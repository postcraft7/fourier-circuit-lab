#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <span>
#include <stdexcept>
#include <string_view>
#include <vector>

using Word = std::uint32_t;
constexpr Word p = 998244353;
constexpr std::size_t n = 256, rows = 512, words = n * rows;
using Row = std::array<Word, n>;
using Clock = std::chrono::steady_clock;
constexpr int samples = 31;

inline Word add(Word a, Word b) {
    Word s = a + b;
    return s < p ? s : s - p;
}
inline Word sub(Word a, Word b) { return a >= b ? a - b : a + p - b; }
inline Word half(Word x) { return (x + ((x & 1) ? p : 0)) >> 1; }

[[gnu::noinline]] bool valid(std::span<const Word> x) {
    return std::ranges::all_of(x, [](Word v) { return v < p; });
}

void classical(std::span<const Word> input, std::span<Word> output, Row& work) {
    if (input.size() != words || output.size() != words)
        throw std::invalid_argument("batch size");
    for (std::size_t row = 0; row < words; row += n) {
        std::copy_n(input.begin() + row, n, work.begin());
        if (!valid(work)) throw std::invalid_argument("noncanonical input");
        for (std::size_t stride = 1; stride < n; stride *= 2)
            for (std::size_t block = 0; block < n; block += 2 * stride)
                for (std::size_t i = block; i < block + stride; ++i) {
                    const auto a = work[i], b = work[i + stride];
                    work[i] = add(a, b);
                    work[i + stride] = sub(a, b);
                }
        std::copy(work.begin(), work.end(), output.begin() + row);
    }
}

struct Plan {
    std::array<bool, n> negative{};
    Plan() {
        for (unsigned i = 0; i < n; ++i)
            negative[i] = (std::popcount((i & 15) & (i >> 4)) & 1) != 0;
    }
    Word phase(unsigned i, Word x) const { return negative[i] ? sub(0, x) : x; }
};

void pair_axis(Row& work, unsigned axis) {
    const unsigned a = 1u << axis, b = a << 4;
    for (unsigned block = 0; block < n; block += 2 * b)
        for (unsigned start = block; start < block + b; start += 2 * a)
            for (unsigned i = start; i < start + a; ++i) {
                auto center = half(add(add(work[i], work[i+a]), add(work[i+b], work[i+a+b])));
                const auto x = work[i], y = work[i+a], z = work[i+b], w = work[i+a+b];
                work[i] = sub(center, w);
                work[i+a] = sub(center, z);
                work[i+b] = sub(center, y);
                work[i+a+b] = sub(center, x);
            }
}

void contracted(std::span<const Word> input, std::span<Word> output, Row& work, const Plan& plan) {
    if (input.size() != words || output.size() != words || !valid(input))
        throw std::invalid_argument("invalid batch");
    for (std::size_t row = 0; row < words; row += n) {
        for (unsigned i = 0; i < n; ++i) work[i] = plan.phase(i, input[row+i]);
        for (unsigned axis = 0; axis < 4; ++axis) pair_axis(work, axis);
        for (unsigned i = 0; i < n; ++i) {
            const auto swapped = ((i & 15) << 4) | (i >> 4);
            output[row+swapped] = static_cast<Word>((std::uint64_t{16} * plan.phase(i, work[i])) % p);
        }
    }
}

std::vector<Word> fixture(const char* path) {
    std::ifstream stream(path, std::ios::binary);
    std::vector<Word> values(words);
    std::array<unsigned char, 4> bytes{};
    for (auto& value : values) {
        if (!stream.read(reinterpret_cast<char*>(bytes.data()), bytes.size()))
            throw std::runtime_error("missing or short fixture");
        value = Word(bytes[0]) | (Word(bytes[1]) << 8) | (Word(bytes[2]) << 16) | (Word(bytes[3]) << 24);
    }
    if (stream.peek() != std::char_traits<char>::eof()) throw std::runtime_error("long fixture");
    return values;
}

std::vector<Word> direct(std::span<const Word> input) {
    std::vector<Word> out(words);
    for (std::size_t row = 0; row < words; row += n)
        for (unsigned k = 0; k < n; ++k) {
            std::int64_t sum = 0;
            for (unsigned i = 0; i < n; ++i)
                sum += (std::popcount(i & k) & 1) ? -std::int64_t(input[row+i]) : input[row+i];
            out[row+k] = static_cast<Word>((sum % p + p) % p);
        }
    return out;
}

struct Workspace {
    std::vector<Word> output = std::vector<Word>(words);
    Row scratch{};
};

// An optimize barrier makes completion observable without hashing in the timer.
void observe(const void* pointer) { asm volatile("" : : "r"(pointer) : "memory"); }

void check(const std::vector<Word>& input, const std::vector<Word>& expected) {
    Workspace ws;
    classical(input, ws.output, ws.scratch);
    if (ws.output != expected) throw std::runtime_error("classical output mismatch");
    contracted(input, ws.output, ws.scratch, Plan{});
    if (ws.output != expected) throw std::runtime_error("contracted output mismatch");
}

template<bool Coded> void measure(std::span<const Word> input) {
    const auto make_plan = [] {
        if constexpr (Coded) return Plan{};
        else return std::array<int, 0>{};
    };
    const auto run = [&](Workspace& ws, const auto& plan) {
        observe(input.data());
        if constexpr (Coded) contracted(input, ws.output, ws.scratch, plan);
        else classical(input, ws.output, ws.scratch);
        observe(ws.output.data());
    };
    Workspace reuse;
    auto plan = make_plan();
    const auto until = Clock::now() + std::chrono::milliseconds(40);
    while (Clock::now() < until) run(reuse, plan);
    const auto ns = [](auto duration) {
        return std::chrono::duration_cast<std::chrono::nanoseconds>(duration).count();
    };
    for (int i = 0; i < samples; ++i) {
        const auto start = Clock::now();
        run(reuse, plan);
        const auto warm_ns = ns(Clock::now() - start);
        const auto fresh_start = Clock::now();
        Workspace fresh;
        auto fresh_plan = make_plan();
        // Keep allocation and plan initialization on the preparation side.
        observe(fresh.output.data());
        observe(fresh.scratch.data());
        observe(&fresh_plan);
        const auto prepared = Clock::now();
        run(fresh, fresh_plan);
        const auto end = Clock::now();
        std::cout << "cpp," << (Coded ? "contracted" : "classical") << "," << i << ","
                  << warm_ns << "," << ns(prepared - fresh_start) << "," << ns(end - fresh_start) << "\n";
    }
}

int main(int argc, char** argv) try {
    if (argc != 2 || (std::string_view(argv[1]) != "--check" && std::string_view(argv[1]) != "--bench"))
        throw std::invalid_argument("usage: matched --check|--bench");
    const auto input = fixture("results/raw/python-input.u32le");
    const auto expected = fixture("results/raw/python-output.u32le");
    if (direct(input) != expected) throw std::runtime_error("direct oracle mismatch");
    check(input, expected);
    std::vector<Word> edge(words);
    for (std::size_t row = 0; row < rows; ++row)
        edge[row*n + row%n] = row < n ? 1 : p-1;
    check(edge, direct(edge));
    std::fill(edge.begin(), edge.end(), p-1);
    check(edge, direct(edge));
    std::fill(edge.begin(), edge.end(), 0);
    check(edge, edge);
    std::cerr << "C++ exact checks passed (fixture, basis batches, p-1, zero)\n";
    if (std::string_view(argv[1]) == "--bench") {
        measure<false>(input);
        measure<true>(input);
    }
} catch (const std::exception& error) {
    std::cerr << error.what() << "\n";
    return 1;
}
