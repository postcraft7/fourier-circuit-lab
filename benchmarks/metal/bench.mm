#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#include <algorithm>
#include <array>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <utility>

extern "C" {
void *fft_plan(size_t);
void fft_run(void *, size_t, const float *, float *);
void fft_drop(void *);
void fft_reference(size_t, const float *, double *);
void *wht_plan(size_t, const uint32_t *);
void wht_run(void *, size_t, const uint32_t *, uint32_t *);
void wht_drop(void *);
void wht_reference(size_t, const uint32_t *, uint32_t *);
void *vdsp_plan();
void vdsp_run(void *, size_t, const float *, float *);
void vdsp_drop(void *);
}

using Clock = std::chrono::steady_clock;
double us(Clock::time_point start) {
    return std::chrono::duration<double, std::micro>(Clock::now() - start).count();
}
[[noreturn]] void fail(const char *message) {
    std::fprintf(stderr, "%s\n", message ? message : "Metal operation failed");
    std::exit(1);
}
uint32_t xorshift(uint32_t &x) {
    x ^= x << 13;
    x ^= x >> 17;
    x ^= x << 5;
    return x;
}
void write_samples(FILE *file, const char *key, const std::vector<double> &v) {
    std::fprintf(file, ",\"%s\":[", key);
    for (size_t i = 0; i < v.size(); ++i)
        std::fprintf(file, "%s%.4f", i ? "," : "", v[i]);
    std::fputc(']', file);
}

std::pair<double, double> timing(id<MTLCommandBuffer> command, Clock::time_point start,
                                 const uint32_t *invalid_input) {
    if (command.status != MTLCommandBufferStatusCompleted)
        fail(command.error.localizedDescription.UTF8String);
    if (invalid_input && *invalid_input != 0)
        fail("out-of-range WHT input");
    const double wall = us(start);
    const double gpu = (command.GPUEndTime - command.GPUStartTime) * 1e6;
    if (!(gpu > 0))
        fail("GPU timer unavailable");
    return {wall, gpu};
}
void encode_fft(id<MTLComputeCommandEncoder> encoder, id<MTLComputePipelineState> fft, id<MTLBuffer> input,
                id<MTLBuffer> output, id<MTLBuffer> roots, unsigned rows) {
    [encoder setComputePipelineState:fft];
    [encoder setBuffer:input offset:0 atIndex:0];
    [encoder setBuffer:output offset:0 atIndex:1];
    [encoder setBuffer:roots offset:0 atIndex:2];
    [encoder dispatchThreadgroups:MTLSizeMake(rows, 1, 1) threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];
}

double fft_error(const float *values, const std::vector<double> &reference, size_t rows) {
    double maximum = 0.0;
    for (size_t row = 0; row < rows; ++row) {
        double error = 0.0, total = 0.0;
        for (size_t k = 0; k < 2050; ++k) {
            size_t pos = 2050 * row + k;
            double diff = values[pos] - reference[pos];
            error += diff * diff;
            total += reference[pos] * reference[pos];
        }
        if (total == 0.0 && error != 0.0)
            fail("FFT of a zero row was not zero");
        double rel = total == 0.0 ? 0.0 : std::sqrt(error / total);
        if (!(rel < 2e-5) || values[2050 * row + 1] != 0 || values[2050 * row + 2049] != 0)
            fail("FFT validation failed");
        maximum = std::max(maximum, rel);
    }
    return maximum;
}

// Shared buffers are created and initialized before timing. The timer starts
// before obtaining a command buffer and ends after completion and status checks.
void measure(id<MTLDevice> dev, id<MTLCommandQueue> queue, id<MTLComputePipelineState> pipeline,
             id<MTLBuffer> roots, bool fft, uint32_t rows, unsigned run, FILE *raw) {
    size_t n = fft ? 2048 : 256;
    size_t output_words = rows * (fft ? 2050 : 256);
    id<MTLBuffer> input = [dev newBufferWithLength:rows * n * 4 options:MTLResourceStorageModeShared];
    id<MTLBuffer> output = [dev newBufferWithLength:output_words * 4 options:MTLResourceStorageModeShared];
    id<MTLBuffer> invalid = [dev newBufferWithLength:4 options:MTLResourceStorageModeShared];
    if (!input || !output || !invalid)
        fail("shared buffer allocation failed");
    auto *xi = static_cast<uint32_t *>(input.contents);
    auto *yi = static_cast<uint32_t *>(output.contents);
    auto *xf = static_cast<float *>(input.contents);
    auto *yf = static_cast<float *>(output.contents);
    auto *bad = static_cast<uint32_t *>(invalid.contents);
    uint32_t random = 0x59a121bu ^ (10991u * run + rows);
    constexpr uint32_t p = 998244353;
    for (size_t i = 0; i < n * rows; ++i) {
        uint32_t a = xorshift(random);
        if (fft)
            xf[i] = static_cast<float>(double(a) / double(UINT32_MAX) - 0.5);
        else
            xi[i] = i % 67 == 0 ? p - 1 : i % 73 == 0 ? 0 : a % p;
    }
    std::vector<double> reference_f;
    std::vector<uint32_t> reference_i;
    void *pr = nullptr, *vd = nullptr;
    if (fft) {
        pr = fft_plan(rows);
        vd = vdsp_plan();
        reference_f.resize(output_words);
        fft_reference(rows, xf, reference_f.data());
    } else {
        std::vector<uint32_t> train(n * rows);
        for (auto &v : train)
            v = xorshift(random) % p;
        pr = wht_plan(rows, train.data());
        reference_i.resize(output_words);
        wht_reference(rows, xi, reference_i.data());
    }
    auto gpu_call = [&]() -> std::pair<double, double> {
        @autoreleasepool {
            auto start = Clock::now();
            *bad = 0;
            id<MTLCommandBuffer> command = [queue commandBuffer];
            id<MTLComputeCommandEncoder> enc = [command computeCommandEncoder];
            if (fft) {
                encode_fft(enc, pipeline, input, output, roots, rows);
            } else {
                [enc setComputePipelineState:pipeline];
                [enc setBuffer:input offset:0 atIndex:0];
                [enc setBuffer:output offset:0 atIndex:1];
                [enc setBytes:&rows length:sizeof(rows) atIndex:2];
                [enc setBuffer:invalid offset:0 atIndex:3];
                [enc dispatchThreadgroups:MTLSizeMake((rows + 3) / 4, 1, 1)
                    threadsPerThreadgroup:MTLSizeMake(128, 1, 1)];
            }
            [enc endEncoding];
            [command commit];
            [command waitUntilCompleted];
            return timing(command, start, fft ? nullptr : bad);
        }
    };
    auto cpu_call = [&](unsigned method) {
        if (!fft)
            wht_run(pr, rows, xi, yi);
        else if (method == 0)
            fft_run(pr, rows, xf, yf);
        else
            vdsp_run(vd, rows, xf, yf);
    };
    auto check = [&]() {
        if (!fft) {
            if (std::memcmp(yi, reference_i.data(), 4 * output_words))
                fail("WHT coefficient mismatch");
            return 0.0;
        }
        return fft_error(yf, reference_f, rows);
    };
    std::vector<double> pr_us, vd_us, wall_us, gpu_us;
    unsigned methods = fft ? 3 : 2;
    double errors[3]{};
    for (unsigned method = 0; method < methods; ++method) {
        std::memset(output.contents, 0xff, output.length);
        if (method == methods - 1)
            gpu_call();
        else
            cpu_call(method);
        errors[method] = check();
    }
    // CPU durations average repeated hot calls for sub-microsecond cases.
    // One GPU submission always produces exactly one batch and is waited for.
    unsigned repeats = std::min(64u, std::max(1u, 128u / rows));
    for (unsigned i = 0; i < 40; ++i) {
        for (unsigned j = 0; j < methods; ++j) {
            unsigned method = (i + j + run) % methods;
            if (method == methods - 1) {
                auto [wall, gpu] = gpu_call();
                if (i >= 9) {
                    wall_us.push_back(wall);
                    gpu_us.push_back(gpu);
                }
            } else {
                auto start = Clock::now();
                for (unsigned rep = 0; rep < repeats; ++rep)
                    cpu_call(method);
                double dur = us(start) / repeats;
                if (i >= 9)
                    (method == 0 ? pr_us : vd_us).push_back(dur);
            }
        }
    }
    std::fprintf(raw,
                 "{\"run\":%u,\"work\":\"%s\",\"rows\":%u,\"cpu_reps\":%u,\"max_row_relative_l2_gpu\":%."
                 "12g,\"max_row_relative_l2_pr\":%.12g",
                 run, fft ? "rfft2048f32" : "wht256mod", rows, repeats, errors[methods - 1], errors[0]);
    write_samples(raw, "pr14_cpu_us", pr_us);
    if (fft)
        write_samples(raw, "vdsp_cpu_us", vd_us);
    write_samples(raw, "metal_wall_us", wall_us);
    write_samples(raw, "metal_gpu_us", gpu_us);
    std::fputs("}\n", raw);
    std::fflush(raw);
    if (fft) {
        fft_drop(pr);
        vdsp_drop(vd);
    } else
        wht_drop(pr);
}

// Control for the effect of materializing intermediates in device memory.
// Each version is committed exactly once, waited for and checked on the CPU.
void fusion_test(id<MTLDevice> dev, id<MTLCommandQueue> q, id<MTLComputePipelineState> fused,
                 id<MTLComputePipelineState> load, id<MTLComputePipelineState> stage,
                 id<MTLComputePipelineState> store, id<MTLBuffer> roots, unsigned rows, unsigned run,
                 FILE *raw) {
    auto input = [dev newBufferWithLength:size_t(rows) * 8192 options:MTLResourceStorageModeShared];
    auto output = [dev newBufferWithLength:size_t(rows) * 8200 options:MTLResourceStorageModeShared];
    auto scratch = [dev newBufferWithLength:input.length options:MTLResourceStorageModePrivate];
    if (!input || !output || !scratch)
        fail("fusion buffer allocation failed");
    auto *x = static_cast<float *>(input.contents);
    auto *y = static_cast<float *>(output.contents);
    uint32_t state = 0x1e3ab2u + run * 13 + rows;
    for (size_t i = 0; i < input.length / 4; i++)
        x[i] = float(double(xorshift(state)) / double(UINT32_MAX) - 0.5);
    std::vector<double> ref(output.length / 4);
    fft_reference(rows, x, ref.data());
    auto dispatch = [&](bool split) -> std::pair<double, double> {
        @autoreleasepool {
            auto start = Clock::now();
            auto cb = [q commandBuffer];
            auto enc = [cb computeCommandEncoder];
            if (!split) {
                encode_fft(enc, fused, input, output, roots, rows);
            } else {
                [enc setComputePipelineState:load];
                [enc setBuffer:input offset:0 atIndex:0];
                [enc setBuffer:scratch offset:0 atIndex:1];
                [enc dispatchThreadgroups:MTLSizeMake(4 * rows, 1, 1)
                    threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];
                [enc memoryBarrierWithScope:MTLBarrierScopeBuffers];
                [enc setComputePipelineState:stage];
                [enc setBuffer:scratch offset:0 atIndex:0];
                [enc setBuffer:roots offset:0 atIndex:1];
                for (uint32_t span = 1; span < 1024; span *= 2) {
                    [enc setBytes:&span length:sizeof(span) atIndex:2];
                    [enc dispatchThreadgroups:MTLSizeMake(2 * rows, 1, 1)
                        threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];
                    [enc memoryBarrierWithScope:MTLBarrierScopeBuffers];
                }
                [enc setComputePipelineState:store];
                [enc setBuffer:scratch offset:0 atIndex:0];
                [enc setBuffer:output offset:0 atIndex:1];
                [enc setBuffer:roots offset:0 atIndex:2];
                [enc dispatchThreadgroups:MTLSizeMake(4 * rows, 1, 1)
                    threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];
            }
            [enc endEncoding];
            [cb commit];
            [cb waitUntilCompleted];
            return timing(cb, start, nullptr);
        }
    };
    std::vector<double> wall[2], gpu[2];
    std::vector<float> first(output.length / 4);
    double error[2]{};
    for (int variant = 0; variant < 2; ++variant) {
        std::memset(y, 0xff, output.length);
        dispatch(variant);
        error[variant] = fft_error(y, ref, rows);
        if (variant == 0)
            std::memcpy(first.data(), y, output.length);
        else if (std::memcmp(first.data(), y, output.length))
            fail("split/fused arithmetic differs");
    }
    for (unsigned i = 0; i < 40; ++i) {
        for (unsigned j = 0; j < 2; ++j) {
            int variant = (run + i + j) % 2;
            auto [w, g] = dispatch(variant);
            if (i >= 9) {
                wall[variant].push_back(w);
                gpu[variant].push_back(g);
            }
        }
    }
    std::fprintf(raw,
                 "{\"run\":%u,\"work\":\"rfft2048f32-fusion\",\"rows\":%u,\"bitwise_equal\":true,\"max_row_"
                 "relative_l2_gpu\":%.12g",
                 run, rows, error[0]);
    write_samples(raw, "fused_wall_us", wall[0]);
    write_samples(raw, "split_wall_us", wall[1]);
    write_samples(raw, "fused_gpu_us", gpu[0]);
    write_samples(raw, "split_gpu_us", gpu[1]);
    std::fputs("}\n", raw);
    std::fflush(raw);
}

// Both shuffle variants use the same input/output/roots as the fused control.
constexpr size_t shuffle_kernel_count = 3;
struct ShuffleVariant {
    const char *name;
    id<MTLComputePipelineState> pipeline;
};

void shuffle_test(id<MTLDevice> dev, id<MTLCommandQueue> queue, id<MTLBuffer> roots,
                  const std::array<ShuffleVariant, shuffle_kernel_count> &variants, unsigned rows, unsigned run,
                  bool fixtures) {
    auto input = [dev newBufferWithLength:size_t(rows) * 2048 * sizeof(float)
                                  options:MTLResourceStorageModeShared];
    auto output = [dev newBufferWithLength:size_t(rows) * 2050 * sizeof(float)
                                   options:MTLResourceStorageModeShared];
    if (!input || !output)
        fail("shuffle buffer allocation failed");
    auto *x = static_cast<float *>(input.contents);
    auto *y = static_cast<float *>(output.contents);
    if (fixtures) {
        // Zero, even/odd shifted impulses, DC, Nyquist, and a complex-valued
        // positive-frequency bin from a real mix of a cosine and a sine.
        std::fill_n(x, rows * 2048, 0.0f);
        x[2048 + 42] = -1;
        x[2 * 2048 + 43] = 1;
        for (unsigned i = 0; i < 2048; ++i) {
            x[3 * 2048 + i] = 0.25f;
            x[4 * 2048 + i] = i % 2 == 0 ? 0.5f : -0.5f;
            const double angle = 2 * std::acos(-1.0) * 137 * i / 2048;
            x[5 * 2048 + i] = float(std::cos(angle) + 0.25 * std::sin(angle));
        }
    } else {
        uint32_t state = 0x1e3ab2u + run * 13 + rows;
        for (size_t i = 0; i < input.length / sizeof(float); ++i)
            x[i] = float(double(xorshift(state)) / double(UINT32_MAX) - 0.5);
    }
    std::vector<double> reference(output.length / sizeof(float));
    fft_reference(rows, x, reference.data());

    auto dispatch = [&](id<MTLComputePipelineState> pipeline) {
        @autoreleasepool {
            auto start = Clock::now();
            auto command = [queue commandBuffer];
            auto enc = [command computeCommandEncoder];
            encode_fft(enc, pipeline, input, output, roots, rows);
            [enc endEncoding];
            [command commit];
            [command waitUntilCompleted];
            return timing(command, start, nullptr);
        }
    };
    std::array<double, shuffle_kernel_count> errors;
    for (size_t i = 0; i < variants.size(); ++i) {
        std::memset(y, 0xff, output.length);
        dispatch(variants[i].pipeline);
        errors[i] = fft_error(y, reference, rows);
    }

    std::array<std::vector<double>, shuffle_kernel_count> wall, gpu;
    if (!fixtures) {
        for (unsigned i = 0; i < 40; ++i) {
            for (unsigned j = 0; j < variants.size(); ++j) {
                size_t variant = (run + i + j) % variants.size();
                auto [w, g] = dispatch(variants[variant].pipeline);
                if (i >= 9) {
                    wall[variant].push_back(w);
                    gpu[variant].push_back(g);
                }
            }
        }
    }
    for (size_t i = 0; i < variants.size(); ++i) {
        std::printf("{\"run\":%u,\"rows\":%u,\"fixtures\":%s,\"kernel\":\"%s\","
                    "\"max_row_relative_l2\":%.12g",
                    run, rows, fixtures ? "true" : "false", variants[i].name, errors[i]);
        if (!fixtures) {
            write_samples(stdout, "wall_us", wall[i]);
            write_samples(stdout, "gpu_us", gpu[i]);
        }
        std::puts("}");
    }
    std::fflush(stdout);
}

int main(int argc, char **argv) {
    if (argc != 3)
        fail("usage: metal-worker mixed|fusion|shuffle TRIAL");
    const bool fusion = std::strcmp(argv[1], "fusion") == 0;
    const bool shuffle = std::strcmp(argv[1], "shuffle") == 0;
    if (!fusion && !shuffle && std::strcmp(argv[1], "mixed") != 0)
        fail("expected mixed, fusion or shuffle");
    unsigned run = 0;
    const char *end = argv[2] + std::strlen(argv[2]);
    const auto parsed = std::from_chars(argv[2], end, run);
    if (parsed.ec != std::errc{} || parsed.ptr != end)
        fail("expected an unsigned trial number");
    @autoreleasepool {
        id<MTLDevice> dev = MTLCreateSystemDefaultDevice();
        if (!dev)
            fail("Metal device unavailable");
        id<MTLCommandQueue> queue = [dev newCommandQueue];
        if (!queue)
            fail("Metal command queue unavailable");
        NSError *error = nil;
        NSString *source = [NSString stringWithContentsOfFile:@"kernels.metal"
                                                     encoding:NSUTF8StringEncoding
                                                        error:&error];
        if (!source)
            fail(error.localizedDescription.UTF8String);
        if (fusion || shuffle) {
            NSString *path = fusion ? @"split.metal" : @"shuffle.metal";
            NSString *extra = [NSString stringWithContentsOfFile:path
                                                        encoding:NSUTF8StringEncoding
                                                           error:&error];
            if (!extra)
                fail(error.localizedDescription.UTF8String);
            source = [source stringByAppendingString:extra];
        }
        MTLCompileOptions *opts = [MTLCompileOptions new];
        opts.mathMode = MTLMathModeSafe;
        id<MTLLibrary> library = [dev newLibraryWithSource:source options:opts error:&error];
        if (!library)
            fail(error.localizedDescription.UTF8String);
        auto pipeline = [&](NSString *name) {
            NSError *e = nil;
            id<MTLComputePipelineState> result =
                [dev newComputePipelineStateWithFunction:[library newFunctionWithName:name] error:&e];
            if (!result)
                fail(e.localizedDescription.UTF8String);
            return result;
        };
        auto fft = pipeline(@"rfft2048"), wht = pipeline(@"wht256");
        if (!dev.hasUnifiedMemory || wht.threadExecutionWidth != 32 ||
            wht.maxTotalThreadsPerThreadgroup < 128 || fft.maxTotalThreadsPerThreadgroup < 256 ||
            dev.maxThreadgroupMemoryLength < 8192)
            fail("prototype expects unified memory, 32-lane WHT and 256-thread FFT groups");
        id<MTLBuffer> roots = [dev newBufferWithLength:1024 * 2 * sizeof(float)
                                               options:MTLResourceStorageModeShared];
        if (!roots)
            fail("twiddle buffer allocation failed");
        float *cs = static_cast<float *>(roots.contents);
        for (int i = 0; i < 1024; i++) {
            double a = -2 * std::acos(-1.0) * i / 2048;
            cs[2 * i] = std::cos(a);
            cs[2 * i + 1] = std::sin(a);
        }
        if (shuffle) {
            const std::array<ShuffleVariant, shuffle_kernel_count> variants{{
                {"fused", fft}, {"simd", pipeline(@"rfft2048_simd")}, {"quad", pipeline(@"rfft2048_quad")},
            }};
            for (const auto &variant : variants)
                if (variant.pipeline.threadExecutionWidth != 32 ||
                    variant.pipeline.maxTotalThreadsPerThreadgroup < 256)
                    fail("shuffle comparison requires 32-lane SIMD and 256-thread groups");
            std::printf("{\"device\":\"%s\",\"thread_width\":%lu,\"threads_per_group\":256,\"run\":%u,"
                        "\"warm_rounds\":9,\"timed_rounds\":31}\n",
                        dev.name.UTF8String, (unsigned long)fft.threadExecutionWidth, run);
            shuffle_test(dev, queue, roots, variants, 6, run, true);
            std::array<unsigned, 6> sizes{1, 8, 32, 128, 512, 2048};
            std::rotate(sizes.begin(), sizes.begin() + run % sizes.size(), sizes.end());
            for (auto rows : sizes)
                @autoreleasepool {
                    shuffle_test(dev, queue, roots, variants, rows, run, false);
                }
            return 0;
        }
        if (fusion) {
            auto load = pipeline(@"split_load"), stage = pipeline(@"split_stage"),
                 store = pipeline(@"split_store");
            std::vector<uint32_t> sizes{1, 32, 128, 512, 2048};
            std::rotate(sizes.begin(), sizes.begin() + run % sizes.size(), sizes.end());
            for (auto rows : sizes)
                @autoreleasepool {
                    fusion_test(dev, queue, fft, load, stage, store, roots, rows, run, stdout);
                }
            return 0;
        }
        std::fprintf(stdout,
                     "{\"device\":\"%s\",\"run\":%u,\"thread_width\":%lu,\"warm_rounds\":9,\"timed_"
                     "rounds\":31,\"gpu_submissions_per_sample\":1,\"shared\":true}\n",
                     dev.name.UTF8String, run, (unsigned long)wht.threadExecutionWidth);
        std::vector<uint32_t> batches{1, 8, 32, 128, 512, 2048};
        std::rotate(batches.begin(), batches.begin() + run % batches.size(), batches.end());
        for (uint32_t rows : batches) {
            for (int j = 0; j < 2; j++)
                @autoreleasepool {
                    bool is_fft = (run + j) % 2 == 0;
                    measure(dev, queue, is_fft ? fft : wht, roots, is_fft, rows, run, stdout);
                }
        }
    }
}
