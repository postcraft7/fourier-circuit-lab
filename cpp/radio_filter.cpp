// A waveform-only service. Both engines implement the same causal linear-phase
// FIR.
#ifdef _WIN32
#include <fftw3.h>
#else
#include <Accelerate/Accelerate.h>
#endif
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <memory>
#include <numbers>
#include <stdexcept>
#include <string>
#include <vector>

constexpr int hop = 512, taps = 513, n = 1024, mid = 256, rate = 48000;
using Block = std::array<float, hop>;
using Signal = std::array<float, n>;
using Coeff = std::array<float, taps>;
using Clock = std::chrono::steady_clock;

static Coeff design() {
  Coeff h{};
  const double pi = std::numbers::pi;
  auto ideal = [&](int fc, int i) {
    return i ? std::sin(2 * pi * fc * i / rate) / (pi * i) : 2. * fc / rate;
  };
  for (int i = 0; i <= mid; ++i) {
    double window = .42 - .5 * std::cos(2 * pi * i / (taps - 1)) +
                    .08 * std::cos(4 * pi * i / (taps - 1));
    h[i] = h[taps - 1 - i] = static_cast<float>(
        window * (ideal(2700, mid - i) - ideal(300, mid - i)));
  }
  return h;
}

struct Engine {
  Signal history{};
  virtual ~Engine() = default;
  virtual void compute(Block &) = 0;
  virtual size_t explicit_bytes() const = 0;
  void step(const Block &in, Block &out) {
    std::copy_n(history.begin() + hop, hop, history.begin());
    std::copy(in.begin(), in.end(), history.begin() + hop);
    compute(out);
  }
};
struct Direct final : Engine {
  Coeff h = design();
  void compute(Block &out) override {
    // Symmetry makes the forward coefficient order equal its reversal.
#ifdef _WIN32
    out.fill(0.f);
    for (int tap = 0; tap < taps; ++tap)
      for (int i = 0; i < hop; ++i)
        out[i] += history[i + tap] * h[tap];
#else
    vDSP_conv(history.data(), 1, h.data(), 1, out.data(), 1, hop, taps);
#endif
  }
  size_t explicit_bytes() const override {
    return sizeof(history) + sizeof(h) + 2 * sizeof(Block);
  }
};
#ifdef _WIN32
struct OverlapSave final : Engine {
  alignas(64) Signal time{};
  alignas(64) fftwf_complex bins[hop + 1]{};
  alignas(64) fftwf_complex filter[hop + 1]{};
  using Plan = std::unique_ptr<fftwf_plan_s, decltype(&fftwf_destroy_plan)>;
  Plan forward{fftwf_plan_dft_r2c_1d(n, time.data(), bins, FFTW_ESTIMATE),
               fftwf_destroy_plan};
  Plan inverse{fftwf_plan_dft_c2r_1d(n, bins, time.data(), FFTW_ESTIMATE),
               fftwf_destroy_plan};
  OverlapSave() {
    if (!forward || !inverse)
      throw std::runtime_error("FFTW plan");
    const auto h = design();
    std::ranges::copy(h, time.begin());
    fftwf_execute(forward.get());
    for (int k = 0; k <= hop; ++k) {
      filter[k][0] = bins[k][0];
      filter[k][1] = bins[k][1];
    }
  }
  void compute(Block &out) override {
    time = history;
    fftwf_execute(forward.get());
    for (int k = 0; k <= hop; ++k) {
      const float re = bins[k][0], im = bins[k][1];
      bins[k][0] = re * filter[k][0] - im * filter[k][1];
      bins[k][1] = re * filter[k][1] + im * filter[k][0];
    }
    fftwf_execute(inverse.get());
    for (int i = 0; i < hop; ++i)
      out[i] = time[hop + i] / n;
  }
  size_t explicit_bytes() const override {
    return sizeof(history) + sizeof(time) + sizeof(bins) + sizeof(filter) +
           2 * sizeof(Block);
  }
};
#else
struct Split {
  Block re{}, im{};
  DSPSplitComplex parts() { return {re.data(), im.data()}; }
};
struct OverlapSave final : Engine {
  Split x, filter;
  FFTSetup plan = vDSP_create_fftsetup(10, kFFTRadix2);
  void transform(Split &a, FFTDirection direction) {
    auto p = a.parts();
    vDSP_fft_zrip(plan, &p, 1, 10, direction);
  }
  OverlapSave() {
    if (!plan)
      throw std::runtime_error("vDSP plan");
    auto h = design();
    for (int i = 0; i < taps; ++i)
      (i % 2 ? filter.im : filter.re)[i / 2] = h[i];
    transform(filter, FFT_FORWARD);
    for (int k = 0; k < hop; ++k) {
      filter.re[k] *= .5f;
      filter.im[k] *= .5f;
    }
  }
  OverlapSave(const OverlapSave &) = delete;
  OverlapSave &operator=(const OverlapSave &) = delete;
  ~OverlapSave() override { vDSP_destroy_fftsetup(plan); }
  void compute(Block &out) override {
    for (int j = 0; j < hop; ++j) {
      x.re[j] = history[2 * j];
      x.im[j] = history[2 * j + 1];
    }
    transform(x, FFT_FORWARD);
    x.re[0] *= filter.re[0];
    x.im[0] *= filter.im[0];
    for (int k = 1; k < hop; ++k) {
      float re = x.re[k], im = x.im[k];
      x.re[k] = re * filter.re[k] - im * filter.im[k];
      x.im[k] = re * filter.im[k] + im * filter.re[k];
    }
    transform(x, FFT_INVERSE);
    for (int i = 0; i < hop; i += 2) {
      out[i] = x.re[(hop + i) / 2] / (2 * n);
      out[i + 1] = x.im[(hop + i) / 2] / (2 * n);
    }
  }
  size_t explicit_bytes() const override {
    return sizeof(history) + sizeof(x) + sizeof(filter) + 2 * sizeof(Block);
  }
};
#endif

static float noise(uint32_t &s) {
  s ^= s << 13;
  s ^= s >> 17;
  s ^= s << 5;
  return (float(int(s & 65535) - 32768)) / 32768;
}
static void check() {
  auto h = design();
  double pass_error = 0, stop = 0;
  for (int hz = 0; hz <= rate / 2; ++hz) {
    if (hz > 50 && hz < 600)
      continue;
    if (hz > 2200 && hz < 3550)
      continue;
    double gain = h[mid];
    for (int j = 1; j <= mid; ++j)
      gain += 2 * h[mid + j] * std::cos(2 * std::numbers::pi * hz * j / rate);
    if (hz >= 600 && hz <= 2200)
      pass_error = std::max(pass_error, std::abs(gain - 1));
    else
      stop = std::max(stop, std::abs(gain));
  }
  if (pass_error > .02 || stop > .01)
    throw std::runtime_error("FIR response outside specified grid");
  Direct direct;
  OverlapSave fft;
  std::vector<float> source(8 * hop + 13);
  uint32_t seed = 113;
  for (auto &v : source)
    v = noise(seed);
  source[0] = 1;
  source[hop - 1] = -1;
  std::array<double, 2> abs{}, square{};
  double norm = 0;
  for (size_t base = 0; base < source.size() + taps - 1; base += hop) {
    Block in{}, a{}, b{};
    for (int j = 0; j < hop && base + j < source.size(); ++j)
      in[j] = source[base + j];
    direct.step(in, a);
    fft.step(in, b);
    for (int j = 0; j < hop; ++j) {
      size_t i = base + j;
      double exact = 0;
      for (int k = 0; k < taps && size_t(k) <= i; ++k)
        if (i - k < source.size())
          exact += double(h[k]) * source[i - k];
      norm += exact * exact;
      const float values[] = {a[j], b[j]};
      for (int m = 0; m < 2; ++m) {
        double d = values[m] - exact;
        if (!std::isfinite(d))
          throw std::runtime_error("nonfinite waveform");
        abs[m] = std::max(abs[m], std::abs(d));
        square[m] += d * d;
      }
    }
  }
  for (int m = 0; m < 2; ++m) {
    double rel = std::sqrt(square[m] / norm);
    if (abs[m] > 2e-5 || rel > 2e-5)
      throw std::runtime_error("FIR waveform mismatch");
    std::cout << "{\"method\":\"" << (m ? "overlap_save" : "direct")
              << "\",\"max_abs\":" << abs[m] << ",\"relative_l2\":" << rel
              << ",\"max_pass_gain_error\":" << pass_error
              << ",\"max_stop_gain\":" << stop << "}\n";
  }
}
static long long elapsed(Clock::time_point start) {
  return std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now() -
                                                              start)
      .count();
}
template <class T> static void measure() {
  auto start = Clock::now();
  T engine;
  auto setup = elapsed(start);
  std::array<long long, 512> samples{};
  Block in{}, out{};
  uint32_t seed = 113;
  double checksum = 0;
  for (int i = 0; i < 64 + 512; ++i) {
    for (auto &v : in)
      v = noise(seed);
    start = Clock::now();
    engine.step(in, out);
    auto t = elapsed(start);
    checksum += out[i % hop];
    if (i >= 64)
      samples[i - 64] = t;
  }
  std::cout << "{\"setup_ns\":" << setup
            << ",\"explicit_bytes\":" << engine.explicit_bytes()
            << ",\"checksum\":" << checksum << ",\"block_ns\":[";
  for (size_t i = 0; i < samples.size(); ++i)
    std::cout << (i ? "," : "") << samples[i];
  std::cout << "]}\n";
}
int main(int argc, char **argv) {
  try {
    if (argc != 2)
      throw std::runtime_error("usage: radio_filter check|direct|overlap_save");
    std::string mode = argv[1];
    if (mode == "check")
      check();
    else if (mode == "direct")
      measure<Direct>();
    else if (mode == "overlap_save")
      measure<OverlapSave>();
    else
      throw std::runtime_error("unknown mode");
  } catch (const std::exception &e) {
    std::cerr << e.what() << "\n";
    return 1;
  }
}
