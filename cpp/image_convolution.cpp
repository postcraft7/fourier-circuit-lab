// Single-channel float32, centered linear convolution with a zero exterior.
#ifndef _WIN32
#include <Accelerate/Accelerate.h>
#include <sys/resource.h>
#endif
#include <algorithm>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <memory>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

using Pixels = std::vector<float>;
#ifndef _WIN32
using Clock = std::chrono::steady_clock;
static auto ns(Clock::time_point from, Clock::time_point to) {
  return std::chrono::duration_cast<std::chrono::nanoseconds>(to - from)
      .count();
}
#endif
static uint32_t next(uint32_t &x) {
  x ^= x << 13;
  x ^= x >> 17;
  x ^= x << 5;
  return x;
}
struct Fixture {
  int n, k;
  Pixels image, kernel;
  Fixture(int side, int width)
      : n(side), k(width), image(n * n), kernel(k * k) {
    uint32_t seed = 79;
    for (auto &x : image)
      x = static_cast<float>(next(seed) & 255) / 256;
    for (auto &v : kernel)
      v = static_cast<float>(static_cast<int>(next(seed) % 7) - 3) / 256;
    // A nonzero 2x2 minor rules out an exactly separable kernel.
    kernel[0] = kernel[k + 1] = 1.f / 256;
    kernel[1] = kernel[k] = 0;
  }
};
struct Plan {
  virtual ~Plan() = default;
  virtual void apply(std::span<const float>, std::span<float>) = 0;
  virtual size_t storage() const = 0;
};

// True spatial convolution, vectorizable over output columns. The dyadic
// products on this fixture also make the full spatial accumulation exact in
// binary32.
struct Spatial final : Plan {
  int n, k, stride;
  Pixels padded, flipped;
  Spatial(int side, int width, std::span<const float> kernel)
      : n(side), k(width), stride(n + k - 1), padded(stride * stride),
        flipped(kernel.rbegin(), kernel.rend()) {}
  explicit Spatial(const Fixture &f) : Spatial(f.n, f.k, f.kernel) {}
  void apply(std::span<const float> x, std::span<float> out) override {
    std::fill(padded.begin(), padded.end(), 0.f);
    for (int y = 0; y < n; ++y)
      std::copy_n(x.data() + y * n, n,
                  padded.data() + (y + k / 2) * stride + k / 2);
    std::fill(out.begin(), out.end(), 0.f);
    for (int y = 0; y < n; ++y) {
      float *dst = out.data() + y * n;
      for (int j = 0; j < k; ++j) {
        const float *src = padded.data() + (y + j) * stride;
        for (int i = 0; i < k; ++i) {
          float weight = flipped[j * k + i];
          for (int col = 0; col < n; ++col)
            dst[col] += src[col + i] * weight;
        }
      }
    }
  }
  size_t storage() const override {
    return sizeof(float) * (padded.size() + flipped.size());
  }
};

#ifdef _WIN32
// Thin C interface lets the Windows worker time the same control via ctypes.
extern "C" {
__declspec(dllexport) int spatial_fixture(int n, int k, float *image,
                                         float *kernel) noexcept {
  try {
    const Fixture fixture(n, k);
    std::ranges::copy(fixture.image, image);
    std::ranges::copy(fixture.kernel, kernel);
    return 0;
  } catch (...) {
    return -1;
  }
}
__declspec(dllexport) Spatial *spatial_create(int n, int k,
                                              const float *kernel) noexcept {
  try {
    return new Spatial(n, k, {kernel, size_t(k) * k});
  } catch (...) {
    return nullptr;
  }
}
__declspec(dllexport) void spatial_apply(Spatial *plan, const float *image,
                                        float *output) noexcept {
  const size_t pixels = size_t(plan->n) * plan->n;
  plan->apply({image, pixels}, {output, pixels});
}
__declspec(dllexport) size_t spatial_storage(const Spatial *plan) noexcept {
  return plan->storage();
}
__declspec(dllexport) void spatial_destroy(Spatial *plan) noexcept {
  delete plan;
}
}
#else
struct VImage final : Plan {
  int n, k;
  Pixels weights;
  std::vector<uint8_t> temp;
  vImage_Error convolve(std::span<const float> x, std::span<float> out,
                        vImage_Flags extra) {
    vImage_Buffer src{const_cast<float *>(x.data()), size_t(n), size_t(n),
                      sizeof(float) * n};
    vImage_Buffer dst{out.data(), size_t(n), size_t(n), sizeof(float) * n};
    return vImageConvolve_PlanarF(
        &src, &dst, temp.data(), 0, 0, weights.data(), k, k, 0,
        kvImageDoNotTile | kvImageBackgroundColorFill | extra);
  }
  VImage(const Fixture &f, Pixels &out)
      : n(f.n), k(f.k), weights(f.kernel.rbegin(), f.kernel.rend()) {
    auto bytes = convolve(f.image, out, kvImageGetTempBufferSize);
    if (bytes < 0)
      throw std::runtime_error("vImage temporary-buffer query failed");
    temp.resize(static_cast<size_t>(bytes));
  }
  void apply(std::span<const float> x, std::span<float> out) override {
    if (convolve(x, out, 0) != kvImageNoError)
      throw std::runtime_error("vImage convolution failed");
  }
  size_t storage() const override {
    return sizeof(float) * weights.size() + temp.size();
  }
};
struct Plane {
  Pixels re, im;
  explicit Plane(size_t length) : re(length), im(length) {}
  DSPSplitComplex split() { return {re.data(), im.data()}; }
};
struct Fft final : Plan {
  int n, k, m;
  unsigned bits;
  Plane data, kernel;
  FFTSetup setup;
  void transform(Plane &p, FFTDirection dir) {
    auto split = p.split();
    vDSP_fft2d_zip(setup, &split, 1, m, bits, bits, dir);
  }
  explicit Fft(const Fixture &f)
      : n(f.n), k(f.k), m(static_cast<int>(std::bit_ceil(unsigned(n + k - 1)))),
        bits(std::bit_width(unsigned(m)) - 1), data(m * m), kernel(m * m),
        setup(vDSP_create_fftsetup(bits, kFFTRadix2)) {
    if (!setup)
      throw std::runtime_error("vDSP setup failed");
    for (int j = 0; j < k; ++j)
      std::copy_n(f.kernel.data() + j * k, k, kernel.re.data() + j * m);
    transform(kernel, FFT_FORWARD);
  }
  Fft(const Fft &) = delete;
  Fft &operator=(const Fft &) = delete;
  ~Fft() override { vDSP_destroy_fftsetup(setup); }
  void apply(std::span<const float> x, std::span<float> out) override {
    std::fill(data.re.begin(), data.re.end(), 0.f);
    std::fill(data.im.begin(), data.im.end(), 0.f);
    for (int y = 0; y < n; ++y)
      std::copy_n(x.data() + y * n, n, data.re.data() + y * m);
    transform(data, FFT_FORWARD);
    for (size_t i = 0; i < data.re.size(); ++i) {
      float a = data.re[i], b = data.im[i], c = kernel.re[i], d = kernel.im[i];
      data.re[i] = a * c - b * d;
      data.im[i] = a * d + b * c;
    }
    transform(data, FFT_INVERSE);
    const float scale = 1.f / (m * m);
    for (int y = 0; y < n; ++y)
      for (int x0 = 0; x0 < n; ++x0)
        out[y * n + x0] = scale * data.re[(y + k / 2) * m + x0 + k / 2];
  }
  size_t storage() const override { return 4 * sizeof(float) * data.re.size(); }
};

static std::unique_ptr<Plan> plan(const std::string &method, const Fixture &f,
                                  Pixels &out) {
  if (method == "spatial")
    return std::make_unique<Spatial>(f);
  if (method == "vimage")
    return std::make_unique<VImage>(f, out);
  if (method == "vdsp2d")
    return std::make_unique<Fft>(f);
  throw std::runtime_error("unknown method");
}
static void verify(const Fixture &f) {
  Pixels expected(f.n * f.n), out(expected.size());
  Spatial(f).apply(f.image, expected);
  for (const std::string method : {"vimage", "vdsp2d"}) {
    plan(method, f, out)->apply(f.image, out);
    double max_abs = 0, norm = 0, sq = 0, ref_peak = 0;
    for (size_t i = 0; i < out.size(); ++i) {
      if (!std::isfinite(out[i]))
        throw std::runtime_error("nonfinite image output");
      double ref = expected[i], delta = out[i] - ref;
      ref_peak = std::max(ref_peak, std::abs(ref));
      max_abs = std::max(max_abs, std::abs(delta));
      norm += ref * ref;
      sq += delta * delta;
    }
    double rel = norm ? std::sqrt(sq / norm) : 0.;
    if (max_abs > 3e-5 * std::max(1., ref_peak) || rel > 3e-5 ||
        (!norm && max_abs != 0)) {
      std::cerr << method << " max=" << max_abs << " relative=" << rel << "\n";
      throw std::runtime_error("full image disagrees with spatial convolution");
    }
    std::cout << "{\"method\":\"" << method << "\",\"max_abs\":" << max_abs
              << ",\"relative_l2\":" << rel << ",\"pixels\":" << out.size()
              << "}\n";
  }
}
static void measure(const std::string &method, const Fixture &f) {
  Pixels out(f.n * f.n);
  auto start = Clock::now();
  auto p = plan(method, f, out);
  auto ready = Clock::now();
  p->apply(f.image, out);
  auto first = Clock::now();
  std::vector<int64_t> samples;
  for (int i = 0; i < 6; ++i) {
    auto t = Clock::now();
    p->apply(f.image, out);
    auto end = Clock::now();
    if (i)
      samples.push_back(ns(t, end));
  }
  double checksum = 0;
  for (auto x : out)
    checksum += x;
  rusage usage{};
  if (getrusage(RUSAGE_SELF, &usage))
    throw std::runtime_error("getrusage");
  std::cout << "{\"plan_ns\":" << ns(start, ready)
            << ",\"first_total_ns\":" << ns(start, first)
            << ",\"explicit_bytes\":"
            << p->storage() + sizeof(float) * (f.image.size() +
                                               f.kernel.size() + out.size())
            << ",\"process_max_rss_bytes\":" << usage.ru_maxrss
            << ",\"checksum\":" << checksum << ",\"reuse_ns\":[";
  for (size_t i = 0; i < samples.size(); ++i)
    std::cout << (i ? "," : "") << samples[i];
  std::cout << "]}\n";
}
int main(int argc, char **argv) {
  try {
    if (argc != 4)
      throw std::runtime_error("usage: image_convolution "
                               "check|spatial|vimage|vdsp2d SIDE ODD_KERNEL");
    int n = std::stoi(argv[2]), k = std::stoi(argv[3]);
    if (n < 8 || n > 1024 || k < 3 || k > 63 || !(k % 2) || k > n)
      throw std::runtime_error("unsupported dimensions");
    Fixture f(n, k);
    if (std::string(argv[1]) == "check") {
      verify(f);
      if (n == 16) {
        std::fill(f.image.begin(), f.image.end(), 0.f);
        verify(f);
        f.image[0] = 1;
        verify(f);
      }
    } else
      measure(argv[1], f);
  } catch (const std::exception &e) {
    std::cerr << e.what() << "\n";
    return 1;
  }
}
#endif
