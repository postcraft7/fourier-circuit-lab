# Choosing an FFT for streaming audio on Apple M4 Pro

English · [日本語](AUDIO_BACKENDS.ja.md) · [Project](../README.md)

**Use Accelerate/vDSP for this 48 kHz spectrum-and-effect service.** At 2,048 samples, 32 channels and double precision, it processed a block in **0.235 ms median** and **0.302 ms p99**. The Newton-8 hybrid took **0.998 ms** and **1.197 ms**. All three engines met the numerical requirements. The fastest median belonged to vDSP at every measured size, precision and channel count. [Ordered block samples](../results/raw/audio-backends.jsonl) · [All 30 timing groups](../results/derived/audio-backends.json)

## What one block delivers

Every channel consumes one hop of real samples and returns both the one-sided amplitudes and a hop of filtered real waveform. All engines share the periodic Hann window, 75% overlap, gain curve, inverse normalization and weighted overlap-add. The timer includes history movement, copies, packing, the forward transform, magnitudes, filtering, inverse transform, synthesis and both outputs. Each stream preallocates bounded buffers. Setup, input generation, device I/O and file encoding are outside the block timer. At 2,048 points the window spans 42.667 ms, the hop budget is 10.667 ms, bin spacing is 23.4375 Hz and the implemented sample delay is three hops (32 ms). Hardware round-trip latency requires a device test. [Streaming loop](../examples/audio_stft/study.rs)

The controls are the project's complex radix-2 FFT and Apple's real FFT in native binary32 and binary64. The third engine applies the paper's two direct triangular Toeplitz products only at eight-point forward leaves, then uses ordinary FFT stages and a radix-2 inverse. All engines expose the same unscaled complex bins from DC through Nyquist. The vDSP wrapper separates the two packed endpoints, removes the real forward factor of two and applies inverse normalization. Format conversions are timed in both directions. [Typed vDSP adapter](../examples/audio_stft/accelerate.rs) · [Newton leaf](../examples/audio_stft/newton.rs) · [Apple's FFT layout and scaling](https://developer.apple.com/library/archive/documentation/Performance/Conceptual/vDSP_Programming_Guide/UsingFourierTransforms/UsingFourierTransforms.html)

## Accuracy before timing

![Pass counts and worst finite relative L2 by Newton width and precision](figures/adoption-precision.svg)

All **18/18** backend × precision × transform-length configurations qualified at 256, 1,024 and 2,048 points. Each was checked on zero, an off-center impulse, DC, Nyquist, an off-bin tone, mixed amplitudes and three noise seeds. Each precision received inputs rounded to that type. An independent 70-decimal-digit implementation supplied every one-sided bin, an independent inverse input and a finite-clip reference for magnitudes and reconstructed waveform, including the partial final hop and tail. Four bins per transform were independently checked by direct summation. Reference values were rounded to binary64 for comparison. [Oracle](../scripts/audio_reference.py) · [Validation code](../examples/audio_stft/study_check.rs)

The limit was relative L2 ≤ 2e-5 (binary32) or 2e-11 (binary64), and maximum absolute error ≤ the same tolerance × max(1, reference peak). An all-zero reference requires exact zero. All samples must be finite. Over these checks the hybrid's worst relative L2 was 1.49e-6 / 2.46e-15, and its worst waveform absolute error was 1.82e-7 / 7.49e-16. The same thresholds also define this **standalone leaf** screen. Nine complex test rows at each width were compared with a 70-digit direct DFT across every bin. The radix-2 control passed all 90 width/precision/input combinations. [Leaf harness](../examples/newton_width.rs) · [Per-input errors](../results/raw/audio-limits.json)

| Standalone Newton width | binary32 passes / 9 | Worst relative L2 | binary64 passes / 9 | Worst relative L2 |
|---:|---:|---:|---:|---:|
| 8 | 9 | 1.48e-6 | 9 | 3.66e-15 |
| 16 | 2 | 1.80e-4 | 9 | 2.36e-13 |
| 32 | 1 | 1.70 | 2 | 4.10e-9 |
| 64 | 1 | 1.02e8 | 1 | 0.158 |
| 128 | 1 | 1.59e24 | 1 | 2.52e15 |

Even the failing cases returned finite bins. Eight was the largest tested leaf passing all inputs in both precisions. Keep the leaf fixed for this implementation. The paper's exact linear-gate bound also covers complex DFTs. Binary floating-point accuracy and execution time need their own evidence. [Earlier 128-point precision diagnosis](TWO_APPLICATIONS.md) · [Pinned theorem](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/lean/docs/379.md)

## Preparation, transforms and deadlines

![Audio block median and p99 at 32 channels and float64](figures/adoption-audio.svg)

Single channel, 2,048 points, binary64. Medians in microseconds. Transform-only timing includes conversion between real waveform and canonical one-sided complex bins. Block timing measures the entire service described above.

| Engine | FFT plan + workspace setup | Additional stream setup | Forward | Inverse | Full block |
|---|---:|---:|---:|---:|---:|
| vDSP real | 37.00 | 20.17 | 2.39 | 2.36 | 7.17 |
| Complex radix-2 | 7.04 | 29.33 | 9.27 | 9.66 | 21.25 |
| Newton-8 hybrid | 8.21 | 25.75 | 18.61 | 9.65 | 30.38 |

For 32 channels, each observation covers **all channels on one thread**. Times below are milliseconds per hop. Each row pools 2,560 observations from five fresh processes.

| Precision | Engine | p50 | p95 | p99 | Max | Over 10.667 ms |
|---|---|---:|---:|---:|---:|---:|
| binary32 | vDSP real | 0.144 | 0.162 | 0.187 | 0.264 | 0 |
| binary32 | Complex radix-2 | 0.635 | 0.726 | 1.949 | 2.640 | 0 |
| binary32 | Newton-8 hybrid | 0.916 | 1.003 | 2.209 | 2.943 | 0 |
| binary64 | vDSP real | 0.235 | 0.263 | 0.302 | 0.746 | 0 |
| binary64 | Complex radix-2 | 0.699 | 0.774 | 1.564 | 3.600 | 0 |
| binary64 | Newton-8 hybrid | 0.998 | 1.092 | 1.197 | 2.467 | 0 |

Across five fresh processes the binary64 vDSP p99 ranged from 0.283 to 0.325 ms at 32 channels. Across all 76,800 measured blocks there were zero deadline overruns. These were unpaced, serial compute-load tests. Device callbacks, competing workloads, energy use and the maximum sustainable number of channels remain open. Known numeric storage including I/O and per-channel history at binary64/32 channels was 1,650,968 B for vDSP, 1,683,736 B for radix-2 and 1,684,376 B for Newton-8. Apple's opaque FFT plan and private work buffers are excluded. RSS was sampled separately. [Per-process quantiles and storage](../results/derived/audio-backends.json)

The predeclared adoption criterion required a 10% lower full-block median than the fastest eligible control, no p99 regression and zero observed misses. The hybrid missed the time criterion throughout the grid. The audio service favors the production FFT. A separate follow-up measures the Newton-8 hybrid on image rows and columns. [2D convolution results](IMAGE_HYBRID.md)

## When the product only needs a filtered waveform

A second contract requires a linear-phase band-pass FIR with 256 samples of group delay (5.333 ms), a 512-sample processing hop, passband 600–2,200 Hz within ±2% gain, and stopbands 0–50 Hz and 3,550–24,000 Hz with gain ≤0.01. Both implementations use the same 513 symmetric binary32 coefficients. One calls the time-domain vDSP convolution. The other uses overlap-save with a pretransformed kernel and a 1,024-point real vDSP FFT. This service returns waveform alone. Its frequency response differs from the spectrum-and-effect service above. [FIR design and implementation](../cpp/radio_filter.cpp)

The largest passband deviation was 0.0001674 and largest stopband gain was 0.0002314 on a 1 Hz grid. Both outputs, including startup and tail, matched independent double-precision direct convolution within 2.46e-7 maximum absolute error. Five processes per engine measured 512 blocks each. Direct FIR took **6.417 µs** median, **15.125 µs** p99 and **5.50 µs** setup with 10,244 B of known storage. FFT overlap-save took **0.917 µs**, **1.125 µs** and **88.08 µs** respectively, with 16,384 B plus opaque setup. A sustained 513-tap service favors overlap-save here. Other filter lengths and IIR phase responses require their own comparison. [Raw timings and errors](../results/raw/audio-limits.json)

## Reproduce

The manifests record source commits and hashes, compiler, SDK, OS build, inputs, flags, run order and all observations. On this Mac the audio source was `a623e9a` and the standalone precision and FIR sources were `0be8f85`. Rust/Cargo 1.100.0, Apple Clang 21, macOS 26.6.2 and SDK 26.5 were used. The streaming study shuffles each process repetition, warms 64 blocks and times 512. The transform-only measurement alternates directions across 41 batches of 16. Each native worker has a 60-second deadline and a sampled RSS stop at 900 MiB. Fresh runs write under `target/`. [Audio runner](../scripts/audio_backend_study.py) · [Leaf and FIR runner](../scripts/audio_limits.py)

```sh
# Audit the saved samples on any platform with Python 3
python3 scripts/audio_backend_study.py --check
python3 scripts/audio_limits.py --check
# Collect fresh samples on macOS with Accelerate
python3 scripts/audio_backend_study.py --run
python3 scripts/audio_limits.py --run
```
