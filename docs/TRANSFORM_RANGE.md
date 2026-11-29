# Real FFT length, precision and direction, and exact Walsh schedules

English · [日本語・全数値表](TRANSFORM_RANGE.ja.md) · [Windows measurements](#windows-measurements)

**Historical study (#14).** For the later native Mac #15 and Ryzen AVX2 #16 results, see [GENERAL_FFT](GENERAL_FFT.md). These measurements remain the #14 baseline; do not read them as current performance.

![Latest native CPU real FFT measurements](figures/range-overview.svg)

![All power-of-two CPU speed ratios](figures/range-matrix.svg)

On an Apple M4 Pro, the Newton8 real forward FFT had a lower median time than both RealFFT and vDSP at 13 of the 15 powers of two from 64 to 1,048,576 in float64. These were the consecutive sizes from 128 through 524,288. In float32 it led both at 2,048 points. At one million points RealFFT led in float64 and vDSP in float32. [All sizes, both directions and precisions](../results/raw/fft-range-powers.jsonl)

## Real FFT

The table gives microseconds per float64 forward transform. Each cell is the median of four fresh processes. Each process used eight rotated batches, warmed plans, identical read-only input and natural-order caller-owned output. The baseline is PR #11, rebuilt with the same harness. Packing, input preservation and inverse normalization are included where the API requires them. [Benchmark](../benchmarks/fft-libraries/examples/real_range.rs) · [vDSP packing](https://developer.apple.com/library/archive/documentation/Performance/Conceptual/vDSP_Programming_Guide/UsingFourierTransforms/UsingFourierTransforms.html) · [RealFFT 3.5](https://docs.rs/realfft/3.5.0/realfft/)

| Real points | PR #11 Newton8 | Current Newton8 | RealFFT | vDSP |
| ---: | ---: | ---: | ---: | ---: |
| 2,048 | 2.074 | 1.877 | 2.567 | 2.350 |
| 8,192 | 10.934 | 9.777 | 12.702 | 10.861 |
| 65,536 | 143.637 | 119.195 | 140.639 | 194.479 |
| 1,048,576 | 3,589.948 | 3,021.031 | 2,879.365 | 4,388.989 |

Large SIMD transforms now complete 128-point rows before writing to the full output array. One intermediate read and write disappear, totaling 1 MiB of logical traffic for a 65,536-point float64 real FFT. Its measured cycles fell from 578,126 to 470,448. At one million points cycles also fell while L1D load misses per thousand cycles increased. The similarly optimized classical FFT took 1.869 µs at 2,048. Both implementations retain the same asymptotic complexity. [Measured CPU counters](../results/raw/fft-range-counters.jsonl) · [Dataflow derivation](FFT_DATAFLOW.md)

`RealPlan` accepts any positive representable length and channel count. Each channel has N samples and `floor(N/2)+1` bins. Odd lengths preserve the imaginary part of the highest bin. The planner combines radix-3/5 factorization, short butterflies, Rader convolutions at 17, 257 and 65,537, and Bluestein for other residual lengths. Of 17 non-power-of-two sizes, Newton8 beat RealFFT in both directions and precisions in every process at 127, 257, 1,009, 48,000 and 65,537. RealFFT led at 480 and 960. The vDSP adapter uses the power-of-two real FFT entry point. [Non-power-of-two samples](../results/raw/fft-range-other.jsonl) · [Rader's paper](https://norbertwiener.umd.edu/Research/papers/prime.pdf)

## Applications and accuracy

At 48 kHz the complete 480-point stereo float32 stream took 5.146 µs per hop at p50 and 12.750 µs at p99. A 2,048-point, 32-channel float64 stream took 225.135 / 298.125 µs versus vDSP's 247.292 / 332.000 µs. All four workloads performed zero Rust heap allocations during timed processing. The 960-point, six-channel p99 varied from 47.125 to 118.375 µs between the two builds while p50 stayed near 32.3 µs. [Final audio samples and 70-digit references](../results/raw/fft-range-audio.jsonl) · [First run](../results/raw/fft-range-audio-first.jsonl)

The exact WHT planner screens 2,520 axis schedules on the target CPU and rechecks finalists at the actual batch size. Composing two 256-point axes produced all 65,536 coefficients in 95.708 µs, compared with 118.375 µs for a conventional 16-stage transform. Both used 1,048,576 field additions and subtractions. Tuning this square took 7.259 ms. At four rows a fixed axis order was slightly faster. [Held-out WHT timings](../results/raw/wht-axis-schedules.jsonl) · [WHT CPU counters](../results/raw/wht-range-counters.jsonl)

Maximum relative L2 error for Newton8 across the Mac FFT size study was below 2.60×10⁻⁷ in float32 and 2.15×10⁻¹⁵ in float64. Both in-house algorithms passed full-pixel checks across 65 image geometries. All 44 tests passed on M4 Pro in both debug and release. Fourteen x86-64 FFT/WHT integration tests passed with AVX2/FMA exposed under Rosetta. [Mac validation samples](../results/raw/fft-range-validation.jsonl)

## Windows measurements

Measured November 29, 2026 (JST) on the Ryzen 7 5825U with Windows 11 Pro 26H2, AC power and the Balanced power plan. The run used Rust/Cargo 1.100.0, the `x86_64-pc-windows-gnu` target, the default release profile and one timing thread. The base for the FFT comparison was `1de558c`, the PR #11 merge, and both builds used the same harness and Cargo.lock. The power-of-two and irregular-length grids match the Mac run. Windows used RealFFT 3.5.0 with RustFFT 6.4.1 for the standalone comparator and FFTW 3.3.11 for the power-of-two audio stream. The Xcode Instruments and Darwin counter results above are from the Mac. [Environment and revisions](../results/raw/fft-range-windows-env.json)

### Real FFT on Ryzen

Float64 forward microseconds per transform, using the median of four process medians. Each process rotates eight batches. The updated Newton8 path sped up versus PR #11 at the four displayed lengths. RealFFT had a lower median than Newton8 in all 60 power-of-two length/precision/direction combinations on this host. [Power-of-two samples](../results/raw/fft-range-windows-powers.jsonl)

| Real points | PR #11 Newton8 | Current Newton8 | Current classical | RealFFT |
| ---: | ---: | ---: | ---: | ---: |
| 2,048 | 9.105 | 2.788 | 2.754 | 2.746 |
| 8,192 | 41.942 | 17.291 | 17.625 | 14.119 |
| 65,536 | 435.077 | 216.048 | 238.242 | 177.002 |
| 1,048,576 | 11,941.025 | 6,966.400 | 6,544.775 | 6,200.600 |

The current build passed forward and inverse checks at all 17 irregular lengths in both precisions. Newton8 had a lower median than RealFFT in two of those 68 combinations, float32 forward at 7 and float64 inverse at 65,537. Across both length grids, the largest current Newton8 relative L2 errors were approximately 2.60×10⁻⁷ (float32) and 2.15×10⁻¹⁵ (float64). [Irregular-length samples](../results/raw/fft-range-windows-other.jsonl)

In the separate short-kernel comparison against the initial arbitrary-length implementation (`4f65799`), float64 forward at 255 points improved from 24.234 to 3.388 µs. At 4,410 points it moved from 109.610 to 110.158 µs. [Short-kernel samples](../results/raw/fft-range-windows-small-kernels.jsonl)

### Audio on Ryzen

Times are p50 / p99 in µs per complete 48 kHz hop. The p50 is the median of four process medians. The p99 pools 512 measured hops per process. Every waveform and spectrum check passed, no measured hop exceeded its budget, and the timed path made zero Rust heap allocations. These samples were collected after serializing FFTW plan creation and destruction. Both operations are outside the hop timer. [Audio samples and Decimal checks](../results/raw/fft-range-windows-audio.jsonl) · [FFTW thread safety](https://fftw.org/fftw3_doc/Thread-safety.html)

| Window, precision, channels | Newton8 | Classical FFT | FFTW |
| --- | ---: | ---: | ---: |
| 480, f32, 2 | 11.500 / 17.100 | 11.450 / 13.700 | — |
| 960, f64, 6 | 67.450 / 95.800 | 67.200 / 96.200 | — |
| 1,000, f64, 3 | 46.750 / 78.200 | 46.700 / 60.700 | — |
| 2,048, f64, 32 | 443.600 / **588.400** | 448.225 / 614.500 | **432.050** / 611.000 |

### Exact WHT on Ryzen

For the 256-point × 512-row `Auto` workload, the held-out process medians were 147.475 µs for fixed classical, 141.375 µs for fixed contracted and 145.825 µs for the tuned order, whose median tuning cost was 19.986 ms. The paired PR #11 replay uses the `phase5` worker. In that replay the fixed classical median increased from 114.100 to 144.100 µs and the fixed contracted median increased from 109.600 to 138.800 µs.

The 65,536-point square was fastest with the fixed contracted schedule at **118.563 µs**. The tuned square took 127.388 µs with 16.668 ms of tuning, and the conventional 16-stage WHT took 196.950 µs. All coefficients matched exactly in both the `Auto` and scalar checks. [Five-process WHT schedules and paired #11 replay](../results/raw/wht-axis-schedules-windows.jsonl)

The native Windows build passed 42 tests in each of debug and release. Both optimized image paths passed all 65 geometries, with a maximum absolute error of 2.39×10⁻⁷. Twelve additional audio regression groups also passed. [Windows audio and image regression samples](../results/raw/fft-range-windows-validation.jsonl)

## Reproduce

From a Git checkout, run the following on Windows or macOS. The runner builds both revisions with the same comparator and lockfile. Choose a fresh output path for each run. The Windows FFT, WHT and audio studies run without FFTW. To include FFTW in the Windows audio comparison, build the audio example with `--features fftw` and pass `--control fftw` to the audio runner. The full report includes commands for irregular lengths, whole-stream audio and Instruments counters. [Detailed reproduction commands](TRANSFORM_RANGE.ja.md#再現とwindows実測)

```sh
cargo test --locked --release --all-targets
python scripts/fft_range.py --build-baseline 1de558c --out target/fft-powers.jsonl --rounds 8 --points 1048576
python scripts/fft_range.py --summarize target/fft-powers.jsonl
python scripts/wht_schedule_study.py --out target/wht-range.jsonl
```
