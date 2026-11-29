# Fourier Circuit Lab

**Turning Fourier circuit ideas into fast, reproducible CPU transforms.**

English · [日本語](README.ja.md)

An independent Rust research library for fast real and complex FFTs, exact finite-field Walsh–Hadamard transforms, and reusable signal-processing plans. Dependency-free Rust core · NEON / AVX2+FMA / scalar paths · open benchmark protocols, accuracy checks and raw samples.

**Standalone FFT and IFFT now cover arbitrary-length real and complex rows, batches and multidimensional arrays.** On M4 Pro the real transform took less time than the merged PR #14 implementation in 125 of 148 size, precision and direction cases. The study includes independent inverse inputs, natural and transposed spectra, native 2D vDSP and the sizes where external libraries lead. [API, results and reproduction](docs/GENERAL_FFT.md) · [Full 1D comparison](results/general-fft-comparison.csv)

**Native Windows on Ryzen 7 5825U.** Across 148 standalone real FFT/IFFT conditions, the AVX2/FMA path beat the PR #15 baseline in 131 and both RealFFT and FFTW MEASURE in 63. For the single-precision forward transform, it beat both at all 18 tested powers of two (8 to 1,048,576 points). [Windows measurements and generated instructions](docs/GENERAL_FFT.md#ryzen-windows)

Inspired by OpenAI's [November 24, 2026 preprint](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/paper.pdf), with NextFFTlab v0.2.0 as an implementation reference. This is independent, unofficial research, **not an implementation of the full new asymptotic bound**. Experimental library; no stable API or production real-time guarantee.

[Quick start](#quickstart) · [Benchmarks](#benchmarks) · [GPU](#gpu) · [Applications](#applications) · [Theory and limits](#theory) · [Roadmap](#roadmap) · [Reproduce and contribute](#reproduce) · [Support with BTC](#support)

<a name="quickstart"></a>

## Quick start

Recorded with Rust/Cargo 1.100.0. The core build and test need no external crates or FFTW (Git and a Rust toolchain are required).

```sh
git clone https://github.com/postcraft7/fourier-circuit-lab.git
cd fourier-circuit-lab
cargo test --locked --offline --release --test real_lengths
cargo test --locked --offline --release --test phase5
cargo run --locked --offline --release --example phase5 -- fft 64 2048 v4 newton8 aos
```

The last command measures a **complex FFT** kernel locally, a different contract from the real FFT table above. To compare real FFTs with external libraries, run the size sweep. [Measurement protocol](docs/TRANSFORM_RANGE.md#reproduce)

### Use the Rust API

The crate is named `fft_research`. Use a local checkout as a path dependency; it is not published to crates.io. The real FFT accepts any positive representable length N and returns `floor(N/2)+1` unnormalized one-sided bins per channel. Only even N has a Nyquist bin. CPU dispatch happens when creating the plan. Reuse the plan and buffers for forward and inverse transforms.

```rust
use fft_research::kernels::{Algorithm, Complex, Cpu, RealPlan};

fn main() {
    let n = 1009; // An odd prime length; no padding of the frequency grid.
    let mut plan = RealPlan::<f64>::new(n, 1, Algorithm::Newton8, Cpu::Auto)
        .expect("valid FFT size");
    let input: Vec<f64> = (0..n).map(|i| (i as f64 * 0.03).sin()).collect();
    let mut bins = vec![Complex::<f64>::default(); n / 2 + 1];
    let mut recovered = vec![0.0; n];
    plan.forward(&input, &mut bins);
    plan.inverse(&bins, &mut recovered);
    assert!(input.iter().zip(&recovered)
        .all(|(a, b)| (a - b).abs() < 1e-10));
}
```

Use `Algorithm::Classical` for the optimized conventional variant or `Cpu::Scalar` to disable explicit SIMD dispatch. See [RealPlan](src/kernels/real.rs), [arbitrary-length complex and multidimensional plans](src/kernels/nd.rs) and [exact WHT](src/wht_kernel.rs).

<a name="benchmarks"></a>

## Earlier CPU and GPU measurements from PR #14

![PR #14 CPU FFT measurements: 13 of 15 float64 forward sizes on Mac beat both external medians; Ryzen 2048 is 3.27× faster than our prior implementation](docs/figures/range-overview.svg)

[Current general-purpose FFT measurements](docs/GENERAL_FFT.md)

### Real FFT: length, precision and direction

![Speed ratios for all 15 powers of two, two precisions and both directions on each CPU](docs/figures/range-matrix.svg)

Each cell is the fastest external median divided by the Newton8 median. Above one means our path is faster. On M4 Pro the float64 forward path leads both external libraries at **13/15** sizes and the inverse at **11/15**; float32 forward and inverse each lead at 1/15. On Ryzen, RealFFT leads Newton8 in all 60 power-of-two cases.

Selected float64 forward times (µs/transform; median of four process medians, eight batches per process).

| Real points | Mac Newton8 | Mac RealFFT | Mac vDSP | Ryzen Newton8 | Ryzen RealFFT |
|---:|---:|---:|---:|---:|---:|
| 2,048 | 1.877 | 2.567 | 2.350 | 2.788 | 2.746 |
| 8,192 | 9.777 | 12.702 | 10.861 | 17.291 | 14.119 |
| 65,536 | 119.195 | 140.639 | 194.479 | 216.048 | 177.002 |
| 1,048,576 | 3,021.031 | 2,879.365 | 4,388.989 | 6,966.400 | 6,200.600 |

For non-power-of-two lengths on Mac, Newton8 leads RealFFT in both precisions, both directions and all four processes at 127, 257, 1,009, 48,000 and 65,537. It loses at lengths including 480 and 960. On Windows it leads in 2 of the 68 irregular-length cases. The public complex `Plan` API remains power-of-two only.

[Full range study and accuracy](docs/TRANSFORM_RANGE.md) · [Windows results](docs/TRANSFORM_RANGE.md#windows-measurements) · [Mac raw samples](results/raw/fft-range-powers.jsonl) · [Windows raw samples](results/raw/fft-range-windows-powers.jsonl)

<a name="gpu"></a>

### GPU: Apple Metal batching experiment

![CPU and synchronous Metal completion for batches of 1 to 2048 independent float32 real FFTs](docs/figures/range-metal.svg)

For 2,048-point float32 real FFTs, a single transform is much faster on CPU. At 512 and 2,048 independent FFTs per batch, Metal wins even including submission and synchronous completion. In the repeat run, 512 FFTs took 637.042 µs for Rust CPU, 631.354 µs for vDSP and 399.938 µs for Metal; 2,048 FFTs took 2,815.958, 2,661.729 and 1,310.542 µs. A separate GPU-only control reduced 512-FFT completion time from 393.250 to 182.709 µs by fusing twelve dispatches into one.

The GPU implementation is an experimental float32 forward FFT and exact 256-point WHT benchmark, not a general-purpose GPU library API. GPU execution and host-observed completion are different metrics. Input/output use shared memory with reused plans and buffers.

[Metal initial and repeat runs, exact WHT and reproduction](docs/METAL_STUDY.md) · [GPU summary](results/raw/metal-m4-pro/repeat/measurements.json)

<details>
<summary>Earlier PR #11 measurements (separate session)</summary>

![PR #11 real FFT comparison](docs/figures/launch-fft.svg)

![PR #11 application comparison](docs/figures/launch-apps.svg)

[Dataflow optimization report](docs/FFT_DATAFLOW.md) · [Experiment index](docs/EXPERIMENTS.md)

</details>

<a name="applications"></a>

## Why this matters

<a name="audio"></a>

### Audio — multi-channel, low-latency DSP

The latest complete 48 kHz, 2,048-point, 512-sample-hop, 32-channel float64 stream takes **225.135 / 298.125 µs** (p50 / p99) on Mac, versus vDSP 247.292 / 332.000 µs. On Windows Newton8 takes 443.600 / 588.400 µs versus FFTW 432.050 / 611.000 µs: median and tail rankings differ. This includes windowing, FFT, magnitudes, EQ, inverse and overlap-add, with zero timed Rust heap allocations. The range study also measures 480- and 960-point windows. Device latency, maximum channel capacity and power remain unmeasured.

[Latest audio and accuracy](docs/TRANSFORM_RANGE.md#applications-and-accuracy) · [Windows audio](docs/TRANSFORM_RANGE.md#windows-measurements) · [Audio demo](docs/media/fourier-radio-ab.mp3)

<a name="images"></a>

### Images — large nonseparable filters under a memory budget

At 1,024², a reused 63² kernel and matched 256² FFT tiles, the PR #11 Mac Newton-derived pipeline dropped from **16.607 to 8.428 ms**. Classical Rust: 8.336 ms; vDSP: 7.942 ms; RealFFT: 8.652 ms. The Rust path is close to existing libraries, but vDSP still leads and the new path uses about 242 KiB more reusable numerical storage than its previous version.

![Saved Newton hybrid image output and error against the exact spatial reference, with a separate magnified error scale](docs/figures/image-hybrid-output.svg)

Earlier matched native-real-FFT studies found that tiling a 963² image reduced time from 42.11 to 5.59 ms on Mac and 41.61 to 7.25 ms on Windows. Padding, memory layout and setup amortization matter as much as the transform itself.

[Mac tiling study](docs/IMAGE_HYBRID.md) · [Windows tiling study](docs/IMAGE_HYBRID_WINDOWS.md) · [Time and storage comparison](docs/figures/platform-tiled-padding.svg)

<a name="flags"></a>

### Exact WHT and analytics — search for better schedules

The exact 256-point WHT planner searches 2,520 axis schedules and reuses its row plan on two axes of a 65,536-point transform. All coefficients agree exactly, and the conventional 16-stage transform and composed transform both use 1,048,576 field additions/subtractions.

| Method (µs/transform) | M4 Pro | Ryzen 7 5825U |
|---|---:|---:|
| Conventional 16 stages | 118.375 | 196.950 |
| Tuned axes | 95.708 | 127.388 |
| Fixed contracted axes | 97.057 | **118.563** |

Tuning costs 7.259 ms on Mac and 16.668 ms on Ryzen for this square; amortize planning separately. Fixed contracted axes win on Ryzen, so tuning is not universally best. The latest WHT kernel's impact on the complete flag-count pipeline needs separate measurement.

[Schedule study and validation](docs/TRANSFORM_RANGE.md#applications-and-accuracy) · [Windows](docs/TRANSFORM_RANGE.md#windows-measurements) · [Flag experiments](docs/WORKLOAD_STUDY.md#flag-counts)

<a name="theory"></a>

## What actually made it faster?

- Finish 128-point subtransforms before writing the full array: remove 1 MiB of intermediate logical reads/writes for a 65,536-point float64 real FFT. Measured Mac cycles fall from 578,126 to 470,448. Logical array traffic is not measured DRAM traffic.
- Select short odd butterflies, radix-3/5, Rader and Bluestein in the plan; preserve the original frequency grid and support both odd and even real FFTs in both directions.
- In the GPU experiment, keep intermediate stages in threadgroup memory and reduce dispatches and global writes.
- The earlier eight-point Newton leaf algebraically reduces to a known DIF FFT8. The equally optimized conventional path takes 1.869 µs at 2,048 float64 forward.

The preprint establishes an exact binary-linear-gate upper bound of $O_\varepsilon(n(\log n)^{1/2+\varepsilon})$ for every $\varepsilon>0$. Our implementation uses known FFT/WHT constructions and dataflow improvements and remains $O(n\log n)$. Bounded 256-point exact cyclic DFT recursion candidates used more gates than classical. The latest speedups do not establish the paper's practical asymptotic advantage.

[Latest range derivation](docs/TRANSFORM_RANGE.md) · [Earlier dataflow derivation](docs/FFT_DATAFLOW.md) · [Paper analysis (Japanese)](docs/PAPER_ANALYSIS.md) · [Recursion gate (Japanese)](docs/LEVEL4_GATE.md)

<a name="roadmap"></a>

## Where we want to go next

The long-term goal is a **circuit-to-CPU optimization lab** that searches computation graphs, scheduling, layout and numerical precision together, not just another fixed FFT implementation.

| Research direction | Potential engineering benefit |
|---|---|
| Optimize standalone FFT/IFFT, especially AVX2 and float32 gaps | Faster transforms regardless of application |
| Extend length, batch, CPU/GPU and cold-cost comparisons | Select a suitable path while accounting for setup, transfer and storage |
| Extend the prepared convolution, filter and streaming STFT plans | Reduce the cost of repeated calls in specific workloads |
| Code generation, larger exact circuits and saving recursion | Test when the mathematical savings become CPU savings |

These are research targets, not claims of delivered speed, energy savings or device latency. [Roadmap and acceptance criteria](docs/ROADMAP.md)

<a name="reproduce"></a>

## Reproduce, challenge, contribute

The PR #14 size sweep, audio streaming and exact WHT studies ran natively on M4 Pro and Ryzen 7 5825U. Debug and release each passed 44 tests on Mac and 42 on Windows. The test sets include platform-specific backends. [Native Windows results and commands](docs/TRANSFORM_RANGE.md#windows-measurements)

| Find | Read |
|---|---|
| Size sweeps, WHT schedules and hardware counters | [Results and Windows commands](docs/TRANSFORM_RANGE.md) |
| M4 Pro GPU batches and fused FFT stages | [Metal timings and reproduction](docs/METAL_STUDY.md) |
| Optimization stages and older comparisons | [Phase 5](docs/PHASE5.md) · [Experiment index](docs/EXPERIMENTS.md) |
| Earlier Windows hardware results | [Windows benchmarks](docs/WINDOWS_BENCHMARK.md) · [Tiled images](docs/IMAGE_HYBRID_WINDOWS.md) |
| Full reproduction instructions and archived evidence | [REPRODUCE](REPRODUCE.md) · [Raw samples](results/raw/) |

Verify archived charts with `node scripts/application_figures.mjs --check` (Node.js, no npm packages). Latest figures are regenerated from raw samples; this is not a new hardware benchmark.

**We welcome measurements on other CPUs, cases where this implementation loses, and counterexamples to correctness.** See [CONTRIBUTING](CONTRIBUTING.md) and share results in an [issue](https://github.com/postcraft7/fourier-circuit-lab/issues). If this project is useful or you want to follow the research, a GitHub star is appreciated.

<a name="有限体上の新しいフーリエ変換の再現研究"></a>
<a name="phase-4-の追試"></a>
<a name="rust-を再現する"></a>
<a name="上流pythonの再現"></a>
<a name="論文pdfの再取得"></a>
<a name="ソースと成果物"></a>
<a name="入出力形式と用途"></a>
<a name="2行の混合による再帰条件の検証"></a>

<a name="support"></a>

## Support this project

Stars, independent reproduction, issues and PRs are valuable. Financial support is optional and does not change access or license terms.

**Bitcoin (BTC) — Bitcoin mainnet only**

```text
33abqrsZxXWFh49yFpPBbwHgJcvaAPyWaL
```

<img src="docs/media/bitcoin-donation.svg" width="148" height="148" alt="QR code for the Bitcoin mainnet donation address above">

Verify the network and address before sending. Do not send other assets or use another network.

## Citation, acknowledgments and license

OpenAI. *The logarithmic exponent of finite Fourier transforms*. Preprint, November 24, 2026. [Pinned manuscript](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/paper.pdf) · [Scope of the Lean formalization](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/lean/docs/379.md)

Thank you to the OpenAI authors for making the manuscript, source and Lean materials available, and to [so-s1m0n and the NextFFTlab contributors](https://github.com/so-s1m0n/NextFFTlab/tree/cf5de0a83461a0df993ef98908bdf969f246dc2f) for the reproducible Python reference and documented limits. Cite the paper for the theorem and this repository separately for the implementations and measurements. [Citation metadata](CITATION.cff)

Original project material: [Apache-2.0](LICENSE). See [third-party notices](THIRD_PARTY_NOTICES.md) and [attribution](NOTICE) for exceptions.
