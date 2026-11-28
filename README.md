# Fourier Circuit Lab

**Turning Fourier circuit ideas into fast, reproducible CPU transforms.**

English · [日本語](README.ja.md)

An independent Rust research library for fast real and complex FFTs, exact finite-field Walsh–Hadamard transforms, and reusable signal-processing plans. Dependency-free Rust core · NEON / AVX2+FMA / scalar paths · open benchmark protocols, accuracy checks and raw samples.

**On M4 Pro, our float64 real forward FFT beat both RealFFT and vDSP at 13 of 15 power-of-two sizes.** It led from 128 through 524,288 points with warmed plans. In float32 it led both at 2,048 points. The planner also accepts odd and composite lengths. [Results by size, precision and direction](docs/TRANSFORM_RANGE.md)

![PR #11, 2,048-point real float64 FFT on M4 Pro: Newton-derived Rust 2.073 µs, classical Rust 2.067 µs, vDSP 2.288 µs, RealFFT 2.576 µs](docs/figures/launch-fft.svg)

**PR #11 reduced time by 9.4% against vDSP and was 2.81× faster than its predecessor.** Measured on Apple M4 Pro for a 2,048-point float64 real forward transform, one thread, reused plans, identical read-only input and caller-owned natural-order output. The Newton-derived path led vDSP in all four independent process medians. Our equally optimized classical FFT is just as fast.

Inspired by OpenAI's [November 24, 2026 preprint](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/paper.pdf), with NextFFTlab v0.2.0 as an implementation reference. This is independent, unofficial research, **not an implementation of the full new asymptotic bound**. Experimental library; no stable API or production real-time guarantee.

[Quick start](#quickstart) · [Benchmarks](#benchmarks) · [Applications](#applications) · [Theory and limits](#theory) · [Roadmap](#roadmap) · [Reproduce and contribute](#reproduce) · [Support](#support)

<a name="quickstart"></a>

## Quick start

Recorded with Rust/Cargo 1.100.0. The core build and test need no external crates or FFTW (Git and a Rust toolchain are required).

```sh
git clone https://github.com/postcraft7/fourier-circuit-lab.git
cd fourier-circuit-lab
cargo test --locked --offline --release --test phase5
cargo run --locked --offline --release --example phase5 -- fft 64 2048 v4 newton8 aos
```

The last command measures a **complex FFT** kernel locally, a different contract from the real FFT table above. To compare real FFTs with external libraries, run the size sweep. [Measurement protocol](docs/TRANSFORM_RANGE.md#reproduce)

### Use the Rust API

The crate is named `fft_research`. Use a local checkout as a path dependency; it is not published to crates.io. The real FFT accepts any positive representable length N and returns `floor(N/2)+1` unnormalized one-sided bins per channel. Only even N has a Nyquist bin. CPU dispatch happens when creating the plan. Reuse the plan and buffers for forward and inverse transforms.

```rust
use fft_research::kernels::{Algorithm, Complex, Cpu, RealPlan};

fn main() {
    let n = 2048;
    let mut plan = RealPlan::<f64>::new(n, 1, Algorithm::Newton8, Cpu::Auto)
        .expect("valid FFT size");
    let input = vec![1.0_f64; n];
    let mut bins = vec![Complex::<f64>::default(); n / 2 + 1];
    plan.forward(&input, &mut bins);
    // DC ... Nyquist; reuse plan and buffers for the next frame.
    assert!((bins[0].re - n as f64).abs() < 1e-10);
}
```

Use `Algorithm::Classical` for the optimized conventional variant or `Cpu::Scalar` to disable explicit SIMD dispatch. See [RealPlan](src/kernels/real.rs), [complex FFT plans](src/kernels/mod.rs) and [exact WHT](src/wht_kernel.rs).

<a name="benchmarks"></a>

## Latest measurements

The November 29 range study covers float32 and float64, forward and inverse, 64 to 1,048,576 points plus 17 non-power-of-two sizes. At 8,192 points the float64 forward medians were 9.777 µs for Newton8, 10.861 µs for vDSP and 12.702 µs for RealFFT. [All sizes and reproduction commands](docs/TRANSFORM_RANGE.md)

### PR #11 measurements

November 28, 2026 · M4 Pro · warm plans · float64 real forward FFT. Median µs/transform, four independent processes × 24 batches. Lower is better.

| Real points | Earlier Newton-8 | Optimized Newton-derived | Optimized classical | RealFFT | vDSP |
|---:|---:|---:|---:|---:|---:|
| 256 | 0.657 | 0.197 | **0.196** | 0.251 | 0.253 |
| 2,048 | 5.818 | 2.073 | **2.067** | 2.576 | 2.288 |
| 8,192 | 27.391 | 10.896 | 10.767 | 12.743 | 10.890 |

In the PR #11 runs the 8,192-point Newton-derived and vDSP distributions overlapped. Keeping a library's native buffer format between stages changes the contract and needs separate measurement.

![PR #11 32-channel audio, image convolution and repeated exact WHT comparisons](docs/figures/launch-apps.svg)

[PR #11 report](docs/FFT_DATAFLOW.md) · [Forward FFT raw CSV](results/raw/fft-dataflow-forward.csv) · [Application raw samples](results/raw/fft-dataflow-apps.jsonl) · [Independent latency follow-up](results/raw/fft-dataflow-latency.jsonl)

<a name="applications"></a>

## Why this matters

<a name="audio"></a>

### Audio — multi-channel, low-latency DSP

In PR #11, at 48 kHz, 2,048 points and a 512-sample hop, the complete sequential 32-channel pipeline dropped from **445.646 to 230.041 µs** (matched vDSP: 248.083 µs). This includes windowing, FFT, magnitudes, EQ, inverse FFT and overlap-add. A three-hop ring also removes history shifts. The saved CPU time may leave more room for effects or analysis; device round-trip latency, maximum channel capacity and power are unmeasured. The additional one-channel study found p99 comparable to vDSP.

[Earlier audio comparison](docs/AUDIO_BACKENDS.md) · [Listen to the radio-filter demo](docs/media/fourier-radio-ab.mp3)

<a name="images"></a>

### Images — large nonseparable filters under a memory budget

At 1,024², a reused 63² kernel and matched 256² FFT tiles, the PR #11 Mac Newton-derived pipeline dropped from **16.607 to 8.428 ms**. Classical Rust: 8.336 ms; vDSP: 7.942 ms; RealFFT: 8.652 ms. The Rust path is close to existing libraries, but vDSP still leads and the new path uses about 242 KiB more reusable numerical storage than its previous version.

![Saved Newton hybrid image output and error against the exact spatial reference, with a separate magnified error scale](docs/figures/image-hybrid-output.svg)

Earlier matched native-real-FFT studies found that tiling a 963² image reduced time from 42.11 to 5.59 ms on Mac and 41.61 to 7.25 ms on Windows. Padding, memory layout and setup amortization matter as much as the transform itself.

[Mac tiling study](docs/IMAGE_HYBRID.md) · [Windows tiling study](docs/IMAGE_HYBRID_WINDOWS.md) · [Time and storage comparison](docs/figures/platform-tiled-padding.svg)

<a name="flags"></a>

### Exact WHT and analytics — search for better schedules

The schedule search now compares all 2,520 axis orders for a 256-point WHT. Reusing the selected row plan on both axes of a 65,536-point transform gave 95.708 µs, versus 118.375 µs for a conventional 16-stage WHT. [WHT measurements and raw samples](docs/TRANSFORM_RANGE.md#applications-and-accuracy)

In a separate PR #11 repeat of 16 process pairs, for the 256-point × 512-row finite-field WHT, the contraction-derived axis schedule had the lower process median in 15 pairs (pooled medians 85.375 vs 90.667 µs, both p99 111.625 µs). Local arithmetic counts are identical; axis order may affect data movement. All 131,072 fixture outputs match exactly.

Earlier flag-count experiments favored direct enumeration for small cohorts, sparse counts for sparse masks, and ordinary WHT for dense masks. The latest WHT kernel's impact on the whole flag pipeline remains to be measured. [Flag experiments](docs/WORKLOAD_STUDY.md#flag-counts)

<a name="theory"></a>

## What actually made it faster?

- Algebraically reduce the 8-point Newton leaf to a known DIF FFT8: 9.605 → 2.930 ns per leaf; classical also 2.930 ns.
- Fuse six passes into two in the internal 1,024-point complex FFT, reducing logical read/write traffic in that interval from 192 to 64 KiB; share real-spectrum rotations across reflected bins.
- Even with explicit SIMD disabled, the 2,048-point scalar-dispatch path improves from 8.106 to 2.832 µs (compiler auto-vectorization allowed).
- Use NEON / AVX2+FMA, a ring for audio history, persistent transposed image spectra, and fuse WHT signs and permutations.

The preprint proves an exact binary-linear-gate upper bound of $O_\varepsilon(n(\log n)^{1/2+\varepsilon})$ for every $\varepsilon>0$. Our fixed-component and mixed-radix implementation remains $O(n\log n)$. The bounded 256-point cyclic DFT packing/recursion candidates also used more gates than classical. The latest wins do not establish the theorem's practical asymptotic advantage or a uniquely new FFT algorithm.

[Latest derivation](docs/FFT_DATAFLOW.md) · [Paper analysis (Japanese)](docs/PAPER_ANALYSIS.md) · [Recursion gate (Japanese)](docs/LEVEL4_GATE.md)

<a name="roadmap"></a>

## Where we want to go next

The long-term goal is a **circuit-to-CPU optimization lab** that searches computation graphs, scheduling, layout and numerical precision together, not just another fixed FFT implementation.

| Research direction | Potential engineering benefit |
|---|---|
| Extend the size and precision sweeps to native Windows AVX2 | Find winning regions and select a safe backend |
| Test learned WHT axis orders on other CPUs and explore FFT layouts | Reduce cache pressure, memory traffic and workspace |
| Fuse transforms with surrounding audio/image stages | Reduce end-to-end compute and intermediate buffers |
| Code generation, larger exact circuits and saving recursion | Test when the mathematical savings become CPU savings |

These are research targets, not claims of delivered speed, energy savings or device latency. [Roadmap and acceptance criteria](docs/ROADMAP.md)

<a name="reproduce"></a>

## Reproduce, challenge, contribute

The size sweep was measured on M4 Pro. All 44 tests passed in both debug and release, including independent FFT and exact WHT checks. Audio was checked against 70-digit references and every pixel across 65 image geometries was compared. Fourteen x86-64 integration tests passed with AVX2/FMA under Rosetta. The Windows GNU targets passed cross-target type checks. Native Ryzen 7 5825U timings are available for earlier implementations and pending for this one.

| Find | Read |
|---|---|
| Size sweeps, WHT schedules and hardware counters | [Results and Windows commands](docs/TRANSFORM_RANGE.md) |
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

<details>
<summary>Support development and experiments with BTC (optional)</summary>

**Bitcoin (BTC) — Bitcoin mainnet only**

```text
33abqrsZxXWFh49yFpPBbwHgJcvaAPyWaL
```

<img src="docs/media/bitcoin-donation.svg" width="148" height="148" alt="QR code for the Bitcoin mainnet donation address above">

Verify the network and address before sending. Do not send other assets or use another network.

</details>

## Citation, acknowledgments and license

OpenAI. *The logarithmic exponent of finite Fourier transforms*. Preprint, November 24, 2026. [Pinned manuscript](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/paper.pdf) · [Scope of the Lean formalization](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/lean/docs/379.md)

Thank you to the OpenAI authors for making the manuscript, source and Lean materials available, and to [so-s1m0n and the NextFFTlab contributors](https://github.com/so-s1m0n/NextFFTlab/tree/cf5de0a83461a0df993ef98908bdf969f246dc2f) for the reproducible Python reference and documented limits. Cite the paper for the theorem and this repository separately for the implementations and measurements. [Citation metadata](CITATION.cff)

Original project material: [Apache-2.0](LICENSE). See [third-party notices](THIRD_PARTY_NOTICES.md) and [attribution](NOTICE) for exceptions.
