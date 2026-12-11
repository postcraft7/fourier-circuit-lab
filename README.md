# Fourier Circuit Lab

**Turning Fourier circuit ideas into fast, reproducible CPU transforms.**

English · [日本語](README.ja.md)

An independent Rust research library for fast real and complex FFTs, exact finite-field Walsh–Hadamard transforms, and reusable signal-processing plans. Dependency-free Rust core · NEON / AVX2+FMA / scalar paths · open benchmark protocols, accuracy checks and raw samples.

**Fast standalone FFT and IFFT on both ARM and x86.** Arbitrary-length real and complex transforms, batches and multidimensional plans, with normalized inverse output and reusable buffers. Native single-thread measurements against optimized libraries on two CPUs:

![M4 Pro: 17/18 float64 power-of-two forwards faster than both controls; Ryzen: 18/18 float32 forwards faster than both controls](docs/figures/general-overview.svg)

- **Apple M4 Pro (#15):** 17/18 power-of-two float64 real forward sizes faster than both RealFFT and vDSP, and 93/148 cases faster than the fastest measured external control.
- **AMD Ryzen 7 5825U (#16):** all 18 power-of-two float32 real forward sizes faster than both RealFFT and FFTW MEASURE (8 to 1,048,576 points); 63/148 cases faster than both and 131/148 faster than the previous in-house build.

These are separate native studies at their recorded revisions, with matched read-only input, caller-owned output, normalized inverses and reused plans. Not all lengths or precisions win. [Full CPU report](docs/GENERAL_FFT.md) · [Mac CSV](results/general-fft-comparison.csv) · [Ryzen CSV](results/ryzen-avx2-comparison.csv)

Inspired by OpenAI's [November 24, 2026 preprint](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/paper.pdf), with NextFFTlab v0.2.0 as an implementation reference. This is independent, unofficial research, **not an implementation of the full new asymptotic bound**. Experimental library; no stable API or production real-time guarantee.

[Latest research](#upstream) · [Quick start](#quickstart) · [Benchmarks](#benchmarks) · [GPU](#gpu) · [Applications](#applications) · [Theory and limits](#theory) · [Roadmap](#roadmap) · [Reproduce and contribute](#reproduce) · [Support with BTC](#support)

<a name="upstream"></a>

## Latest research: optimize the computation itself (#18)

![EPYC transfer and full-transform speedups on M4 and Ryzen](docs/figures/upstream-comparison.svg)

**Three hosts, 30,112 measurement records.** Four of ten promising EPYC choices replicated on Mac, six on Ryzen. The new Windows in-place column schedule beat the best previous method (including earlier experimental paths) in all four evaluation processes for all 16 cases; 14 exceeded 1.05× median speedup. At 96-point f32 complex forward: 0.457 → 0.330 µs; at 1,008-point f32 prepared filter: 17.799 → 14.722 µs. On M4, the 1,008-point f32 complex forward candidate was 1.419× faster than the selected ordinary control. Shorter shapes can regress; fewer radix-five multiplies did not consistently improve full transforms.

**Scope:** the figure compares with ordinary plans on each host. M4 uses earlier layouts; Ryzen includes the new columns. This is not a same-implementation CPU ranking or the #15/#16 external-library comparison. Default dispatch is unchanged.

[Three-host comparison and all values](docs/UPSTREAM_OVERVIEW.md) · [M4 details (Japanese)](docs/UPSTREAM_M4.ja.md) · [Windows details](docs/UPSTREAM_RYZEN.md) · [Derivations](docs/UPSTREAM_OPTIMIZATION.md)

<a name="quickstart"></a>

## Quick start

Recorded with Rust/Cargo 1.100.0. The core build and test need no external crates or FFTW (Git and a Rust toolchain are required).

```sh
git clone https://github.com/postcraft7/fourier-circuit-lab.git
cd fourier-circuit-lab
cargo test --locked --offline --release --test general_fft
cargo test --locked --offline --release --test real_lengths
cargo test --locked --offline --release --test phase5
cargo run --locked --offline --release --example phase5 -- fft 64 2048 v4 newton8 aos
```

The last command measures a **complex FFT** kernel locally, a different contract from the real FFT table above. To compare real FFTs with external libraries, run the size sweep. [Mac #15 protocol](docs/GENERAL_FFT.md#measurement-and-reproduction) · [Ryzen #16 protocol](docs/GENERAL_FFT.md#ryzen-windows)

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

Use `Algorithm::Classical` for the optimized conventional variant or `Cpu::Scalar` to disable explicit SIMD dispatch. See [RealPlan](src/kernels/real.rs), [ComplexPlan / RealNdPlan / ComplexNdPlan](src/kernels/nd.rs), [ConvolutionPlan / StftPlan](src/kernels/signal.rs) and [exact WHT](src/wht_kernel.rs). The older `Plan` is still the power-of-two interface.

<a name="benchmarks"></a>

## Native CPU benchmarks (#15 Mac / #16 Windows)

### 1D real FFT and IFFT

![Complete power-of-two FFT and IFFT speed-ratio grid, 72 cases per CPU](docs/figures/general-powers.svg)

Every cell is the fastest measured external time divided by the Newton8 time. Above one is faster; below one is slower. The rows below count wins against the fastest available external control (RealFFT / vDSP on Mac; RealFFT / FFTW MEASURE on Ryzen).

| Real length group | Precision / direction | Mac #15 | Ryzen #16 |
|---|---|---:|---:|
| Powers of two | f32 forward | 9/18 | **18/18** |
| Powers of two | f32 inverse | 8/18 | 14/18 |
| Powers of two | f64 forward | **17/18** | 7/18 |
| Powers of two | f64 inverse | 14/18 | 12/18 |
| Other lengths | f32 forward | 12/19 | 4/19 |
| Other lengths | f32 inverse | 11/19 | 3/19 |
| Other lengths | f64 forward | 11/19 | 3/19 |
| Other lengths | f64 inverse | 11/19 | 2/19 |
| **Total** | | **93/148** | **63/148** |

![All composite and prime length cases, including slower cases](docs/figures/general-irregular.svg)

Mac non-power-of-two cases compare with RealFFT only because the tested vDSP radix-2 adapter does not support those lengths. Windows includes FFTW MEASURE on all 37 lengths. These counts do not compare one CPU directly with the other.

### AVX2/FMA: native Windows results

![Native Ryzen AVX2 improvements, static SIMD helper call sites and remaining non-power-of-two gap](docs/figures/general-avx2.svg)

The Windows sweep improved 131/148 cases against PR #15, beat RealFFT at 84/148 and FFTW MEASURE at 81/148. It beat both at 63/148, with all four process medians winning both controls in 54 cases. The short f64 64-point forward improved from 0.591 to 0.045 µs (13.06× our own baseline), while the f64 960-point inverse remains much slower than the external controls.

Selected standalone real-transform medians, µs/transform. Each uses four fresh processes × eight batches. `—` means not tested by that adapter.

| CPU / study | Points · precision · direction | Rust Newton8 | RealFFT | Native control |
|---|---|---:|---:|---:|
| M4 Pro #15 | 2,048 · f64 forward | 1.886 | 2.607 | 2.345 (vDSP) |
| M4 Pro #15 | 32,768 · f64 forward | 48.401 | 75.927 | 80.080 (vDSP) |
| M4 Pro #15 | 48,000 · f64 inverse | 142.103 | 221.690 | — |
| Ryzen #16 | 64 · f64 forward | 0.045 | 0.064 | 0.061 (FFTW) |
| Ryzen #16 | 1,024 · f32 forward | 0.474 | 0.817 | 0.568 (FFTW) |
| Ryzen #16 | 1,024 · f32 inverse | 0.525 | 0.892 | 0.687 (FFTW) |
| Ryzen #16 | 1,048,576 · f64 inverse | 5,262.425 | 5,701.775 | 7,018.500 (FFTW) |
| Ryzen #16 | 960 · f64 inverse | 10.452 | 1.589 | 1.143 (FFTW) |

Measured Mac revision `4f24d9b`; Windows revision `4a027c6`. The Mac #15 study was not rerun after #16. The Windows FFTW 3.3.11 control uses `FFTW_MEASURE | FFTW_PRESERVE_INPUT` on the same 64-byte-aligned buffers; planning is outside the timer. RustFFT 6.4.1 / RealFFT 3.5.0. See [measurement contract and reproduction](docs/GENERAL_FFT.md), [native Windows details](docs/GENERAL_FFT.md#ryzen-windows), [Mac raw samples](results/raw/general-fft-powers.jsonl) and [Ryzen raw samples](results/raw/ryzen-avx2-real.jsonl).

### Complex, batch and multidimensional transforms

The public general-purpose plans are not limited to a fused application pipeline. For natural-order 1,024² float32 real forward transforms, Mac #15 took 1.420 ms against 1.825 ms for separable RealFFT/RustFFT and 4.677 ms for the tested native vDSP adapter. Ryzen #16 took 1.796 ms against 1.997 ms for separable RealFFT/RustFFT. For standalone complex transforms on Ryzen, only 9/40 conditions led RustFFT. The extended suites cover 440 Mac and 340 Windows conditions; these grids differ.

[API, accuracy and all extended-suite measurements](docs/GENERAL_FFT.md)

<a name="gpu"></a>

## GPU: earlier Apple Metal batching experiment (#14)

![CPU and synchronous Metal completion for batches of 1 to 2048 independent float32 real FFTs](docs/figures/range-metal.svg)

For 2,048-point float32 real FFTs, a single transform is much faster on CPU. At 512 and 2,048 independent FFTs per batch, Metal wins even including submission and synchronous completion. In the repeat run, 512 FFTs took 637.042 µs for Rust CPU, 631.354 µs for vDSP and 399.938 µs for Metal; 2,048 FFTs took 2,815.958, 2,661.729 and 1,310.542 µs. A separate GPU-only control reduced 512-FFT completion time from 393.250 to 182.709 µs by fusing twelve dispatches into one.

The PR #14 GPU implementation is an experimental float32 forward FFT and exact 256-point WHT benchmark, not a general-purpose GPU library API. GPU execution and host-observed completion are different metrics. Input/output use shared memory with reused plans and buffers.

[Metal initial and repeat runs, exact WHT and reproduction](docs/METAL_STUDY.md) · [GPU summary](results/raw/metal-m4-pro/repeat/measurements.json)

A follow-up on M4 Pro uses SIMD-group shuffles within the fused FFT. At 2,048 rows it cut GPU execution by 8.4% and synchronous completion by 5.1%. [Shuffle results and reproduction](docs/METAL_SHUFFLE.md)

<details>
<summary>Historical CPU figures (#14 and #11, not current CPU results)</summary>

![PR #14 CPU overview](docs/figures/range-overview.svg)

![PR #14 power-of-two grid](docs/figures/range-matrix.svg)

![PR #11 real FFT comparison](docs/figures/launch-fft.svg)

![PR #11 application comparison](docs/figures/launch-apps.svg)

[PR #14 report](docs/TRANSFORM_RANGE.md) · [PR #11 report](docs/FFT_DATAFLOW.md) · [Experiment index](docs/EXPERIMENTS.md)

</details>

<a name="applications"></a>

## Why this matters

<a name="audio"></a>

### Audio — multi-channel, low-latency DSP

In the earlier PR #14 application study, the complete 48 kHz, 2,048-point, 512-sample-hop, 32-channel float64 stream takes **225.135 / 298.125 µs** (p50 / p99) on Mac, versus vDSP 247.292 / 332.000 µs. On Windows Newton8 takes 443.600 / 588.400 µs versus FFTW 432.050 / 611.000 µs: median and tail rankings differ. This includes windowing, FFT, magnitudes, EQ, inverse and overlap-add, with zero timed Rust heap allocations. The range study also measures 480- and 960-point windows. Device latency, maximum channel capacity and power remain unmeasured.

[PR #14 audio and accuracy](docs/TRANSFORM_RANGE.md#applications-and-accuracy) · [Windows audio](docs/TRANSFORM_RANGE.md#windows-measurements) · [Audio demo](docs/media/fourier-radio-ab.mp3)

<a name="images"></a>

### Images — large nonseparable filters under a memory budget

At 1,024², a reused 63² kernel and matched 256² FFT tiles, the PR #11 Mac Newton-derived pipeline dropped from **16.607 to 8.428 ms**. Classical Rust: 8.336 ms; vDSP: 7.942 ms; RealFFT: 8.652 ms. The Rust path is close to existing libraries, but vDSP still leads and the new path uses about 242 KiB more reusable numerical storage than its previous version.

![Saved Newton hybrid image output and error against the exact spatial reference, with a separate magnified error scale](docs/figures/image-hybrid-output.svg)

Earlier matched native-real-FFT studies found that tiling a 963² image reduced time from 42.11 to 5.59 ms on Mac and 41.61 to 7.25 ms on Windows. Padding, memory layout and setup amortization matter as much as the transform itself.

[Mac tiling study](docs/IMAGE_HYBRID.md) · [Windows tiling study](docs/IMAGE_HYBRID_WINDOWS.md) · [Time and storage comparison](docs/figures/platform-tiled-padding.svg)

<a name="flags"></a>

### Exact WHT and analytics — search for better schedules

In the PR #14 study, the exact 256-point WHT planner searches 2,520 axis schedules and reuses its row plan on two axes of a 65,536-point transform. All coefficients agree exactly, and the conventional 16-stage transform and composed transform both use 1,048,576 field additions/subtractions.

| Method (µs/transform) | M4 Pro | Ryzen 7 5825U |
|---|---:|---:|
| Conventional 16 stages | 118.375 | 196.950 |
| Tuned axes | 95.708 | 127.388 |
| Fixed contracted axes | 97.057 | **118.563** |

Tuning costs 7.259 ms on Mac and 16.668 ms on Ryzen for this square; amortize planning separately. Fixed contracted axes win on Ryzen, so tuning is not universally best. The latest WHT kernel's impact on the complete flag-count pipeline needs separate measurement.

[Schedule study and validation](docs/TRANSFORM_RANGE.md#applications-and-accuracy) · [Windows](docs/TRANSFORM_RANGE.md#windows-measurements) · [Flag experiments](docs/WORKLOAD_STUDY.md#flag-counts)

<a name="theory"></a>

## What actually made it faster?

- **AVX2 code generation (#16):** a generic Rust `Fn` boundary left 86 static calls to SIMD helpers inside the old f64 16-point kernel. Inlining the fixed kernel in the AVX2/FMA region removed those helper call sites in the new folded entry. The compiled PE contains `vaddpd`, `vsubpd` and `vfmadd231pd`. No project-wide native CPU flag is required; dispatch happens at plan creation.
- **Data layout (#16):** align complex values and twiddles with YMM lanes, write directly into caller output where possible, and finish large f64 transforms in blocked rows. In a separate six-process-pair comparison, direct output at 16,384 f64 points reduced 31.711 to 25.700 µs. The first work-buffer candidate had regressed.
- **Standalone FFT/IFFT (#15):** four-way short real kernels, independent inverse-spectrum input, fused final normalization, Good–Thomas, mixed radix, Rader and Bluestein for arbitrary lengths; natural and transposed multidimensional layouts.
- **Earlier dataflow (#11/#14):** fuse passes, share real-spectrum pairs, and finish 128-point subtransforms before writing the full array. The 65,536-point f64 real FFT eliminated 1 MiB of logical intermediate reads/writes in #14 (not measured DRAM traffic).

The preprint establishes an exact binary-linear-gate upper bound of $O_\varepsilon(n(\log n)^{1/2+\varepsilon})$ for every $\varepsilon>0$. The implemented FFT remains $O(n\log n)$; the reduced Newton-8 leaf is a known DIF FFT8, and short paths share conventional codelets. The `Newton8` label denotes a plan selection, not a claim of a new algorithm. Optimized classical controls are archived as well. Bounded exact cyclic DFT candidates have not realized the theoretical savings.

[Generated instructions and layout](docs/GENERAL_FFT.md#ryzen-windows) · [Earlier dataflow derivation](docs/FFT_DATAFLOW.md) · [Paper analysis (Japanese)](docs/PAPER_ANALYSIS.md) · [Recursion gate (Japanese)](docs/LEVEL4_GATE.md)

### Algebra, factorization and layout search (#18)

Use a shared DAG for exact checks and radix-five Rust generation; compare Compact, Batched and InPlaceColumns Good–Thomas layouts. Real multiplies fall from 16 to 10, but arithmetic count alone is not an adoption criterion. Candidates are opt-in via `upstream-experiments`. [All results](docs/UPSTREAM_OVERVIEW.md) · [Primary sources and proof scope](docs/UPSTREAM_SOURCES.md)

<a name="roadmap"></a>

## Where we want to go next

The long-term goal is a **circuit-to-CPU optimization lab** that searches computation graphs, scheduling, layout and numerical precision together, not just another fixed FFT implementation.

| Research direction | Potential engineering benefit |
|---|---|
| Optimize remaining standalone FFT/IFFT gaps: Ryzen irregular lengths and complex, Mac large f32 | Faster transforms regardless of application |
| Extend length, batch, CPU/GPU and cold-cost comparisons | Select a suitable path while accounting for setup, transfer and storage |
| Extend the prepared convolution, filter and streaming STFT plans | Reduce the cost of repeated calls in specific workloads |
| Code generation, larger exact circuits and saving recursion | Test when the mathematical savings become CPU savings |

These are research targets, not claims of delivered speed, energy savings or device latency. [Roadmap and acceptance criteria](docs/ROADMAP.md)

<a name="reproduce"></a>

## Reproduce, challenge, contribute

Archived external-library comparison test runs: 51 tests in both debug and release on Mac (#15), 50 in both on Windows (#16), with platform-specific suites. Windows also reports one rustdoc example and seven FFTW-enabled STFT tests. Standalone real maximum relative L2 error: Mac f32 2.60e-7 / f64 2.15e-15; Windows f32 2.61e-7 / f64 2.16e-15. Both extended benchmark grids recorded zero timed Rust heap allocations. These are results of the measured revisions, not new tests of this documentation commit.

| Find | Read |
|---|---|
| Upstream optimization (#18) | [Three-host results](docs/UPSTREAM_OVERVIEW.md) · [Figure verification](scripts/upstream_overview.mjs) |
| Latest native CPU FFT/IFFT | [Mac #15](docs/GENERAL_FFT.md#measurement-and-reproduction) · [Ryzen #16](docs/GENERAL_FFT.md#ryzen-windows) · [Mac CSV](results/general-fft-comparison.csv) · [Ryzen CSV](results/ryzen-avx2-comparison.csv) |
| Earlier (#14) size sweeps, WHT schedules and hardware counters | [Results and Windows commands](docs/TRANSFORM_RANGE.md) |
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
