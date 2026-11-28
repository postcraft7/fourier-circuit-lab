# Fourier Circuit Lab

**From new Fourier circuit theory to engineering decisions: what actually improves on a CPU?**

English · [日本語](README.ja.md)

Independent, unofficial experiments inspired by OpenAI's [November 24, 2026 preprint](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/paper.pdf), using NextFFTlab v0.2.0 as a reference. Rust / C++20 · Apple M4 Pro and AMD Ryzen 7 5825U · exact arithmetic and floating-point tests.

**Current result:** the tested paper-derived kernels do not beat established alternatives. The experiments identify where ordinary FFT/WHT, spatial convolution, or direct counting are preferable. They do not implement the full asymptotic construction or disprove its practical potential.

[Audio](#audio) · [Images](#images) · [Flags](#flags) · [Theory and limits](#theory) · [Reproduce](#reproduce)

[Native Windows benchmarks on Ryzen 7 5825U](docs/WINDOWS_BENCHMARK.md) cover FFTW audio, OpenCV image convolution, flag counts and the matched Rust/C++ WHT.

<a name="audio"></a>

## 1. Audio — choose a backend for the required output

![Full-block median and p99 for three audio FFT backends at 2,048 points, 32 channels, float64](docs/figures/adoption-audio.svg)

For the measured spectrum-plus-filtered-waveform service, **vDSP is the choice**. All 18 accuracy configurations passed; the hybrid needed 4.25× the vDSP median time in the displayed workload. The 10.667 ms hop budget is not device latency. No audio device or maximum channel-capacity test was performed.

For a separate waveform-only contract (same 513-tap FIR), vDSP overlap-save took 0.917 µs per hop vs. 6.417 µs for direct FIR, with a higher setup cost.

[Streaming benchmark, precision limits and FIR](docs/AUDIO_BACKENDS.md) · [Listen: dry vs. radio effect](docs/media/fourier-radio-ab.mp3) · [Earlier STFT demo](docs/AUDIO_STFT.md)

<a name="images"></a>

## 2. Images — choose by kernel size and memory budget

![Image convolution timings and buffer tradeoffs for 7×7 and 63×63 kernels](docs/figures/adoption-image.svg)

The same 1,024² image contract changes its fastest implementation from vImage at 7×7 to vDSP FFT at 63×63. All pixels were checked against spatial convolution. The 63×63 FFT is about 7.27× faster than the spatial loop with a reused kernel, but needs more explicit buffer space. The crossover between the two tested widths is not measured.

![Seeded 128×128 image fixture crop and independently regenerated reference convolutions](docs/figures/image-fixture.svg)

This is a crop of the seeded synthetic benchmark input and its regenerated **spatial reference**, with signed output colors on a shared scale. It is not an aesthetic image filter or a saved FFT output. The image study compares conventional methods; Newton-8 was **not** ported to 2D after failing the audio adoption gate.

[Full size grid, first-use cost, accuracy and memory](docs/WORKLOAD_STUDY.md#image-convolution)

<a name="flags"></a>

## 3. Flags — choose by data distribution and requested output

![Exact XOR histogram timing matrix for four cohort types](docs/figures/adoption-flags.svg)

Direct pairs win for small cohorts, sparse counting for eight occupied masks, and classical WHT for the dense 1,024 × 768 fixture. The experimental API now executes just three active transform rows rather than 1,024 padded rows; it still does not beat classical WHT on the dense fixture. For only 37 interaction coefficients, selected direct computation can win at 32 observations while WHT wins at 2,048.

[Flag workload, 37-output contract and count guard](docs/WORKLOAD_STUDY.md#flag-counts)

<a name="theory"></a>

## 4. Theory — what has actually been implemented?

The preprint gives an asymptotic upper bound of $O_\varepsilon(n(\log n)^{1/2+\varepsilon})$ for every $\varepsilon>0$ on exact binary linear gates for Fourier transforms on finite abelian groups. Unlike the usual $O(n\log n)$ FFT/WHT count, this concerns a circuit model, not CPU instructions, memory traffic, floating-point error or end-to-end latency. The implementations below cover only bounded constructions.

| Construction | Demonstrated | Not demonstrated |
|---|---|---|
| Finite-field WHT | 131,072 exact fixture outputs; 24 → 8 axes/row; scratch ~1 MiB → 1 KiB between experimental schedules | Fewer than the classical 8 axes; a saving recursion; classical-memory advantage |
| Complex cyclic DFT | Geometric Newton factorization in 8-point leaves inside ordinary FFT | Full faster circuit or stable larger leaves at practical precision |
| Exact cyclic DFT | All 256 basis vectors matched in eight bounded packing candidates | Fewer gates than classical radix-2 or a CPU-time gain |

![Axis calls and time before and after routing cancellation, compared with classical WHT](docs/figures/phase4.svg)

The 24→8 reduction removes work in the reproduced schedule, not from classical WHT (also 8 axes). In the matched-copy benchmark, cancellation remained slower in Rust and C++ with the same 1 KiB scratch plus a plan.

[Matched benchmark](docs/CPP_BENCHMARK.md) · [Derivation](docs/PHASE4_ROUTING.md) · [Recursion gate](docs/LEVEL4_GATE.md) · [Paper vs. CPU](docs/FROM_GATES_TO_RUST.en.md) · [Bounded cyclic gate screen](docs/WORKLOAD_STUDY.md#recursion-screen)

<a name="reproduce"></a>

## 5. Verify and reproduce

From the repository root (Python 3 for saved-evidence checks; Rust/Cargo and C++20 clang++ for builds):

```sh
python3 scripts/check_application_results.py
cargo test --locked --offline --release --all-targets
python3 scripts/matched_cpp_rust.py --check
```

Optional figure regeneration uses Node.js without npm packages: `node scripts/application_figures.mjs --check` (or `--write`). This does not run native benchmarks.

[Full reproduction guide](REPRODUCE.md) · [Raw samples](results/raw/) · [Derived metrics](results/derived/) · [Architecture (Japanese)](docs/ARCHITECTURE.md) · [Initial adoption review (historical)](docs/APPLICATION_DECISIONS.md) · [Paper analysis (Japanese)](docs/PAPER_ANALYSIS.md) · [Original benchmark report (Japanese)](docs/BENCHMARK_REPORT.md)

<a name="有限体上の新しいフーリエ変換の再現研究"></a>
<a name="phase-4-の追試"></a>
<a name="rust-を再現する"></a>
<a name="上流pythonの再現"></a>
<a name="論文pdfの再取得"></a>
<a name="ソースと成果物"></a>
<a name="入出力形式と用途"></a>
<a name="2行の混合による再帰条件の検証"></a>

## Citation, acknowledgments and license

OpenAI. *The logarithmic exponent of finite Fourier transforms*. Preprint, November 24, 2026. [Pinned manuscript](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/paper.pdf) · [Scope of the Lean formalization](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/lean/docs/379.md)

Thank you to the OpenAI authors for making the manuscript, source and Lean materials available, and to [so-s1m0n and the NextFFTlab contributors](https://github.com/so-s1m0n/NextFFTlab/tree/cf5de0a83461a0df993ef98908bdf969f246dc2f) for the reproducible Python reference and documented limits. Cite the paper for the theorem and this repository separately for the implementations and measurements. [Citation metadata](CITATION.cff)

Original project material: [Apache-2.0](LICENSE). See [third-party notices](THIRD_PARTY_NOTICES.md) and [attribution](NOTICE) for exceptions.
