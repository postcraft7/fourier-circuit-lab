# Fourier Circuit Lab

**From new Fourier circuit theory to engineering decisions: what actually improves on a CPU?**

English · [日本語](README.ja.md)

Independent, unofficial experiments inspired by OpenAI's [November 24, 2026 preprint](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/paper.pdf), using NextFFTlab v0.2.0 as a reference. Rust / C++20 · Apple M4 Pro and AMD Ryzen 7 5825U · exact arithmetic and floating-point tests.

**Current result:** the tested Newton-8 audio hybrid and path-cancellation WHT lose to their conventional controls on both machines. Image convolution, tiling and real-data storage deliver practical benefits, separate from the paper's asymptotic construction.

| Measured platform | Fastest audio backend | Image study coverage |
|---|---|---|
| macOS / Apple M4 Pro | Accelerate/vDSP | vImage, whole-image FFT, tiled real FFT, 2D Newton hybrid |
| Windows / AMD Ryzen 7 5825U | FFTW 3.3.11 | OpenCV filter2D, explicit DFT, C++ spatial loop, tiled FFTW |

Both runs use one thread. CPU, OS, compiler and libraries differ; these are complete implementation comparisons, not isolated CPU rankings.

[Audio](#audio) · [Images](#images) · [Flags](#flags) · [Theory and limits](#theory) · [Reproduce](#reproduce) · [Full Windows results](docs/WINDOWS_BENCHMARK.md)

<a name="audio"></a>

## 1. Audio — choose a backend for the required output

![Audio backends on macOS and Windows: median and p99](docs/figures/platform-audio.svg)

**For spectrum plus filtered waveform, choose vDSP on Mac and FFTW on Windows.** At 2,048 points, 32 channels and float64, Newton-8 took 4.25× / 4.57× the fastest median on each machine. All 18 accuracy configurations passed on each platform, with zero observed deadline misses in 76,800 blocks each. The 10.667 ms hop budget is not device round-trip latency; maximum channel capacity is unmeasured.

For the separate waveform-only 513-tap FIR, FFT overlap-save won on reused processing: direct → FFT was 6.417 → 0.917 µs/hop on Mac and 21.100 → 2.100 µs/hop on Windows. FFT setup was more expensive on both.

[Mac audio, accuracy and FIR](docs/AUDIO_BACKENDS.md) · [Windows audio and FIR](docs/WINDOWS_BENCHMARK.md#audio-with-fftw) · [Listen: dry vs. radio effect](docs/media/fourier-radio-ab.mp3) · [Earlier STFT](docs/AUDIO_STFT.md)

<a name="images"></a>

## 2. Images — choose by kernel size and memory budget

### Whole-image baseline: macOS and Windows

![Whole-image convolution timings on both platforms](docs/figures/platform-image.svg)

At 1,024² with a reused 63² kernel, Windows `filter2D` took 25.335 ms, explicit DFT 54.855 ms and the C++ spatial loop 407.643 ms. OpenCV can use DFT internally for large kernels; filter2D is not necessarily a spatial algorithm. Explicit DFT won for the smaller 128² and 512² images at width 63. Both OpenCV paths passed full-pixel validation. Windows timings include Python dispatch.

[Windows size grid, first-use cost and memory](docs/WINDOWS_BENCHMARK.md#image-convolution-with-opencv) · [Original Mac baseline](docs/WORKLOAD_STUDY.md#image-convolution)

### 2D Newton hybrid and tiled optimization on both platforms

![Whole-image convolution time as the filter grows, with each FFT using 256-square tiles](docs/figures/image-hybrid-crossover.svg)

The Newton-8 hybrid now processes **both image axes**. On the M4 Pro, for a 1,024² image and a reused 63² filter, the spatial loop took **194.79 ms/image**, the hybrid **27.92 ms**, matched Rust radix-2 **19.60 ms**, and packed-real vDSP **7.88 ms**. All three FFT times use 256² tiles. Comparing the best tested layouts over thirteen widths, vDSP overtook the faster spatial method from 7 to 9 pixels, and the hybrid from 19 to 21. The matched radix-2 remained faster than the hybrid in all 64 layouts and used 320 fewer bytes.

![Actual Newton-8 output and amplified error against exact spatial convolution across four tiles](docs/figures/image-hybrid-output.svg)

Padding can reverse a deployment choice. At 963² with a 63² filter, the tiled hybrid took **19.37 ms and 7.598 MiB** of numerical data, versus **26.87 ms and 71.090 MiB** for whole-image, full-complex vDSP. Applying the same tiling to packed-real vDSP reduced this to **5.59 ms and 7.590 MiB**.

On the Ryzen 7 5825U, the same 1,024²/63² workload and 256² tiles took **10.51 ms/image** with FFTW, **37.21 ms** with Rust radix-2, and **49.19 ms** with Newton-8. At 1,024², the lowest warm median switched from OpenCV `filter2D` to tiled FFTW between kernel widths 11 and 13. The tiled studies were measured in separate sessions from the original whole-image baseline.

[Hybrid measurements, memory limits and crossover conditions on M4 Pro](docs/IMAGE_HYBRID.md) · [Ryzen 7 5825U sweep with FFTW and OpenCV](docs/IMAGE_HYBRID_WINDOWS.md)

<a name="flags"></a>

## 3. Flags — choose by data distribution and requested output

![Fastest XOR method in each fixture on both machines](docs/figures/platform-flags.svg)

Both machines give the same choice: direct pairs for tiny or short cohorts, sparse counting for eight occupied masks, and classical WHT for the dense 1,024 × 768 fixture. The active-row API improved from 1,024 padded rows to three, but path cancellation still loses to classical WHT in the dense case. For 37 coefficients from native byte events, direct selection wins at 32 observations and WHT wins at 2,048 on both machines.

[Mac all methods, 37 coefficients and count guard](docs/WORKLOAD_STUDY.md#flag-counts) · [Windows flags and WHT](docs/WINDOWS_BENCHMARK.md#exact-wht-and-flag-counts)

<a name="theory"></a>

## 4. Theory — what has actually been implemented?

The preprint gives an asymptotic upper bound of $O_\varepsilon(n(\log n)^{1/2+\varepsilon})$ for every $\varepsilon>0$ on exact binary linear gates for Fourier transforms on finite abelian groups. Unlike the usual $O(n\log n)$ FFT/WHT count, this concerns a circuit model, not CPU instructions, memory traffic, floating-point error or end-to-end latency. The implementations below cover only bounded constructions.

| Construction | Demonstrated | Not demonstrated |
|---|---|---|
| Finite-field WHT | 131,072 exact fixture outputs; 24 → 8 axes/row; scratch ~1 MiB → 1 KiB between experimental schedules | Fewer than the classical 8 axes; a saving recursion; classical-memory advantage |
| Complex cyclic DFT | Geometric Newton factorization in 8-point forward leaves for audio and both axes of 2D image convolution | Full faster circuit or stable larger leaves at practical precision |
| Exact cyclic DFT | All 256 basis vectors matched in eight bounded packing candidates | Fewer gates than classical radix-2 or a CPU-time gain |

![Matched WHT on both platforms](docs/figures/platform-wht.svg)

The 24→8 reduction removes work in the reproduced circuit, not from classical WHT (also 8 axes). Cancellation remains slower in both languages on both machines and needs a plan in addition to the same 1 KiB scratch. [Detailed routing and scratch figure](docs/figures/phase4.svg)

[Matched benchmark](docs/CPP_BENCHMARK.md) · [Derivation](docs/PHASE4_ROUTING.md) · [Recursion gate](docs/LEVEL4_GATE.md) · [Paper vs. CPU](docs/FROM_GATES_TO_RUST.en.md) · [Bounded cyclic gate screen](docs/WORKLOAD_STUDY.md#recursion-screen)

<a name="reproduce"></a>

## 5. Verify and reproduce

**Audit archived evidence (both platforms)** — use a Git checkout with the recorded history and run from the repository root; no fresh timing is required.

```sh
python scripts/check_application_results.py
node scripts/application_figures.mjs --check
```

On macOS, use `python3` if needed. Node.js is optional, only for verifying or regenerating figures (`--write`); no npm packages.

| Fresh measurements | Instructions |
|---|---|
| macOS / Accelerate | [Build and reproduce all Mac experiments](REPRODUCE.md) |
| Windows / FFTW and OpenCV | [Library setup and PowerShell commands](docs/WINDOWS_BENCHMARK.md#reproduce-on-windows) |

[Raw samples](results/raw/) · [Derived metrics](results/derived/) · [Architecture (Japanese)](docs/ARCHITECTURE.md) · [Initial adoption review (historical)](docs/APPLICATION_DECISIONS.md) · [Paper analysis (Japanese)](docs/PAPER_ANALYSIS.md) · [Original benchmark report (Japanese)](docs/BENCHMARK_REPORT.md)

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
