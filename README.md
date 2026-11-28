# Fourier Circuit Lab

**From new Fourier circuit theory to engineering decisions: what actually improves on a CPU?**

English · [日本語](README.ja.md)

Independent, unofficial experiments inspired by OpenAI's [November 24, 2026 preprint](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/paper.pdf), using NextFFTlab v0.2.0 as a reference. Rust / C++20 · Apple M4 Pro and AMD Ryzen 7 5825U · exact arithmetic and floating-point tests.

**Latest M4 Pro measurements.** Reducing the eight-point Newton polynomial to a decimation-in-frequency FFT, sharing symmetric bins and fusing memory passes cut the 2,048-point float64 real forward transform from **5.818 to 2.073 µs**. With identical caller buffers, vDSP took **2.288 µs** and RealFFT **2.576 µs**. At 8,192 points the Newton-derived path and vDSP were tied within the observed spread. Image convolution at 1,024² fell from **16.607 to 8.428 ms**, with vDSP at **7.942 ms**. [Derivation, accuracy, raw samples and reproduction (Japanese)](docs/FFT_DATAFLOW.ja.md)

In the earlier macOS and Windows comparison, the conventional controls generally led the Newton-8 audio and image hybrids and path-cancellation WHT on reused processing. Real FFTs and tiling improved image runtime and memory use on both machines. The two-platform figures below describe those earlier implementations.

**Phase 5 on M4 Pro.** Fixed 8-point kernels, NEON and stage fusion bring 1,024² image convolution with the Newton8 hybrid from **28.322 to 16.567 ms** (41.5% less time). The equally optimized classical FFT takes **15.828 ms**, realfft **8.507 ms**, and vDSP **7.607 ms** on the same 256² tiles. If a single padded transform is required, Newton8 beats that vDSP layout, while classical V4 and realfft are faster still. All 65 image geometries passed the original pixel-error gates. Windows Phase 5 timing is the post-merge experiment. [Results, speed and memory crossovers, and reproduction](docs/PHASE5.md)

| Measured platform | Fastest audio backend in the earlier comparison | Image study coverage |
|---|---|---|
| macOS / Apple M4 Pro | Accelerate/vDSP | vImage, whole-image FFT, tiled real FFT, 2D Newton hybrid |
| Windows / AMD Ryzen 7 5825U | FFTW 3.3.11 | OpenCV filter2D, explicit DFT, C++ spatial loop, tiled FFTW, 2D Newton hybrid |

Both runs use one thread. CPU, OS, compiler and libraries differ; these are complete implementation comparisons, not isolated CPU rankings.

[Audio](#audio) · [Images](#images) · [Flags](#flags) · [Theory and limits](#theory) · [Reproduce](#reproduce) · [Full Windows results](docs/WINDOWS_BENCHMARK.md) · [Support](#support)

<a name="audio"></a>

## 1. Audio — choose a backend for the required output

![Audio backends on macOS and Windows: median and p99](docs/figures/platform-audio.svg)

**In the earlier study, vDSP on Mac and FFTW on Windows had the fastest medians for returning a spectrum and filtered waveform.** At 2,048 points, 32 channels and float64, Newton-8 took 4.25× / 4.57× the fastest median on each machine. All 18 accuracy configurations passed on each platform, with zero observed deadline misses in 76,800 blocks each. The 10.667 ms hop budget is not device round-trip latency; maximum channel capacity is unmeasured.

For the separate waveform-only 513-tap FIR, FFT overlap-save won on reused processing: direct → FFT was 6.417 → 0.917 µs/hop on Mac and 21.100 → 2.100 µs/hop on Windows. FFT setup was more expensive on both.

[Mac audio, accuracy and FIR](docs/AUDIO_BACKENDS.md) · [Windows audio and FIR](docs/WINDOWS_BENCHMARK.md#audio-with-fftw) · [Listen: dry vs. radio effect](docs/media/fourier-radio-ab.mp3) · [Earlier STFT](docs/AUDIO_STFT.md)

<a name="images"></a>

## 2. Images — choose by kernel size and memory budget

### Matched tiles: macOS and Windows

![Matched tiled 2D FFT warm times and first observed best-layout crossover on both platforms](docs/figures/platform-tiled-image.svg)

Newton-8 runs in the **forward row and column transforms** of the image and prepared kernel. At 1,024² with a reused 63² kernel and matched 256² tiles, real vDSP wins on Mac and real FFTW on Windows. The hybrid took about 1.42× and 1.32× the matched Rust radix-2 warm median, respectively. It was slower in all 64 geometries on each platform. All three backends passed full-pixel checks in 65 image/kernel/tile accuracy geometries on each machine; the Windows integer reference checksums matched the Mac archive.

Across thirteen measured widths, using the best measured layout per method, the fastest implementation switched to a native real FFT between widths 7 and 9 on Mac and 11 and 13 on Windows. These intervals apply to the measured nonseparable kernels and machines. OpenCV `filter2D` can select a DFT internally for large kernels.

[Mac width sweep](docs/figures/image-hybrid-crossover.svg) · [Windows width sweep](docs/figures/image-hybrid-crossover-windows.svg) · [Mac report](docs/IMAGE_HYBRID.md) · [Windows report](docs/IMAGE_HYBRID_WINDOWS.md)

### Padding and the cost of a tile

![Same native real FFT engine at 963²: whole-image versus tiled time and known data on both platforms](docs/figures/platform-tiled-padding.svg)

For a 63² kernel, increasing the image side from 962 to 963 doubles the padded whole-image FFT side from 1,024 to 2,048. At 963², switching to 256² tiles reduces vDSP's warm median from 42.11 to 5.59 ms and FFTW's from 41.61 to 7.25 ms. This is a layout benefit within each native backend, not a Newton-factorization gain. Known numerical data includes caller I/O but excludes private library storage and is not process RSS.

The decision tool ranks archived results under a numerical storage budget and a specified number of images sharing a kernel (no fresh timing required):

```sh
python scripts/image_choice.py --side 1024 --kernel 63 --images 4 --memory-mib 16
python scripts/image_choice.py --platform windows --side 1024 --kernel 63 --images 4 --memory-mib 16
```

<details>
<summary>Actual output and numerical validation (saved Mac pixels)</summary>

![Mac Newton-8 output and amplified error against exact spatial convolution across four tiles](docs/figures/image-hybrid-output.svg)

The figure shows saved binary32 Mac output and amplified error against exact integer spatial convolution. On both platforms the maximum Newton-8 relative L2 error was 2.56e-6, below the 3e-5 limit.

</details>

<details>
<summary>Earlier whole-image baseline (separate sessions)</summary>

![Original whole-image convolution timings on both platforms](docs/figures/platform-image.svg)

At 1,024²/63², the original whole-image vDSP FFT recorded 26.878 ms and Windows filter2D 25.335 ms. These are separate sessions from the later tiled study. Windows OpenCV and C++ controls include Python dispatch.

[Original Mac study](docs/WORKLOAD_STUDY.md#image-convolution) · [Original Windows study](docs/WINDOWS_BENCHMARK.md#image-convolution-with-opencv)

</details>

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
| Windows / FFTW and OpenCV | [Library setup and PowerShell commands](docs/WINDOWS_BENCHMARK.md#reproduce-on-windows) · [Tiled image study](docs/IMAGE_HYBRID_WINDOWS.md#reproduce-on-windows) |

[Raw samples](results/raw/) · [Derived metrics](results/derived/) · [Architecture (Japanese)](docs/ARCHITECTURE.md) · [Initial adoption review (historical)](docs/APPLICATION_DECISIONS.md) · [Paper analysis (Japanese)](docs/PAPER_ANALYSIS.md) · [Original benchmark report (Japanese)](docs/BENCHMARK_REPORT.md)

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

If this independent reproduction and benchmarking work is useful to you, optional contributions help support further implementation, experiments and development infrastructure. Source code and results remain available under the same license regardless of contributions.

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
