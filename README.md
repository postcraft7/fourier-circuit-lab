# Fourier Circuit Lab

**What changes when a new Fourier circuit meets a real CPU?**

English · [日本語](README.ja.md)

An independent, unofficial reproduction and experimental check inspired by OpenAI's November 24, 2026 [preprint](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/paper.pdf). We use NextFFTlab v0.2.0 as a reference and implement finite-field Walsh–Hadamard transforms (WHT) in Rust and C++20. This is not an official OpenAI implementation or endorsement.

## Application decisions

| Workload | What the recorded results support |
|---|---|
| Streaming audio | Use Accelerate/vDSP on this M4 Pro. At 2,048 points, 32 channels and binary64 its median / p99 were **0.235 / 0.302 ms** versus **0.998 / 1.197 ms** for Newton-8. Both passed the precision gate. |
| Finite-field WHT | Path cancellation took **1.55× (Rust) / 1.67× (C++)** the classical time, with the same scratch requirement plus a plan. Choose classical WHT for this workload. |
| Flag counts | At 1,024 × 768 observations, conventional WHT won on dense masks and sparse counting won on 8 occupied masks. Direct pairs won for 4 × 5 observations. |
| Image convolution | On a 1,024² plane, vImage was fastest with a 7² kernel (**2.159 ms** reused). Conventional vDSP 2D FFT was fastest with a 63² kernel (**26.878 ms** reused). |

[Streaming, accuracy and waveform-only FIR](docs/AUDIO_BACKENDS.md) · [Image, flag and recursion decisions](docs/WORKLOAD_STUDY.md) · [Original adoption criteria and evidence](docs/APPLICATION_DECISIONS.md)

## Circuit results

| Correctness | Circuit reduction | Extra scratch |
| :--- | :--- | :--- |
| **131,072 / 131,072** exact outputs | **24 → 8 axes/row** | **~1 MiB → 1 KiB** |
| Python reference and direct sums | Fixed upstream-style circuit | 18-axis transform sharing vs. 8-axis path cancellation |

**We removed redundant work from the reproduced schedule, but classical WHT remains faster.** The experiments do not realize the paper's asymptotic circuit bound.

## 1. Speed and memory: which architecture wins?

![Matched Rust and C++20 timing: classical WHT beats 8-axis path cancellation in both languages](docs/figures/matched.svg)

512 independent rows of 256 finite-field elements (modulus 998,244,353). Apple M4 Pro, one thread, including row copies.

| Explicit buffer | Classical WHT | Path cancellation (8 axes) |
|---|---:|---:|
| Input / output | 512 KiB each | 512 KiB each |
| Reusable scratch | 1 KiB | 1 KiB |
| Extra plan | None | Rust 1,024 B / C++ 256 B |

Choose classical WHT for this workload: it was faster and required no extra plan. This is not a general comparison of programming languages or whole-process RAM.

[Matched benchmark and memory accounting](docs/CPP_BENCHMARK.md) · [Raw CSV](results/raw/matched-cpp-rust.csv)

## 2. How the circuit became smaller

![Axis calls per row and timing for the NextFFTlab reference, transform sharing, path cancellation and classical WHT](docs/figures/phase4.svg)

The NextFFTlab reference circuit uses 24 axis transforms per row. **Transform sharing (18 axes)** reuses intermediate results across paths. **Path cancellation (8 axes)** removes opposite-sign paths and redundant auxiliary transforms before execution. Between the latter two methods, the Rust benchmark dropped from 0.894 to 0.296 ms and extra scratch from 1,050,624 to 1,024 B.

Path cancellation still uses 8 axes, matching classical WHT, and misses the necessary recursion gate of fewer than 8. This is a fixed-size result, not a test of recursion at arbitrary widths.

[Derivation and measurements (Japanese)](docs/PHASE4_ROUTING.md) · [Restricted lower bound (Japanese)](docs/LEVEL4_GATE.md) · [From gates to CPU code](docs/FROM_GATES_TO_RUST.en.md)

In a separate 256-point cyclic DFT experiment over a finite field, the outputs matched exactly. The ordinary radix-2 circuit needed **2,048 gates**, one level of the paper’s packing needed **105,534**, and the smallest of six two-level variants in the expanded screen needed **163,130**. [Exact cyclic DFT results](docs/CYCLIC_EXACT.md) · [Gate and amortized cost screen](docs/WORKLOAD_STUDY.md#bounded-recursion-cost-screen)

## 3. Application examples

### Audio frequency analysis (complex FFT)

![Spectrogram of a synthetic 48 kHz signal with a frequency change at 0.5 seconds](docs/audio-stft.svg)

An FFT using the paper-derived geometric Newton factorization in 8-point leaves detects the same peaks as classical FFT. For 90 frames, the classical median was **1.007 ms** and the hybrid median was **1.921 ms**. Standalone factorization at 64 points reached 5.76% relative error.

**Finite-field WHT is not a drop-in replacement for complex FFT:** their bases differ. General complex FFT acceleration and stability remain unverified.

[Audio precision, timing and memory](docs/AUDIO_STFT.md)

[Listen: original vs. radio band-pass (MP3)](docs/media/fourier-radio-ab.mp3) · [Audio effect demo and benchmark](docs/AUDIO_EFFECT.md)

### 8-bit flag differences and interactions

| Task | Result |
|---|---|
| XOR differences between two cohorts | All 256 counts agree with direct counting. The active-row API executes two forward transforms and one inverse with zero padding rows. |
| All binary-feature interactions | With native one-byte masks, classical WHT including aggregation took 0.267 ms vs 1.016 ms for eight fields |

The latter uses synthetic observations (512 groups × 2,048 observations). Packing after ingestion has its own cost. Neither example demonstrates a new-method speedup over classical WHT.

[Two application examples](docs/TWO_APPLICATIONS.md) · [Input-format benchmark (Japanese)](docs/USE_CASES.md)

## 4. Run the checks

From the repository root, with Rust/Cargo, `clang++` with C++20 support and Python 3. The runner invokes `clang++`; the recorded Rust version is 1.100.0. No upstream checkout, external Rust crates or Python packages required.

```sh
python3 scripts/matched_cpp_rust.py --check
python3 scripts/matched_cpp_rust.py > target/matched-cpp-rust.csv
cargo test --locked --offline --release --all-targets
```

Exact output equality is the correctness criterion, not reproducing a particular CPU timing.

To check the derived application metrics against the saved samples, using only Python:

```sh
python3 scripts/check_application_results.py
```

<a name="有限体上の新しいフーリエ変換の再現研究"></a>
<a name="phase-4-の追試"></a>
<a name="rust-を再現する"></a>
<a name="上流pythonの再現"></a>
<a name="論文pdfの再取得"></a>

**[Full reproduction guide, upstream Python setup and pinned versions](REPRODUCE.md)**

## 5. Measurements and methods

| Topic | Document |
|---|---|
| Baseline benchmark and operation counts | [Benchmark report (Japanese)](docs/BENCHMARK_REPORT.md) |
| Paper, Lean and attribution | [Paper analysis (Japanese)](docs/PAPER_ANALYSIS.md) |
| Implementation architecture | [Architecture (Japanese)](docs/ARCHITECTURE.md) |
| Recorded data | [results/raw/](results/raw/) |

<a name="ソースと成果物"></a>
<a name="入出力形式と用途"></a>
<a name="2行の混合による再帰条件の検証"></a>

## Citation, acknowledgments and license

OpenAI. *The logarithmic exponent of finite Fourier transforms*. Preprint, November 24, 2026. [Pinned manuscript](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/paper.pdf) · [Scope of the Lean formalization](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/lean/docs/379.md)

Thank you to the OpenAI authors for making the manuscript, source and Lean materials available, and to [so-s1m0n and the NextFFTlab contributors](https://github.com/so-s1m0n/NextFFTlab/tree/cf5de0a83461a0df993ef98908bdf969f246dc2f) for the reproducible Python reference and documented limits. Cite the paper for the theorem and this repository separately for the implementations and measurements. [Citation metadata](CITATION.cff)

Original project material: [Apache-2.0](LICENSE). See [third-party notices](THIRD_PARTY_NOTICES.md) and [attribution](NOTICE) for exceptions.
