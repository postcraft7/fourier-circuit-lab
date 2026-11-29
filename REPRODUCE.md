# Reproduction guide

[Overview](README.md) · [日本語](REPRODUCE.ja.md)

**Latest native CPU studies.** Mac #15 measures standalone real/complex FFT and IFFT, batches, arbitrary-rank arrays and prepared convolution. Ryzen #16 compares a new AVX2/FMA build against #15, RealFFT and FFTW MEASURE. Use the recorded implementation/harness revisions for historical timings; a fresh run on current main is a new result.

- [Mac #15 protocol](docs/GENERAL_FFT.md#measurement-and-reproduction)
- [Windows #16 protocol, FFTW setup and output-buffer repeat](docs/GENERAL_FFT.md#ryzen-windows)

The figure checker also reaggregates the raw native samples and compares the 296 condition rows with their two published CSV tables (no hardware measurement).

To compare PR #14 with PR #11 at multiple sizes, use the same source-based runner on Windows or macOS. The study includes exact WHT schedule selection and M4 Pro hardware counters. [Range study and commands](docs/TRANSFORM_RANGE.md#reproduce)

The Metal study can be rerun on Apple Silicon. Its archived samples can be verified with Python on any OS. [GPU benchmark and verification commands](docs/METAL_STUDY.md#reproduce)

To reproduce the original PR #11 dataflow study, use its archived protocol. [FFT, audio, image and WHT measurements](docs/FFT_DATAFLOW.md#reproduce)

For native Windows builds, library setup and sample collection, see the [Windows reproduction commands](docs/WINDOWS_BENCHMARK.md#reproduce-on-windows).

<a name="quick-start-build-and-check-offline"></a>

## macOS quick start: build and check offline

For the optimized FFT, application trials, precision checks and optional library controls, use the [Phase 5 single-core reproduction commands](docs/PHASE5.md#measurement-and-reproduction).

Run from the repository root. Tested on Apple Silicon macOS with Rust/Cargo 1.100.0 (Rust 2024 edition), Apple Clang 21 (C++20), and Python 3. No upstream checkout, external Rust crates, or Python packages are needed for these checks.

```sh
cargo build --locked --offline --release --bin fft_research
cargo test --locked --offline --release --all-targets
python3 scripts/matched_cpp_rust.py --check
python3 scripts/matched_cpp_rust.py > target/matched-cpp-rust.csv
```

The first two commands build and test Rust. The third builds both Rust and C++20, then compares all 131,072 outputs with the checked-in fixture and direct parity sums, including basis and boundary cases. The fourth runs the matched benchmark and writes sample-level CSV. Timings are hardware-specific; exact output equality, not matching timing, is the correctness criterion.

To build and check C++ alone:

```sh
mkdir -p target/release/examples
clang++ -std=c++20 -O3 -DNDEBUG -Wall -Wextra -Werror cpp/matched.cpp -o target/release/examples/matched-cpp
python3 scripts/bounded.py --seconds 60 -- target/release/examples/matched-cpp --check
```

<a name="phase-4-の追試"></a>

## Reproduce Rust and the fixed-template experiments

<a name="rust-を再現する"></a>

From the repository root. The Rust project uses edition 2024 and no external crates. The checked-in fixtures suffice for offline testing.

```sh
cargo test --locked --offline --all-targets --release
cargo run --locked --offline --release --example repair
cargo build --locked --offline --release --bin fft_research
python3 scripts/bounded.py --seconds 60 -- target/release/fft_research
python3 scripts/bounded.py --seconds 60 -- target/release/fft_research --phase4
python3 scripts/recursion_gate.py
python3 scripts/bounded.py --seconds 15 -- python3 scripts/phase4_accounting.py --csv results/raw/rust-release.csv --csv results/raw/phase4-release.csv
```

The benchmark prints CSV. The optional symbolic audit uses the pinned upstream checkout below. The watchdog applies a wall deadline and samples process RSS against a 900 MiB stop line inside a 1 GiB experiment budget. Shapes and buffers are bounded in the experiments. [Baseline CSV](results/raw/rust-release.csv) · [Routing experiment CSV](results/raw/phase4-release.csv)

```sh
python3 scripts/bounded.py --seconds 15 -- .venv/bin/python scripts/phase4_symbolic.py
cargo build --locked --offline --release --example coded_axes
python3 scripts/bounded.py --seconds 60 -- target/release/examples/coded_axes
python3 scripts/bounded.py --seconds 15 -- python3 scripts/coded_axes_check.py
python3 scripts/bounded.py --seconds 15 -- python3 scripts/coded_axes_rank.py
```

## Reproduce the application decisions

Optionally verify or regenerate the figures with Node.js (no npm dependencies). The image fixture is reconstructed using exact integer spatial sums and checked against the recorded checksums. Raw results and timings are not modified.

```sh
node scripts/application_figures.mjs --check
# Verify archived Metal samples (no GPU required)
python3 scripts/metal_study.py verify
# Regenerate figures
node scripts/application_figures.mjs --write
```

Run `python3 scripts/check_application_results.py` for a single portable check of the original and new evidence. The individual commands below verify samples and source digests. Use a Git checkout with the measured source commits in its history so the checks can retrieve source files that have since changed. Run the macOS studies with `--run` on macOS to collect fresh data under `target/`. The [Windows reproduction commands](docs/WINDOWS_BENCHMARK.md#reproduce-on-windows) cover the toolchain and FFTW arguments for a fresh Windows run. Native workers are capped at 60 seconds and 900 MiB sampled RSS. [Audio protocol and accuracy](docs/AUDIO_BACKENDS.md) · [Image, flags and recursion protocol](docs/WORKLOAD_STUDY.md) · [2D Newton hybrid and crossover models](docs/IMAGE_HYBRID.md)

```sh
python3 scripts/audio_backend_study.py --check
python3 scripts/audio_limits.py --check
python3 scripts/workload_study.py --check
python3 scripts/image_hybrid_study.py --check
python3 scripts/windows_benchmark.py --check
```

Use `python3 scripts/image_hybrid_study.py --run` on macOS, or follow the [Windows image sweep instructions](docs/IMAGE_HYBRID_WINDOWS.md#reproduce-on-windows). To rank saved results for four images sharing one kernel within 16 MiB of numerical data, run `python3 scripts/image_choice.py --side 1024 --kernel 63 --images 4 --memory-mib 16`. Add `--platform windows` to rank the Ryzen results.

## Audio DSP example

A synthetic 48 kHz STFT tracks a changing tone. The demo compares conventional radix-2 FFT with a hybrid that uses the paper’s geometric Newton factorization in 8-point leaves. The report explains the different bases of finite-field WHT and cyclic complex DFT. [Audio experiment and reproduction](docs/AUDIO_STFT.md) · [日本語](docs/AUDIO_STFT.ja.md)

[Paired application examples](docs/TWO_APPLICATIONS.md) compare audio precision at 128 points with exact finite-field XOR counts for two cohorts of 8-bit flags. [日本語](docs/TWO_APPLICATIONS.ja.md)

## Reproduce Rust and C++20 on the same fixture

```sh
python3 scripts/matched_cpp_rust.py --check
python3 scripts/matched_cpp_rust.py
```

The runner builds the C++20 source with Apple Clang and the Rust example with Cargo release. Each process checks direct arithmetic, basis batches, zeros and the largest canonical residue. The benchmark measures a reused workspace, fresh preparation and preparation plus transform. [Matched benchmark and reproduction](docs/CPP_BENCHMARK.md) · [日本語](docs/CPP_BENCHMARK.ja.md)

<a name="上流pythonの再現"></a>

## Reproduce the upstream Python results

The fixed upstream revision is NextFFTlab v0.2.0, `cf5de0a83461a0df993ef98908bdf969f246dc2f`. Use an existing matching checkout if present. The upstream project is MIT. Its two Sussman-derived H8 data files carry an Apache-2.0 notice. [Pinned dependency versions](references/python-requirements.txt) · [Upstream H8 notice](https://github.com/so-s1m0n/NextFFTlab/blob/cf5de0a83461a0df993ef98908bdf969f246dc2f/results/record-circuits/NOTICE.md)

```sh
git clone --depth 1 --branch v0.2.0 https://github.com/so-s1m0n/NextFFTlab.git references/NextFFTlab
test "$(git -C references/NextFFTlab rev-parse HEAD)" = cf5de0a83461a0df993ef98908bdf969f246dc2f
python3.12 -m venv .venv
.venv/bin/python -m pip install --only-binary=:all: -r references/python-requirements.txt

py="$PWD/.venv/bin/python"
python3 scripts/bounded.py --seconds 150 --cwd references/NextFFTlab -- "$py" -m pytest -q -p no:cacheprovider
python3 scripts/bounded.py --seconds 45 -- "$py" scripts/python_oracle.py fixture
for variant in classical baseline compact; do
  python3 scripts/bounded.py --seconds 120 --cwd references/NextFFTlab -- "$py" -m nextfft_lab.bench_optimization --variant "$variant" --repeats 3
  python3 scripts/bounded.py --seconds 180 -- "$py" scripts/python_matched.py "$variant"
done
python3 scripts/bounded.py --seconds 120 -- "$py" scripts/python_oracle.py profile
python3 scripts/python_counts.py
```

Each fixture is 524,288 bytes of little-endian u32 words. The SHA-256 hashes are `c0a172d86bab16265f0fe92e32d55a006de788d0bb71dc177950cb8390ef81ad` for input and `ce35435a0a4b7dcbfaf418ac965607678000d12e903d0fa3e0d64a876673c574` for output.

<a name="論文pdfの再取得"></a>

## Paper and validation references

```sh
curl --max-time 30 -fsSL https://raw.githubusercontent.com/openai/math/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/paper.pdf -o references/paper.pdf
shasum -a 256 references/paper.pdf
```

The expected SHA-256 is `275bf75a814d5dcffb57ee906e5b7b90d817fbfb0eef66dfd89940b118047523`. The OpenAI source repository provides an Apache-2.0 license. [Pinned manuscript](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/paper.pdf) · [License](references/openai-math-LICENSE.txt)

- [Benchmark](docs/BENCHMARK_REPORT.md) · [Paper and attribution](docs/PAPER_ANALYSIS.md) · [Architecture](docs/ARCHITECTURE.md) (Japanese).
- Route cancellation and the restricted Level 4 lower bound (Japanese). [Routing](docs/PHASE4_ROUTING.md) · [Rank argument and search](docs/LEVEL4_GATE.md)
- Binary-feature interactions and the effect of input format (Japanese). [Use cases](docs/USE_CASES.md) · [Reproduction](results/USE_CASES_REPRODUCTION.md)
- [Exact cyclic DFT and recursion costs](docs/CYCLIC_EXACT.md) · [From gates to CPU code](docs/FROM_GATES_TO_RUST.en.md).

<a name="ソースと成果物"></a>
<a name="入出力形式と用途"></a>
<a name="2行の混合による再帰条件の検証"></a>

The Rust library lives in `src/`. The C++ implementation and independent checks are in `cpp/matched.cpp`. Both matched entry points emit the same sample schema through `scripts/matched_cpp_rust.py`.

## Citation, acknowledgments and license

OpenAI. *The logarithmic exponent of finite Fourier transforms*. Preprint, November 24, 2026. [Pinned manuscript](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/paper.pdf) · [Scope of the Lean formalization](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/lean/docs/379.md)

Thank you to the OpenAI authors for making the manuscript, source and Lean materials available, and to [so-s1m0n and the NextFFTlab contributors](https://github.com/so-s1m0n/NextFFTlab/tree/cf5de0a83461a0df993ef98908bdf969f246dc2f) for the reproducible Python reference and documented limits. Cite the paper for the theorem and this repository separately for the implementations and measurements. [Citation metadata](CITATION.cff)

Original project material: [Apache-2.0](LICENSE). See [third-party notices](THIRD_PARTY_NOTICES.md) and [attribution](NOTICE) for exceptions.
