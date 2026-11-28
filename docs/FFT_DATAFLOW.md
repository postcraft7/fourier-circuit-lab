# Real FFT dataflow: removing arithmetic and memory passes

English · [日本語・数式と詳細実験](FFT_DATAFLOW.ja.md) · [Overview](../README.md)

Measured on November 28, 2026, Apple M4 Pro, macOS 26.6.2, one thread, release defaults. The baseline is `65363b7`, after Phase 5; the timed optimized AArch64 build is `a897818`. All comparisons here are separate from the original Mac/Windows studies.

![Matched real FFT at 2,048 points](figures/launch-fft.svg)

## What changed

The geometric Newton evaluation for eight roots of unity can be expanded and factored. For $q=e^{-i\pi/4}$, split the coefficients into $x_j+x_{j+4}$ and $d_j=x_j-x_{j+4}$. At the even roots $t^4=1$ the first four sums give a length-four DFT. At odd roots $t^4=-1$ only the cubic difference polynomial remains. Expanding the Newton difference and using $q^2=-i$ yields:

```text
X1, X5 = (d0 - i*d2) ± q  * (d1 - i*d3)
X3, X7 = (d0 + i*d2) ± q³ * (d1 + i*d3)
```

This is a known decimation-in-frequency FFT8. The two triangular products disappear; the nontrivial constant products reduce to four real multiplications. At float64 the leaf batch time drops from 9.605 to 2.930 ns per row, equal to the matched classical leaf; the Newton coefficient heap falls from 2,176 to 0 B. The actual triangular Newton variants remain available as `Reference`, `Fixed`, `Within` and `Across`. No new asymptotic advantage follows from the identity. [Leaf code](../src/kernels/leaf.rs)

The internal half-length complex FFT for 2,048 real samples uses two radix-8 stages instead of six radix-2 stages after its 16-point leaf. Logical array traffic in that interval is 64 KiB rather than 192 KiB; twiddle application sites fall from 3,072 to 1,792. These are logical read/write counts, not measured DRAM traffic. The real FFT reconstructs reflected bins using a single shared rotation per pair (511 pairs), and writes the first stages directly into caller storage instead of materializing a complex input. Inverse normalization is fused into output writes. [Real FFT](../src/kernels/real.rs) · [Mixed radices](../src/kernels/engine.rs)

## Matched real forward FFT

Median µs/transform, float64. The final comparisons reuse the same read-only time input and same caller-owned natural-order, unnormalized one-sided output. vDSP includes even/odd packing, endpoint expansion and its factor-of-two correction; RealFFT includes copying into its mutable input. Library-native buffers retained across stages are a different contract.

| N | Baseline Newton-8 | Optimized Newton-derived | Optimized classical | RealFFT 3.5.0 | vDSP |
|---:|---:|---:|---:|---:|---:|
| 256 | 0.657 | 0.197 | 0.196 | 0.251 | 0.253 |
| 2,048 | 5.818 | 2.073 | 2.067 | 2.576 | 2.288 |
| 8,192 | 27.391 | 10.896 | 10.767 | 12.743 | 10.890 |

For 2,048, Newton-derived Q1–Q3 is 2.052–2.106 µs; vDSP 2.250–2.338 µs. All four process medians favor the optimized path. At 8,192, their distributions overlap and each wins two process comparisons. The explicitly scalar-dispatch path improves from 8.106 to 2.832 µs at 2,048; compiler auto-vectorization is allowed.

Each group uses 64 warm-up calls, 24 rotated-order timed batches per process and four fresh process pairs, alternating build order. Each batch comprises `1,048,576/N` transforms. Reported medians pool the 96 per-batch means. No CPU frequency or affinity lock, cold-cache benchmark, planning-cost comparison or native Windows hardware timing in this study. [All samples](../results/raw/fft-dataflow-forward.csv) · [Matched harness](../benchmarks/fft-libraries/examples/real_forward.rs)

## End-to-end workloads

![Application and exact WHT comparisons](figures/launch-apps.svg)

| Workload | Previous Newton-derived median / p99 | Optimized Newton-derived median / p99 | Matched comparator |
|---|---:|---:|---:|
| Audio, 1 channel (µs/hop) | 13.584 / 38.500 | 7.125 / 31.917 | vDSP 7.500 / 16.000 |
| Audio, 32 channels sequential (µs/hop) | 445.646 / 528.333 | 230.041 / 271.208 | vDSP 248.083 / 308.083 |
| Audio, 32 channels batched (µs/hop) | 522.500 / 619.875 | 240.791 / 300.417 | classical batch 241.958 / 300.500 |
| Image, 1,024² (ms/image) | 16.607 / 21.933 | 8.428 / 9.006 | vDSP 7.942 / 8.514; RealFFT 8.652 / 9.322 |
| Exact WHT, 512 × 256 (µs/batch) | 157.854 / 195.583 | 83.416 / 109.042 | classical 90.188 / 193.458 |

Audio includes the full 48 kHz, 2,048-point, 512-sample hop service (window, FFT, magnitudes, EQ, inverse, overlap-add). The three-hop ring eliminates history moves; the batched 32-channel plan shrinks from 609,280 to 41,968 B. In the separate 16-process-pair single-channel follow-up, optimized Newton-derived median / p99 is 7.041 / 13.709 µs, versus vDSP 7.500 / 13.666 µs. Tail latency is sensitive to process scheduling; no physical device is attached.

The binary32 image convolution uses a reused 63² kernel and 256² tiles. Both forward axes and the inverse share a persistent transposed spectrum across the frequency-domain multiplication. Optimized classical is 8.336 / 8.905 ms; the image Newton-derived path still trails it and vDSP. Known numerical storage grows from 8,956,676 to 9,204,092 B (approximately 242 KiB extra). A separate phase profile identifies both the forward and inverse transforms as remaining improvement targets.

For exact WHT over F998244353 the four-point reflected local operator becomes a regular H2 × H2 after absorbing signs and permutations; the local modular additions/subtractions fall from 11 to 8. Classical and contraction-derived schedules now perform identical local arithmetic but pair axes differently. The latter had the lower process median in 15 of 16 additional process pairs: pooled medians 85.375 vs 90.667 µs; both p99 111.625 µs. This is evidence for a schedule effect, not fewer arithmetic operations than the optimized classical schedule. Cache and hardware counters are unmeasured. [WHT implementation](../src/wht_kernel.rs)

[App samples, manifest and binary hashes](../results/raw/fft-dataflow-apps.jsonl) · [16-pair latency samples](../results/raw/fft-dataflow-latency.jsonl)

## Accuracy and scope

- All bins of the three real FFT sizes checked against a direct DFT; maximum relative L2 error for optimized Newton-derived ≤ 2.57e-15, maximum absolute error ≤ 1.54e-12.
- Both precisions, three audio sizes, two algorithms, ten cases each: independent 70-digit reference, with maximum relative L2 ≤ 1.93e-7 in float32 and ≤ 4.24e-16 in float64.
- Every pixel in 65 image/kernel/tile geometries for both algorithms; maximum absolute error ≤ 2.39e-7.
- All 131,072 WHT fixture outputs exactly equal; all 256 basis vectors checked. Zero recorded Rust heap allocations during the app, WHT and leaf timing loops.

The latest PR reports 37 passing tests in debug and release, strict Clippy and formatting. The x86-64 scalar and AVX2+FMA paths passed seven integration tests each under Rosetta and the Windows x86-64 build was checked. Native Windows timing of this version is pending; earlier native Windows results are in [WINDOWS_BENCHMARK](WINDOWS_BENCHMARK.md) and [IMAGE_HYBRID_WINDOWS](IMAGE_HYBRID_WINDOWS.md).

[Accuracy archive](../results/raw/fft-dataflow-accuracy.jsonl) · [SIMD instructions and binary hashes](../results/raw/fft-dataflow-simd.json) · [Exploratory factorization timings](../results/raw/fft-dataflow-search.json) · [Detailed derivations and rejected variants (Japanese)](FFT_DATAFLOW.ja.md)

<a name="reproduce"></a>

## Reproduce

The following is the same macOS reproduction procedure as the detailed Japanese report. It requires the full Git history containing the baseline, Rust 1.100.0, Accelerate, Python 3, and the optional library comparator's pinned dependencies. For strict historical reproduction use the recorded source revision and preserve both build outputs separately.

```sh
mkdir -p target
base_dir=$(mktemp -d "$PWD/target/fft-main.XXXXXX")
git archive 65363b761d5baca5f10ccf53cce8d61e95fed92d | tar -x -C "$base_dir"
mkdir -p "$base_dir/benchmarks/fft-libraries/examples"
cp benchmarks/fft-libraries/examples/real_forward.rs "$base_dir/benchmarks/fft-libraries/examples/"
cp examples/audio_stft/accelerate.rs "$base_dir/examples/audio_stft/"

cargo build --locked --release --manifest-path "$base_dir/Cargo.toml" --examples --target-dir "$PWD/target/main-baseline"
cargo build --locked --release --manifest-path "$base_dir/benchmarks/fft-libraries/Cargo.toml" --example real_forward --target-dir "$PWD/target/main-matched"
cargo build --locked --release --examples
cargo build --locked --release --manifest-path benchmarks/fft-libraries/Cargo.toml --examples --bins --target-dir "$PWD/target/final-external"

python3 -B scripts/fft_dataflow_bench.py \
  --baseline target/main-baseline/release/examples --candidate target/release/examples \
  --baseline-forward target/main-matched/release/examples/real_forward \
  --candidate-forward target/final-external/release/examples/real_forward \
  --libraries target/final-external/release/phase5-fft-libraries --out target/fft-dataflow-raw
cargo test --locked --all-targets
cargo test --locked --release --all-targets --features assembly-audit
python3 -B scripts/phase5_assembly.py --run
```

The copied harness and vDSP adapter align the comparison and common Complex type imports. The optional comparator uses RealFFT 3.5.0 and RustFFT 6.4.1; see its [Cargo.lock](../benchmarks/fft-libraries/Cargo.lock). New measurements go under target/ rather than replacing the archive. `node scripts/application_figures.mjs --check` validates archived figures, not current hardware timings.
