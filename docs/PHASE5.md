# Phase 5 · Single-core FFT kernels on Apple M4 Pro

English · [日本語](PHASE5.ja.md) · [Overview](../README.md)

The M4 Pro took **16.567 ms per image** with the fused Newton8 hybrid, down **41.5%** from its matched 28.322 ms reference. Optimizing the classical FFT under the same contract brought it to **15.828 ms**. For this image, vDSP at **7.607 ms** is the measured choice. The Newton8 speedup is an implementation result for the same computation. The optimized hybrid had a higher median than matched classical in every FFT, image and audio comparison in both build profiles. Windows Phase 5 timings are pending.

## Images · 1,024², nonseparable 63² filter, 256² tiles

![Time per image and p99 for both algorithms and four library adapters](figures/phase5-image.svg)

| Stage | Classical median / p99 (ms) | Newton8 median / p99 (ms) |
|---|---:|---:|
| V0 | 20.097 / 20.922 | 28.322 / 29.129 |
| V1 | 17.701 / 21.230 | 23.966 / 25.089 |
| V2 | 17.865 / 18.697 | 20.322 / 21.254 |
| V3 | 17.367 / 17.931 | 18.608 / 19.233 |
| V4 | **15.828 / 16.536** | **16.567 / 17.149** |

The original **25.13, 19.60 and 17.64 ms** targets were all met. 17.64 ms is **10%** below the historical 19.60 ms classical median. An 80% reduction would have required 3.92 ms. In the frozen pre-change build, Newton8 took 28.119 ms portable and 28.178 ms with `target-cpu=native`. In this matched V4 grid the corresponding medians were 16.567 and 16.465 ms, and classical took 15.828 and 15.858 ms. Host-specific compilation alone explains little of the gain. [Frozen baseline samples](../results/raw/phase5-baseline.jsonl)

| Portable release, same cropped output | Setup (ms) | First image incl. setup (ms) | Reused median / p99 (ms) | Explicit bytes incl. I/O |
|---|---:|---:|---:|---:|
| Classical V4 | 0.237 | 16.389 | 15.828 / 16.536 | 8,955,652 |
| Newton8 V4 | 0.251 | 16.912 | 16.567 / 17.149 | 8,956,676 |
| RustFFT, complex adapter | 0.395 | 24.101 | 23.465 / 25.234 | 9,457,156 |
| realfft, real rows | 0.182 | 9.364 | 8.507 / 8.978 | 8,937,988 |
| FFTW, real 2D | 1.386 | 12.117 | 10.043 / 11.302 | 8,932,868 |
| vDSP, real 2D | 0.171 | 8.509 | **7.607 / 8.111** | 8,928,772 |

Across all 65 legacy geometries the maximum all-pixel relative L2 was 2.884e−7 for V4 classical and 1.637e−6 for V4 Newton8. Both passed the original scaled maximum-error and 3e−5 relative-L2 gates. This includes zero padding, impulses at seams, checkerboards and the 962→963 padding step. There were zero Rust heap allocations after setup in every timed configuration. The highest in-process peak RSS was 78.125 MiB and the watchdog's highest sample, including accuracy workers, was 86.16 MiB. Opaque library plan data is excluded from the explicit byte column. [Full image checks](../results/raw/phase5-coverage.json)

**Where the time went.** In the separate phase trace the Newton forward pass fell from 17.108 to 7.576 ms. The V4 classical forward pass took 6.887 ms. Newton/classical inverses took 7.311/7.210 ms. The V4 Newton single-column copy, eight-column strip, and SIMD-across-columns variants gave 16.368, 16.567 and 17.182 ms respectively. Their matched classical runs were 15.739, 15.828 and 16.465 ms. Staging more adjacent columns did not pay back its cost here. The minimum Newton median (single-column) and minimum Newton p99 (strip) occur in different variants.

## Leaves, layout and complete transforms

| Portable V4, classical / Newton8 | 8 points (ns) | 256 (µs) | 1,024 (µs) | 2,048 (µs) |
|---|---:|---:|---:|---:|
| f32 | 3.58 / 7.32 | 0.651 / 0.698 | 3.266 / 3.469 | 7.458 / 7.771 |
| f64 | 3.09 / 10.74 | 0.734 / 0.979 | 4.005 / 4.469 | 8.141 / 10.255 |

For f32 the classical eight-point medians from V0 through V4 were **15.46, 5.21, 4.23, 3.58, 3.58 ns**. Newton8 took **48.34, 26.70, 12.37, 7.16, 7.32 ns**. For f64 the corresponding sequences were **15.14, 3.91, 4.56, 3.09, 3.09 ns** and **46.55, 31.09, 17.25, 10.74, 10.74 ns**. An extra SIMD step could cost time, particularly in one small classical transform. In the diagnostic with materialized intermediates, scaling/upper/lower took 2.28/20.02/7.32 ns per f32 Newton leaf and 3.09/20.02/21.00 ns for f64. This locates the cost in the triangular products. The separate, stage-major timer has different cache behavior from calling the reference leaf and is excluded from speedup calculations.

| Layout, ns/leaf | f32 classical | f32 Newton8 | f64 classical | f64 Newton8 |
|---|---:|---:|---:|---:|
| AoS | 3.58 | 8.14 | 3.09 | 11.23 |
| SoA | 4.88 / 10.74 | 7.32 / 12.86 | 5.21 / 11.23 | 10.91 / 16.77 |
| AoSoA | 1.14 / 10.91 | 4.72 / 14.32 | 2.12 / 12.70 | 9.28 / 20.34 |

In this separate run at `5433677`, a single AoS value is the direct interleaved transform. Each other cell shows **already resident kernel / pack + kernel + unpack** for 256 independent rows. SoA stores all real bins and all imaginary bins in two batch-wide planes. AoSoA groups the real/imaginary rows by the native SIMD width. A native tiled producer and consumer could use 4.72 ns per f32 Newton leaf. Converting for a single operation raises that to 14.32 ns, versus 8.14 ns direct. Classical gets the same opportunity and takes 1.14 ns resident. [Layout samples, separate timers and source](../results/raw/phase5-layouts.json)

## Audio and exact WHT

| Audio · f64, 2,048 points, 32 channels | Hop median / p99 (µs) | Forward / inverse single transform (µs) | Known stream, plan and numerical work (bytes) |
|---|---:|---:|---:|
| Classical reference | 696.48 / 794.54 | 9.17 / 9.78 | 1,683,736 |
| Newton8 reference | 981.10 / 1,091.17 | 18.60 / 9.97 | 1,684,376 |
| V4 real, classical, channels serial | 409.73 / 480.21 | 5.06 / 5.13 | 1,701,144 |
| V4 real, Newton8, channels serial | 436.58 / 510.42 | 5.78 / 4.99 | 1,703,192 |
| V4 real, classical, SIMD across channels | 479.50 / 545.88 | — | 3,258,120 |
| V4 real, Newton8, SIMD across channels | 509.12 / 589.42 | — | 3,260,168 |
| vDSP | **237.71 / 274.42** | 2.48 / 2.48 | 1,650,968 |

The new real-input path halves the complex problem before recombination. Grouping channels adds persistent channel-major frames, bins and layout transfers. At 32 channels the serial V4 service is faster and uses less explicit storage. All precision checks passed against the 70-digit reference, with maximum relative L2 of 1.491e−6 for f32 and 2.636e−15 for f64 across the audio fixtures. Each of the 84 timed profile/method/precision/channel configurations had 1,536 blocks. All met their 10.667 ms hop deadline in this offline load, including 32 channels. Device I/O latency and sustained maximum capacity remain unmeasured.

| WHT · 512 × 256, exact modulo 998244353 | Classical median / p99 (µs) | Path cancellation median / p99 (µs) |
|---|---:|---:|
| Original V0 | 181.42 / 225.46 | 218.17 / 263.46 |
| Position-major scalar V1 | 461.88 / 536.62 | 632.21 / 720.83 |
| Position-major NEON V4 | **119.79 / 150.04** | **158.58 / 180.33** |

Each integer backend matched all 131,072 archived outputs. Tests additionally cover independent direct sums, tails and invalid residues before any output mutation. Doubling each reflection cancels the four factors of one half against the final 16. The two V4 methods each use a 4,096-byte work buffer on NEON. Two transfers of canonical residues and modular additions/subtractions remain in the timed contract. [Integer implementation](../src/wht_kernel.rs) · [Independent tests](../tests/phase5.rs)

The byte-to-count flag application exposes a different decision. Each independent cohort has 1,024 and 768 observed masks, and returns all 256 cross-pair XOR counts. Timing includes two histograms, the checked pair bound, both forward transforms, multiplication, inverse normalization and canonical output. Direct pair enumeration verified every output before and after timing. Each cell below is median / p99 in µs for **all** cohorts in a request.

| Independent cohorts | Original classical | Across-row classical | Across-row cancellation |
|---:|---:|---:|---:|
| 1 | **2.042 / 2.542** | 7.917 / 10.208 | 8.375 / 10.750 |
| 4 | 8.375 / **9.375** | **7.333** / 21.541 | 8.458 / 10.375 |
| 32 | 63.833 / 81.167 | **59.042 / 75.458** | 66.667 / 119.042 |

The single-cohort path cannot fill all four NEON lanes. At four cohorts the classical SIMD median improves but its p99 regresses. At 32 it improves both observed metrics, with 135,168 bytes of extra persistent work storage versus zero extra heap for the original stack-based transform. Cancellation still loses to the equally optimized classical method on median. The three tested cohort counts bound these observations. Reproduce with `python3 -B scripts/phase5_flags.py --run`, or run one application directly with `cargo run --release --locked --offline --example flag_xor -- --phase5 classical 32`. [Byte-to-XOR samples](../results/raw/phase5-flags.json) · [Application](../examples/flag_xor/phase5.rs)

## When can the choice change?

- **A different product constraint already changes the measured ranking.** With a single 2,048² padded FFT, V4 Newton8 takes **38.301 ms**, ahead of that layout's vDSP at **41.487 ms**. V4 classical takes 37.524 ms and realfft 20.322 ms in the same full-image case. Allowing tiles brings vDSP to 7.607 ms. Tiling the *same* V4 Newton implementation changes its explicit storage from **42,174,980 to 8,956,676 bytes**. The full-complex RustFFT adapter also loses to both V4 algorithms on the chosen tiles. These are observed layout/backend crossovers.
- **Beating the matched FFT requires another saving.** With the V4 strip, the hybrid would have to remove more than **0.739 ms per image (4.46% of its time)** to beat classical on median and **0.613 ms** to beat its p99. To match vDSP's median requires 8.960 ms, or **54.1%**. If the forward phase alone changes, 0.739 ms is about 9.8% of its measured 7.576 ms. That is a sensitivity estimate. A different schedule would have to pass identical all-pixel and tail-latency tests.
- **Setup and reuse have a measurable boundary.** For a run of R images, estimate `T(R) = setup + R × warm time`, then check the first-image measurement. With the V4 strip both setup and warm time are higher for Newton, so positive reuse alone produces no crossover. A native SoA/AoSoA pipeline could amortize conversion when preparation and consumption share that representation. The resident classical comparison above still wins.
- **Memory is also a matched comparison.** The V4 f32 hybrid carries 1,024 extra coefficient bytes at equal image geometry. To gain net storage it would need to eliminate more than that in other live buffers while giving classical the same reuse and tiling. A smaller tile or a different required output can change the decision for both. No smaller matched Newton footprint was established here. In 32-channel audio its serial p99 is 510.42 µs against 480.21 µs for classical. In exact WHT it needs a further 24.5% reduction in median time to reach the matched integer SIMD classical schedule.

## What the stages change

Both algorithms take the same natural-order input and produce the same natural-order outputs. Newton8 replaces only the eight-point forward leaves of Cooley–Tukey. The inverse uses the classical algorithm with the same normalization for both candidates. All larger stages are shared.

| Stage | Eight-point leaf | Layout, scheduling and storage |
|---|---|---|
| V0 | Original textbook radix-2 or two triangular geometric-Newton products | Original bit reversal and twiddle lookup. The baseline commit retains both original implementations. |
| V1 | Straight-line scalar code for each algorithm | Fixed indices and plan-time coefficients. LLVM can still auto-vectorize a scalar implementation. |
| V2 | SIMD within one FFT | Frequencies share a register. The classical leaf combines two FFT4s, the Newton leaf computes blocks of triangular outputs. Larger stages vectorize adjacent butterflies. |
| V3 | SIMD across independent eight-point leaves | Real and imaginary lanes are stored separately within each tile. Stage-major twiddles replace strided lookups. The leaf benchmark measures both native interleaved input and explicit packing/unpacking. |
| V4 | V3 plus fused input gathering, leaf and 16-point merge | Bit-reversed base offsets replace an in-place swap pass. Each pair emits its 16-point result on the first global store. The following stages use a reusable complex work row. At length eight, V3 and V4 use the same kernel. |

The image V4 entry additionally stages eight adjacent columns for locality. The `v4plain` control keeps V4 arithmetic with the original column copy. The `v4cols` control carries independent columns in SIMD lanes and materializes the leaf before the following stage. These are measured alternatives. The V3→V4 image result includes the change in column handling. [FFT stages](../src/kernels/engine.rs) · [Image rows and columns](../examples/image_hybrid/rust_fft.rs)

### From arithmetic to instructions

The reference Newton leaf uses two triangular sums with 36 complex coefficient products each, plus three eight-element complex diagonal products. The fixed leaf folds the diagonals into the two triangles at setup. Its upper row zero is the ordinary sum, and the first coefficient of every lower row is one. That leaves 28 upper and 28 lower complex coefficient products in the straight-line scalar and across-leaf kernels. The within-leaf SIMD version also evaluates padded zero lanes. The classical leaf uses two radix-4 transforms, sign changes, swaps and four real multiplications by a fixed eighth-root component. The Newton schedule keeps its triangular dependency. These counts describe one finite leaf in this implementation. The paper's linear-gate upper bound requires a recursive construction. [Fixed coefficients and leaves](../src/kernels/leaf.rs) · [Reference factorization](../src/kernels/reference_newton.rs) · [Theory scope](LEVEL4_GATE.md)

The portable M4 build produces 750 static instructions in the f32 reference Newton probe, 503 in the scalar fixed probe, and 405 for **four** independent leaves in the across-leaf probe. The four-leaf body contains 210 FMA instructions, 121 loads and 14 stores. The fused Newton probe contains 1,005 instructions and 215 stack-relative memory instructions for four pairs of leaves. The matched fused classical probe has 341 and 26. Stack counts include register preservation and bounds-check paths. Pairs of loads or stores each count as one instruction. These are static bodies including cold paths. Executed instructions, cache-miss traffic and isolated spill cycles were not measured. [Assembly bodies and counts](../results/raw/phase5-assembly.json) · [Probe definitions](../src/kernels/audit.rs)

### API and dispatch

The dependency-free root crate exports `kernels::Plan<f32/f64>`, `RealPlan` for one-sided real transforms and `wht_kernel::WhtPlan` for exact 256-point row batches. `Cpu::Auto` selects NEON or AVX2+FMA for floating point and NEON or AVX2 for modular integers. The plan caches the selected functions and owns reusable work arrays. `Cpu::Scalar` exercises the fallback. A portable release binary can use runtime dispatch. A binary built with `-C target-cpu=native` targets its build machine. [Plan and dispatch](../src/kernels/mod.rs) · [Real transforms](../src/kernels/real.rs) · [Exact WHT](../src/wht_kernel.rs)

```rust
use fft_research::kernels::{Algorithm, Complex, Cpu, Plan, Variant};

fn main() -> Result<(), &'static str> {
    let mut plan = Plan::<f32>::new(256, Algorithm::Newton8, Variant::Fused, Cpu::Auto)?;
    let mut row = vec![Complex::default(); 256];
    row[0].re = 1.0;
    plan.transform(&mut row, false);
    plan.transform(&mut row, true);
    Ok(())
}
```

## Measurement and reproduction

Source `325b713` recorded the unmodified-kernel baseline before implementation. Source `229e247` produced the optimized grid. Each profile uses release level 3, LTO off, one worker at a time, and one thread per backend. Three fresh processes per method/profile share a seeded, shuffled order across both profiles. Each image and FFT batch has 101 timed calls per process. FFT figures divide batch time by 256 leaves or eight full transforms. Audio has 512 timed blocks after 64 warm-ups per process. p99 is the nearest-rank percentile of all 303 or 1,536 individual timings. Independent process medians and raw samples are saved. OS scheduling and clock frequency can vary. [Unmodified baseline](../results/raw/phase5-baseline.jsonl) · [Raw optimized samples](../results/raw/phase5-study.jsonl) · [Full timing grid](../results/derived/phase5-study.json)

Image setup includes the filter transform. First image includes setup, packing, forward FFTs, multiplication, inverse FFTs and crop. Warm time reuses the filter. Caller input/output allocation and deterministic fixture generation precede timing. The five instrumented phases are a separate pass. Audio includes the Hann window, magnitudes, EQ gain, inverse, overlap-add and both requested outputs. Synthetic input generation precedes each timed block. The transform-only timer includes each adapter's format conversion. The WHT timer includes residue validation and both standard input/output transfers. All declared storage totals are numerical payloads. RSS measures the entire process including validation buffers and libraries. The allocator counts Rust allocation/reallocation calls after setup. Vendor-internal allocations and hardware audio I/O were outside the instrumentation. [Runner](../scripts/phase5_study.py) · [Image fixture and timer](../examples/image_hybrid.rs) · [Streaming timer](../examples/audio_stft/study.rs)

RustFFT 6.4.1 (full complex) and realfft 3.5.0 (real rows and complex columns) share the lab's end-to-end image timer. The adapters explicitly move columns into reusable scratch. FFTW 3.3.11 uses a native 2D real plan with FFTW_ESTIMATE. vDSP uses a native 2D real plan. These measurements include each adapter's layout, packing and normalization costs. The optional Cargo package and the separately installed FFTW library leave the root Rust crate dependency-free. The measured Mac FFTW came from the Homebrew arm64 Tahoe bottle with archive SHA-256 `76838ae9996012873472e19281919700cbaf2bd8f5b46ea45ba85218c96a7b77`. The manifest records the linked local dylib hashes. [Adapters and pinned dependencies](../benchmarks/fft-libraries) · [Attribution](../THIRD_PARTY_NOTICES.md)

From the repository root, check the archived results and regenerate the figures offline.

```sh
cargo test --release --locked --offline --all-targets
python3 -B scripts/check_application_results.py
python3 -B scripts/phase5_figures.py
```

To measure on Apple Silicon, supply an installed FFTW and cache the optional benchmark dependencies once. The run uses a fresh output directory. Each measured child has a 60-second deadline and a 900 MiB sampled RSS guard.

```sh
cargo fetch --locked --manifest-path benchmarks/fft-libraries/Cargo.toml
python3 -B scripts/phase5_study.py --run --fftw "$(brew --prefix fftw)" --out target/phase5/mac-run
python3 -B scripts/phase5_coverage.py --run --study-out target/phase5/mac-run
python3 -B scripts/phase5_layouts.py --run --out target/phase5/mac-layouts
python3 -B scripts/phase5_assembly.py --run
```

To redo the original baseline, run `python3 -B scripts/phase5_baseline.py` in a separate checkout of `325b713`. For a quick optimized example, run `cargo run --release --locked --offline --example phase5 -- fft 32 256 v4 newton8 aos`. The isolated comparator is optional for this command.

The x86-64 Windows GNU examples, tests and optional comparator passed cross-target Rust type checks on Mac. Release assembly contained the 256-bit floating-point FMA `vfmadd231ps` and modular integer minimum `vpminud`. The post-merge Windows measurements will exercise the executable on Ryzen. Use the UCRT64 FFTW layout in the [existing Windows guide](WINDOWS_BENCHMARK.md#reproduce-on-windows). The following commands write new Windows files under `target`.

```powershell
$env:RUSTUP_TOOLCHAIN = '1.100.0-x86_64-pc-windows-gnu'
cargo fetch --locked --manifest-path benchmarks/fft-libraries/Cargo.toml
python -B scripts/phase5_study.py --run --fftw C:\tools\ucrt64 --out target/phase5/windows-run
python -B scripts/phase5_coverage.py --run --study-out target/phase5/windows-run --fftw C:\tools\ucrt64
python -B scripts/phase5_layouts.py --run --out target/phase5/windows-layouts
```
