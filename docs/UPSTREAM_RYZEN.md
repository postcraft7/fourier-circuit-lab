# Good–Thomas FFT columns on a Ryzen 7 5825U

[Three-host overview and all values](UPSTREAM_OVERVIEW.md) · The new column layout was measured on Ryzen; the earlier M4 study does not include it.

Transforming the columns in the row workspace cut the 96-point f32 complex FFT from **0.457 to 0.330 µs forward** and **0.450 to 0.331 µs inverse**. The paired speedups over the best previously available methods were **1.374× and 1.357×**. The 1,008-point prepared f32 filter improved from **17.799 to 14.722 µs (1.211×)**. Across 12 complex FFT and four filter cases, the selected layout won in every held-out process. Fourteen of the 16 median speedups exceeded 1.05×. [日本語](UPSTREAM_RYZEN.ja.md) · [All selections and paired samples](../results/raw/upstream-pipeline-ryzen-5825u-20261129/summary.json)

## Host and comparison

November 29, 2026. AMD Ryzen 7 5825U, Windows 11 26H2 build 26300.10075, AC power, Balanced plan. Rust 1.100.0 with LLVM 23.1.5, release, `x86_64-pc-windows-gnu`, empty `RUSTFLAGS`. Auto detected AVX2/FMA. Each fresh process ran on one thread. The OS managed frequency and affinity. [Run manifest](../results/raw/upstream-pipeline-ryzen-5825u-20261129/manifest.json)

| Study | Conditions × processes | Records |
|---|---:|---:|
| Original radix-five and coprime grid | 1,496 × 4 | [5,984](../results/raw/upstream-ryzen-5825u-20261129) |
| Original full transforms and prepared filters | 488 × 8 | [3,904](../results/raw/upstream-pipeline-ryzen-5825u-before-20261129) |
| Full transforms and filters including in-place columns | 544 × 8 | [4,352](../results/raw/upstream-pipeline-ryzen-5825u-20261129) |

Both tables use the last study. Every comparison timed its methods on the same input in rotating order, including Classical/Newton8 × Scalar/Auto. Trials 0–3 independently selected the column candidate and the fastest previous method, including earlier Good–Thomas layouts and generated radix-five methods where available. Trials 4–7 evaluated the fixed choices. Times are held-out medians in µs per warm call. Speedups are medians of within-process time ratios, so they can differ slightly from ratios of the displayed medians. Timing excludes planning and filter preparation. [Measurement](../examples/upstream_pipeline.rs) · [Selection and validation](../scripts/upstream_pipeline.py)

## Complex FFTs

Each pair is forward / normalized inverse. Both directions use natural-order input and output. The last column compares against the Batched layout with identical ordered factors and CPU. [Per-process comparisons](../results/raw/upstream-pipeline-ryzen-5825u-20261129/summary.json)

| Length | Precision | New factors and CPU | Previous µs | In-place µs | Previous / in-place | Matched Batched / in-place |
|---:|---|---|---:|---:|---:|---:|
| 96 | f32 | 3×32 Auto | 0.457 / 0.450 | 0.330 / 0.331 | 1.374 / 1.357 | 1.429 / 1.416 |
| 96 | f64 | 3×32 Auto | 0.282 / 0.288 | 0.257 / 0.267 | 1.101 / 1.087 | 1.177 / 1.123 |
| 120 | f32 | 5×24 Auto | 0.593 / 0.627 | 0.522 / 0.519 | 1.134 / 1.206 | 1.247 / 1.244 |
| 120 | f64 | 5×24 Auto | 0.440 / 0.449 | 0.407 / 0.417 | 1.082 / 1.078 | 1.118 / 1.109 |
| 1,008 | f32 | 7×144 Scalar | 7.946 / 8.627 | 7.470 / 7.801 | 1.059 / 1.101 | 1.061 / 1.285 |
| 1,008 | f64 | 7×144 Scalar | 8.342 / 8.912 | 8.136 / 8.525 | 1.019 / 1.043 | 1.019 / 1.201 |

At 1,008 points, f64 improved by 1.019× forward and 1.043× inverse. These were the two cases below 1.05×. The four forward ratios ranged from 1.007 to 1.030. The 96- and 120-point selections used Auto at both precisions. Enable `upstream-experiments` and select `CoprimeLayout::InPlaceColumns` in `CoprimePlan::with_layout` to use this schedule. [Implementation](../src/kernels/coprime_experiment.rs)

## Prepared complex circular filters

One call includes the forward FFT, a pointwise complex product with a prepared response, and the normalized inverse. The timing control was selected from all previous methods. The heap comparison uses the previous internal-order filter at the same factors and CPU. [Filter samples and retained heap](../results/raw/upstream-pipeline-ryzen-5825u-20261129)

| Length | Precision | Factors and CPU | Previous → in-place µs | Speedup | Matched heap before → after, B |
|---:|---|---|---:|---:|---:|
| 120 | f32 | 24×5 Auto | 1.264 → 1.110 | 1.152 | 3,840 → 2,880 |
| 120 | f64 | 24×5 Auto | 0.910 → 0.764 | 1.187 | 6,720 → 4,800 |
| 1,008 | f32 | 7×144 Scalar | 17.799 → 14.722 | 1.211 | 34,560 → 26,440 |
| 1,008 | f64 | 7×144 Scalar | 18.442 → 16.099 | 1.147 | 60,784 → 44,544 |

After the row FFTs for `N = P × Q`, the new schedule transforms adjacent P-point columns together. The seven-point codelet shares the even and odd contributions from paired inputs. Bin k occupies row-major slot `(k % P) * Q + k % Q`. The filter multiplies in that order and inverts the columns in the same array, eliminating two transposes and a second buffer of N complex values. At 1,008 points in f64, the prepared filter retains **44,544 B**, down from **60,784 B**. The standalone FFT scatters the result back into natural order. [Codelet](../src/kernels/leaf.rs) · [Plan and filter](../src/kernels/coprime_experiment.rs)

## Replication and accuracy

- The original Newton8 grid selected Scalar as its ordinary control in all 56 comparison blocks. Of the ten frozen EPYC candidates that won both held-out trials with a median above 1.05× on EPYC, six met the same threshold on Ryzen. [Frozen EPYC choices evaluated on Ryzen](../results/derived/upstream/epyc-to-ryzen-5825u.json)
- For 960-point f32 forwards, the paths using compressed radix-five codelets beat the selected ordinary plan by 1.452× complex and 1.097× real. Against the generated 16-multiply control with matched CPU and layout, the ratios were 1.000× and 1.002×. Little of the observed advantage was attributable to the arithmetic reduction. [Whole-transform radix-five comparisons](../results/raw/upstream-pipeline-ryzen-5825u-20261129/summary.json)
- All 4,352 records from the extended pipeline checked every output against an independent direct DFT or time-domain convolution. Maximum relative L2 errors were below `2.383e-7` for f32 and `1.280e-15` for f64. All three studies reported zero timed Rust heap allocations. The original 4,800-point grid checks 32 independent DFT bins plus all bins against the existing FFT. The timings describe repeated execution of prepared plans on this host. [Extended pipeline samples](../results/raw/upstream-pipeline-ryzen-5825u-20261129) · [Original grid samples](../results/raw/upstream-ryzen-5825u-20261129)

## Reproduction

The fetched PR head `de6a0b9` and baseline `36a218d` have identical Rust sources. The baseline records Windows raw data with LF so SHA-256 checks survive a Git checkout. On Ryzen, optimized revision `8dd2cf5` passed 50 default and 60 experimental release all-target tests, one doctest, strict Clippy, rustfmt and the generated radix-five source check. The existing exact checkers revalidated 100 coefficients for each of the three radix-five formulas, 151,595,543 phase congruences across 45 ordered CRT pairs, and their negative controls. [Numerical tests](../tests/coprime_experiment.rs) · [CRT checker](../scripts/coprime_certificate.py)

From the repository root, verify both measured source revisions and the archived data.

```sh
git worktree add --detach target/pr18-ryzen-baseline 36a218d0c1cbef2766676c90158096090adca3d1
git worktree add --detach target/pr18-ryzen-columns 8dd2cf5193426b45899085a403f832263c56600f
python target/pr18-ryzen-baseline/scripts/upstream_study.py --verify results/raw/upstream-ryzen-5825u-20261129 --check-source
python target/pr18-ryzen-baseline/scripts/upstream_pipeline.py --verify results/raw/upstream-pipeline-ryzen-5825u-before-20261129 --check-source
python target/pr18-ryzen-columns/scripts/upstream_pipeline.py --verify results/raw/upstream-pipeline-ryzen-5825u-20261129 --check-source
python scripts/upstream_transfer.py results/raw/upstream-epyc-20261129 results/raw/upstream-ryzen-5825u-20261129 results/derived/upstream/epyc-to-ryzen-5825u.json --verify
```

To repeat the timing on the same host, run these commands sequentially with new output directories.

```sh
python target/pr18-ryzen-baseline/scripts/upstream_study.py --record target/new-ryzen-grid --trials 4 --cpu-label "AMD Ryzen 7 5825U"
python target/pr18-ryzen-baseline/scripts/upstream_pipeline.py --record target/new-ryzen-before --cpu-label "AMD Ryzen 7 5825U"
python target/pr18-ryzen-columns/scripts/upstream_pipeline.py --record target/new-ryzen-columns --cpu-label "AMD Ryzen 7 5825U"
```
