# Upstream FFT optimization — three-host results (#18)

[日本語](UPSTREAM_OVERVIEW.ja.md) · [README](../README.md) · [Experiment index](EXPERIMENTS.md)

**Fewer arithmetic operations are not sufficient; factorization, layout and CPU selection matter together.** Four of ten frozen EPYC choices replicated on M4 Pro and six on Ryzen. The new Ryzen in-place column schedule won all four evaluation processes in each of 16 cases against the best previous method, including earlier experimental paths; 14 median ratios exceeded 1.05×. Default dispatch is unchanged.

![Cross-host replication and full-transform speedups](figures/upstream-comparison.svg)

## Three comparisons, three distinct baselines

| Comparison | Candidate and control | Evaluation |
|---|---|---|
| Frozen EPYC transfer | Freeze EPYC candidate (ordered factors, layout, CPU setting); choose the ordinary Newton8 Scalar/Auto control separately on each host | Select on first 2 processes, evaluate on last 2 |
| Full transforms | Select candidate and fastest ordinary Classical/Newton8 × Scalar/Auto control independently on each host | First 4 / last 4 |
| Windows incremental gain | Select in-place columns and strongest previous method, including earlier Good–Thomas paths, within the same timing block | First 4 / last 4 |

Speedups are medians of paired control/candidate ratios in evaluation processes. Above one is faster. The Mac study has earlier layouts; Windows includes new columns. This is neither a CPU throughput ranking nor a same-implementation hardware comparison. All timings are single-thread, warm-cache, excluding planning and filter preparation; frequency and affinity are not locked. External library measurements belong to [#15/#16](GENERAL_FFT.md), not this experiment.

## 1. Frozen EPYC choices

Of the 56 original comparison blocks, show all ten where the EPYC candidate won both evaluation processes and median speedup exceeded 1.05×. Apply the same rule on each native host.

| Complex FFT | Frozen candidate | EPYC | M4 Pro | Ryzen |
|---|---|---:|---:|---:|
| 96 f32 forward | 32×3 batched / auto | 1.071× | 0.833× | 1.009× |
| 96 f32 inverse | 32×3 batched / auto | 1.082× | 0.838× | 1.082× |
| 120 f32 forward | 24×5 batched / auto | 1.112× | 0.811× | 0.926× |
| 120 f32 inverse | 24×5 batched / auto | 1.190× | 0.804× | 0.955× |
| 120 f64 forward | 24×5 batched / auto | 1.239× | 0.795× | 1.205× |
| 120 f64 inverse | 24×5 batched / auto | 1.254× | 0.764× | 1.225× |
| 1,008 f32 forward | 144×7 compact / scalar | 1.216× | 1.245× | 1.131× |
| 1,008 f32 inverse | 16×63 batched / scalar | 1.106× | 1.102× | 1.052× |
| 1,008 f64 forward | 7×144 batched / scalar | 1.170× | 1.223× | 1.124× |
| 1,008 f64 inverse | 63×16 compact / scalar | 1.104× | 1.067× | 1.024× |

The ordinary control is Auto in all 56 blocks on M4, Scalar on EPYC and Ryzen. Frozen choices replicated 4/10 on M4 and 6/10 on Ryzen; a selection on one host need not transfer. [M4 transfer data](../results/derived/upstream/epyc-to-m4.json) · [Ryzen transfer data](../results/derived/upstream/epyc-to-ryzen-5825u.json)

## 2. Full transforms against ordinary plans

Candidates were fixed after selection on the first four processes. M4 uses Good–Thomas complex FFTs and internal-order filters; Ryzen uses new in-place columns. All 16 cases from the figure are shown (forward / inverse, or one circular filter call).

| Transform | M4 Pro | Ryzen |
|---|---:|---:|
| Complex FFT 96 f32 | 0.819× / 0.836× | 1.374× / 1.488× |
| Complex FFT 96 f64 | 0.827× / 0.936× | 1.833× / 1.830× |
| Complex FFT 120 f32 | 0.840× / 0.842× | 1.134× / 1.206× |
| Complex FFT 120 f64 | 0.751× / 0.805× | 1.360× / 1.420× |
| Complex FFT 1,008 f32 | 1.419× / 1.206× | 1.219× / 1.204× |
| Complex FFT 1,008 f64 | 1.266× / 1.162× | 1.141× / 1.118× |
| Prepared filter 120 f32 | 0.927× | 1.152× |
| Prepared filter 120 f64 | 0.908× | 1.559× |
| Prepared filter 1,008 f32 | 1.293× | 1.268× |
| Prepared filter 1,008 f64 | 1.294× | 1.196× |

M4 loses on 96/120-point complex FFTs and 120-point filters, but all six 1,008-point complex/filter cases win every evaluation process. Ryzen columns win all four processes in all 16 cases against ordinary plans. The new column implementation has not yet been timed on M4. [M4 full summary](../results/raw/upstream-pipeline-m4-pro-20261129/summary.json) · [Ryzen full summary](../results/raw/upstream-pipeline-ryzen-5825u-20261129/summary.json)

## 3. Windows incremental improvement over previous experimental methods

This is a stronger, broader control than section 2. The new schedule is compared with the best previous method in the same run. Ratios and displayed times are separately aggregated medians.

| Transform | Direction | Previous µs | Columns µs | Speedup |
|---|---|---:|---:|---:|
| Complex FFT 96 f32 | forward | 0.457 | 0.330 | 1.374× |
| Complex FFT 96 f32 | inverse | 0.450 | 0.331 | 1.357× |
| Complex FFT 96 f64 | forward | 0.282 | 0.257 | 1.101× |
| Complex FFT 96 f64 | inverse | 0.288 | 0.267 | 1.087× |
| Complex FFT 120 f32 | forward | 0.593 | 0.522 | 1.134× |
| Complex FFT 120 f32 | inverse | 0.627 | 0.519 | 1.206× |
| Complex FFT 120 f64 | forward | 0.440 | 0.407 | 1.082× |
| Complex FFT 120 f64 | inverse | 0.449 | 0.417 | 1.078× |
| Complex FFT 1,008 f32 | forward | 7.946 | 7.470 | 1.059× |
| Complex FFT 1,008 f32 | inverse | 8.627 | 7.801 | 1.101× |
| Complex FFT 1,008 f64 | forward | 8.342 | 8.136 | 1.019× |
| Complex FFT 1,008 f64 | inverse | 8.912 | 8.525 | 1.043× |
| Prepared filter 120 f32 | circular | 1.264 | 1.110 | 1.152× |
| Prepared filter 120 f64 | circular | 0.910 | 0.764 | 1.187× |
| Prepared filter 1,008 f32 | circular | 17.799 | 14.722 | 1.211× |
| Prepared filter 1,008 f64 | circular | 18.442 | 16.099 | 1.147× |

**16/16 cases win all four evaluation processes; 14/16 exceed 1.05×.** The matched internal-order f64 1,008-point filter's retained heap falls from 60,784 to 44,544 B (26.7% less). Columns are transformed directly in the row workspace; the internal-order filter removes two transposes and an additional buffer of N complex values. Retained heap is not total process memory or measured DRAM traffic.

## 4. Separate arithmetic reduction from data movement

- Radix five uses 16 → 12 → 10 real multiplies and 32 → 32 → 34 adds/subtracts. Dependency depth, SIMD and memory also matter; fewer multiplies do not guarantee lower time.
- On Ryzen, the 960-point f32 forward compressed paths are 1.452× (complex) and 1.097× (real) against ordinary plans, but 1.000× and 1.002× against the generated 16-multiply control with matched CPU and layout. Almost none of that gain is attributable to the reduced arithmetic.
- Across the 20 full-transform radix-five cases on M4, the selected compressed variants are 0.943–1.003× against ordinary controls. No universal replacement is supported.
- The same radix-five DAG now feeds exact coefficient checks and Rust generation. A general rewrite search, Lean-kernel proof and guarantees for every IEEE 754 input remain out of scope. The FFT remains O(N log N).

## 5. Evidence and reproduction

Six archives contain **30,112 records** (one per condition per process, not one per individual FFT call). The separate M4 diagnostic counters are excluded from this count.

| Study | Measured source | Records |
|---|---|---:|
| EPYC grid | [`c349f238`](https://github.com/postcraft7/fourier-circuit-lab/commit/c349f238) | [5,984](../results/raw/upstream-epyc-20261129) |
| M4 grid | [`a34109c`](https://github.com/postcraft7/fourier-circuit-lab/commit/a34109c) | [5,984](../results/raw/upstream-m4-pro-20261129) |
| Ryzen grid | [`36a218d`](https://github.com/postcraft7/fourier-circuit-lab/commit/36a218d) | [5,984](../results/raw/upstream-ryzen-5825u-20261129) |
| M4 pipeline | [`11ced061`](https://github.com/postcraft7/fourier-circuit-lab/commit/11ced061) | [3,904](../results/raw/upstream-pipeline-m4-pro-20261129) |
| Ryzen pipeline (before columns) | [`36a218d`](https://github.com/postcraft7/fourier-circuit-lab/commit/36a218d) | [3,904](../results/raw/upstream-pipeline-ryzen-5825u-before-20261129) |
| Ryzen pipeline (columns) | [`8dd2cf5`](https://github.com/postcraft7/fourier-circuit-lab/commit/8dd2cf5) | [4,352](../results/raw/upstream-pipeline-ryzen-5825u-20261129) |

Use each archive's manifest and pinned source checkout for hash verification. The original EPYC report, M4 diagnostics and Ryzen implementation reports contain reproduction commands. Every output in the extended pipelines is independently checked against a direct DFT or time-domain convolution; the original 4,800-point grid uses 32 direct bins plus full existing-output comparison. Timed Rust allocations are zero. This overview reorganizes recorded results, not new timings.

- [Original EPYC report and derivations](UPSTREAM_OPTIMIZATION.md) · [Primary sources](UPSTREAM_SOURCES.md)
- [M4 Pro replication, counters and reproduction (Japanese)](UPSTREAM_M4.ja.md)
- [Ryzen in-place columns, accuracy and reproduction](UPSTREAM_RYZEN.md)

Regenerate or verify the comparison figures from saved summaries (Node.js, no extra packages).

```sh
node scripts/upstream_overview.mjs
node scripts/upstream_overview.mjs --check
```

## Next decision gate

Retest new columns on M4; determine which 96/120- and 1,008-point wins transfer. Validate a policy on other CPUs, inputs, working sets and cold calls, accounting for planning, memory and accuracy. No promotion into default dispatch yet. [Roadmap](ROADMAP.md)
