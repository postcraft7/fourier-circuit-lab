# Upstream FFT optimization: algebra, decomposition, and evidence

> **Original EPYC study.** For the subsequent Mac/Windows replications, full transforms and in-place columns, see the [three-host overview](UPSTREAM_OVERVIEW.md). The findings and roadmap below describe the original stage.

2026-11-29 · Experimental implementation and research report · [Native Ryzen measurements and in-place columns](UPSTREAM_RYZEN.md)

## Finding and scope

The current optimization direction has useful foundations. The repository
already simplifies the Newton-derived eight-point computation to a conventional
DIF FFT8, shares reflected real-spectrum bins, fuses stages, and retains useful
layouts across some multidimensional operations. These are substantial changes
to the computation itself, documented in the [dataflow study](FFT_DATAFLOW.md).
Treating the current implementation as merely a literal mathematical formula
with SIMD added would misdescribe it.

The remaining opportunity is to make alternative derivations and decompositions
explicit, check their meaning independently, and compare their complete machine
costs. This study adds two such experiments: three algebraically equivalent
radix-five codelets, and generalized Good–Thomas decompositions with two memory
schedules. Both are available behind `upstream-experiments`. The normal planner
and its default behavior remain unchanged.

These are known FFT techniques. Their usefulness here is an implementation and
measurement question, separate from the original paper's asymptotic circuit
result. A lower multiplication count alone does not establish a faster program.
[Primary sources and the full Good–Thomas derivation](UPSTREAM_SOURCES.md)
explain the prior work and the limits of each claim.

The strongest experimental finding concerns the comparison itself: many apparent
gains over the existing automatic dispatch disappear against the existing scalar
dispatch. Good–Thomas retains conditional gains at 96 and 120 complex points
under Auto and at 1008 points under Scalar on this host. At 480 points, removing
hundreds of twiddle product sites does not beat the stronger existing control.
This evidence makes dispatch and data movement part of the next upstream
investigation.

## 1. Compress the radix-five graph without hiding its tradeoffs

Pairing opposite inputs separates a five-point transform into even sums and odd
differences. The current codelet uses the corresponding cosine and sine products.
The first alternative shares the cosine sum/difference factors. The second also
uses a three-multiplication form for the two-by-two sine rotation.

| Codelet | Real multiplications | Additions/subtractions | Unit-operation depth | Peak live scalar values |
|---|---:|---:|---:|---:|
| Current production leaf | 16 | 32 | 5 | 19 |
| Cosine-factored | 12 | 32 | 6 | 17 |
| Winograd-style | 10 | 34 | 6 | 15 |

Two unary sign changes are counted separately. The table excludes memory
operations, constant loads, and inverse normalization. Depth assigns equal cost
to each graph operation. Liveness follows one explicit construction order,
retains all outputs, includes inputs, and allocates each result before releasing
its final-use operands. It is a conservative graph metric, not a prediction of
the compiler's register allocation or stack spills.

The cosine-factored version removes four multiplications without increasing
additions. The ten-multiplication version removes two more but adds two
additions. Both deepen the dependency graph. FMA contraction, available SIMD
lanes, instruction throughput, and register allocation can therefore reverse
the ordering suggested by multiplication count. FFTW's generator already
demonstrated the 16-to-12 multiplication tradeoff for a five-point transform;
Winograd-style short-transform factorizations supply the other candidate.
[Sources](UPSTREAM_SOURCES.md)

`Radix5Plan` preserves the same natural-order complex input/output contract for
all three methods. The control calls the actual existing production leaf. It
does not substitute a slower textbook implementation. Forward and normalized
inverse calls support batches, including SIMD tails. This experiment measures
codelet substitution; it does not establish a speedup for a complete mixed-radix
FFT or change which codelet the production planner selects.

## 2. Change the factorization: Good–Thomas with ordered factors

For $N=pq$ and $\gcd(p,q)=1$, gather input index
$j=(qr+ps)\bmod N$. Its phase separates as

$$
jk \equiv qr(k\bmod p)+ps(k\bmod q)\pmod N.
$$

Thus a $q$-point transform along each row, followed by a $p$-point transform
along each column, gives natural frequency $k$ at coordinates
$(k\bmod p,k\bmod q)$. The cross-factor twiddle diagonal disappears. Both factors
may be composite. The inverse changes the phase sign and applies the two child
normalizations, whose product is $1/N$.

The input and output permutations still have a cost. `CoprimePlan` precomputes
two index maps and exposes both factor order and column layout:

| Layout | Own numerical workspace | Column execution |
|---|---:|---|
| Compact | $N+p$ complex values | Reuse one $p$-element column |
| Batched | $2N$ complex values | Materialize columns as consecutive rows and use the child's batch path |

Both additionally own two $N$-entry `usize` maps and the two child plans. Their
input gather, column gather, and output scatter account for $6N$ complex-value
reads/writes combined, excluding child work and index loads. This is logical
payload, not measured DRAM traffic. Batched execution trades workspace for
potentially better SIMD utilization. Reversing $p,q$ changes child dispatch,
locality, and Compact's column size even when the arithmetic count is identical.

An honest comparison also counts the ordinary planner's actual decomposition.
At $N=480$, its mixed-radix tree has **704** cross-factor product sites:

| Candidate split | Mixed product sites retained in children | Net sites removed from the ordinary tree |
|---|---:|---:|
| $15\times32$ or $32\times15$ | 320 | 384 |
| $3\times160$ or $160\times3$ | 384 | 320 |
| $5\times96$ or $96\times5$ | 320 | 384 |

For example, $(15-1)32=448$ is the diagonal size of a *matched outer-15*
Cooley–Tukey split. It is not the net saving against the actual ordinary planner.
All these counts include unity and special roots and exclude power-of-two
internals and fixed-codelet arithmetic. They are product sites, not executed
real multiplication instructions. The certificate records the source hashes
and planner assumptions used for this accounting.

## 3. Correctness evidence and its boundary

The radix-five checker constructs each ten-input, ten-output real linear map
over $\mathbb{Q}(\zeta_{20})$, using exact rational coefficients modulo the
cyclotomic polynomial. It compares every coefficient against an independently
constructed DFT matrix. Deliberately corrupted coefficients, signs, and output
orders must be rejected. The graph used for this check also supplies the cost,
depth, and liveness counts above.

The Good–Thomas checker uses unbounded integers and rational normalization. Its
default run covers all **36 ordered factor pairs** in the benchmark, plus edge
cases, for **45 pairs total**. It checks **151,595,543 coefficient exponents**,
**91,246 independent CRT inverse-map entries**, and detects **42 wrong-output
permutations** and **three noncoprime counterexamples**. This includes exhaustive
$N^2$ checks at $N=4800$, without sampling.

These establish exact algebraic equivalence for the represented computations.
The source hashes identify associated implementations; hashing is not a proof
that a Rust compiler implements the mathematical graph. No Lean kernel has
checked these new certificates, and they do not establish universal IEEE-754
error bounds.

Separate Rust tests compare both directions against direct DFTs. Fixtures include
zero, basis/impulse inputs, DC, alternating signs, cancellation, mixed dynamic
ranges, unrelated inverse inputs, both precisions and dispatches, repeated plan
reuse, and invalid dimensions. The larger decomposition tests include reversed
factors, both layouts, and a nested non-smooth child. Immutable inputs and reused
storage are checked. These numerical checks supplement the algebraic evidence;
round trips alone would not detect matching forward/inverse ordering errors.

The measured source revision `c349f238` also passed the
[GitHub Actions correctness workflow](https://github.com/postcraft7/fourier-circuit-lab/actions/runs/46224647958)
on Ubuntu, macOS, and Windows. That workflow checks default and experimental
builds/tests, formatting, lints, and both exact certificates. This is
cross-platform correctness evidence; the performance measurements below come
only from the identified EPYC virtual machine.

## 4. Measurement protocol

The study runs on a **Linux AMD EPYC 9V74 virtual machine**. It is a separate
environment from the existing Mac M4 Pro and Ryzen 7 5825U measurements.
Results from this host cannot establish their performance ranking.

The grid has **120 radix-five and 1,376 coprime conditions**, or **1,496 per
trial**. Each of four trials launches a fresh process for each suite, producing
**5,984 records**. Conditions include f32/f64, scalar/automatic dispatch, and both
directions. Coprime cases also include Classical/Newton8 children, ordered
factors, and both layouts.

Every coprime group includes the existing implementation under **both Scalar and
Auto dispatch**, timed in the same rotation as the candidates. `cpu` identifies
the candidate's dispatch group; `execution_cpu` records the actual dispatch of
each method, including `current_other_cpu`. Depending on the number of factors,
coprime conditions record 12, 20, or 28 warm-cache batches: two complete cyclic
rotations put every method in every timing position exactly twice. Radix-five
conditions record nine batches across their three methods.

Planning is excluded from execution timing and recorded separately. Execution
must allocate nothing. Matched methods use the same immutable input and
natural-order caller-owned outputs. The radix study rotates four input banks.
Process-specific deterministic inputs vary between fresh processes.

A process result is the median batch elapsed time divided by its repetitions.
`median_ns` means **nanoseconds per plan call**. A radix-five plan call may contain
512 transforms; `median_ns_per_transform` divides by that row count. Coprime calls
contain one transform. These are throughput measurements from repeated calls,
not individual-call tail-latency measurements.

Candidate selection uses only processes 0 and 1. For each coprime group, those
same two processes independently select the faster existing Scalar/Auto
control. Both selections remain fixed while processes 2 and 3 evaluate them;
the control is not chosen again using held-out results. Controls never enter the
candidate pool, so the selected candidate may lose. The summary reports paired
ratios against both the same-dispatch control and the selected existing control.

The stronger control search is limited to **the same algorithm**, size,
precision, and direction. For example, Newton8 candidates compare against
existing Newton8 Scalar and Auto plans; this does not select across all
algorithms or external libraries. Radix-five comparisons retain their
same-dispatch production-leaf control. Two held-out processes reduce selection
bias but do not establish statistical significance or cross-machine portability.

Direct-DFT checks cover all bins through $N=1008$ and 32 spread-out bins at
$N=4800$; comparison with the current FFT covers every bin. The radix absolute
error is a maximum component error, whereas coprime uses complex magnitude.
CPU affinity and frequency are not locked. The archive records compiler and
host information, source and binary hashes, and every batch sample; verification
recomputes summaries and rejects missing, duplicated, or invalid records.

## Measured results

The complete archive passed schema, source-hash, raw-hash, accuracy, allocation,
and summary reconstruction checks: **1,496 conditions × four trials = 5,984
records**. The recorded source revision is
`c349f238c6f82ffa8aca9380ad22b483c83f407e`, compiled with rustc 1.100.0 and LLVM
23.1.5. See the [manifest](../results/raw/upstream-epyc-20261129/manifest.json),
[summary and held-out choices](../results/raw/upstream-epyc-20261129/summary.json),
[radix-five certificate](../results/derived/upstream/radix5-certificate.json), and
[coprime certificate](../results/derived/upstream/coprime-certificate.json).

### Good–Thomas: conditional gains after checking existing dispatch choices

For **Newton8 children and Auto candidates**, the selected candidate beats the
same-dispatch current implementation in both held-out processes in **28/28
size/precision/direction groups**, with a median paired speedup of **1.748×**.
That broad gain disappears under the stronger comparison. Against the existing
Scalar/Auto control selected on processes 0–1, only **8/28 groups** have a median
speedup above one, and only **6/28** win in both held-out processes. The median
across all 28 groups is **0.898×**, with a range of **0.302×–1.254×**. All selected
controls in this subset use Scalar dispatch. Thus the original Auto path is an
inadequate sole control for a general claim of improvement.

The six consistent wins have median speedups above 1.05× and are confined to
these conditions:

| Complex length / precision | Selected factors and layout | Forward speedup | Inverse speedup |
|---|---|---:|---:|
| 96 / f32 | 32 × 3, Batched | 1.0713× | 1.0824× |
| 120 / f32 | 24 × 5, Batched | 1.1116× | 1.1905× |
| 120 / f64 | 24 × 5, Batched | 1.2392× | 1.2541× |

These ratios use the selected existing Scalar control and Newton8 children.
The f64 96-point forward/inverse results are 1.0006×/1.0396×, but each wins only
one held-out process; they do not support adoption. With Scalar candidates,
only **4/28 groups** win both processes and the median ratio is **0.857×**. The
archive retains all Classical-child conditions and every losing candidate.

The four Scalar wins are all at **1008 complex points**, with both precisions
and directions improving against the selected existing Scalar control in both
held-out processes:

| Precision / direction | Selected factors and layout | Existing Scalar (µs) | Scalar candidate (µs) | Paired speedup |
|---|---|---:|---:|---:|
| f32 / forward | 144 × 7, Compact | 9.46953 | 7.78901 | 1.21578× |
| f32 / inverse | 16 × 63, Batched | 10.00448 | 9.04352 | 1.10619× |
| f64 / forward | 7 × 144, Batched | 10.06316 | 8.59719 | 1.17049× |
| f64 / inverse | 63 × 16, Compact | 10.30152 | 9.33478 | 1.10422× |

This provides a separate case for factorization and layout changes under Scalar
dispatch. Its gains survive comparison with the stronger existing control,
although the present experiment does not isolate the contribution of each
change. The supported follow-up candidates are therefore the specified
96/120-point Auto cases **and** these 1008-point Scalar cases.

The 480-point f64 results expose the dispatch confound directly:

| Candidate dispatch / direction | Selected factors and layout | Existing Scalar (µs) | Candidate (µs) | Speedup vs selected control | Speedup vs same-dispatch control |
|---|---|---:|---:|---:|---:|
| Auto / forward | 15 × 32, Batched | 3.4321 | 3.7298 | 0.9203× | 2.4078× |
| Auto / inverse | 15 × 32, Batched | 3.6677 | 3.8856 | 0.9441× | 3.6298× |
| Scalar / forward | 96 × 5, Compact | 3.4499 | 3.9903 | 0.8653× | 0.8653× |

Times are medians of the two held-out process values. Speedups are medians of
the two *paired* ratios, so they need not equal ratios of displayed medians.
The two forward Scalar controls appear in different timing groups, explaining
their slightly different measurements. The Auto candidate's reusable heap
payload grows from **19,232 to 24,880 bytes**. Here removing 384 structural
product sites and spending more workspace still produces a slower result than
the existing Scalar plan.

The changed decomposition also changes child vectorization, batching, memory
access, and call structure. No ablation in this run isolates how much of the
gain comes from removing twiddles. It is evidence for the combined candidate.
These are complex-FFT measurements, not a measured 960-real-point FFT pipeline,
application-level gain, or comparison against FFTW or another external library.

### Radix five: multiplication savings do not predict the winner

For Auto dispatch, selected radix-five candidates won in both held-out processes
in **12/20 groups**. **Four groups** won both processes with a median held-out
speedup above 1.05×; the median over all 20 groups was **1.010×**.
The all-four-process forward medians for batches of 512 independent FFT5 rows
are:

| Precision | Current, 16M (ns/FFT) | Cosine-factored, 12M (ns/FFT) | Winograd-style, 10M (ns/FFT) |
|---|---:|---:|---:|
| f32 | 2.5132 | 2.4912 | 2.5152 |
| f64 | 2.9996 | 2.9811 | 3.0004 |

These are amortized per-transform throughputs, not single-call latencies. The
ten-multiplication form is slightly slower than the current leaf in both rows.
At one-row f64 forward, the cosine-factored candidate selected on the first two
processes lost in both held-out processes, with a **0.9141×** paired speedup.
Reducing 16 multiplications to 10 is a **37.5% reduction in that operation
category**, not a 37.5% reduction in CPU time. The results support keeping these
forms as testable alternatives rather than replacing the production leaf.

### Numerical observations

Across the measured coprime grid, maximum relative L2 differences from the
current FFT were **2.033×10⁻⁷ for f32** and **5.230×10⁻¹⁶ for f64**. Maximum
complex absolute differences from the direct f64 DFT oracle were **5.071×10⁻⁵**
and **7.439×10⁻¹³**, respectively. The direct check covers only 32 bins at
$N=4800$, as specified above.

The radix study's maximum relative L2 errors against its direct DFT oracle were
**1.051×10⁻⁷ for f32** and **4.973×10⁻¹⁶ for f64**; maximum component absolute
errors were **4.393×10⁻⁷** and **2.221×10⁻¹⁵**. These are observed maxima for the
recorded inputs, not worst-case guarantees. Every measured execution reported
zero allocations. The default planner remains unchanged.

## 5. Next experiments and acceptance criteria

| Priority | Experiment | Acceptance criterion |
|---|---|---|
| First | Explain the existing Auto-versus-Scalar gap and confirm the 96/120-point Auto and 1008-point Scalar candidates on the Mac and Ryzen hosts | Compare decomposition, SIMD batching, and memory schedules against existing dispatch alternatives; require independent repeated wins, acceptable error, and explicit storage/planning costs before narrowly changing defaults |
| Next | Insert successful radix-five candidates into complete mixed-radix transforms | Whole-transform improvement, including child dispatch and twiddles; no inference from isolated codelets alone |
| Next | Extend the small graph representation to generated code and multiple schedules | Exact coefficient checks and negative controls for every rewrite; compare depth, liveness, compiled instructions, error, and runtime |
| Exploratory | Scaled split-radix | Count scale propagation/restoration and evaluate error and full execution time, rather than quoting the paper's arithmetic saving as a speedup |
| Exploratory | Retain internal permutations and scales across a fixed-filter pipeline | Same end-to-end convolution, including normalization and boundaries; verify actual removed work rather than assuming standalone permutation passes exist |
| Later | Rader versus Bluestein and alternative prime-length plans | Include index maps, convolution length, planning, scratch space, and reused-kernel costs; compare against the current prime-length path |

The point of a general graph representation is to expose reusable alternatives,
not to force every transform through one derivation. Algebraic simplification,
decomposition, and memory scheduling should remain separate choices that can be
combined and rejected independently. The existing approaches remain useful
controls. [Source discussion and deferred pipeline derivation](UPSTREAM_SOURCES.md)
give the background for these follow-ups.

## Reproduce

From the repository root, using the toolchain recorded in the archive:

```sh
python3 scripts/radix5_certificate.py
python3 scripts/coprime_certificate.py
cargo test --locked --offline --release --features upstream-experiments
python3 scripts/upstream_study.py --record results/raw/upstream-local-001 --trials 4
python3 scripts/upstream_study.py --verify results/raw/upstream-local-001 --check-source
```

Use a new output directory for each run. The recorder refuses to overwrite an
existing archive, builds the release examples, and executes processes sequentially.
Do not run other timed studies concurrently. `--check-source` requires the
current implementation and scripts to match the archived source hashes; omit
that option when verifying an older archive against its own raw samples.

To exercise the experimental plan from Rust, enable `upstream-experiments` for
this crate and explicitly construct the desired factors and layout:

```rust
use fft_research::kernels::{Algorithm, Complex, Cpu};
use fft_research::kernels::coprime_experiment::{CoprimeLayout, CoprimePlan};

let mut plan = CoprimePlan::<f64>::with_layout(
    15, 32, Algorithm::Newton8, Cpu::Auto, CoprimeLayout::Batched,
).unwrap();
let input = vec![Complex::default(); plan.len()];
let mut output = vec![Complex::default(); plan.len()];
plan.forward(&input, &mut output);
```

Reuse the plan and buffers for repeated calls. Choosing the experimental plan
does not change the behavior of `ComplexPlan` or `RealPlan` elsewhere.
