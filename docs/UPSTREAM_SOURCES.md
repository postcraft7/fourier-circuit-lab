# Sources and proof scope for upstream FFT experiments

Research checked on 2026-11-29. The experiments test established decompositions
and algebraic rewrites as alternatives to the current planner. They do not
establish a new FFT complexity bound, and they do not replace the original
finite-Fourier circuit experiment. The existing Newton-derived FFT8 has already
been simplified to a conventional DIF FFT8; see [the earlier dataflow study](FFT_DATAFLOW.md).

## 1. Good–Thomas: remove the cross-factor diagonal

**I. J. Good, “The Interaction Algorithm and Practical Fourier Analysis,”**
*Journal of the Royal Statistical Society, Series B* 20(2), 361–372 (1958).
[Publisher record and abstract](https://rss.onlinelibrary.wiley.com/doi/10.1111/j.2517-6161.1958.tb00300.x),
[DOI](https://doi.org/10.1111/j.2517-6161.1958.tb00300.x).
This is an original source for the prime-factor decomposition. The bibliographic
record and abstract were checked; this work does not claim a line-by-line audit
of the original article. A current implementation's explicit statement of the
maps and theorem is in [FLINT's DFT documentation](https://flintlib.org/doc/algorithms/fft/dft-algorithms.html#the-prime-factor-algorithm).
The derivation below independently supplies the identity used here.

Let $N=pq$ with positive, coprime integers $p,q$. Neither factor has to be prime.
For $0\le r<p$ and $0\le s<q$, gather

$$j(r,s)=(qr+ps)\bmod N.$$

The input map is bijective: equality of two mapped indices, reduced modulo $p$,
implies $q(r-r')=0\pmod p$, hence $r=r'$; reduction modulo $q$ similarly gives
$s=s'$. This uses the coprimality assumption. There are $N$ pairs, so injectivity
also proves surjectivity. The output map $k\mapsto(k\bmod p,k\bmod q)$ is a
bijection by the same argument, or by the Chinese remainder theorem.

For any $N$th root $w$ and any natural frequency $k$,

$$
w^{j(r,s)k}
 = (w^q)^{r(k\bmod p)}(w^p)^{s(k\bmod q)}.
$$

Indeed, replacing $k$ by its residue modulo $p$ changes $qrk$ by a multiple of
$pq$, and the other term works the same way. The resulting coefficient matrix
is exactly two smaller DFTs with input and output permutations. There is no
cross-factor twiddle diagonal. In the implementation, $q$-point row transforms
precede $p$-point column transforms. A natural output $k$ is scattered from
column frequency $k\bmod q$ and row frequency $k\bmod p$.

The inverse uses the same identity with opposite phase and child normalizations
$(1/p)(1/q)=1/N$. For an inverse over a general field, the relevant roots and
the invertibility of $N$ must also exist. The experiment uses complex floating
point, for which numerical error is checked separately.

### What the certificate establishes

Run `python3 scripts/coprime_certificate.py`. The standard-library checker tests
both orders of the listed factors, including $15\times32$, $7\times144$, and
$75\times64$. It exhaustively checks all $N^2$ coefficient exponents for each
case, both index bijections, independent CRT inverses, and rational inverse
normalization. It rejects noncoprime examples and detects an intentionally wrong
output ordering even though that wrong ordering is itself a permutation. There
is no random sampling or floating-point tolerance in these checks.

This is an exact finite verification of the stated maps, together with the
general algebraic argument above. It is **not a Lean-kernel proof**, a proof of
the compiled Rust program, or a universal IEEE-754 error bound. Rust integration
tests check the implemented transforms independently against direct DFT outputs.

### What the cost model counts

The checker reports the new outer split's zero twiddle sites and the matched
outer-$p$ Cooley–Tukey count $(p-1)q$. It also follows the ordinary planner's
current mixed-radix selection, including its existing small coprime leaves, to
count `Mixed::merge` sites in the full baseline and in both candidate children.
This avoids confusing the removed outer diagonal with the net change from the
actual default decomposition. Power-of-two internals, fixed-codelet arithmetic,
and convolution fallbacks are outside that structural model. Unity and special
roots still count as sites; sites are not real multiplications or CPU instructions.

Twiddle removal costs something: this prototype performs an input gather, a
column gather, and an output scatter. Their logical complex-value payload is
$6N$ reads/writes combined, excluding child-transform traffic and index loads.
This is not measured DRAM traffic. Compact mode uses $N+p$ complex values;
batched mode uses $2N$ and transforms the column plane together, preserving the
child kernels' SIMD batching. Both modes use two $N$-entry index maps. Both
factor orders must be measured because their
locality, column size, child dispatch, and storage differ.

## 2. FFTW's generator: simplify, transpose, and schedule the graph

**Matteo Frigo, “A Fast Fourier Transform Compiler,” PLDI 1999, 169–180.**
[Author's project page](https://fftw.org/~athena/abstracts/abstract13.html),
[paper](https://www.cs.cornell.edu/courses/cs612/2006sp/papers/frigo99fftw.pdf).

The relevant sequence is graph construction, algebraic simplification and
common-subexpression elimination, graph scheduling, then code emission. Graph
transposition can expose additional sharing before transposing back. Figure 7
gives a particularly relevant example: a complex five-point transform changes
from 16 multiplications and 32 additions to 12 and 32. This motivates retaining
the cosine-factored candidate alongside the 10-multiplication candidate. Register
lifetimes and instruction scheduling are separate objectives from algebraic
operation counts. These are historical algorithmic precedents, not a prediction
of a speedup on the machines used by this repository.

## 3. Winograd: compare lower multiplication counts with their other costs

**Shmuel Winograd, “On computing the Discrete Fourier Transform,”**
*PNAS* 73(4), 1005–1006 (1976).
[Original paper record and scan](https://pmc.ncbi.nlm.nih.gov/articles/PMC430186/),
[DOI](https://doi.org/10.1073/pnas.73.4.1005).

An explicit established radix-5 circuit appears in **AMD/Xilinx, Discrete Fourier
Transform v4.2, PG106**, 2020-12-10, page 17, Figure 3-7:
[product guide](https://docs.amd.com/api/khub/documents/TK55cmoCpePfy16_L7mi2g/content).
Its cosine sum/difference and three-multiplication sine rotation explain the
known factorization tested here. The hardware guide is evidence for the circuit,
not for its speed on a CPU. The experiment compares 16M/32A, 12M/32A, and 10M/34A
forms; FMA contraction, dependency depth, and register pressure can change their
ranking. The repository implements and checks these identities independently;
it does not copy a vendor's implementation.

## 4. FFTW and SPIRAL: search the decomposition and implementation together

**Matteo Frigo and Steven G. Johnson, “The Design and Implementation of FFTW3,”**
*Proceedings of the IEEE* 93(2), 216–231 (2005).
[Paper](https://www.fftw.org/fftw-paper-ieee.pdf).

**Markus Püschel et al., “SPIRAL: Code Generation for DSP Transforms,”**
*Proceedings of the IEEE* 93(2), 232–275 (2005).
[Project publication record](https://spiral.ece.cmu.edu/pub-spiral/abstract.jsp?id=1),
[paper](https://spiral.ece.cmu.edu/pub-spiral/pubfile/paper_1.pdf).

These systems explore alternatives in transform factorization, memory layout,
and generated code, with measurements guiding selection. SPIRAL also treats
accuracy, operation count, and instruction count as possible costs. Their
lesson for this experiment is to retain an explicit candidate set and compare
the complete input/output contract. A coprime split with fewer twiddles can lose
to an ordinary split with better memory access or better child kernels. Planning
time, execution time, and reusable storage should be reported separately.

## 5. Scaled split-radix: internal scaling can simplify later work

**Steven G. Johnson and Matteo Frigo, “A Modified Split-Radix FFT With Fewer
Arithmetic Operations,”** *IEEE Transactions on Signal Processing* 55(1),
111–119 (2007). [Paper](https://www.fftw.org/newsplit.pdf).

Recursive internal rescaling simplifies twiddle products and reduces the leading
arithmetic count by about 5.6% relative to ordinary split-radix. The saving is not
a measured CPU speed ratio; at $N=64$, the paper's counts are 1160 and 1152.
The technique is a candidate for a later codelet/decomposition study, not part
of this PR's implementation. Scaling and any subsequent restoration must be
included in both cost and numerical-error comparisons.

## 6. Numerical validation is independent of algebraic equivalence

**“Combining Tools for Optimization and Analysis of Floating-Point
Computations,” FM 2018.** [Paper](https://fptalks.org/fm18-paper.pdf).

The work combines heuristic expression rewriting in Herbie with static error
analysis in Daisy. It illustrates why discovering an algebraically promising
rewrite and establishing a floating-point error bound are separate tasks.
Exact cyclotomic coefficient equality does not imply bitwise equality after
rounding. The present experiments have numerical tests, not Daisy proofs or
formal IEEE-754 error bounds. Any future static analysis must state its input
ranges and treatment of overflow, underflow, and fused operations.

## Deferred experiment: optimize the whole filter pipeline

For a fixed convolution, the mathematical operator is
$F^{-1}\operatorname{diag}(H)F$. For a permutation $P$,
$P\operatorname{diag}(H)P^{-1}=\operatorname{diag}(PH)$, so the private spectrum
and precomputed filter may keep the same non-natural order. A DIF forward and
DIT inverse, together with planning-time normalization of the filter, are worth
testing as a complete pipeline. This is an algebraic proposal, not a benchmark
result or an implementation in this PR.

The current code already fuses bit-reversed addressing with other work and
retains transposed spectra in some multidimensional workloads. Consequently,
claiming to remove two standalone permutation passes would be misleading.
Measure actual buffer traffic, accesses, arithmetic, and end-to-end output error.
This proposal follows the broader FFTW/SPIRAL treatment of memory layout as
part of the algorithm rather than assuming every intermediate must use the
public API's representation.
