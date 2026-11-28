# How much work can a fixed Walsh transform save?

English · [日本語](PUBLIC_SUMMARY_DRAFT.md) · [Project](../README.md)

An independent, unofficial reproduction inspired by OpenAI's preprint. For 512 independent rows of length 256 over a finite field, all 131,072 outputs agree exactly with the pinned Python reference and direct parity sums.

## Result and limit

![Circuit reduction and timing](figures/phase4.svg)

- Sharing and cancellation reduced the upstream-style schedule from 24 to 18 to 8 axis calls per row (Level 3).
- Classical WHT also uses 8; the necessary strict recursion gate was not met.
- A separate lower bound rules out axis savings for address-independent row mixing with fixed axes and rank-one transforms.

[Measurements (Japanese)](PHASE4_ROUTING.md) · [Restricted lower bound (Japanese)](LEVEL4_GATE.md)

## CPU architecture choice

![Matched Rust and C++ timing](figures/matched.svg)

Classical WHT wins in both languages and needs no extra plan. Lower scratch than the earlier shared schedule does not mean lower RAM than classical WHT. Native one-byte feature masks reduced aggregation costs in a separate experiment. [Matched benchmark](CPP_BENCHMARK.md) · [Input-format experiment (Japanese)](USE_CASES.md)

## Relationship to the theorem

OpenAI’s theorem concerns an asymptotic bound in binary weighted-sum gates. Jacob Sussman’s *The Walsh-Hadamard transform with fewer operations* studies a separate family that reduces the constant in $N\log_2 N$. Its two reported bounds use distinct conventions for scalar operations. Counting additions, subtractions and constant scaling individually gives $(5/6)N\log_2 N+N$ at $N=8^j$. Counting a scaled addition or subtraction as one gives $(3/4)N\log_2 N+N/4$ at powers of two. We did not benchmark Sussman’s circuits on this Mac. The next theoretical milestone requires a saving recursive implementation. The fixed finite-field measurements leave general complex FFT performance untested. [OpenAI manuscript](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/paper.pdf) · [Sussman’s pinned source and conventions](https://github.com/jacobalansussman/wht-fewer-operations/blob/bbb7f830d8c5612465a9922ace566750ce6d09d2/README.md)

## Reproduction and attribution

The baseline is `e888e31`, and the contraction was introduced at `5681577`. The reproduction pins NextFFTlab v0.2.0 at `cf5de0a83461a0df993ef98908bdf969f246dc2f`. NextFFTlab’s original material is MIT. Its two Sussman-derived H8 data files have a separate Apache-2.0 notice and were outside this 256-point implementation. Sussman’s repository provides attribution for third-party components in its NOTICE. [Reproduction](../REPRODUCE.md) · [Reference and license details (Japanese)](PAPER_ANALYSIS.md) · [NextFFTlab notice](https://github.com/so-s1m0n/NextFFTlab/blob/cf5de0a83461a0df993ef98908bdf969f246dc2f/results/record-circuits/NOTICE.md) · [Sussman notice](https://github.com/jacobalansussman/wht-fewer-operations/blob/bbb7f830d8c5612465a9922ace566750ce6d09d2/NOTICE)
