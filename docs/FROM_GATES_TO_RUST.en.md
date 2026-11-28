# From Fourier circuit bounds to Rust and C++ measurements

English · [日本語の原文](FROM_GATES_TO_RUST.md) · [Project](../README.md)

![Circuit contraction measurements](figures/phase4.svg)


OpenAI’s result bounds the number of binary linear gates for $J$ Fourier transforms of size $N$. One gate forms $au+bv$ from two available wires with arbitrary field constants. The upper bound is $O_\varepsilon(JN(1+\log N)^{1/2+\varepsilon})$ for every fixed $\varepsilon>0$, under the theorem’s root-of-unity and invertibility hypotheses. Translating a circuit into a program introduces coefficient preparation, modular arithmetic, indexing and data movement. Each has its own cost. [Pinned paper and scope (Japanese)](PAPER_ANALYSIS.md)

| Circuit component | What Rust and C++ execute |
|---|---|
| A weighted sum | Field additions or subtractions and, where needed, scalar multiplications or modular halving. The field correction and compiler lowering affect CPU time. |
| A paired transform | Repeated four-entry fibers with modular sum, half and reversed subtraction. Two paper-style axis calls correspond to a pair in this template. |
| Label routing | Row sums, permutations and accumulation in the Rust schedules that retain routing. In the path-cancellation schedule, weighted paths cancel algebraically before runtime. |
| Endpoints | Signs, a half-index swap and the factor 16. The Rust and C++ path-cancellation implementations retain these in their natural-order finite-field paths. |
| Repair and recursion | Extra conversions, coefficients and padded rows enter the cost of a general algorithm. The fixed 256-point case has zero exceptions, and the isolated nonzero-exception example checks Hermite repair on a smaller instance. |

The Rust baseline and routing experiments use 512 independent 256-point rows and the prime 998,244,353. Their respective axis counts per row are 24 for the upstream sparse schedule, 18 for parity sharing and 8 after cancellation. The fixed batch keeps its full 131,072 outputs. Scratch falls from 1,050,624 bytes in the 18-axis transform-sharing circuit to 1,024 bytes after cancellation. The recorded routing run took 0.894 ms for parity sharing, 0.296 ms after cancellation and 0.173 ms for classical WHT. In a separate matched run that timed both row transfers, Rust took 189.417/294.334 µs and C++ took 132.500/220.792 µs for classical WHT / 8-axis path cancellation, respectively. The matched report describes setup and loop differences. [Routing arithmetic and traffic (Japanese)](PHASE4_ROUTING.md) · [Matched Rust/C++ results](CPP_BENCHMARK.md)

A different experiment measured binary-feature interactions. For 512 groups of 2,048 observations, the classical pipeline from existing one-byte masks to all 256 signed coefficients took 0.267 ms. Starting from eight separate byte fields and packing them during aggregation took 1.016 ms. This gain applies when the producer already supplies packed masks. The compared pipelines include histogram construction. An already-computed histogram chose a different timing boundary. Classical WHT led the path-cancellation implementation in every format measured. [Integer workload, timing boundaries and raw data (Japanese)](USE_CASES.md)

For Level 4, the candidate must work for every child width $f$, account for repair and axis work, and satisfy $(\sigma/W)(1+W/2^r)<A^\theta$ with $1/2<\theta<1$. The eight-axis schedule has $\sigma/W=8$ at $A=8$. A separate experiment with two coded rows proved that every axis needs at least $W$ calls for any $f$ **in its restricted model**. Each call transforms one rank-one row direction, and the mixing is uniform across addresses. Flipping the eigenvalue on one axis makes the target’s row action change by rank $W$, while each call on that axis contributes at most rank one. The search found no exact three-call schedule among 219,661 schedules of length up to three. Address-dependent routing and additional work rows lie outside this proof. The demonstrated result remains Level 3 for the fixed template. An integrated nonzero-exception schedule, a saving recursive implementation, and general complex FFT performance remain open in this project. [Lower bound, search and reproduction (Japanese)](LEVEL4_GATE.md)
