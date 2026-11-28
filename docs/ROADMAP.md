# Research roadmap — from circuit work to product cost

English · [日本語](ROADMAP.ja.md) · [Overview](../README.md)

These are proposed experiments, not delivered improvements or energy promises. Use the matched [latest dataflow study](FFT_DATAFLOW.md) as the baseline.

| Priority | Experiment | Acceptance or stop condition |
|---|---|---|
| P0 | Native Ryzen 7 5825U retest of latest AVX2/FMA; M4 Pro sweep of sizes, precisions, batch counts and planning | Same I/O contract and comparable optimization; fresh processes and rotated order; median, p99, cold cost, storage and accuracy |
| P0 | Profile real and complex FFTs: caches, instructions, memory traffic where available | Separate logical data movement from measured counters; do not invent unavailable metrics |
| P1 | Explore exact WHT axis pairings and orders (105 pairings of eight axes, 2,520 ordered pairings) | Same arithmetic and exact results; independent validation inputs and hardware; check p99 and storage |
| P1 | Fuse surrounding audio/image stages with real forward/inverse FFTs, tiling, windows, scaling and requested outputs | Same error, boundary and waveform contract; reject if whole-pipeline cost does not improve |
| P2 | Circuit IR, constant/common-subexpression reduction, mixed-radix scheduling, automated code generation, larger exact DFT and recursion | Report rediscovered known FFTs; separate paper-specific savings from ordinary optimization; account for setup, coefficients, padding and accuracy |
| P2 | Real device I/O, multi-core, power and long-duration behavior | Measure on hardware before claiming latency, capacity or energy savings |

## Why more efficient implementations matter

A 9.4% reduction in the FFT portion would reduce total time by 4.7% in a hypothetical pipeline where that portion accounts for half of runtime and other costs are unchanged. This is illustrative, not an application forecast. The actual 32-channel audio service showed about 7.3% less median time than vDSP in the latest run. Image convolution remains at 8.428 vs 7.942 ms; inverse transforms and data movement also need attention. Map winning regions by machine and size, then select a plan accordingly.

Keep the classical controls equally optimized. Test alternative contracts retaining native library buffers. Publish negative results, ties, crossover intervals and accuracy failures as well as speedups.

[Contributing](../CONTRIBUTING.md) · [Experiment index](EXPERIMENTS.md)
