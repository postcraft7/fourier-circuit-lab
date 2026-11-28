# Research roadmap — from circuit work to product cost

English · [日本語](ROADMAP.ja.md) · [Overview](../README.md)

The M4 Pro study covers 32 real FFT lengths in both precisions and directions, searches 2,520 WHT axis schedules and records hardware counters. The next comparisons extend those measurements across CPUs and working sets. [Current results](TRANSFORM_RANGE.md)

| Priority | Experiment | Acceptance or stop condition |
|---|---|---|
| P0 | Run the same size and precision sweep on native Ryzen 7 5825U AVX2/FMA and vary cold starts and batch counts | Same I/O contract and comparable optimization; fresh processes and rotated order; median, p99, cold cost, storage and accuracy |
| P0 | Extend profiling to inverse and complex FFTs, including cold working sets and memory traffic where available | Separate logical data movement from measured counters; do not invent unavailable metrics |
| P1 | Compare selected WHT axis schedules on native Ryzen, including their tuning cost | Same arithmetic and exact results; independent validation inputs and hardware; check p99 and storage |
| P1 | Fuse surrounding audio/image stages with real forward/inverse FFTs, tiling, windows, scaling and requested outputs | Same error, boundary and waveform contract; reject if whole-pipeline cost does not improve |
| P2 | Circuit IR, constant/common-subexpression reduction, mixed-radix scheduling, automated code generation, larger exact DFT and recursion | Report rediscovered known FFTs; separate paper-specific savings from ordinary optimization; account for setup, coefficients, padding and accuracy |
| P2 | Real device I/O, multi-core, power and long-duration behavior | Measure on hardware before claiming latency, capacity or energy savings |

## Why more efficient implementations matter

A 9.4% reduction in the FFT portion would reduce total time by 4.7% in a hypothetical pipeline where that portion accounts for half of runtime and other costs are unchanged. This is illustrative, not an application forecast. The actual 32-channel audio service showed about 7.3% less median time than vDSP in PR #11. Image convolution remains at 8.428 vs 7.942 ms; inverse transforms and data movement also need attention. Map winning regions by machine and size, then select a plan accordingly.

Keep the classical controls equally optimized. Test alternative contracts retaining native library buffers. Publish negative results, ties, crossover intervals and accuracy failures as well as speedups.

[Contributing](../CONTRIBUTING.md) · [Experiment index](EXPERIMENTS.md)
