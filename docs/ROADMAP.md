# Research roadmap — from circuit work to product cost

English · [日本語](ROADMAP.ja.md) · [Overview](../README.md)

Both M4 Pro and Ryzen 7 5825U have native measurements for 32 real FFT lengths, both precisions and directions, and WHT schedules. Metal batch experiments are also recorded. Next, prioritize standalone general-purpose FFT/IFFT optimization. [Current results](TRANSFORM_RANGE.md)

| Priority | Experiment | Acceptance or stop condition |
|---|---|---|
| P0 | Investigate Ryzen's RealFFT gap and Mac float32 gaps; improve standalone forward/inverse transforms, then extend cold starts and batch counts | Same I/O contract and comparable optimization; fresh processes and rotated order; median, p99, cold cost, storage and accuracy |
| P0 | Extend profiling to inverse and complex FFTs, including cold working sets and memory traffic where available | Separate logical data movement from measured counters; do not invent unavailable metrics |
| P1 | Extend the measured fixed/tuned WHT comparison to other CPUs and batch sizes; assess amortization | Same arithmetic and exact results; independent validation inputs and hardware; check p99 and storage |
| P2 | Optional application-fusion API separate from standalone FFT; tiling, windows, scaling and requested output layouts | Same error, boundary and waveform contract; reject if whole-pipeline cost does not improve |
| P2 | Circuit IR, constant/common-subexpression reduction, mixed-radix scheduling, automated code generation, larger exact DFT and recursion | Report rediscovered known FFTs; separate paper-specific savings from ordinary optimization; account for setup, coefficients, padding and accuracy |
| P2 | Real device I/O, multi-core, power and long-duration behavior | Measure on hardware before claiming latency, capacity or energy savings |

## Why more efficient implementations matter

A 9.4% reduction in the FFT portion would reduce total time by 4.7% in a hypothetical pipeline where that portion accounts for half of runtime and other costs are unchanged. This is illustrative, not an application forecast. The actual 32-channel audio service showed about 7.3% less median time than vDSP in PR #11. Image convolution remains at 8.428 vs 7.942 ms; inverse transforms and data movement also need attention. Map winning regions by machine and size, then select a plan accordingly.

Keep the classical controls equally optimized. Test alternative contracts retaining native library buffers. Publish negative results, ties, crossover intervals and accuracy failures as well as speedups.

[Contributing](../CONTRIBUTING.md) · [Experiment index](EXPERIMENTS.md)
