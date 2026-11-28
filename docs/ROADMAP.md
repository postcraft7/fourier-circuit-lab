# Research roadmap — from circuit work to product cost

English · [日本語](ROADMAP.ja.md) · [Overview](../README.md)

The M4 Pro study now covers 37 real lengths, independent complex transforms, batched volumes and prepared filtering. Native Ryzen measurements cover the preceding implementation. The open comparisons include large f32 transforms, current AVX2 performance, and cold plans. [General FFT study](GENERAL_FFT.md) · [Previous two-platform study](TRANSFORM_RANGE.md)

| Priority | Experiment | Acceptance or stop condition |
|---|---|---|
| P0 | Investigate Ryzen's RealFFT gap and Mac float32 gaps; improve standalone forward/inverse transforms, then extend cold starts and batch counts | Same I/O contract and comparable optimization; fresh processes and rotated order; median, p99, cold cost, storage and accuracy |
| P0 | Extend profiling to inverse and complex FFTs, including cold working sets and memory traffic where available | Separate logical data movement from measured counters; do not invent unavailable metrics |
| P1 | Extend the measured fixed/tuned WHT comparison to other CPUs and batch sizes; assess amortization | Same arithmetic and exact results; independent validation inputs and hardware; check p99 and storage |
| P2 | Extend prepared convolution and streaming STFT to additional workloads | Compare the complete operation at matched accuracy, boundaries and output layout |
| P2 | Circuit IR, constant/common-subexpression reduction, mixed-radix scheduling, automated code generation, larger exact DFT and recursion | Report rediscovered known FFTs; separate paper-specific savings from ordinary optimization; account for setup, coefficients, padding and accuracy |
| P2 | Real device I/O, multi-core, power and long-duration behavior | Measure on hardware before claiming latency, capacity or energy savings |

## Why more efficient implementations matter

A 9.4% reduction in the FFT portion would reduce total time by 4.7% in a hypothetical pipeline where that portion accounts for half of runtime and other costs are unchanged. This is illustrative, not an application forecast. The actual 32-channel audio service showed about 7.3% less median time than vDSP in PR #11. Image convolution remains at 8.428 vs 7.942 ms; inverse transforms and data movement also need attention. Map winning regions by machine and size, then select a plan accordingly.

Keep the classical controls equally optimized. Test alternative contracts retaining native library buffers. Publish negative results, ties, crossover intervals and accuracy failures as well as speedups.

[Contributing](../CONTRIBUTING.md) · [Experiment index](EXPERIMENTS.md)
