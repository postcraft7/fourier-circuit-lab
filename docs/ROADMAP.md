# Research roadmap — from circuit work to product cost

English · [日本語](ROADMAP.ja.md) · [Overview](../README.md)

Native real-transform sweeps now cover 37 lengths on both CPUs (Mac #15, Ryzen #16). Ryzen wins all 18 power-of-two f32 forward sizes against both measured external controls; its irregular lengths and complex transforms remain significant gaps. Mac still has large f32 and some inverse gaps. [Current measurements](GENERAL_FFT.md). The next research prioritizes standalone kernels before optional application fusion.

| Priority | Experiment | Acceptance or stop condition |
|---|---|---|
| P0 | Reproduce the opt-in [upstream algebra/decomposition study](UPSTREAM_OPTIMIZATION.md) on Mac and Ryzen; test codelet savings inside complete mixed-radix transforms | Choose both candidate and strongest existing Scalar/Auto control on separate selection samples, then validate; include memory, accuracy and the full I/O contract |
| P0 | Optimize Ryzen irregular lengths and complex FFT/IFFT, and Mac large f32; preserve the measured power-of-two wins | Same I/O contract and comparable optimization; fresh processes and rotated order; median, p99, cold cost, storage and accuracy |
| P0 | Profile generated instructions, permutations, cache traffic, plan creation, cold working sets and varying batch sizes on both architectures | Separate logical data movement from measured counters; do not invent unavailable metrics |
| P1 | Extend the measured fixed/tuned WHT comparison to other CPUs and batch sizes; assess amortization | Same arithmetic and exact results; independent validation inputs and hardware; check p99 and storage |
| P2 | Extend prepared convolution and streaming STFT to additional workloads | Compare the complete operation at matched accuracy, boundaries and output layout |
| P1 | Extend the exact codelet DAG into candidate generation, constant/common-subexpression reduction and scheduling | Keep source/IR correspondence explicit; compare arithmetic, dependency depth, storage, accuracy and measured execution rather than multiplication count alone |
| P2 | Larger exact DFT and saving recursion | Report rediscovered known FFTs; separate paper-specific savings from ordinary optimization; account for setup, coefficients, padding and accuracy |
| P2 | Real device I/O, multi-core, power and long-duration behavior | Measure on hardware before claiming latency, capacity or energy savings |

## Why more efficient implementations matter

Ryzen #16 reduced the 1,024-point f32 inverse from 2.431 to 0.525 µs under the same standalone contract, and beat FFTW MEASURE at 0.687 µs. The 960-point f64 inverse is still 10.452 vs 1.143 µs against FFTW. These are kernel results, not new end-to-end audio or image measurements. Map the winning regions by shape, precision and CPU; compare setup and execution separately, and validate a policy on independent inputs before adopting it.

Keep the classical controls equally optimized. Test alternative contracts retaining native library buffers. Publish negative results, ties, crossover intervals and accuracy failures as well as speedups.

[Contributing](../CONTRIBUTING.md) · [Experiment index](EXPERIMENTS.md)
