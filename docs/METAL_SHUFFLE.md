# Metal FFT with SIMD-group shuffles on M4 Pro

English · [日本語](METAL_SHUFFLE.ja.md)

On a 16-GPU-core Mac mini with M4 Pro, the shuffle kernel reduced GPU execution from 186.042 to 170.354 µs (8.4%) for a batch of 2,048 independent 2,048-point real FFTs. Time from creating the command buffer to synchronous completion fell from 312.292 to 296.271 µs (5.1%). Both gains appeared in all four processes. All three kernels had a maximum per-row relative L2 error of 1.34 × 10⁻⁷ against a double-precision reference. [Raw samples and environment](../results/raw/metal-m4-pro/shuffle)

## Kernel

The existing fused float32 kernel processes one real row per 256-thread group. It packs adjacent real samples as complex pairs, writes them in bit-reversed order to 8 KiB of threadgroup memory, then runs ten radix-2 stages of a 1,024-point complex FFT. A barrier follows the initial load and every stage.

The shuffle version loads four pairs directly into each lane in the order needed by a radix-4 butterfly. Those four slots cover two FFT stages in registers. The next five stages exchange each slot with lane `lane ^ mask` in the same 32-lane SIMD-group. Each group finishes a 128-point FFT. The first full-group barrier makes all eight FFT128 outputs visible in threadgroup memory. One thread per column then combines the eight values with strides of 128, keeping the last three radix-2 stages in registers. The second full-group barrier makes the conjugate partners available for the real reconstruction. The output has 1,025 natural-order complex bins, with real DC and Nyquist bins. Both designs use one dispatch and 8 KiB of threadgroup memory. [Fused control](../benchmarks/metal/kernels.metal) · [Shuffle kernels](../benchmarks/metal/shuffle.metal)

Dougall Johnson’s G13 reverse-engineering describes separate SIMD-group and quad-group exchange instructions. That distinction motivated testing two versions of the same dataflow. The SIMD version uses `simd_shuffle_xor` for all five exchange stages. The quad version uses `quad_shuffle_xor` for masks 1 and 2, which stay within each four-lane quad, and the SIMD intrinsic for masks 4, 8 and 16. Metal reported a 32-lane execution width on this device, and the benchmark checks the width at pipeline creation. [G13 ISA reference](https://dougallj.github.io/applegpu/docs.html#simd_shuffle) · [G13 opcode definitions](https://github.com/dougallj/applegpu/blob/28dd80468d4a6c94fa4dac34ed488196f5fedc5f/applegpu.py#L4263-L4346) · [Metal execution width](https://developer.apple.com/documentation/metal/mtlcomputepipelinestate/threadexecutionwidth)

The runtime Metal compiler produced M4 Pro binary archives for all three kernels using safe math. The archive extractor from `applegpu` revision `28dd804` located the compute code, but that revision’s G13 disassembler encountered unrecognized data and operand decode errors on the M4 Pro archives. The barrier counts here come from the shader source. The exact M4 Pro instruction encodings and any compiler lowering shared by the SIMD and quad versions are unverified. [Disassembler and archive tooling](https://github.com/dougallj/applegpu/tree/28dd80468d4a6c94fa4dac34ed488196f5fedc5f)

## Measurements

Each value is the median of four process medians, in µs per batch. Each process uses 9 warmup rounds, 31 timed rounds and rotating kernel order within a batch. Each sample is one command buffer and one dispatch over reused shared buffers. GPU time comes from the command buffer’s GPU timestamps. Completion includes command creation, submission and a synchronous wait. Compilation, buffer setup, reference computation and validation are outside the timed rounds. [Benchmark worker](../benchmarks/metal/bench.mm) · [Measurements](../results/raw/metal-m4-pro/shuffle/measurements.json)

| Batch | Fused GPU | SIMD GPU | Quad GPU | Fused completion | SIMD completion | Quad completion |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 7.583 | 6.708 | 6.750 | 114.334 | 114.416 | 113.875 |
| 8 | 12.062 | 10.625 | 10.729 | 119.125 | 115.375 | 115.604 |
| 32 | 8.104 | 7.208 | 7.354 | 122.500 | 118.792 | 119.479 |
| 128 | 15.937 | 15.167 | 15.125 | 116.855 | 117.374 | 114.334 |
| 512 | 50.500 | 46.667 | 46.771 | 147.584 | 144.020 | 144.875 |
| 2,048 | 186.042 | 170.354 | 170.521 | 312.292 | 296.271 | 295.459 |

Both shuffle versions lowered GPU time at every batch size in all four processes. Their GPU medians differ by about 2% or less, with mixed rankings between processes. The SIMD version has a 7.6% GPU gain and a 2.4% completion gain at 512 rows. At 1 and 128 rows its completion median was slightly higher than the control. Absolute times vary between processes, especially for small batches. GPU clock and temperature were unrecorded.

Every output bin was checked with a separate float64 complex FFT of the real input. Untimed fixtures include a zero row, even and odd shifted impulses, DC, Nyquist and a signed sine/cosine mixture. Each output buffer was prefilled with NaNs before its validation dispatch. The benchmark verifies an exact zero row, real DC and Nyquist bins, and the relative error of every row. [Float64 reference](../benchmarks/metal/cpu.rs)

## Reproduce

The recorded run used macOS 26.6.2 (25G83), Apple Clang 21, the macOS 26.5 SDK and `MTLMathModeSafe`. Run these commands from the repository root with direct access to Metal.

```sh
python3 scripts/metal_study.py record --shuffle target/metal-shuffle-local
python3 scripts/metal_study.py verify target/metal-shuffle-local
```

The published recording can be verified on a machine without a GPU. The verifier checks the batch grid, fixture errors, sample hashes and medians.

```sh
python3 scripts/metal_study.py verify results/raw/metal-m4-pro/shuffle
```
