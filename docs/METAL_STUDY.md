# Batched real FFTs and exact Walsh transforms on the M4 Pro GPU

English · [日本語](METAL_STUDY.ja.md)

![GPU batch completion and stage-fusion comparison](figures/range-metal.svg)

A single 2,048-point float32 real forward FFT returned in about 1.1 µs on the M4 Pro CPU in both sessions. At a batch of 512, Metal was 1.42× faster than the in-house CPU plan in the first session and 1.59× faster in the repeat, including synchronous completion. Metal led both CPU implementations in every process at 512 and 2,048 transforms. The same PR contains a separate native Windows CPU study. [Initial samples](../results/raw/metal-m4-pro/initial) · [Repeat samples](../results/raw/metal-m4-pro/repeat) · [Ryzen 7 5825U measurements](TRANSFORM_RANGE.md#windows-measurements)

## Real forward FFT

Each cell gives **initial / repeat**, in µs for the entire batch. Methods read immutable float32 input in the same shared buffer and produce all 1,025 natural-order complex bins per row. The CPU uses the PR #14 Newton8 plan. vDSP includes packing and scaling. GPU time uses Metal's command buffer timestamps. Synchronous wall time starts before creating the command buffer and ends after the host confirms completion. Plans, pipelines and buffers are reused, with no explicit host copy. [Measurement code](../benchmarks/metal/bench.mm) · [Apple GPU timestamps](https://developer.apple.com/documentation/metal/mtlcommandbuffer/gpustarttime)

| FFTs per batch | In-house CPU | vDSP | Metal GPU | Metal wall |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 1.078 / 1.099 | 1.158 / 1.152 | 30.375 / 30.292 | 160.834 / 162.750 |
| 8 | 8.335 / 8.677 | 9.562 / 9.652 | 29.500 / 19.146 | 151.771 / 142.708 |
| 32 | 34.448 / 35.417 | 39.146 / 38.870 | 31.333 / 11.688 | 153.688 / 135.062 |
| 128 | 142.062 / 164.250 | 154.583 / 157.437 | 70.125 / 69.938 | 201.709 / 191.312 |
| 512 | 575.042 / 637.042 | 627.500 / 631.354 | 233.562 / 232.771 | 405.709 / 399.938 |
| 2,048 | 2,547.604 / 2,815.958 | 2,640.771 / 2,661.729 | 848.104 / 848.688 | 1,314.271 / 1,310.542 |

Every output bin was checked against an independent float64 complex FFT. Across both sessions the largest per-row Metal relative L2 error was below 1.34×10⁻⁷, and the DC and Nyquist imaginary parts were zero. This GPU kernel computes float32 forward transforms. Metal's scalar types exclude native `double`. [Metal kernels](../benchmarks/metal/kernels.metal) · [Metal Shading Language §2.1](https://developer.apple.com/metal/Metal-Shading-Language-Specification.pdf)

## Fusing intermediate stages

The GPU control uses the same packed 1,024-point complex FFT, twiddles, ten butterfly stages and conversion to a one-sided spectrum. It issues 12 dispatches in a single command buffer and synchronizes a device-memory intermediate between stages. The fused kernel completes a row with 256 threads and 8 KiB of threadgroup memory in one dispatch. Their outputs were bitwise identical for every batch. [Split-stage control](../benchmarks/metal/split.metal)

At 512 transforms, **12 dispatches → one dispatch** measured as follows. These trials alternated two GPU kernels. The table above alternated CPU and GPU work. The controlled difference includes dispatch and synchronization overhead as well as placement of the intermediate array.

| 512 FFTs | Initial (µs) | Repeat (µs) |
| --- | ---: | ---: |
| GPU execution | 263.771 → 51.062 | 257.271 → 51.042 |
| Synchronous wall time | 399.104 → 187.896 | 393.250 → 182.709 |

## Exact Walsh–Hadamard transform

Each row is a 256-point WHT modulo 998,244,353. A 32-lane SIMD group computes five axes by shuffling between lanes and three axes on eight values per lane. The CPU schedule was tuned on separate input. Both implementations checked canonical input residues and all outputs matched the conventional field transform exactly. The CPU led at 512 rows. At 2,048 rows the GPU won including completion in every process of both sessions.

| Rows | In-house CPU | Metal GPU | Metal wall |
| ---: | ---: | ---: | ---: |
| 1 | 0.201 / 0.190 | 11.500 / 7.521 | 135.020 / 123.562 |
| 8 | 1.325 / 1.267 | 11.729 / 11.562 | 135.896 / 130.792 |
| 32 | 4.922 / 4.958 | 11.625 / 11.646 | 133.333 / 136.062 |
| 128 | 20.104 / 20.417 | 8.042 / 12.396 | 130.000 / 131.208 |
| 512 | 78.584 / 78.062 | 23.729 / 23.750 | 155.562 / 158.208 |
| 2,048 | 300.292 / 318.291 | 65.562 / 65.542 | 219.979 / 200.520 |

## Reproduce

The initial session used CPU revision `4d66afe`. After incorporating Windows results at `6163f83`, the benchmark was rerun from the published harness at `fde40ea`. The CPU kernels and vDSP adapter used here are identical between the two recordings. The eight initial raw files and their summary are archived byte-for-byte. The repeat manifest includes the measured source and binary hashes, compiler, SDK and OS build. [Initial manifest](../results/raw/metal-m4-pro/initial/measurements.json) · [Repeat manifest](../results/raw/metal-m4-pro/repeat/measurements.json)

M4 Pro, macOS 26.6.2, Rust 1.100.0, Apple Clang 21, single-threaded CPU, release Rust, `-O3` Objective-C++ and `MTLMathModeSafe`. Each comparison used four fresh processes with rotated workload and method order. Each process warmed up for nine rounds, then timed 31. Reported values are medians of the four process medians. Short CPU calls were averaged over one to 64 repetitions. Each GPU sample submitted and waited once. Clock speeds and thermals were unrecorded.

On an Apple Silicon Mac with Rust, Python 3 and Xcode or Command Line Tools including a macOS 15 or later Metal SDK, use a new directory for each recording.

```sh
python3 scripts/metal_study.py record target/metal-local
python3 scripts/metal_study.py verify target/metal-local
```

On any OS, verify the SHA-256 of all 16 published raw files, sample counts, recorded accuracy checks and medians using Python alone.

```sh
python3 scripts/metal_study.py verify
```
