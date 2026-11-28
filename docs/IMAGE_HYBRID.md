# When does the 2D Newton hybrid pay off?

English · [日本語](IMAGE_HYBRID.ja.md) · [Project](../README.md#images)

[Matched cross-platform tile comparison](figures/platform-tiled-image.svg) · [Cross-platform padding and storage comparison](figures/platform-tiled-padding.svg)

This page reports the M4 Pro run. See the [Ryzen 7 5825U run](IMAGE_HYBRID_WINDOWS.md) for the same tiled geometries with FFTW and OpenCV controls.

For a 1,024 × 1,024 image and a reused 63 × 63 nonseparable filter on an M4 Pro, the hybrid took **27.92 ms/image** with 256 × 256 FFT tiles. The faster spatial method took **194.79 ms**. Using the same tiles, ordinary Rust radix-2 took **19.60 ms** and Apple’s packed-real vDSP took **7.88 ms**. Wide filters make FFT convolution useful here. Replacing the eight-point radix-2 calculation with Newton increased time in all 64 matched image/kernel/tile comparisons, both for a first image and with a prepared kernel. [Raw observations](../results/raw/image-hybrid.jsonl) · [Medians, quartiles and storage](../results/derived/image-hybrid.json)

## Where the choice changes

Warm median milliseconds per whole image. For **each** of the thirteen tested filter widths at 1,024², each of the three FFTs could use side 128, 256, 512 or the full padded side 2,048. The table gives the fastest tested layout **for each method**. Parentheses identify the spatial implementation or FFT side. The chart holds all FFTs at side 256 so a change of tile cannot stand in for a change of algorithm.

| Filter side | Faster spatial | Rust radix-2 | Rust Newton-8 | vDSP real |
|---:|---:|---:|---:|---:|
| 7 | 2.09 (vImage) | 10.30 (128) | 15.16 (128) | 2.96 (128) |
| 9 | 3.54 (vImage) | 10.28 (128) | 15.04 (128) | 2.96 (128) |
| 11 | 5.12 (vImage) | 10.35 (128) | 15.15 (128) | 3.00 (128) |
| 13 | 7.18 (vImage) | 10.05 (128) | 15.14 (128) | 3.00 (128) |
| 15 | 9.70 (vImage) | 10.09 (128) | 15.06 (128) | 3.03 (128) |
| 19 | 15.82 (vImage) | 12.41 (128) | 18.45 (128) | 3.48 (128) |
| 21 | 19.83 (vImage) | 12.48 (128) | 18.58 (128) | 3.64 (128) |
| 23 | 23.75 (vImage) | 12.34 (128) | 18.46 (128) | 3.67 (128) |
| 63 | 194.79 (loop) | 19.60 (256) | 27.92 (256) | 7.88 (256) |

Among the measured widths, the best packed-real vDSP first overtook the faster spatial implementation between **7 and 9**. The best hybrid crossed that same spatial baseline between **19 and 21**. Holding the FFT side at 256 put the hybrid crossing between **19 and 21**. At width 21 in that fixed layout the two medians differ by only 0.04 ms and their interquartile ranges overlap. At width 23 they are 19.49 vs 23.75 ms with separated interquartile ranges. At fixed image size, a dense direct filter visits roughly `K²` weights per pixel. An FFT tile pays for a forward transform, spectral product and inverse, returning up to `(L−K+1)²` valid pixels. The table brackets observed changes for this kernel family and hardware. Separable filters, a different border rule or a GPU would need their own comparison.

![Measured kernel-width sweep at a fixed 256-pixel FFT side](figures/image-hybrid-crossover.svg)

### One pixel can change the padding

For a 63² filter, a side of 962 requires a full FFT side of 1,024. At 963 the minimum linear-convolution extent is 1,025, and the full FFT side doubles to 2,048. A 256² tile still produces up to 194² output pixels, requiring 25 tiles at both sizes. Actual cumulative times start before planning and include the requested number of images with one fixed kernel.

| Image | Newton FFT side | First image, ms | First two combined, ms | Warm ms/image | Numerical data, MiB |
|---:|---:|---:|---:|---:|---:|
| 962² | 1024 | 22.93 | 36.78 | 13.75 | 15.103 |
| 962² | 256 | 20.20 | 39.67 | 19.74 | 7.583 |
| 963² | 2048 | 98.50 | 158.43 | 60.07 | 39.145 |
| 963² | 256 | 20.20 | 39.59 | 19.37 | 7.598 |

At 962², one image favored tiling (20.20 vs 22.93 ms). Two images sharing the kernel reversed the choice (39.67 vs 36.78 ms total). At that size, 13.75 ms per warm image favors the full hybrid over tiling at 19.74 ms. At 963², the tiled hybrid took **19.37 ms and 7.598 MiB**. This improved on the earlier whole-plane, full-complex vDSP implementation at **26.87 ms and 71.090 MiB** on both measures. Giving packed-real vDSP the identical tile reduced that to **5.59 ms and 7.590 MiB**. The reversal against the whole-plane baseline comes from padding, tiling and representation. The matched Rust control isolates the additional cost of the leaf.

### Memory, reuse and a target for future kernels

For a side-`N` image and side-`K` filter the caller holds `I = 8N² + 4K²` bytes for input, output and coefficients. With FFT side `L`, two native packed-real planes add `8L²`. Rust radix-2 adds `8L² + 28L` for its two half-spectra, line and roots. Newton adds exactly **320 B** to that total at every size (192 B of reusable coefficients and up to 128 B of numerical temporaries). The earlier full-complex vDSP planes add `16L²`. These counts describe numerical storage. Allocator and SDK-private costs enter the separately recorded process high-water RSS.

At 1,024²/63², a known-payload budget of **8.05 MiB** admits vImage at 238.79 ms. At **8.2 MiB** packed-real vDSP with side 128 is fastest at 8.53 ms. At **16 MiB** the best is side 256 at 7.88 ms. Each threshold includes the caller buffers. For side 256 the hybrid, matched radix-2 and packed-real vDSP peaked at 14.281, 14.281 and 14.359 MiB process RSS respectively. A deployment with an RSS cap must budget those costs too.

For `J` images sharing coefficients, estimate total time as `first + (J−1) × warm`. The first time already includes setup. The decision tool shows that estimate alongside **directly measured totals for 1, 2, 4 and 7 images** for the new backends. If both first and warm cost are higher at the same geometry, amortizing setup cannot produce a win in this model. Five independent process-median pairs per geometry put the hybrid behind radix-2 in 320 of 320 comparisons. Its warm-time ratio across geometries ranged from 1.32× to 1.51×.

What would a better leaf have to achieve? At 1,024²/63² with side 256, the separate phase profile assigns 17.09 ms of hybrid warm time to **all** forward work and 10.84 ms to packing, multiplication, inverse and crop. If the entire forward stage became `s` times faster and everything else kept its cost, matching ordinary radix-2 would require **1.95×** forward speed. The remaining 10.84 ms alone exceed the 7.88 ms fastest conventional target. That target would require reducing other stages or traffic as well. A memory win over matched Rust likewise requires eliminating shared storage worth more than the added 320 B. These are design requirements inferred from this run.

## What ran and what passed

The input is one resident binary32 grayscale plane and a deterministic asymmetric, nonseparable kernel. All six implementations compute true linear convolution with zero exterior and return the same centered, input-sized crop. The hybrid evaluates the paper’s geometric Newton factorization in eight-point leaves on **both forward axes**, including the prepared kernel. Two real rows share one complex transform. The remaining forward stages and both inverse axes use ordinary radix-2. Two direct triangular products visit 36 terms each per leaf, plus three sets of eight diagonal products. The corresponding three radix-2 stages have 12 butterflies. This fixed substitution retains the two-dimensional `O(L² log L)` FFT order. The paper’s exact-gate bound would require a saving recursive construction and a numerical realization at the required precision. [Rust transform and packing](../examples/image_hybrid/rust_fft.rs) · [Newton leaf](../examples/audio_stft/newton.rs) · [Native real packing](../examples/image_hybrid/apple.rs) · [Theory and recursion](CYCLIC_EXACT.md)

The integer spatial oracle accumulates pixel/filter products in units of 1/65,536. All pixels in 65 accuracy geometries passed. Tests cover zeros, corner and seam impulses, checkerboard/DC/Nyquist, partial tiles, reused plans with changed inputs and a 16² independent complex DFT. Maximum hybrid errors across the measured checks were **2.56e-6 relative L2** and **2.64e-6 absolute**. The acceptance limits were `3e−5` relative L2 and `3e−5 × max(1, reference peak)` absolute, with finite outputs and exact zeros for a blank input. The example below uses actual binary32 output bits and separately magnifies the signed difference from the exact spatial result. [Oracle and application entry point](../examples/image_hybrid.rs)

![Input, computed hybrid image and amplified signed error across four tiles](figures/image-hybrid-output.svg)

## Reproduce the decision

On one M4 Pro, macOS 26.6.2, SDK 26.5, Rust 1.100.0 release and Apple Clang 21 at `-O3`, one thread ran 249 configurations in 1,245 shuffled worker processes. We timed five warm images per process (6,225 in all), with a 60 s limit and 900 MiB sampled-RSS stop per worker. Maximum timing-process high-water RSS was 78.000 MiB. Timed work includes all padding, data movement, FFTs, products, inverse and crop. Input generation, file decoding, display and caller-buffer allocation are outside it. The warm test repeats a resident input. The manifest records the measured source commit `95867b2`, hashes, flags and every timing. Fresh native runs write to `target/image-study/`. [Benchmark runner](../scripts/image_hybrid_study.py) · [Apple’s real FFT packing and scaling](https://developer.apple.com/library/archive/documentation/Performance/Conceptual/vDSP_Programming_Guide/UsingFourierTransforms/UsingFourierTransforms.html)

```sh
python3 scripts/image_hybrid_study.py --check
python3 scripts/image_choice.py --side 1024 --kernel 63 --images 4 --memory-mib 16
cargo test --locked --offline --release --example image_hybrid
# Fresh native timings on Apple Silicon macOS
python3 scripts/image_hybrid_study.py --run
```

The same questions of setup and reusable work apply elsewhere. In the separate 513-tap audio FIR measurements, the median-cost model (5.500 vs 88.084 µs setup, 6.417 vs 0.917 µs/hop) favors ordinary FFT overlap-save from **16 hops** under constant per-hop costs. In the 37-coefficient flag workload, direct accumulation won at 32 observations and classical WHT won at 2,048. Both examples depend on the product’s requested output. These reversals arise in conventional algorithms. [Audio FIR](AUDIO_BACKENDS.md) · [Flag measurements and prior image benchmarks](WORKLOAD_STUDY.md)
