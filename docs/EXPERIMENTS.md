# Experiment index

English · [日本語](EXPERIMENTS.ja.md) · [Overview](../README.md)

Keep implementation generations and timing contracts separate. Do not combine numbers from different sessions as a matched benchmark.

| Stage | Evidence |
|---|---|
| Upstream algebra, decomposition and layout (#18, three hosts) | [Comparison and all values](UPSTREAM_OVERVIEW.md) · [EPYC original](UPSTREAM_OPTIMIZATION.md) · [M4 details (Japanese)](UPSTREAM_M4.ja.md) · [Ryzen columns](UPSTREAM_RYZEN.md) |
| Native Ryzen AVX2/FMA (#16) | [Real FFT/IFFT, FFTW MEASURE, instruction sites, extended suite](GENERAL_FFT.md#ryzen-windows) |
| General-purpose FFT and inverse (#15) | [Standalone real and complex transforms, batches, N-D and prepared convolution on M4 Pro](GENERAL_FFT.md) |
| Apple Metal FFT and WHT batches | [Synchronous CPU/GPU timings, fused-stage control and two recordings](METAL_STUDY.md) |
| Transform range and Walsh schedules | [M4 Pro and hardware counters](TRANSFORM_RANGE.md) · [Windows Ryzen 7 5825U](TRANSFORM_RANGE.md#windows-measurements) |
| Dataflow optimization (#11) | [Derivation, measurements and accuracy on M4 Pro](FFT_DATAFLOW.md) · [Windows comparison against #11](TRANSFORM_RANGE.md#windows-measurements) |
| Phase 5 (#10) | [Fixed kernels, SIMD, layouts and fusion](PHASE5.md) — M4 Pro |
| Earlier two-platform tiled study (#5, #8) | [Mac](IMAGE_HYBRID.md) · [Windows](IMAGE_HYBRID_WINDOWS.md) · [Matched tile figure](figures/platform-tiled-image.svg) · [Padding](figures/platform-tiled-padding.svg) |
| Earlier audio, images, flags, WHT (#3, #6) | [Audio](AUDIO_BACKENDS.md) · [Windows](WINDOWS_BENCHMARK.md) · [Workloads](WORKLOAD_STUDY.md) · [Matched WHT](CPP_BENCHMARK.md) |
| Fixed circuits | [Contraction (Japanese)](PHASE4_ROUTING.md) · [Recursion gate (Japanese)](LEVEL4_GATE.md) · [Exact cyclic DFT](CYCLIC_EXACT.md) · [Paper analysis (Japanese)](PAPER_ANALYSIS.md) · [Architecture (Japanese)](ARCHITECTURE.md) · [Gates to Rust](FROM_GATES_TO_RUST.en.md) |
| Early demos | [STFT](AUDIO_STFT.md) · [Audio effect](AUDIO_EFFECT.md) · [Flags and precision](TWO_APPLICATIONS.md) · [Input representation (Japanese)](USE_CASES.md) |
| Original review | [Adoption review (historical)](APPLICATION_DECISIONS.md) · [Original benchmark (Japanese)](BENCHMARK_REPORT.md) |

## Latest CPU figures (#15 and #16)

![CPU overview](figures/general-overview.svg)

![Power-of-two grid](figures/general-powers.svg)

![Irregular-length grid](figures/general-irregular.svg)

![Ryzen AVX2](figures/general-avx2.svg)

## Earlier figures (#14)

![Representative CPU results](figures/range-overview.svg)

![Complete power-of-two grid](figures/range-matrix.svg)

![Metal](figures/range-metal.svg)

## Historical figures

<details>
<summary>Earlier macOS / Windows comparisons (not the latest optimized implementation)</summary>

![Audio](figures/platform-audio.svg)

![Whole-image convolution](figures/platform-image.svg)

![Flags](figures/platform-flags.svg)

![WHT](figures/platform-wht.svg)

![Fixed-circuit reduction](figures/phase4.svg)

</details>

[Reproduce](../REPRODUCE.md) · [Raw data](../results/raw/) · [Derived metrics](../results/derived/) · [Roadmap](ROADMAP.md)
