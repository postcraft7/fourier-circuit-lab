# Practical value and adoption decisions

> **Later experiments:** [Windows native benchmarks](WINDOWS_BENCHMARK.md), [Mac tiled 2D Newton](IMAGE_HYBRID.md) and [Windows tiled 2D Newton](IMAGE_HYBRID_WINDOWS.md) are now available. The review below is historical.



> **Historical review (PR #2):** statements below about missing measurements and planned work describe the original review. See the [current README](../README.md), [audio report](AUDIO_BACKENDS.md), [workload report](WORKLOAD_STUDY.md) and [2D hybrid and crossover study](IMAGE_HYBRID.md) for the subsequent experiments and figures.

English · [日本語](APPLICATION_DECISIONS.ja.md) · [Project](../README.md)

**Keep the current paper-derived implementations as experimental alternatives. The recorded workloads favor conventional transforms for production use.** The useful result today is a clearer account of which costs and numerical obstacles an improved implementation must overcome. No recorded experiment establishes a new-method speedup for audio or images.

**Follow-up experiments.** For this M4 Pro the production real FFT was fastest throughout the accuracy-qualified streaming matrix. Separate waveform-only, image and flag tasks selected different algorithms as the requested output, kernel or density changed. The bounded exact-circuit cost screen found no saving candidate. The two reports record the outcomes of P0 through P2, all samples and the remaining device and workload questions. [Audio and accuracy report](AUDIO_BACKENDS.md) · [Image, flags and recursion report](WORKLOAD_STUDY.md)

The original assessment and priorities below use the code and saved measurements inspected at commit `7852867836c7cc6e7c01312e939d4611dfc5bc32`. Timings below are existing Apple M4 Pro, single-thread measurements, not new runs or predictions for another machine. [Measurement conditions](AUDIO_STFT.md#accuracy-time-and-memory) · [Input-format conditions](USE_CASES.md)

## What an architect can decide now

| Workload | Recorded evidence | Current decision |
|---|---|---|
| Audio spectrum analysis, 90 frames | Conventional FFT **1.006708 ms**; Newton-8 hybrid **1.920833 ms**. Relative coefficient error **2.39e-15** against the conventional path. | Same analysis, about **1.91×** the time. Keep the conventional path; evaluate a production FFT backend before optimizing this hybrid. |
| Radio-style audio effect, 8 seconds | Conventional **15.260000 ms**; hybrid **22.333708 ms**. All **384,000 PCM16 samples** match. | No demonstrated quality benefit; hybrid takes **46.35%** longer. Use the clip to explain the effect and output equivalence. |
| Dense finite-field WHT, 512 × 256 values | Matched Rust: conventional **0.189417 ms**, path cancellation **0.294334 ms**; C++: **0.132500 ms**, **0.220792 ms**. | Path cancellation takes **1.55× / 1.67×** the time. Conventional WHT wins this workload. |
| Binary-feature analysis, 512 groups × 2,048 observations | Conventional WHT including aggregation: native byte masks **0.266500 ms**, eight byte-valued fields **1.015958 ms**. | Investigate the input representation. This approximately **3.81×** difference is not a speedup from the new transform. |
| Cross-cohort XOR counts | All 256 cells agree with direct counting; application timing is absent. | Correctness demonstration only. Remove avoidable padding and measure against direct and conventional methods. |
| Image processing | No recorded 2D application benchmark. | No adoption or speed claim yet. Select one image task and measure its complete pipeline. |

Sources: [STFT data](../results/raw/audio-stft.json), [audio-effect data](../results/raw/audio-effect.json), [matched WHT](CPP_BENCHMARK.md), [input-format CSV](../results/raw/use-cases.csv), [XOR explanation](TWO_APPLICATIONS.md). These are separate experiments; do not combine their timing columns into a synthetic benchmark.

## Keep three different claims separate

**The theorem concerns a circuit model.** Its field, root-of-unity, coefficient and gate assumptions matter. A count of exact linear gates does not include every cost of constructing a plan, representing constants, moving data or meeting a numerical error budget. The paper's complex-DFT coverage must also be distinguished from the fixed finite-field WHT implemented here. [Paper analysis](PAPER_ANALYSIS.md)

**The implementations test particular constructions.** The fixed WHT schedule goes from 24 axis calls to 8, but conventional WHT also uses 8. The audio hybrid substitutes 8-point Newton leaves and retains conventional Cooley–Tukey stages and a conventional inverse. Its two triangular Toeplitz products are evaluated directly. Neither experiment realizes the general asymptotic circuit bound. [WHT derivation](PHASE4_ROUTING.md) · [Newton implementation](../examples/audio_stft/newton.rs) · [Audio integration](../examples/audio_stft.rs)

**An application needs a measurable advantage under its own contract.** For an exact transform with the same input, output and accuracy requirement, a faster implementation primarily offers lower processing cost, more capacity or additional processing within a budget. Better audio or image quality requires a further system change, such as spending saved time on a more demanding algorithm. That benefit must be measured; it does not follow from changing the transform alone.

Consequently, the current negative results reject these candidates for these measured workloads. They neither refute the theorem nor establish that every future implementation will be slower.

## Translate the measurements into application budgets

For the eight-second effect, dividing processing time by audio duration gives an **offline real-time factor** of **0.0019075** for conventional FFT and **0.0027917135** for the hybrid. Equivalently, processing one second of this audio costs **1.9075 ms** and **2.7917135 ms**. The hybrid adds **7.073708 ms per eight-second clip**. These derived quantities describe throughput on the recorded run. [Underlying samples](../results/raw/audio-effect.json)

They do **not** establish live callback latency, absence of glitches or a maximum channel count. The code processes a resident clip; scheduling, audio-device buffering and concurrent load were not measured. Similarly, the 2,048-sample analysis window spans **42.667 ms** and its hop spans **10.667 ms**. These signal-processing intervals are distinct from CPU execution time and from total device-to-device latency. [Audio setup](AUDIO_STFT.md)

Memory needs the same distinction. The WHT headline of approximately 1 MiB to 1 KiB concerns scratch for two experimental schedules. Matched classical WHT also needs only 1 KiB of scratch. Input, output, scratch and plan total **1,049,600 bytes** for classical, **1,050,624 bytes** for Rust path cancellation and **1,049,856 bytes** for C++ path cancellation. The measured candidate does not improve on classical memory. [Matched accounting](CPP_BENCHMARK.md)

The effect reports **6,230,016 bytes** of processing buffers and **640 additional bytes** for the hybrid. The benchmark also retains a **3,072,000-byte** reference waveform for validation; the processing-buffer figure excludes it and is not whole-process peak memory. A streaming implementation needs a separate accounting based on bounded working buffers. [Buffer accounting and retained reference](../examples/audio_stft/effect_demo.rs)

Measure the fraction of application time spent in the transform before choosing an optimization target. If that fraction is `f` and the transform becomes `s` times faster, an illustrative estimate with all other work unchanged is `1/((1-f)+f/s)`. For example, a hypothetical 2× transform improvement when transforms occupy 20% of total time produces only about 1.11× overall speedup. Those fractions are explanatory assumptions, not measurements from this repository.

The [evidence script](../scripts/application_evidence.py) and [derived JSON](../results/derived/application-evidence.json) make the recorded numerical comparisons inspectable. They analyze saved results; running them is not a new performance measurement.

## Next work, in priority order

### 1. Establish the production comparison and numerical envelope

Add a backend comparison with the same mathematical outputs, precision, normalization and timing boundaries. On the recorded Mac, include Accelerate/vDSP; retain the transparent radix-2 implementation as a diagnostic baseline. For real audio, include real-to-complex and complex-to-real transforms rather than requiring every backend to compute a redundant full complex spectrum. Include format conversion and scaling needed by the application. Apple documents both [FFT facilities](https://developer.apple.com/documentation/accelerate/vdsp/fft) and [real-data packing and scaling](https://developer.apple.com/library/archive/documentation/Performance/Conceptual/vDSP_Programming_Guide/UsingFourierTransforms/UsingFourierTransforms.html).

Report plan construction separately from repeated execution. Test single and double precision, several transform sizes, and independent process repetitions after adequate warm-up. Preserve sample order and report uncertainty. The saved STFT samples decline during the run despite warm-ups; alternating methods helps, but does not identify the cause or eliminate the need for repeatability checks. [Timing samples](../results/raw/audio-stft.json)

Pair every performance result with accuracy checks on zero, impulse, DC, Nyquist, off-bin tones, noise, mixed amplitudes and multiple seeds. Check non-finite values explicitly, all required outputs, reconstruction and application-level error. The standalone Newton error already rises to **5.76% at 64 points**, and the separate 128-point diagnostic shows severe binary64 error amplification. Larger leaves need a numerical solution before a wider performance search. [Precision evidence](AUDIO_STFT.md) · [128-point diagnosis](TWO_APPLICATIONS.md)

**Completion:** each tested configuration has a reproducible correctness result, precision, plan cost, execution distribution and memory definition. Mark failed accuracy cases as unsupported instead of averaging them into a speed result.

### 2. Choose one audio task and measure the complete service

The radio effect is an accessible demonstration, but its purpose does not by itself require an FFT. A time-domain IIR or FIR meeting specified passband, stopband, phase and latency requirements is another architectural candidate. Do not compare different filters as if their outputs were identical.

A useful next workload is long FIR convolution or reverberation with fixed coefficients. Compare direct FIR, a production FFT with overlap-save/add, and the experimental transform under identical boundary handling. Alternatively, retain full-spectrum STFT if all its bins are genuinely needed.

Then add bounded streaming buffers, several channel counts, and measurements of p50/p95/p99, maximum processing time and deadline misses under a specified load. Separate offline scheduling tests from actual device-I/O tests. Allocation and blocking behavior belong in this evaluation: [PortAudio's callback contract](https://portaudio.com/docs/v19-doxydocs/portaudio_8h.html) requires consistent deadlines and excludes unpredictable operations such as allocation and file access in callbacks.

**Completion:** state whether the candidate meets the chosen quality and latency budget, and what it improves over the strongest qualifying baseline. Do not convert batch averages into promised live capacity.

### 3. Test one image pipeline, including data movement

Use large, nonseparable 2D convolution with a specified kernel and boundary rule, or phase correlation with a known image shift. For convolution, compare a spatial baseline and a production FFT pipeline. Include padding, row/column access or transposition, pointwise operations, inverse transform and cropping; show whether the kernel spectrum is reused.

Measure several image and kernel sizes, complete-pipeline time, peak memory and numerical or task-level error. A small separable blur needs its own separable spatial baseline and should not be used to imply FFT is always the appropriate architecture.

**Completion:** produce an observed size-dependent decision table and output comparison. Until then, mark image benefits as unmeasured.

### 4. Turn the flag examples into realistic contracts

Allow the XOR application to process its active rows without 512-row padding. Compare raw-pair counting, sparse histogram methods, conventional WHT and the experimental path. State the supported count range: the current guard requires total cross-pairs below **998,244,353**; equal-size cohorts are therefore limited to **31,595 observations each**. Larger inputs need a different exact arithmetic strategy. [Implementation](../examples/flag_xor.rs)

For feature analysis, distinguish native masks, eight incoming fields and a measured pack-then-transform pipeline. Do not add medians from separately timed stages. Also compare only the coefficients the consumer needs: all 256 Walsh coefficients are not automatically necessary, and they are not causal effects. [Input-format analysis and selected-output alternatives](USE_CASES.md)

**Completion:** report the same requested outputs from the same starting representation, including ingestion costs and realistic distributions. Attribute improvements to representation, aggregation or transform separately.

## Adoption and stopping conditions

Choose thresholds before collecting the next results. As a **proposed example**, an application could require at least 10% lower end-to-end median time, no p99 regression, its existing quality target and its memory ceiling. Different applications may instead prioritize energy or capacity; those metrics need actual measurements.

Stop widening a candidate's size range when it fails numerical requirements. Stop adding demonstration workloads when it remains dominated and no measured bottleneck suggests a remedy. Preserve the useful negative result and identify the specific condition that would justify reopening it.

Implementing the theorem's broader construction is a separate research task. It should have explicit milestones for coefficient generation, auxiliary transforms, stability and actual cost, rather than treating additional application demos as evidence that the theoretical speedup has been realized.
