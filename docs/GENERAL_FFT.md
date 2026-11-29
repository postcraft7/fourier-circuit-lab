# General-purpose FFT and inverse FFT

[日本語](GENERAL_FFT.ja.md) · [Overview](../README.md) · [Native Windows results](#ryzen-windows)

On an Apple M4 Pro we timed standalone forward transforms and inverses of independently supplied spectra. The baseline is `ae79a90`, the merged Windows and Metal study. The measured revision is `4f24d9b`. The matched standalone real sweep covers 37 lengths, two precisions and two directions, giving 148 comparisons. The new median was lower than the baseline in **125/148** cases and lower than the fastest available external control in **93/148**. [All 148 comparisons](../results/general-fft-comparison.csv)

![Native Mac #15 and Windows #16 FFT highlights](figures/general-overview.svg)

The two CPU studies below use different candidate revisions and external controls. Mac has not been rerun after #16; the Windows #16 control includes FFTW MEASURE.

## Standalone real transforms

![Full 2-power performance matrix](figures/general-powers.svg)

![Full irregular-length performance matrix](figures/general-irregular.svg)

Times are µs per transform. Both baseline and current library columns use the Newton8 selection. The archive also records the optimized classical selection. A dash indicates a length outside the tested radix-2 vDSP adapter.

| N | Bits | Direction | Baseline | Current | RealFFT | vDSP | Baseline / current |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 17 | 32 | inverse | 0.093 | 0.010 | 0.022 | — | 8.92× |
| 64 | 32 | inverse | 0.057 | 0.027 | 0.035 | 0.043 | 2.15× |
| 256 | 32 | forward | 0.179 | 0.106 | 0.173 | 0.114 | 1.68× |
| 256 | 64 | inverse | 0.235 | 0.189 | 0.269 | 0.249 | 1.25× |
| 2,048 | 64 | forward | 1.877 | 1.886 | 2.607 | 2.345 | 1.00× |
| 2,048 | 64 | inverse | 2.016 | 2.061 | 2.688 | 2.360 | 0.98× |
| 960 | 32 | inverse | 1.945 | 1.405 | 1.051 | — | 1.38× |
| 4,410 | 64 | inverse | 30.015 | 12.198 | 12.089 | — | 2.46× |
| 48,000 | 64 | inverse | 181.159 | 142.103 | 221.690 | — | 1.27× |
| 65,536 | 64 | inverse | 136.992 | 133.854 | 148.840 | 195.206 | 1.02× |
| 1,048,576 | 32 | forward | 1,391.937 | 1,418.177 | 1,632.489 | 888.740 | 0.98× |
| 1,048,576 | 64 | inverse | 3,557.406 | 3,488.500 | 3,096.927 | 4,328.698 | 1.02× |

The counts below use process medians. The external comparison uses the fastest available RealFFT or vDSP median at each length. For f64 power-of-two forwards, 17 of 18 lengths led both external libraries in every one of the four process comparisons. [Power-of-two samples](../results/raw/general-fft-powers.jsonl) · [Composite and prime samples](../results/raw/general-fft-irregular.jsonl)

| Lengths | Bits | Direction | Faster than baseline | Faster than external controls |
| --- | ---: | ---: | ---: | ---: |
| Powers of two | 32 | forward | 12/18 | 9/18 |
| Powers of two | 32 | inverse | 13/18 | 8/18 |
| Powers of two | 64 | forward | 12/18 | 17/18 |
| Powers of two | 64 | inverse | 14/18 | 14/18 |
| Composites / primes | 32 | forward | 19/19 | 12/19 |
| Composites / primes | 32 | inverse | 19/19 | 11/19 |
| Composites / primes | 64 | forward | 17/19 | 11/19 |
| Composites / primes | 64 | inverse | 19/19 | 11/19 |

At 1,048,576 points the f32 forward took 1,418.177 µs against vDSP at 888.740 µs. The f64 inverse took 3,488.500 µs against RealFFT at 3,096.927 µs. The largest relative slowdown against the baseline in the matched grid was 3.8% at 131,072 points, f32, forward.

## Complex, batched and multidimensional transforms

Times are µs per call for the complete batch. Selected rows use natural order. The archive also includes transposed spectra. The 1D RustFFT control uses its immutable-input operation directly. All inverse controls include normalization. The multidimensional Rust reference composes 1D RealFFT and RustFFT plans axis by axis. On the supported 2D shapes we also call native Accelerate 2D functions directly and convert the packed DC and Nyquist columns. [Comparators](../benchmarks/fft-libraries/examples/general_fft.rs) · [Apple's packing and scaling conventions](https://developer.apple.com/library/archive/documentation/Performance/Conceptual/vDSP_Programming_Guide/UsingFourierTransforms/UsingFourierTransforms.html)

| Input | Shape | Batch | Bits | Direction | Library | RealFFT / RustFFT | vDSP |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Complex | 17 | 1 | 32 | forward | 0.017 | 0.013 | — |
| Complex | 128 | 1 | 64 | inverse | 0.142 | 0.188 | 0.196 |
| Complex | 2,048 | 1 | 64 | forward | 3.650 | 4.211 | 4.474 |
| Complex | 1,048,576 | 1 | 32 | inverse | 2,830.812 | 3,447.063 | 2,192.875 |
| Real | 16 | 32 | 32 | inverse | 0.107 | 0.403 | 0.638 |
| Real | 257 | 7 | 64 | forward | 8.361 | 18.527 | — |
| Real | 64 × 96 | 3 | 64 | inverse | 37.088 | 43.984 | — |
| Real | 64 × 128 | 3 | 32 | inverse | 23.795 | 34.142 | 19.705 |
| Real | 1,024 × 1,024 | 1 | 32 | forward | 1,420.062 | 1,825.021 | 4,676.916 |
| Real | 1,024 × 1,024 | 1 | 32 | inverse | 1,502.916 | 1,944.417 | 4,706.625 |
| Complex | 1,024 × 1,024 | 1 | 32 | inverse | 2,697.021 | 7,963.646 | 3,080.604 |
| Real | 16 × 24 × 32 | 2 | 32 | forward | 44.712 | 34.833 | — |
| Real | 16 × 24 × 32 | 2 | 64 | inverse | 48.882 | 52.240 | — |

The natural 1,024² f32 real forward took 1.420 ms, against 1.825 ms for the separable control and 4.677 ms for the native vDSP adapter. For two real f32 volumes of 16 × 24 × 32 the forward took 44.712 µs versus 34.833 µs. The complex 1,024² f32 inverse took 2.697 ms from natural spectra and 2.533 ms from transposed spectra. [Raw samples for all 440 conditions](../results/raw/general-fft-volumes.jsonl)

## Computation and memory traffic

- At real lengths 32, 64 and 128 the supported vector widths split the time indices into four residue classes and operate on quartets from the half spectrum. The inverse consumes these frequencies in its first butterflies and scales as it writes the time samples. Short batches can vectorize across independent rows. At odd real lengths 3 through 17 and complex lengths 11, 13 and 17 the kernel pairs opposite time samples once and vectorizes dot products across positive frequencies or output times. [Real plan](../src/kernels/real.rs) · [Four-way kernels](../src/kernels/folded.rs) · [Short odd kernels](../src/kernels/short_odd.rs)
- The power-of-two complex inverse swaps real and imaginary components on load and on final store, folding in normalization on that store. At length 128 the code fixes the eight length-16 subtransforms and the final radix-8 merge. Larger SIMD transforms finish 128-point tiles locally. When two successive radix-8 levels allow it, they finish together inside each 8,192-complex-value block. [Stage implementation](../src/kernels/engine.rs)
- Good–Thomas permutations eliminate inter-factor twiddle multiplications for selected products of 3 or 5 and a small power of two. The other lengths use mixed radices 2, 3, 5 and 7, Rader for selected primes, or Bluestein convolution. Internal padding preserves the caller's frequency grid. [Arbitrary-length planner](../src/kernels/length.rs) · [Coprime axes](../src/kernels/columns.rs)
- Multidimensional plans select contiguous rows, SIMD columns or transposed panels. Some axis kernels write transposed output directly. The natural real inverse can gather the first set of columns directly from immutable input. Plans own and reuse their scratch. [Multidimensional implementation](../src/kernels/nd.rs)

For the four-way real kernel, write `N = 4M` and let `Y_r` be the M-point DFT of `x[4j+r]`. With `W_N = exp(−2πi/N)`, the output is `X[k] = Σᵣ W_N^(rk) Y_r[k mod M]`. Each of the four real subsequences has Hermitian symmetry. This gives four related output frequencies per shared set of subtransform bins. Inverting that four-term DFT recovers the four subsequences directly from the independent half spectrum. For the general complex inverse, the map `S(z) = i·conj(z)` swaps the two components, and `IFFT(x) = S(FFT(S(x))) / N`. Both identities preserve the original DFT and its normalization. Their benefit depends on the target's cost of gathers, permutations and stores. The 128-point merge has its own plan entry so changes to its code generation stay outside the large-transform inner loop. The power-of-two transform still takes O(N log N) operations. Both algorithm settings share some short codelets.

## Calling the plans

Use `RealPlan` for real rows, and `ComplexPlan` for arbitrary-length complex rows. `ComplexPlan::transform` works in place. Its `forward` and `inverse` preserve the input. `RealNdPlan::new` and `ComplexNdPlan::new` take a row-major shape and accept batches of whole volumes. Forward output is unscaled. Inverse output is normalized by the product of the axis lengths. A real spectrum stores `floor(N/2)+1` bins on its last axis. [Public API](../src/kernels/mod.rs) · [FFTW real-data array format](https://fftw.org/fftw3_doc/Real_002ddata-DFT-Array-Format.html)

Use `SpectrumOrder::Transposed` for a contiguous outer frequency axis. In this example each time volume is `[4,3,25]`, the natural spectrum is `[4,3,13]`, and the stored spectrum is `[3,13,4]`. The inverse accepts that layout directly.

```rust
use fft_research::kernels::{Algorithm, Complex, Cpu, RealNdPlan, SpectrumOrder};

fn main() -> Result<(), &'static str> {
    let mut fft = RealNdPlan::<f32>::with_order(
        &[4, 3, 25], SpectrumOrder::Transposed, Algorithm::Newton8, Cpu::Auto,
    )?;
    let batch = 2;
    let time = vec![1.0; batch * fft.samples_per_volume()];
    let mut bins = vec![Complex::default(); batch * fft.bins_per_volume()];
    let mut recovered = vec![0.0; time.len()];
    fft.forward(&time, &mut bins);
    fft.inverse(&bins, &mut recovered);
    assert!(recovered.iter().zip(time).all(|(a, b)| (a - b).abs() < 1e-5));
    Ok(())
}
```

`ConvolutionPlan::linear` returns the full linear result including both tails. `circular` uses the kernel length, and `from_response` accepts a fixed frequency response. The packed even-length path multiplies the spectra as it unpacks the inverse. `StftPlan` accepts analysis and synthesis windows and a hop size, and exposes independent `analyze` and `synthesize` calls. Overlapping window products that sum to one yield unity-gain reconstruction delayed by `N-hop` samples. At 65,536 points the f64 circular filter took 256.302 µs with prepared multiplication and 259.990 µs with a separate product pass. [Optional signal-processing API](../src/kernels/signal.rs)

## Measurement and reproduction

Apple M4 Pro, macOS 26.6.2, Rust 1.100.0, one thread, reused plans and buffers. The matched 1D sweep alternates the build order across four fresh processes per build. Each of the eight batches per condition transforms at least 1,048,576 points. The complex, volume and convolution suite uses four processes, seven batches and at least 131,072 points per batch. Each reported value is the median of the four process medians after dividing by repeats. Timings cover preservation of caller input, inverse scaling and vDSP layout conversion. Planning takes place before timing. The Rust global allocator recorded zero calls in the timed complex, volume and convolution loops, including the controls. [RealFFT 3.5.0](https://docs.rs/realfft/3.5.0/realfft/) · [RustFFT 6.4.1 immutable-input API](https://docs.rs/rustfft/6.4.1/rustfft/trait.Fft.html)

The maximum relative L2 error in the standalone Newton8 real sweep was 2.6e-07 for f32 and 2.15e-15 for f64. In the extended suite the maximum relative differences between the library and its control were 2.85e-07 and 9.46e-16. Direct DFT tests also check independent inverse spectra, separated channel amplitudes, Hermitian endpoints, overlap-add reconstruction and the full linear convolution tails. [Direct DFT and application tests](../tests/general_fft.rs) · [Independent 1D inverses](../tests/real_lengths.rs)

On arm64 macOS, all 51 tests passed in each of debug and release, as did the rustdoc example. Under x86-64 Rosetta, 18 release tests passed with scalar dispatch and again with AVX2/FMA enabled. The example reported four f64 lanes when run with `ROSETTA_ADVERTISE_AVX=1`. The core, its targets and the comparator examples also passed cross-target compilation checks for x86-64 Windows GNU.

For exact historical Mac reproduction, use a checkout of the PR #15 results (`dfa84fc`) or the measured source plus its matching harness. Run from the repository root, using new filenames for recordings. On Windows use `py -3` in place of `python3`. The external comparator crates need to be available to Cargo on the first build. The native Ryzen comparison below uses the merge of this study as its baseline. [Previous Windows measurements](TRANSFORM_RANGE.md#windows-measurements)

```sh
cargo test --locked --offline --release --all-targets
python3 scripts/fft_range.py --build-baseline ae79a90 --min-log2 3 --max-log2 20 --trials 4 --rounds 8 --points 1048576 --out target/power-run.jsonl
python3 scripts/fft_range.py --build-baseline ae79a90 --sizes 7,15,17,31,48,63,80,96,127,255,257,480,960,1000,1009,1536,4410,48000,65537 --trials 4 --rounds 8 --points 1048576 --out target/irregular-run.jsonl
python3 scripts/general_fft_study.py real-table target/power-run.jsonl target/irregular-run.jsonl
python3 scripts/general_fft_study.py record target/volume-run.jsonl
python3 scripts/general_fft_study.py verify target/volume-run.jsonl --summary
```

<a id="ryzen-windows"></a>

## Native Windows FFT and inverse FFT on Ryzen 7 5825U

![Ryzen AVX2 timings and static helper call-site comparison](figures/general-avx2.svg)

Against the merged PR #15 on the same machine, Newton8 had a lower median in **131/148** standalone real FFT/IFFT conditions. It beat RealFFT in **84/148**, FFTW with measured planning in **81/148**, and both in **63/148**. It beat both within each of the four candidate processes in **54/148**. Its median elapsed time was at least 5% lower than the faster external median in 60 conditions. The largest relative slowdown against PR #15 was the 8-point f64 inverse, from 13.886 to 14.489 ns (4.3% longer).

Each entry below counts conditions faster than both external controls.

| Lengths | f32 forward | f32 inverse | f64 forward | f64 inverse |
|---|---:|---:|---:|---:|
| Powers of two | 18/18 | 14/18 | 7/18 | 12/18 |
| Other composites and primes | 4/19 | 3/19 | 3/19 | 2/19 |

At power-of-two lengths the library beat RealFFT in 68/72 conditions and FFTW in 54/72. At the remaining lengths it beat both in 12/76 conditions.

Selected medians in µs per transform. [All 148 comparisons](../results/ryzen-avx2-comparison.csv) · [Raw timing batches and errors](../results/raw/ryzen-avx2-real.jsonl)

| N | Bits | Direction | PR #15 | This PR | RealFFT | FFTW MEASURE | PR #15 / this PR |
|---:|---:|---|---:|---:|---:|---:|---:|
| 64 | f64 | forward | 0.591 | 0.045 | 0.064 | 0.061 | 13.06× |
| 512 | f32 | inverse | 1.338 | 0.274 | 0.419 | 0.352 | 4.88× |
| 960 | f64 | inverse | 11.777 | 10.452 | 1.589 | 1.143 | 1.13× |
| 1,024 | f32 | forward | 1.121 | 0.474 | 0.817 | 0.568 | 2.37× |
| 1,024 | f32 | inverse | 2.431 | 0.525 | 0.892 | 0.687 | 4.63× |
| 2,048 | f64 | forward | 2.678 | 1.878 | 2.632 | 1.686 | 1.43× |
| 2,048 | f64 | inverse | 8.697 | 2.112 | 2.936 | 2.255 | 4.12× |
| 4,096 | f32 | forward | 4.937 | 2.203 | 3.716 | 2.425 | 2.24× |
| 16,384 | f64 | forward | 30.084 | 24.155 | 27.804 | 22.107 | 1.25× |
| 65,537 | f32 | forward | 883.725 | 618.100 | 362.981 | 1,006.386 | 1.43× |
| 524,288 | f64 | inverse | 3,638.425 | 1,683.475 | 1,667.037 | 2,615.975 | 2.16× |
| 1,048,576 | f64 | forward | 5,312.875 | 5,260.100 | 5,452.775 | 4,328.525 | 1.01× |
| 1,048,576 | f64 | inverse | 9,986.125 | 5,262.425 | 5,701.775 | 7,018.500 | 1.90× |

A focused six-process experiment isolated the 16,384-point f64 forward. The first AVX2 revision wrote leaves to plan scratch and took 31.907 µs against PR #15 at 30.436 µs. In a second paired experiment, writing directly to the caller’s output changed the median from 31.711 to 25.700 µs and was faster in 6/6 process pairs. Both experiments also cover 8,192 and 32,768 points with 12 batches of at least 4,194,304 points per process and condition. [PR #15 and the scratch implementation](../results/raw/ryzen-avx2-f64-repeat.jsonl) · [Scratch and direct output](../results/raw/ryzen-avx2-output-buffer.jsonl)

For standalone complex transforms, the library took less time than immutable-input RustFFT in 9/40 conditions. At 2,048 complex f32 points the inverse took 1.884 µs against 2.200 µs. The natural-order 1,024 × 1,024 real f32 forward took 1.796 ms against 1.997 ms for the separable RealFFT/RustFFT control.

### Instructions and data layout

The native Windows x86-64 release selects AVX2 and FMA at plan creation. In PR #15 the folded 64-point f64 forward transform called a generic Rust `Fn` shim for its 16-point subtransform. The linked binary contained 86 call sites in that shim, including 28 calls to a vector-subtract helper and 25 to a vector-add helper. Giving each fixed-size codelet a directly inlined implementation lets LLVM keep the arithmetic inside the target-feature function. The new folded forward entry contains packed `vaddpd`, `vsubpd` and `vfmadd231pd` instructions and zero calls to SIMD arithmetic helpers. The counts for the whole entry span its 32-, 64- and 128-point branches. [Disassembly, symbol ranges and binary hashes](../results/raw/ryzen-avx2-environment.json) · [Folded codelets](../src/kernels/folded.rs)

Newton8 labels the public plan selection. Its longer forward transforms retain the reduced Newton-8 leaf, short real codelets are shared with the classical selection, and the normalized inverse uses classical butterflies.

The length-16 leaves carry adjacent complex pairs in YMM registers. A register transpose writes contiguous output rows. Larger radix-2, 4 and 8 merges unpack values and twiddles in the same lane order within each 128-bit half. When the caller supplies a separate immutable input, the leaves write directly into the output and the remaining merges finish in place. An in-place transform uses the plan's scratch until the source has been consumed. The final inverse store swaps the components and applies the scale. Real-spectrum pairs use alternating fused multiply-add/subtract and process both reflected outputs together.

For complex f64 rows of at least 262,144 points, the general planner factors the length into two powers of two. It transforms contiguous rows, factors the inter-axis twiddle into two small tables and transposes 16-column panels. With $W_N=e^{-2\pi i/N}$, $N=AB$, $t=jB+c$ and $k=q+A\ell$, the phase factors as $W_N^{tk}=W_A^{jq}W_N^{cq}W_B^{c\ell}$. Padding internal rows by one cache line changes the cache-set stride. The transforms still take O(N log N) arithmetic operations. These kernels are Rust `std::arch` intrinsics compiled by rustc/LLVM into a regular x86-64 Windows executable. [AVX2 kernels](../src/kernels/x86.rs) · [Large-row plan](../src/kernels/blocked.rs)

### Windows measurement and reproduction

Windows 11 Pro 26H2, Ryzen 7 5825U, AC power, Balanced, Rust 1.100.0 `x86_64-pc-windows-gnu` with default release flags. The paired standalone sweep used PR #15 merge `10ed04b` and implementation `4a027c6` with the same harness and lockfile. Both read immutable inputs and write the same 64-byte-aligned buffers. Every inverse starts from an independently generated spectrum and includes normalization. RealFFT 3.5.0 uses RustFFT 6.4.1 and preserves caller input by copying into its reusable work buffer. FFTW 3.3.11 plans directly on the benchmark buffers with `FFTW_MEASURE | FFTW_PRESERVE_INPUT`. Planning and fixture restoration precede timing. Each build runs in four fresh processes with alternating build and case order. Each process records eight batches of at least 1,048,576 points per condition. The table uses the median of the four process medians. [Standalone harness](../benchmarks/fft-libraries/examples/real_range.rs) · [Direct FFTW adapter](../benchmarks/fft-libraries/examples/real_range/fftw.rs) · [FFTW planner flags](https://fftw.org/fftw3_doc/Planner-Flags.html)

The extended suite uses four processes, seven batches and at least 131,072 points per batch. The maximum standalone Newton8 relative L2 errors were 2.61e-07 for f32 and 2.16e-15 for f64. All 340 extended-suite configurations passed the accuracy checks and recorded zero Rust heap allocations in their timed loops. The maximum relative L2 differences from the controls were 2.95e-07 and 1.07e-15. [Complex, batched, multidimensional and convolution samples](../results/raw/ryzen-avx2-general.jsonl)

Run at the implementation revision above or the results commit. The FFTW paths below assume the standard MSYS2 UCRT64 installation. The two Rust libraries and both FFTW DLLs are versioned in the environment record. Use new filenames for each recording.

```powershell
# Put cargo, Python 3, and the FFTW UCRT64 DLLs on PATH. Use the GNU Rust target.
$env:LIBRARY_PATH = 'C:\msys64\ucrt64\lib'
$env:Path = 'C:\msys64\ucrt64\bin;' + $env:Path
$sizes = '7,8,15,16,17,31,32,48,63,64,80,96,127,128,255,256,257,480,512,960,1000,1009,1024,1536,2048,4096,4410,8192,16384,32768,48000,65536,65537,131072,262144,524288,1048576'
py -3 scripts/fft_range.py --build-baseline 10ed04b --fftw measure --sizes $sizes --trials 4 --rounds 8 --points 1048576 --timeout 1800 --out target/ryzen-real.jsonl
py -3 scripts/general_fft_study.py real-table target/ryzen-real.jsonl
py -3 scripts/general_fft_study.py record target/ryzen-general.jsonl
py -3 scripts/general_fft_study.py verify target/ryzen-general.jsonl --summary
```
