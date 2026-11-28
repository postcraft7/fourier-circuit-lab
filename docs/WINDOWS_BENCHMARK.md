# Native Windows benchmark on Ryzen 7 5825U

English · [日本語](WINDOWS_BENCHMARK.ja.md) · [Project](../README.md)

Measured November 28, 2026 (JST) on an HP Pavilion Aero 13-be1xxx, AMD Ryzen 7 5825U (8 cores, 16 threads), with 15.34 GiB visible to Windows 11 Pro 26H2 (build 26300.10075). The laptop was on AC power with the Balanced plan. Each worker used one CPU thread. Builds used Rust 1.100.0 (`x86_64-pc-windows-gnu`, LLVM 23.1.5), Clang 21.1.5 (LLVM-MinGW UCRT), FFTW 3.3.11 (MSYS2 UCRT64), Python 3.13.17, OpenCV 4.13.0 (`opencv-python-headless` 4.13.0.92) and NumPy 2.4.2. There were no project-level native-CPU flags. The libraries retain their built-in CPU dispatch. [Run manifest and raw samples](../results/raw/windows-benchmark.jsonl) · [Derived metrics](../results/derived/windows-benchmark.json)

The Windows and Apple M4 Pro results compare complete implementations on each machine. Toolchains, architectures and native backends vary between the two runs.

[Audio](#audio-with-fftw) · [Images](#image-convolution-with-opencv) · [WHT and flags](#exact-wht-and-flag-counts) · [Reproduce](#reproduce-on-windows)

This page records the original whole-image comparisons. The [tiled image follow-up](IMAGE_HYBRID_WINDOWS.md) measures FFTW, Rust and OpenCV across a wider grid of sizes and kernel widths.

## Audio with FFTW

![Cross-platform audio timing](figures/platform-audio.svg)

The Windows worker uses the same Rust streaming pipeline, fixture generator and independent Decimal oracle as the [Mac audio benchmark](AUDIO_BACKENDS.md). The three accuracy fixture hashes matched the Mac hashes in float32. The independently generated float64 files differed bytewise and were validated against their own Decimal references. The timed worker uses the same seeded Rust input generator on both platforms. FFTW uses single- and double-precision real transforms with aligned buffers and `FFTW_ESTIMATE` plans. Timing includes packing or copying, scaling, windowing, spectra and waveform output. Each timing group has five fresh processes with 512 timed blocks each. The worker runs in memory without pacing or an audio device.

All 18 accuracy configurations passed. FFTW had the lowest full-block median in all ten size/precision/channel configurations. At 2,048 points and 32 channels in float64, it took 0.435 ms per block, 3.53× faster than Rust radix-2 and 4.57× faster than Newton-8 by median. Two FFTW plans and their buffers took a median 2.927 ms to prepare in that case. All Windows timing blocks finished within their corresponding hop budgets.

| Backend at 2,048 points, 32 channels, float64 | Windows median / p99 (ms) | M4 Pro median / p99 (ms) |
|---|---:|---:|
| FFTW on Windows, vDSP on Mac | **0.435 / 0.615** | **0.235 / 0.302** |
| Rust radix-2 | 1.534 / 2.112 | 0.699 / 1.564 |
| Rust Newton-8 hybrid | 1.987 / 3.024 | 0.998 / 1.197 |

For the separate waveform-only workload, Windows FFTW overlap-save took **2.100 µs** per 512-frame hop with the original 513-tap FIR, compared with **21.100 µs** for the C++ direct loop. Both passed the waveform and frequency-response checks. FFTW's setup median was 2.733 ms. The Mac vDSP run recorded 0.917 µs for overlap-save and 6.417 µs for direct FIR. [Waveform-only protocol](AUDIO_BACKENDS.md#when-the-product-only-needs-a-filtered-waveform)

## Image convolution with OpenCV

![Cross-platform whole-image convolution baseline](figures/platform-image.svg)

The [Mac study](WORKLOAD_STUDY.md#image-convolution) supplies the seeded binary32 inputs and the spatial control. All methods produce the centered, image-sized crop of linear convolution with zero borders. OpenCV `filter2D` uses a pre-flipped kernel for true convolution and can select a DFT internally for large kernels. The explicit OpenCV `dft` path uses the same power-of-two padding rule, precomputes the kernel spectrum and includes padding, transforms, multiplication, scaling and cropping per application. Timing includes Python dispatch with resident arrays, including a `ctypes` call for the C++ spatial control. OpenCL is disabled. [OpenCV `filter2D` documentation](https://docs.opencv.org/4.x/d4/d86/group__imgproc__filter.html)

Each group has three fresh processes with five reuse samples each. First-use timings include plan construction, with source and destination already allocated. Recorded wrapper storage counts explicit buffers and excludes OpenCV-private workspaces. Sampled Windows working set includes the Python worker.

Both OpenCV methods passed every full-image check. The maximum absolute error was 1.79e-7 and the maximum relative L2 error was 2.00e-7 across the validation grid. Both returned zero for the all-zero input. Median reuse time in milliseconds follows.

| Image | Kernel | C++ spatial loop | OpenCV `filter2D` | OpenCV explicit DFT |
|---:|---:|---:|---:|---:|
| 128² | 7² | 0.152 | **0.039** | 0.324 |
| 128² | 63² | 6.287 | 0.915 | **0.330** |
| 512² | 7² | 1.395 | **0.360** | 7.147 |
| 512² | 63² | 105.648 | 7.190 | **6.877** |
| 1,024² | 7² | 5.703 | **1.486** | 52.602 |
| 1,024² | 63² | 407.643 | **25.335** | 54.855 |

`filter2D` had the lowest median for all three 7² workloads and for the largest 63² image. The explicit DFT path had the lowest medians for 128² and 512² with the 63² kernel. At 1,024²/63², `filter2D` returned the first image in 26.124 ms. Its explicit buffers occupied 8,420,360 bytes compared with 75,513,348 bytes for the explicit DFT path. The M4 Pro run favored vImage for all three 7² cases and explicit vDSP FFT for all three 63² cases.

## Exact WHT and flag counts

![Cross-platform exact WHT](figures/platform-wht.svg)

![Fastest XOR method in each fixture on both machines](figures/platform-flags.svg)

The [matched Rust/C++ benchmark](CPP_BENCHMARK.md) compares 512 independent 256-point WHTs over $\mathbb F_{998244353}$. It checks all 131,072 outputs against the pinned fixture and direct parity sums. Each of the three rounds has 31 timed samples per method, alternating language order. The [flag benchmark](WORKLOAD_STUDY.md#flag-counts) uses the original method rotation, cohort fixtures and per-sample iteration counts. Each method checks its result against direct enumeration or independent parity sums before timing.

Classical WHT had the lower reused-transform median within each language on both machines. Times are microseconds per 512-row batch.

| Implementation | Windows reused (Q1–Q3) | Windows fresh preparation | Windows preparation + transform | M4 Pro reused |
|---|---:|---:|---:|---:|
| Rust classical | **276.100** (271.000–281.200) | 80.800 | 356.400 | 189.417 |
| Rust path cancellation | 434.400 (431.900–439.200) | 79.600 | 515.000 | 294.334 |
| C++ classical | **239.900** (234.800–249.100) | 5.600 | 247.900 | 132.500 |
| C++ path cancellation | 450.000 (440.200–456.200) | 5.600 | 456.700 | 220.792 |

Per-phase samples are separately timed. For XOR counts, Windows had the same winners as the M4 Pro at the tested sizes. Direct pairs led on the 4 × 5 and 32 × 48 cases (0.050 and 0.531 µs), sparse counts on eight occupied masks (1.275 µs), and classical WHT on the dense 1,024 × 768 case (2.800 µs). For 37 coefficients from native byte events, direct selection led at 32 events (112.5 ns versus 331.25 ns), while WHT led at 2,048 events (818.75 ns versus 6,587.5 ns).

## Reproduce on Windows

Use a full Git checkout to verify historical source digests. Install [Rust via rustup](https://rust-lang.org/tools/install/), [Python 3](https://www.python.org/downloads/windows/) and the x64 UCRT [LLVM-MinGW release](https://github.com/mstorsjo/llvm-mingw/releases/tag/20251104). Extract the [MSYS2 UCRT64 FFTW package](https://packages.msys2.org/packages/mingw-w64-ucrt-x86_64-fftw) so that `ucrt64` contains `bin`, `include` and `lib`. Use the full path to `clang++.exe` in `CXX` and keep LLVM-MinGW off `PATH` so Rust can use its bundled GNU linker.

From the repository root in PowerShell, adjust the two tool paths for your installation.

```powershell
rustup toolchain install 1.100.0-x86_64-pc-windows-gnu --profile minimal
$env:RUSTUP_TOOLCHAIN = '1.100.0-x86_64-pc-windows-gnu'
$env:CXX = 'C:\tools\llvm-mingw-20251104-ucrt-x86_64\bin\clang++.exe'
$fftw = 'C:\tools\ucrt64'

python -m venv .venv
.\.venv\Scripts\python.exe -m pip install numpy==2.4.2 opencv-python-headless==4.13.0.92
cargo test --locked --offline --release --all-targets
.\.venv\Scripts\python.exe scripts/windows_benchmark.py --run --fftw $fftw
.\.venv\Scripts\python.exe scripts/check_application_results.py
```

The benchmark writes fresh samples and a summary under `target/windows-benchmark/`. The evidence check audits the checked-in samples. Each native worker has a 60-second wall limit and a 900 MiB sampled working-set guard.
