# Tiled image convolution on Windows

English · [日本語](IMAGE_HYBRID_WINDOWS.ja.md) · [M4 Pro results](IMAGE_HYBRID.md)

[Matched cross-platform tile comparison](figures/platform-tiled-image.svg) · [Cross-platform padding and storage comparison](figures/platform-tiled-padding.svg)

The Ryzen 7 5825U run uses the same shapes, fixtures, tile sides and timing protocol as the M4 Pro study. The six methods are the C++ spatial loop, OpenCV `filter2D`, whole-image OpenCV DFT, Rust radix-2, Rust Newton-8, and in-place single-precision FFTW. The last three share the Rust overlap-save scheduler and use the same candidate FFT sides. `filter2D` can select a DFT internally for large kernels. [OpenCV filtering reference](https://docs.opencv.org/4.x/d4/d86/group__imgproc__filter.html)

Measured November 28, 2026 (JST) on an HP Pavilion Aero 13-be1xxx running Windows 11 Pro 26H2 (26300.10075), on AC power with the Balanced plan. Each worker used one CPU thread. The toolchain was Rust 1.100.0 (`x86_64-pc-windows-gnu`), Clang 21.1.5, FFTW 3.3.11 (MSYS2 UCRT64), Python 3.13.17, OpenCV 4.13.0 and NumPy 2.4.2. There were no project-level CPU-specific optimization flags. [Raw observations and source manifest](../results/raw/image-hybrid-windows.jsonl) · [Derived performance and storage](../results/derived/image-hybrid-windows.json)

## Kernel width and tile size

![Windows convolution time by kernel width, with the three FFTs using 256-square tiles](figures/image-hybrid-crossover-windows.svg)

At 1,024², the lowest warm median changed from `filter2D` at width 11 to FFTW at width 13. Across all 19 image/kernel shapes, FFTW had the lowest warm median in 11, `filter2D` in seven, and whole-image OpenCV DFT in one. At 962²/63², the OpenCV DFT and full-size FFTW medians were 7.305 and 7.323 ms with overlapping interquartile ranges.

Warm median milliseconds per 1,024² image. Each FFT cell gives the fastest measured FFT side for that method in parentheses. The figure above holds the FFT side at 256 across all widths.

| Kernel side | OpenCV `filter2D` | Rust radix-2 | Rust Newton-8 | FFTW real |
|---:|---:|---:|---:|---:|
| 3 | **0.33** | 19.78 (128) | 26.30 (128) | 6.02 (128) |
| 5 | **0.80** | 19.65 (128) | 26.76 (128) | 6.18 (128) |
| 7 | **1.48** | 19.59 (128) | 26.68 (128) | 6.10 (128) |
| 9 | **2.28** | 19.65 (128) | 26.54 (128) | 6.20 (128) |
| 11 | **3.42** | 19.90 (128) | 26.46 (128) | 6.07 (128) |
| 13 | 20.08 | 19.63 (128) | 26.38 (128) | **5.99 (128)** |
| 15 | 19.83 | 19.83 (128) | 26.60 (128) | **6.30 (128)** |
| 19 | 20.19 | 24.44 (128) | 32.21 (128) | **7.06 (256)** |
| 21 | 20.23 | 24.53 (128) | 32.43 (128) | **7.13 (256)** |
| 23 | 19.96 | 24.30 (128) | 32.80 (128) | **7.19 (256)** |
| 31 | 20.35 | 25.80 (256) | 34.35 (256) | **7.14 (256)** |
| 47 | 24.85 | 26.06 (256) | 34.21 (256) | **7.50 (256)** |
| 63 | 25.09 | 37.21 (256) | 49.19 (256) | **10.51 (256)** |

At 1,024²/63², the C++ spatial loop took 398.64 ms per warm image and whole-image OpenCV DFT took 52.97 ms. In the same 256² geometry, M4 Pro recorded 7.88 ms for vDSP real, 19.60 ms for Rust radix-2 and 27.92 ms for Newton-8. The comparison includes hardware, OS, compiler and library differences. [M4 Pro timing table](IMAGE_HYBRID.md#where-the-choice-changes)

The Windows Newton-8 warm median was higher than matched radix-2 in all 64 tiled or full geometries, by 1.20× to 1.38×. It was also higher in all 320 paired process medians. First-image medians favored radix-2 in 63 geometries. The exception was the 128² image with a 7² kernel and side 128, at 1.655 ms for Newton-8 and 1.710 ms for radix-2.

## Padding, first image and memory

For a 63² kernel, going from a 962² to a 963² image doubles the padded full FFT side. For FFTW on the 963² image, tiling at 256² cut the warm median from 41.61 to 7.25 ms and known numerical storage from 39.122 to 7.594 MiB. The 962² table shows nearly equal warm FFTW times with different setup costs. Times are medians in milliseconds, with the two-image time measured directly.

| Image | FFTW side | First image | First two images | Warm ms/image | Known MiB |
|---:|---:|---:|---:|---:|---:|
| 962² | 1,024 | 18.72 | 26.10 | 7.32 | 15.091 |
| 962² | 256 | 13.04 | 20.38 | 7.38 | 7.580 |
| 963² | 2,048 | 76.06 | 117.94 | 41.61 | 39.122 |
| 963² | 256 | 12.37 | 19.56 | 7.25 | 7.594 |

At 1,024²/63², a known-payload cap of 8.05 MiB admits `filter2D` at 25.09 ms per warm image. At 16 MiB the fastest qualifying method is FFTW at side 256. It takes 15.62 ms for the first image and 47.67 ms for the first four combined, with 8.519 MiB of known numerical data and a 16.941 MiB peak process working set.

## Timing and accuracy

The output is a resident binary32 square plane containing the centered, input-sized crop of true linear convolution with zero exterior. The first-image measurement includes plan creation and the first output. The second image warms the plan. Five subsequent applications are timed per process, with five shuffled process repetitions per configuration. In total, 249 configurations produced 6,225 warm timings across 1,245 processes. The three Rust-hosted FFT methods also record cumulative cold times for 1, 2, 4 and 7 images and a separate phase profile. Image generation and caller-buffer allocation are outside the timer. The controls include Python dispatch to OpenCV or the C++ spatial loop, with OpenCL disabled.

The three tiled backends passed all 65 image/kernel/tile validation geometries against the integer spatial oracle. Checks include blank, corner and seam impulse, and checkerboard inputs. The integer reference checksums and preview input matched the Mac archive. Both OpenCV controls passed all 19 shapes against the C++ spatial reference. The seeded input and kernel are dyadic, and the spatial loop accumulates the tested weights exactly in binary32. The limit is `3e-5` relative L2 and `3e-5 × max(1, reference peak)` absolute, with finite outputs and exact zero for blank images. Maximum relative L2 error was 2.56e-6 for Newton-8 and 2.68e-7 for FFTW.

The FFTW plans reuse two `L × (L+2)` float32 planes. Both planes are FFTW-aligned and share one forward and one inverse `FFTW_ESTIMATE` plan. Normalization is folded into the prepared kernel. Known FFTW storage is `8L² + 16L` bytes in addition to caller I/O. The process peak on Windows is the OS high-water working set and includes the Python runtime for the OpenCV and spatial controls. The decision tool filters by known numerical storage. [FFTW real 2D layout](https://www.fftw.org/fftw3_doc/Multi_002dDimensional-DFTs-of-Real-Data.html)

## Reproduce on Windows

In PowerShell, use the [Rust, LLVM-MinGW, FFTW and OpenCV setup](WINDOWS_BENCHMARK.md#reproduce-on-windows) and run from the repository root. `$fftw` is the UCRT64 package prefix and `$env:CXX` points to `clang++.exe`.

```powershell
.\.venv\Scripts\python.exe scripts/image_hybrid_study.py --run --fftw $fftw
.\.venv\Scripts\python.exe scripts/image_hybrid_study.py --check
.\.venv\Scripts\python.exe scripts/image_choice.py --platform windows --side 1024 --kernel 63 --images 4 --memory-mib 16
```

Fresh native samples and summary go to `target/image-study-windows/`. The audit uses the checked-in results for both platforms and the Git commits named by their manifests. Each worker has a 60-second wall limit and a 900 MiB sampled working-set guard.
