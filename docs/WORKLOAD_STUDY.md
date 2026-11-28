# When image, flag and circuit costs change the choice

English · [日本語](WORKLOAD_STUDY.ja.md) · [Project](../README.md)

On this M4 Pro, **kernel size changed the image choice, and cohort size and density changed the flag choice**. The experimental WHT became usable on a single row, while classical WHT retained the lowest time on the dense XOR fixture. None of the eight exact packing candidates saved work. All timings below are end to end for their stated in-memory output. [Raw observations and manifest](../results/raw/workload-study.jsonl) · [Machine-readable results](../results/derived/workload-study.json)

<a name="image-convolution"></a>

## One nonseparable image convolution

![Image convolution times and explicit buffers](figures/adoption-image.svg)

![Seeded input and regenerated spatial reference](figures/image-fixture.svg)

The figure reconstructs the measured 128² fixture and displays its top-left 48² crop. The full spatial-reference checksum agrees, at the C++ output's six significant digits, with all three recorded spatial trials for both kernels. Output colors share a signed scale. These are not saved Accelerate outputs.

All methods return the centered, input-sized crop of true linear convolution of a single binary32 plane, with zero exterior. The fixture fixes a nonzero 2×2 minor in an asymmetric kernel and uses dyadic values whose spatial accumulation is exact in binary32 at these sizes. Every output pixel was compared with direct spatial convolution before timing. The 16×16 check also includes a corner impulse and all-zero image. vImage matched the reference exactly on these fixtures. The largest absolute FFT error was 2.09e-7. At 1,024² with a 63² kernel its relative L2 was 2.16e-7. The predeclared limit for relative L2 and peak-scaled maximum error was 3e-5. [Implementation and oracle](../cpp/image_convolution.cpp)

Median time in milliseconds per image with a prepared kernel. Each cell combines three fresh processes with five timed applications each. A separate measurement in each process times the first application from the start of plan construction. The full grid includes both measures, setup time, images/second, explicit bytes and peak process RSS.

| Image | Kernel | Spatial loop | Apple vImage spatial | Apple vDSP 2D FFT |
|---:|---:|---:|---:|---:|
| 128² | 7² | 0.046 | **0.043** | 0.191 |
| 128² | 63² | 3.375 | 12.585 | **0.193** |
| 512² | 7² | 0.681 | **0.516** | 5.521 |
| 512² | 63² | 49.285 | 82.049 | **5.443** |
| 1,024² | 7² | 2.731 | **2.159** | 26.786 |
| 1,024² | 63² | 195.340 | 232.832 | **26.878** |

At 1,024²/63², the FFT took 45.155 ms for its first result versus 196.133 ms for the spatial loop. With a reused kernel it delivered **37.2 images/s** versus **5.12**. The FFT used 75,513,348 explicit bytes, peaking at 81,788,928 B process RSS. The spatial loop used 13,137,944 B and peaked at 19,005,440 B. vImage used 8,420,360 B and peaked at 14,254,080 B. For a 7² kernel at the same image size, vImage delivered **463 images/s**. These points give a choice at the measured sizes. The follow-up tested thirteen widths from 3 to 63 and records the effect of tiling. [Kernel-width sweep](IMAGE_HYBRID.md) · [Timing and storage grid](../results/derived/workload-study.json)

The FFT branch includes padding each dimension to the next power of two ≥ side + kernel − 1, the native row/column transform, complex multiplication, inverse, scaling and crop. Setup includes transforming the kernel. vImage includes its queried temporary storage and disables internal tiling. The spatial loop includes padding and the output buffer. The source image and destination are already resident for all three. Image decoding, GPU execution and backend-private storage are outside the explicit buffer counts. This first experiment compared conventional image algorithms. The follow-up runs Newton-8 on both image axes, adds packed-real vDSP and gives each new FFT the same tile sizes. [2D hybrid measurements and crossover conditions](IMAGE_HYBRID.md) · [Audio decision](AUDIO_BACKENDS.md)

<a name="flag-counts"></a>

## Count flag differences or request 37 interactions

![XOR counting times by cohort size and distribution](figures/adoption-flags.svg)

The new row API accepts any number of complete 256-element rows, validates the input before writing and reuses one 1,024 B scratch row. The fixed 512-row entry point is still available. XOR on nonempty cohorts now executes two forward and one inverse transform, **3 useful rows / 24 axis calls**. The original demonstration padded to 1,024 executed rows. Its 256 integer outputs and the bound `|A| × |B| < 998244353` are preserved. Checked arithmetic rejects overflow and modular wrap. [Row API](../src/square.rs) · [Example and tests](../examples/flag_xor.rs)

Medians are microseconds from native event bytes to all 256 cross-pair counts. Direct pairs enumerate observations. The sparse method first forms histograms and multiplies only occupied cells. The two WHT methods include histogramming, validation, transforms, coefficient products and output. Setup was separate (median 1.333 µs for the 1 KiB path plan). Every method matched all cells of independent direct enumeration. These synthetic cross-cohort counts describe all pairs, including repeated observations.

| Cohort sizes | Occupied masks A / B | Direct pairs | Sparse | Classical WHT | Path cancellation |
|---|---:|---:|---:|---:|---:|
| 4 × 5 | 3 / 3 | **0.060** | 0.451 | 1.628 | 1.815 |
| 32 × 48 | 27 / 47 | **0.388** | 1.146 | 1.727 | 1.794 |
| 1,024 × 768 | 252 / 241 | 186.125 | 23.982 | **1.961** | 2.146 |
| 1,024 × 768 | 8 / 8 | 419.125 | **1.349** | 2.417 | 2.693 |

A second product requires only the constant, eight first-order and 28 pairwise signed Walsh coefficients in natural mask order. All 37 match independent parity sums. With **32 native byte events**, direct selected-output accumulation took **44 ns** versus **232 ns** for histogram + classical WHT + select. At **2,048 events** that ordering reversed to **2,609 ns** and **716 ns**. For 2,048 eight-field records, fusing packing into histogramming took 1,276 ns versus 2,112 ns to materialize masks then transform, with reusable packing storage. Direct accumulation for eight fields took 2,898 ns. The precomputed sign table uses 9,509 B including mask indices and took 4.042 µs median to construct. Fixture generation is excluded. All required per-call ingestion and packing are timed. No cohort threshold was fitted between these points. The gains here come from representation, density or the requested output. [Flag benchmark](../examples/flag_xor/study.rs) · [All 31 flag groups](../results/derived/workload-study.json)

<a name="recursion-screen"></a>

## Bounded recursion cost screen

![Classical and cheapest one- and two-level gate counts](figures/adoption-recursion.svg)

The screen exercises the positive-characteristic Newton → fixed convolution → packed auxiliary transforms route for a 256-point cyclic DFT over F998244353. In the existing builder it enumerates supported (extension degree, address count) pairs (2,3), (1,7), (1,119), with 8n ≤ erA ≤ 9n, no aliasing and strictly shorter occupied child operands. At the outer level it also requires 6er < n. This leaves widths 18 and 19 at A=119. For each, a direct inner product or one further packing level gives eight candidates total. All candidates and the radix-2 control matched all 256 basis vectors and six other inputs. Each uses exact field arithmetic. [Screen implementation](../examples/cyclic_exact.rs) · [Derivation and limits](CYCLIC_EXACT.md)

| Path | Live gates | Setup / online field operations | Cost, one use | Cost, 1,000 uses | Explicit resident bytes |
|---|---:|---:|---:|---:|---:|
| Compiled classical radix-2 | 2,048 | 968 / 3,586 | 4,554 | 3,586,968 | 46,084 |
| Lowest one-level candidate (1,18,119) | 105,534 | 68,316 / 214,262 | 282,578 | 214,330,316 | 2,117,844 |
| Lowest two-level candidate, inner (2,13,3) | 163,130 | 91,626 / 318,044 | 409,670 | 318,135,626 | 3,269,764 |

A two-input linear gate computes au+bv. Scalar cost weights each executed base-field add, subtract and multiply equally, with coefficient construction charged once. Inversions already include their exponentiation work. The lowest one-level candidate schedules 70 auxiliary transforms and 7,544 aggregate padding slots across both operands and all calls. The lowest two-level plan schedules 6,496 and 40,388. The raw records separate live, fixed and inverse auxiliary transforms, leaves, arena and plan storage. Aggregate padding counts repeated work, while resident bytes cover one compiled plan, evaluation arena and caller input/output. The native classical NTT independently uses 2,817 online field operations. CPU latency needs a separate timing comparison.

No candidate reduced either online work or setup. The proof's additional prime-prefix constraints cannot all hold at n ≤ 256. The bounded screen supplies no saving recursive construction or general lower bound. The finite-field WHT remains at Level 3. [Proof obstruction](CYCLIC_EXACT.md#where-the-recurrence-stops) · [All circuit records](../results/raw/workload-study.jsonl)

## Reproduce

The manifest identifies source commit `4d22bcd`, source hashes, flags, macOS/SDK and compiler versions, seeds, process order and timing boundaries. Images use shuffled jobs, flags rotate method order within each of three processes, and the flag runner records four warm-ups followed by 21 batches per method. The memory watchdog samples at 900 MiB within the 1 GiB limit and each native invocation has a 60-second deadline. Fresh results go under `target/workload-study/`. [Runner](../scripts/workload_study.py)

```sh
python3 scripts/workload_study.py --check
# Fresh timings and exact verification on Apple Silicon macOS
python3 scripts/workload_study.py --run
```
