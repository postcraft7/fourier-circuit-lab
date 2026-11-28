# Audio STFT with an 8-point geometric Newton experiment

English · [日本語](AUDIO_STFT.ja.md) · [Project](../README.md)

A 48 kHz synthetic signal contains a steady 375 Hz tone and a second tone that changes from 1,000 to 1,500 Hz at 0.5 seconds. Both a conventional complex radix-2 FFT and a hybrid using the paper’s geometric Newton factorization in 8-point leaves recovered the same spectral peak bins. On this Mac the hybrid took **1.921 ms**, compared with **1.007 ms** for radix-2, to analyze the full signal.

![Spectrogram showing a steady 375 Hz tone and a step from 1000 to 1500 Hz](audio-stft.svg)


![Audio STFT runtime and standalone Newton errors](figures/audio.svg)

## What the audio analysis shows

The input is one second of mono, generated from sinusoids of amplitudes 0.60 and 0.32. The short-time Fourier transform uses a periodic Hann window, 2,048 samples per frame (42.667 ms) and a 512-sample hop (10.667 ms). We process 90 complete frames, with no padding, and measure frequency change over time. The bin spacing is $48{,}000/2048=23.4375$ Hz. Hann spreads a tone across several bins, so bin spacing is distinct from the minimum spacing at which two nearby tones can be resolved. The CSV and SVG show the hybrid’s bins through 2.4 kHz, while the timing includes all 1,025 one-sided magnitude bins per frame. Magnitudes account for the Hann coherent gain and use a full-scale peak of 1 as the dBFS reference.

| Frame center | Peak bins | Bin-center frequencies |
|---|---|---|
| 0.234667 s | 16, 43 | 375 Hz, 1007.8125 Hz |
| 0.768000 s | 16, 64 | 375 Hz, 1500 Hz |

The early 1,000 Hz tone falls between bins, making bin 43 the closest measured peak. The late 1,500 Hz tone lies exactly on bin 64. This is the type of readout used to track tones or flag a frequency shift. [Hybrid spectrogram data](../results/raw/audio-stft.csv)

## What the paper supplies

The repository’s finite-field WHT computes characters $(-1)^{\operatorname{popcount}(j\,\&\,k)}$ of the binary product group $(\mathbb Z/2)^8$ over $\mathbb F_{998244353}$. The audio transform uses characters $e^{-2\pi i jk/N}$ of the cyclic group $\mathbb Z/N$ acting on complex data. Their groups, bases and arithmetic differ. Replacing finite-field residues with floats would still compute Walsh coefficients. [Fixed WHT analysis](PHASE4_ROUTING.md)

Sections 6–8 and Theorem 8.1 of the pinned paper cover geometric evaluation and yield a circuit upper bound for cyclic complex DFTs. That bound measures exact binary gates $au+bv$ with arbitrary field constants. The separate real WHT stability result has its own hypotheses. Numerical stability for general complex DFT factorization requires separate evidence. [Pinned manuscript §§6–8 and Proposition 5.2](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/paper.pdf)

The hybrid implements the geometric Newton evaluation $D_h T D_{c/h} T^{\mathsf T} D_h$, where $h_i=\prod_{m=1}^i(1-q^m)$, $c_i=(-1)^i q^{i(i-1)/2}$, $q=e^{-2\pi i/8}$, and the lower triangular Toeplitz $T$ has kernel $1/h_i$. It computes the two triangular products directly. At length 2,048 it replaces the first three radix-2 stages with 256 independent 8-point leaves per frame, then uses the remaining conventional Cooley–Tukey stages. The inverse used to check reconstruction is conventional radix-2 for both paths. NextFFTlab v0.2.0’s MIT-licensed geometric evaluation is the implementation reference. The Rust code implements the factorization with no runtime dependency. [Newton leaf](../examples/audio_stft/newton.rs) · [NextFFTlab implementation](https://github.com/so-s1m0n/NextFFTlab/blob/cf5de0a83461a0df993ef98908bdf969f246dc2f/nextfft_lab/complex_geometric.py) · [Upstream precision data](https://github.com/so-s1m0n/NextFFTlab/blob/cf5de0a83461a0df993ef98908bdf969f246dc2f/results/complex-geometric-a5.json)

## Accuracy, time and memory

Apple M4 Pro, macOS 26.6.2 (25G83), Rust 1.100.0 default release, one thread. Median of 21 samples per method, alternating execution order, with four warm-ups per method. Timing starts with precomputed signal, window and coefficients and includes windowing, FFT and one-sided magnitude extraction. Direct DFT, inverse, CSV and rendering run outside the timed region.

| Metric | Radix-2 | Newton-8 hybrid |
|---|---:|---:|
| 90-frame median | 1.007 ms | 1.921 ms |
| Q1–Q3 | 0.926–1.103 ms | 1.794–2.013 ms |
| Windowed-frame round-trip max absolute error | $4.73\times10^{-16}$ | $5.68\times10^{-15}$ |
| Overlap-add reconstruction max absolute error | $7.77\times10^{-16}$ | $6.33\times10^{-15}$ |

The 64-point complex radix-2 check against direct DFT had maximum absolute error $1.12\times10^{-14}$. Six independently summed bins of an actual 2,048-point window differed by at most $2.65\times10^{-13}$. Across all 184,320 complex STFT coefficients, hybrid versus radix-2 had maximum absolute error $2.78\times10^{-13}$ and relative $L_2$ error $2.39\times10^{-15}$. Overlap-add normalized by the summed squared windows and checked 46,837 of the 47,616 covered samples with weights at least 0.1. Samples near the edges with small weights and the 384-sample tail were outside that reconstruction check.

On a deterministic complex input compared with direct DFT, the standalone direct Newton factorization’s relative $L_2$ errors were $2.43\times10^{-15}$ at 8 points, $1.50\times10^{-13}$ at 16, $8.29\times10^{-10}$ at 32 and **5.76% at 64**. We used only 8-point leaves in the STFT.

Common explicit forward buffers total **1,187,536 bytes** including input 384,000, output magnitudes 738,000, window and twiddles 16,384 each, and one reusable complex frame 32,768. The hybrid adds **384 bytes of coefficients and 256 bytes of leaf scratch**, reused across leaves. The inverse check separately uses 761,856 bytes for overlap-add sums and weights. A single recorded preparation measurement was 45.7 µs for common allocation and setup and an additional 0.583 µs for the Newton coefficients. The watchdog sampled process RSS at **3,584 KiB**. [Raw samples and buffer sizes](../results/raw/audio-stft.json) · [Watchdog log](../results/raw/audio-stft-rss.txt)

The measured hybrid uses one paper-derived factorization, with ordinary Cooley–Tukey completing the transform. It was about **1.91× slower** here. An implementation of the general circuit bound would need concrete coefficient and auxiliary transform generation, a finite-precision stability analysis across sizes and inputs, and matched measurements of both time and memory on the same audio pipeline. Apple Accelerate and general-size stability were outside this experiment.

## Reproduce

Run from the repository root. Cargo and Python’s standard library are sufficient.

```sh
cargo build --locked --offline --release --example audio_stft
python3 scripts/bounded.py --seconds 30 --output target/audio-stft.json -- target/release/examples/audio_stft target/audio-stft.csv
python3 scripts/audio_stft_svg.py target/audio-stft.csv target/audio-stft.svg
cargo test --locked --offline --release --all-targets
```
