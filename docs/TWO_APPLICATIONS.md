# Two Fourier applications with different accuracy requirements

English · [日本語](TWO_APPLICATIONS.ja.md) · [Project](../README.md)

A flag comparison uses finite-field Walsh–Hadamard transforms (WHTs) to recover exact integer counts. An audio example uses a cyclic complex DFT to locate tones and exposes the precision cost of one paper-derived factorization. [Full audio STFT experiment](AUDIO_STFT.md)

## Count all cross-cohort flag differences exactly

Take two lists of 8-bit feature masks, `A = [0x31, 0x31, 0x33, 0x11]` and `B = [0x31, 0x31, 0x31, 0x33, 0x11]`. For each possible mask $d$, count all pairs $(a,b)\in A\times B$ with $a\oplus b=d$. Duplicate observations keep their multiplicities. For example, mask `0x02` counts pairs that differ only at bit 1, using zero-based bit numbers.

| XOR difference | Count |
|---|---:|
| `0x00` | 8 |
| `0x02` | 5 |
| `0x20` | 5 |
| `0x22` | 2 |

The total is 20 and the remaining 252 cells are zero. This is a cross-product comparison of two cohorts. It measures pair counts, with neither timestamp alignment nor an estimate of causal effects.

With histograms $A[x],B[x]$, the result is $C[d]=\sum_x A[x]B[x\oplus d]$. The WHT converts XOR convolution to a pointwise product. Both implementations transform the two histograms, multiply corresponding coefficients modulo $p=998244353$, and apply the inverse WHT, which divides by 256 in the field. The example requires checked histogram sums and a checked cross-pair total strictly below $p$. Since all counts are nonnegative and their sum is that total, each canonical field representative equals its integer count. Larger totals are rejected before any field conversion.

The direct cross-pair count, classical WHT and the 8-axis path-cancellation WHT match across all 256 cells. The path-cancellation demonstration uses the existing 512-row API. Its forward batch packs two histograms and 510 zero rows. Its inverse batch uses one product and 511 zero rows. It executes 1,024 row transforms (8,192 axis equivalents) for three useful row transforms (24 equivalents). The two reusable batch arrays occupy 524,288 bytes each, plus a 1,024-byte scratch row and a 1,024-byte plan. Counts and arithmetic apply to the same natural-order contract. No runtime benchmark was run for this flag example. [Rust source](../examples/flag_xor.rs) · [Full output](../results/raw/flag-xor.json)

From the repository root. The Rust example has no external dependencies.

```sh
cargo build --locked --offline --release --example flag_xor
python3 scripts/bounded.py --seconds 30 -- target/release/examples/flag_xor
cargo test --locked --offline --release --example flag_xor
```

## Diagnose a precision failure on an audio window

Take 128 samples at 48 kHz of a 440 Hz tone plus a 1,750 Hz tone at 0.6 amplitude, then apply a symmetric Hann window. The evaluation ratio is $q=e^{-2\pi i/128}$. Compare the same geometric Newton factorization in binary64 and 40-digit Decimal. Both perform two direct lower triangular Toeplitz products, reversals and diagonal scaling. Decimal receives the exact binary64 real and imaginary components via `Decimal.from_float`, so changing arithmetic precision leaves the input node ratio unchanged. The reference is 100-digit direct Horner evaluation using that rounded ratio. A second Horner reference uses the high-precision ideal ratio to isolate node rounding.

| Comparison | Relative $L_2$ difference |
|---|---:|
| Binary64 factorization vs rounded-$q$ Horner | $1.4123\times10^{15}$ |
| Decimal40 factorization vs rounded-$q$ Horner | $1.3841\times10^{-9}$ |
| Rounded-$q$ Horner vs ideal-$q$ Horner | $7.0702\times10^{-14}$ |

The large error in this case develops while evaluating the factors. The rounded root alone changes the direct answer by about $7\times10^{-14}$. This is a diagnostic for one signal and the direct Toeplitz factorization. The earlier 2,048-point STFT experiment confines Newton evaluation to 8-point leaves and uses conventional Cooley–Tukey to assemble the full cyclic DFT.

This optional diagnostic uses the pinned NextFFTlab v0.2.0 Python environment documented in the README. It checks the upstream revision before invoking its binary64 implementation and high-precision Horner reference. [Diagnostic source](../scripts/audio_newton_precision.py) · [Raw diagnostics](../results/raw/audio-newton-precision.json) · [Upstream setup](../README.md#reproduce-the-upstream-python-results)

```sh
python3 scripts/bounded.py --seconds 30 -- .venv/bin/python scripts/audio_newton_precision.py
```
