# Third-party material and attribution

The root [Apache-2.0 license](LICENSE) applies to the original project
material available for licensing. It does not replace any third-party terms.

- **OpenAI, `openai/math`** at
  [`3344da59991ed94f9ba711217b29c1d760badfa6`](https://github.com/openai/math/tree/3344da59991ed94f9ba711217b29c1d760badfa6):
  the reference manuscript is linked (not bundled in the public snapshot);
  [the archived Lean scope note](references/lean-379.md) is from this project
  and retains the [upstream Apache-2.0 terms](references/openai-math-LICENSE.txt).
  [Original scope note and links](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/lean/docs/379.md).
- **so-s1m0n and contributors, NextFFTlab v0.2.0** at
  [`cf5de0a83461a0df993ef98908bdf969f246dc2f`](https://github.com/so-s1m0n/NextFFTlab/tree/cf5de0a83461a0df993ef98908bdf969f246dc2f):
  source reference for the algorithms and reference outputs used in the
  fixed-size reproduction. See the [original MIT notice](references/NextFFTlab-LICENSE.txt)
  for any portions adapted from it. The upstream checkout is not distributed.
- **Jacob Sussman** is cited as related work, not included as a code dependency.
  Two Sussman-derived H8 data files in the upstream NextFFTlab checkout are
  [separately attributed and licensed Apache-2.0](https://github.com/so-s1m0n/NextFFTlab/blob/cf5de0a83461a0df993ef98908bdf969f246dc2f/results/record-circuits/NOTICE.md).
  They are neither included in this distribution nor used by the fixed 256-point experiment.

The optional `benchmarks/fft-libraries` comparator depends on RustFFT 6.4.1 (MIT or Apache-2.0) and realfft 3.5.0 (MIT); its Cargo.lock pins the transitive dependencies. The root Rust library has no external dependencies. See the [RustFFT license](https://docs.rs/crate/rustfft/6.4.1/source/LICENSE-MIT) and [realfft license declaration](https://docs.rs/crate/realfft/3.5.0/source/Cargo.toml).

Image comparisons call Apple Accelerate on macOS and the separately installed FFTW 3 library (GPL-2.0-or-later, separate commercial licensing available). The repository ships benchmark adapters and measurements. Users supply the SDK and FFTW binaries. [Apple Accelerate](https://developer.apple.com/accelerate/) · [FFTW license](https://www.fftw.org/doc/License-and-Copyright.html).

Project results and interpretations are not statements by the cited authors.
