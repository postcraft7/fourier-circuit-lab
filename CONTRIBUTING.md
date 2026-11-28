# Contributing to Fourier Circuit Lab

English · [日本語](CONTRIBUTING.ja.md) · [README](README.md)

We welcome independent benchmarks, slower cases, numerical counterexamples and implementation patches. No contribution needs to demonstrate a speedup.

## Start here

```sh
cargo test --locked --offline --release --test phase5
cargo test --locked --offline --release --all-targets
```

Use the [reproduction guide](REPRODUCE.md) and [latest protocol](docs/FFT_DATAFLOW.md#reproduce) for native comparisons. The optional external FFT comparator has a separate Cargo manifest; don't turn its dependencies into requirements of the core.

## Report a measurement

Open an issue using the benchmark template. Include the full commit SHA, CPU, OS, Rust/compiler and library versions, flags, thread count, power/thermal conditions if known, sizes, data precision, input/output layout, planning and allocation policy, timing boundary and independent process samples. Compare equal outputs and report accuracy first. Share raw CSV/JSON when possible, including median and tail metrics. Do not upload private paths, tokens or personal data.

## Propose a change

Keep historical raw measurements and source revisions unchanged. Write fresh samples to target/ first; preserve benchmark manifests when archiving new results. Add an independent correctness check, keep the conventional control equally optimized, and document any new allocation, approximation or layout change. Clearly distinguish algorithm changes, SIMD, data movement and API contract changes. For SIMD code, retain scalar fallback and exercise tail/alignment and CPU-feature guards.

For documentation changes, `node scripts/application_figures.mjs --check` checks regenerated SVGs. The [experiment index](docs/EXPERIMENTS.md) explains which revision and workload each report describes. The [roadmap](docs/ROADMAP.md) lists open research questions.

Original contributions are under the repository's [Apache-2.0 license](LICENSE). Preserve third-party notices. Please do not describe an independent benchmark as an official upstream result.
