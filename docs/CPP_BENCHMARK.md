# Matched Rust and C++20 benchmark

English · [日本語](CPP_BENCHMARK.ja.md) · [Project](../README.md)

Both implementations compute the exact, unnormalized WHT in $\mathbb F_{998244353}$, on 512 independent 256-point rows. Both produced all 131,072 canonical residues in natural binary order, matching the pinned fixture and an independently computed parity sum. The checks also cover a batch containing every one-hot address at both weights 1 and $p-1$, all $p-1$, and all zero. The C++ comparison covers forward classical and the 8-axis path-cancellation implementation, which removes opposite-sign paths before runtime. [C++ source](../cpp/matched.cpp) · [Rust benchmark entry point](../examples/matched.rs) · [Run log](../results/raw/matched-cpp-rust-run.txt)

## Results

Times in microseconds per batch, pooled medians of 31 samples across each of three rounds (93 per case). The language order alternated across rounds. Reused-transform quartiles use sorted ranks 24 and 70.


![Matched transform timing](figures/matched.svg)

| Implementation | Reused transform (Q1–Q3) | Fresh preparation | Preparation + transform |
|---|---:|---:|---:|
| Rust classical | 189.417 (187.375–193.625) | 2.667 | 183.958 |
| Rust path cancellation | 294.334 (291.375–298.541) | 3.417 | 297.125 |
| C++ classical | 132.500 (132.208–135.125) | 2.167 | 135.500 |
| C++ path cancellation | 220.792 (217.792–226.584) | 2.209 | 223.833 |

Fresh preparation covers allocating and zeroing the output, initializing one scratch row and building the plan where applicable. The total includes a transform with that fresh workspace. Reused and fresh samples come from separate invocations, so their medians do not add. The Rust classical fresh median was lower than its reused median in this run. No per-phase attribution follows from that gap. The timers exclude fixture loading, correctness checks, logging and destruction. [Raw samples](../results/raw/matched-cpp-rust.csv)

Each method uses a 1,024-byte scratch row and a 524,288-byte output. The input is another 524,288 bytes. Both classical implementations copy from input to scratch, validate each scratch row and copy the final row out. Both path-cancellation implementations validate the batch once, phase each input row into scratch and phase, scale and permute it as they write output. C++ has a 256-byte phase plan. Rust retains its existing 1,024-byte plan, which also contains swap tables used by other schedules. These are explicit working-data sizes. The largest sampled process RSS was 4,704 KiB. [Run log](../results/raw/matched-cpp-rust-run.txt)

Hardware was an Apple M4 Pro on macOS 26.6.2 (25G83) with one thread. Rust 1.100.0 used Cargo’s default release profile (LLVM 23.1.6). Apple Clang 21.0.0 (`clang-2100.1.1.101`) used `-std=c++20 -O3 -DNDEBUG -Wall -Wextra -Werror`. No native-CPU flags or manually written SIMD. C++ was faster in both recorded comparisons and classical won within each executable. The loop and validation code, aliasing information visible to the compiler, toolchains, and generated instructions can differ. The timings identify these two builds on this machine. Inverse C++, the upstream sparse C++ schedule, and other platforms were outside this experiment.

## Reproduce

From the repository root. The runner builds both examples with a 60-second limit per build and runs each executable with the local RSS watchdog and a 60-second wall limit. It needs only Cargo, Apple Clang, Python 3 and the checked-in fixtures.

```sh
python3 scripts/matched_cpp_rust.py --check
python3 scripts/matched_cpp_rust.py > target/matched-cpp-rust.csv
cargo test --locked --offline --release --all-targets
```

[Runner and exact build commands](../scripts/matched_cpp_rust.py) · [Environment record](../results/raw/matched-cpp-rust-env.txt)
