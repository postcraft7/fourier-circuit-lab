# RustとC++20の同条件計測

[English](CPP_BENCHMARK.md) · 日本語 · [プロジェクト](../README.ja.md)

素数998,244,353の有限体で長さ256の独立入力512本を処理した。自然な二進順の非正規化WHTを標準代表で出力し、両言語の通常版と8軸の統合版が、全131,072要素で保存済みfixtureと直接符号和に一致した。全256アドレスの基底を係数1・$p-1$で試したほか、全要素が $p-1$ の場合とゼロの場合も照合した。[C++実装](../cpp/matched.cpp) · [Rust計測入口](../examples/matched.rs) · [実行ログ](../results/raw/matched-cpp-rust-run.txt)

| 実装 | 再利用時の変換中央値（Q1–Q3） | 新規準備中央値 | 準備＋変換中央値 |
|---|---:|---:|---:|
| Rust 通常 | 189.417 (187.375–193.625) | 2.667 | 183.958 |
| Rust 統合 | 294.334 (291.375–298.541) | 3.417 | 297.125 |
| C++ 通常 | 132.500 (132.208–135.125) | 2.167 | 135.500 |
| C++ 統合 | 220.792 (217.792–226.584) | 2.209 | 223.833 |

単位は1バッチあたりµs。各方式31標本を3巡、計93標本。巡ごとに言語の順を交替した。新規準備に出力確保・初期化、1行scratch、必要な計画の作成を含めた。準備込みと再利用は別呼出しなので各中央値は加算できない。今回Rust通常版では準備込み中央値の方が小さかった。fixtureの読込、正解検査、ログ、破棄は時計の外。[生CSV](../results/raw/matched-cpp-rust.csv)

両言語ともscratchは1,024 bytes、入力と出力は各524,288 bytes。通常版は入力→scratch→出力の2転送と行ごとの標準代表検査を含む。統合版はバッチを検査し、scratchに入れる時点で位相を、出力時に位相・置換・スケールを適用する。C++の計画表は256 bytes。Rust既存の計画表は別スケジュール向けの置換も含め1,024 bytes。監視で観測した最大RSSは4,704 KiB。[実行ログ](../results/raw/matched-cpp-rust-run.txt)

Apple M4 Pro、macOS 26.6.2 (25G83)、単一スレッド。Rust 1.100.0の標準release、Apple Clang 21.0.0 (`clang-2100.1.1.101`) の `-std=c++20 -O3 -DNDEBUG -Wall -Wextra -Werror`。このビルドではC++が対応するRust版より短く、両言語で通常WHTが最速だった。ループや入力検査の実装、コンパイラ、生成コードが異なるため、言語一般の性能差はこの比較から判断できない。C++の逆変換・上流の疎テンプレート・他環境は未検証。[環境記録](../results/raw/matched-cpp-rust-env.txt)

```sh
python3 scripts/matched_cpp_rust.py --check
python3 scripts/matched_cpp_rust.py > target/matched-cpp-rust.csv
cargo test --locked --offline --release --all-targets
```

リポジトリのルートから実行する。外部パッケージは不要。各ビルドと各実行は60秒上限。実験プロセスにRSS監視を適用する。[ビルドと監視の入口](../scripts/matched_cpp_rust.py)
