# 有限体上の新しいフーリエ変換の再現研究

[English](README.md) · 日本語

本プロジェクトは、OpenAIが2026年11月24日に公開した論文『The logarithmic exponent of finite Fourier transforms』の一部を、自作コードで再現し検証する独立プロジェクトです。OpenAIの公式実装ではなく、同社の承認を示すものでもありません。

長さ256の独立な512行に対し、NextFFTlab v0.2.0 の二進テンプレートを Rust で実装した。各値は $\mathbb F_{998244353}$ の標準代表であり、行順はラベル、ラベル内の行、自然二進順のアドレスである。128本ずつの4ブロックは同じ入力の複製ではなく、異なるデータを運ぶ。

Apple M4 Pro で通常WHTは **0.188 ms**、新方式の元の16段版は **18.772 ms**、上流相当の疎4段版は **1.078 ms**、ラベル間で計算を共有する4段版は **0.898 ms**（各512行の変換時間中央値）。固定ケースで **Level 3** に到達した。独立な直接計算との一致、上流Pythonとの差、再帰に必要な条件を各報告に記載した。

- [論文のゲートからRustの実測まで：何が減って、何が残ったか](docs/FROM_GATES_TO_RUST.md) · [English](docs/FROM_GATES_TO_RUST.en.md)
- [計測結果・演算数・判定](docs/BENCHMARK_REPORT.md)
- [論文とLeanの解析・原資料の版と許諾](docs/PAPER_ANALYSIS.md)
- [実装の構造・メモリ配置](docs/ARCHITECTURE.md)
- [実験記録と次の判定条件](docs/RESEARCH_LOG.md)

## 実装を選ぶ基準：速度とRAM

M4 Pro・1スレッドで、両言語とも同じ有限体の256点×512独立行を変換し、全出力が一致した。計時には行の入出力コピーを含む。各方式とも入力512 KiB、出力512 KiB、再利用する作業領域1 KiB。計画表は別に数える。

| 実装 | 通常WHTの中央値 | 8軸統合版の中央値 | 統合版の追加計画表 |
|---|---:|---:|---:|
| Rust | **189.4 µs** | 294.3 µs（所要時間1.55倍） | 1,024 B |
| C++20 | **132.5 µs** | 220.8 µs（所要時間1.67倍） | 256 B |

- **この条件の実用なら通常WHT。** どちらの言語でも速く、追加の計画表も不要。言語一般の速度差を示すものではない。
- **論文の構成を研究するなら、旧共有版より統合版。** 別のRust比較では作業領域を1,050,624 B→1,024 B、中央値を0.894→0.296 msに削減した。RAMが減った相手は旧共有版であって、**通常WHTではない**。ここでのRAMは明示的なバッファの大きさで、プロセス全体の使用量とは別。
- **従来の複素FFTとの比較は別。** 今回の比較相手は有限体上の足し引きを使う古典WHT。複素FFTは出力の基底が異なり、通常は複素回転係数を使う。一般の複素FFTの速度、RAM、数値誤差は未測定。

[同条件の速度・メモリ内訳](docs/CPP_BENCHMARK.ja.md) · [相殺による作業領域削減](docs/PHASE4_ROUTING.md)

## クイックスタート：ビルドとオフライン検証

リポジトリのルートで実行。Apple SiliconのmacOS、Rust/Cargo 1.100.0（Rust 2024 edition）、Apple Clang 21（C++20）、Python 3で確認しました。上流のチェックアウトや外部crate、追加Pythonパッケージは不要です。

```sh
cargo build --locked --offline --release --bin fft_research
cargo test --locked --offline --release --all-targets
python3 scripts/matched_cpp_rust.py --check
python3 scripts/matched_cpp_rust.py > target/matched-cpp-rust.csv
```

1〜2行目はRustのビルドとテスト。3行目はRustとC++20をビルドし、全131,072出力を同梱の照合データと独立な直接計算に突き合わせます。基底・境界値も確認します。4行目は比較ベンチマークの全標本をCSVに保存します。再現確認の基準は出力の厳密一致で、実行時間の一致ではありません。

C++だけビルド・検証する場合：

```sh
mkdir -p target/release/examples
clang++ -std=c++20 -O3 -DNDEBUG -Wall -Wextra -Werror cpp/matched.cpp -o target/release/examples/matched-cpp
python3 scripts/bounded.py --seconds 60 -- target/release/examples/matched-cpp --check
```

## 音声DSPの例

48 kHzの合成音をSTFTに通し、通常FFTと8点の幾何Newton分解を組み込んだハイブリッドを比較した。有限体WHTと複素DFTの基底の違い、精度、処理時間、再現手順を記載した。[日本語の実験報告](docs/AUDIO_STFT.ja.md) · [English](docs/AUDIO_STFT.md)

[2つの応用例](docs/TWO_APPLICATIONS.ja.md)に、128点の音声での精度診断と、8-bitフラグの全交差ペアを有限体WHTで数える例を追加した。[English](docs/TWO_APPLICATIONS.md)

## Rust / C++20 の同条件比較

512行×256点を、同じ1 KiBの作業領域と2回の行転送で計測した。C++20版のビルド・照合・計測は `python3 scripts/matched_cpp_rust.py`。両言語の直接和・基底・境界値を確認するだけなら `--check`。[実測結果と再現手順](docs/CPP_BENCHMARK.ja.md) · [公開用英語要約](docs/PUBLIC_SUMMARY_DRAFT.en.md)

## 2行の混合による再帰条件の検証

[採否条件・探索範囲・階数下界・再現手順](docs/LEVEL4_GATE.md) と [公開用要約の草稿](docs/PUBLIC_SUMMARY_DRAFT.md)。

## 入出力形式と用途

[8個のバイナリ特徴の全相互作用](docs/USE_CASES.md)で、整数ヒストグラム・既存マスク・8フィールド入力を同一の出力契約で比較した。[再現手順](results/USE_CASES_REPRODUCTION.md)

## Phase 4 の追試

上流の4ラベル間の相殺と補助軸の自乗を用いると、旧共有版の18軸/行を8軸/行にできた。512独立行の中央値は旧共有版0.894 ms、統合版0.296 ms、同時に測った通常WHTが0.173 ms。厳密な再帰条件に届かず、この仮説はここで打ち切った。[導出・計数・正確性・測定](docs/PHASE4_ROUTING.md)

```sh
cargo test --locked --offline --release --all-targets
cargo build --locked --offline --release --bin fft_research
python3 scripts/bounded.py --seconds 60 -- target/release/fft_research --phase4
python3 scripts/bounded.py --seconds 15 -- .venv/bin/python scripts/phase4_symbolic.py
python3 scripts/bounded.py --seconds 15 -- python3 scripts/phase4_accounting.py --csv results/raw/rust-release.csv --csv results/raw/phase4-release.csv
```

記号監査は下記の固定版Python checkoutを使う。Rustのビルド・テスト・ベンチは単独で実行できる。会計スクリプトは保存済みのCSV・JSONを検算する。

## Rust を再現する

Macのプロジェクトルートで実行する。依存crateは0件。Rust/Cargo 1.100.0、edition 2024、release標準設定で検証した。保存済みの照合データを使うため、Rust側の再現にはネットワークや上流Python環境を要しない。

```sh
cargo test --locked --offline --all-targets --release
cargo run --locked --offline --release --example repair
cargo build --locked --offline --release --bin fft_research
python3 scripts/bounded.py --seconds 60 -- target/release/fft_research
python3 scripts/recursion_gate.py
```

ベンチは標準出力にCSVを出す。1標本の通常WHT、全方式で512行と2,048行を測る。詳細は [生CSV](results/raw/rust-release.csv)。`scripts/bounded.py` はMac上の単一実験プロセスを監視し、壁時計時間とRSSに停止条件を適用する。実験のメモリ予算は1 GiB。RSS観測間隔は約0.1秒で、停止線を900 MiBに置いた。観測式のガードのため、固定形状から事前に計算したバッファ上限も併用した。

## 上流Pythonの再現

この作業コピーでは `references/NextFFTlab` と `.venv` を準備済み。新しい作業コピーでは次の手順でこの2つを用意する。既存フォルダへの再cloneは不要。固定コミットのソース、MITライセンス、H8データのApache-2.0個別NOTICEを確認してから実行する。依存環境は [requirements](references/python-requirements.txt) に固定した。

```sh
git clone --depth 1 --branch v0.2.0 https://github.com/so-s1m0n/NextFFTlab.git references/NextFFTlab
test "$(git -C references/NextFFTlab rev-parse HEAD)" = cf5de0a83461a0df993ef98908bdf969f246dc2f
python3.12 -m venv .venv
.venv/bin/python -m pip install --only-binary=:all: -r references/python-requirements.txt
```

次のコマンドはプロジェクトルートから実行する。再測定のログは別のファイル名で保存できる。

```sh
py="$PWD/.venv/bin/python"
python3 scripts/bounded.py --seconds 150 --cwd references/NextFFTlab -- "$py" -m pytest -q -p no:cacheprovider
python3 scripts/bounded.py --seconds 45 -- "$py" scripts/python_oracle.py fixture
for variant in classical baseline compact; do
  python3 scripts/bounded.py --seconds 120 --cwd references/NextFFTlab -- "$py" -m nextfft_lab.bench_optimization --variant "$variant" --repeats 3
  python3 scripts/bounded.py --seconds 180 -- "$py" scripts/python_matched.py "$variant"
done
python3 scripts/bounded.py --seconds 120 -- "$py" scripts/python_oracle.py profile
python3 scripts/python_counts.py
```

fixture生成は同一seedの2ファイルを再生成する。各ファイルは524,288 bytes、little-endian u32。SHA-256は入力 `c0a172d86bab16265f0fe92e32d55a006de788d0bb71dc177950cb8390ef81ad`、出力 `ce35435a0a4b7dcbfaf418ac965607678000d12e903d0fa3e0d64a876673c574`。試験は出力を全要素で比較する。

## 論文PDFの再取得

参照用に保存したPDFは上流コミットから再取得できる。SHA-256を原資料と照合する。

```sh
curl --max-time 30 -fsSL https://raw.githubusercontent.com/openai/math/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/paper.pdf -o references/paper.pdf
shasum -a 256 references/paper.pdf
```

期待値は `275bf75a814d5dcffb57ee906e5b7b90d817fbfb0eef66dfd89940b118047523`。

## ソースと成果物

`src/lib.rs` が直接和・通常WHT・逆変換・演算計数、`src/square.rs` が固定テンプレート3方式、`src/main.rs` が測定入口。`tests/exact.rs` が独立検証、`examples/repair.rs` が非ゼロ例外を実際に訂正する小例。論文・上流コードの許諾は [参照記録](docs/PAPER_ANALYSIS.md) と `references/` に保存した。研究はこのローカルリポジトリ内で実施した。


## 引用・謝辞・ライセンス

OpenAI. *The logarithmic exponent of finite Fourier transforms*. プレプリント、2026年11月24日。[固定版の論文](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/paper.pdf) · [Lean形式化の対象範囲](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/lean/docs/379.md)

論文、原稿ソース、Lean資料を公開したOpenAIの著者の皆さま、再現可能なPython実装とその限界を公開した[so-s1m0nとNextFFTlabの貢献者の皆さま](https://github.com/so-s1m0n/NextFFTlab/tree/cf5de0a83461a0df993ef98908bdf969f246dc2f)に感謝します。定理を引用する場合は原論文、本リポジトリの実装・実測を引用する場合は本リポジトリを区別してください。[引用メタデータ](CITATION.cff)

本プロジェクトの独自部分は [Apache-2.0](LICENSE)。第三者資料には[元のライセンスと表示](THIRD_PARTY_NOTICES.md)が適用されます。[NOTICE](NOTICE)
