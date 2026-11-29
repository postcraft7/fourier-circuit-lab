# 実験の再現手順

[概要](README.ja.md) · [English](REPRODUCE.md)

**最新CPUの実機計測。** Mac #15は汎用実数・複素FFT/IFFT・バッチ・多次元・畳み込み、Ryzen #16は新しいAVX2/FMA版を#15・RealFFT・FFTW MEASUREと比較。過去の計時は記録済みの実装とハーネスを使い、現行mainでの再計測は新規結果として扱う。

- [Mac #15の再現手順](docs/GENERAL_FFT.ja.md#測定と再現)
- [Windows #16の再現手順・FFTW設定・出力直書き追試](docs/GENERAL_FFT.ja.md#ryzen-windows)

図の検証コマンドは両機種の生標本を再集計し、公開CSV全296行と照合する（新規実機計時不要）。

PR #14とPR #11の実数FFTをWindowsでもmacOSでも同一のスクリプトで測れます。任意長の測定、WHTの軸順序探索、M4 Proの実機カウンタも収録しています。[サイズ別測定の再現手順](docs/TRANSFORM_RANGE.ja.md#再現とwindows実測)

Metalの一括変換をApple Siliconで再測定できます。保存した全標本の照合はWindowsを含む各OSでPythonから実行できます。[GPU測定と検証のコマンド](docs/METAL_STUDY.ja.md#再現)

PR #11公開時の測定を再現するには、当時の手順を使います。[順変換・音声・画像・WHTの測定手順](docs/FFT_DATAFLOW.ja.md#再現)

Windowsネイティブのビルド、ライブラリの準備、再計測は[Windows版の再現手順](docs/WINDOWS_BENCHMARK.ja.md#reproduce-on-windows)を参照してください。

<a name="クイックスタートビルドとオフライン検証"></a>

## macOSクイックスタート：ビルドとオフライン検証

最適化FFT・実用処理の計時、精度照合、比較ライブラリの実行は[Phase 5の再現手順](docs/PHASE5.ja.md#測定条件と再現)にまとめています。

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

## 用途別の採用判断を追試する

保存済み結果から図を再生成・照合する場合は、任意でNode.js（npm依存なし）を使用します。画像fixtureは整数の直接和で再生成し、保存済みチェックサムに照合します。生データや性能値は更新しません。

```sh
node scripts/application_figures.mjs --check
# Metalの保存済み計測値を検証（GPU不要）
python3 scripts/metal_study.py verify
# 図を再生成する場合
node scripts/application_figures.mjs --write
```

一括検査は `python3 scripts/check_application_results.py`。既存値と今回の標本をPython 3で照合する。次のコマンドは各実験の精度判定・集計・計測元ソースのハッシュを照合する。計測後に変更されたソースは当時のコミットから参照するため、計測時の履歴を含むGitチェックアウトを使う。macOS用の実験はmacOSで `--run` を指定すると、付属SDKとオフラインRustで新しい標本を `target/` に出力する。Windowsの再計測は[Windows版の再現手順](docs/WINDOWS_BENCHMARK.ja.md#reproduce-on-windows)に従う。各ネイティブ実行は60秒を上限とし、RSSを監視して900 MiBで停止する。[音声・精度の条件](docs/AUDIO_BACKENDS.ja.md) · [画像・フラグ・再帰の条件](docs/WORKLOAD_STUDY.ja.md) · [2D Newton混成と逆転条件](docs/IMAGE_HYBRID.ja.md)

```sh
python3 scripts/audio_backend_study.py --check
python3 scripts/audio_limits.py --check
python3 scripts/workload_study.py --check
python3 scripts/image_hybrid_study.py --check
python3 scripts/windows_benchmark.py --check
```

macOSでの画像の新規計測は `python3 scripts/image_hybrid_study.py --run`。Windowsでは[画像タイル比較の再現手順](docs/IMAGE_HYBRID_WINDOWS.ja.md#reproduce-on-windows)を参照する。保存済みの計測から同じカーネルで4枚、明示領域16 MiBという条件で比較する場合は `python3 scripts/image_choice.py --side 1024 --kernel 63 --images 4 --memory-mib 16` を実行し、Ryzenの結果には `--platform windows` を追加する。

## 音声とフラグ差分の再現例

48 kHzの合成音を短い区間に分け、通常FFTと、8点の幾何Newton分解を組み込んだFFTで周波数の変化を調べました。有限体WHTと複素DFTの違い、精度と処理時間、再現手順を報告にまとめています。[日本語の実験報告](docs/AUDIO_STFT.ja.md) · [English](docs/AUDIO_STFT.md)

[2つの応用例](docs/TWO_APPLICATIONS.ja.md)では、128点の音声で丸め誤差が増える過程を調べます。もう一つの例では、2群の8ビットフラグから全組み合わせの差分を、有限体WHTで数えます。[English](docs/TWO_APPLICATIONS.md)

## Rust / C++20 の同条件比較

512行×256点の入力に対し、両方式とも作業用バッファ1 KiBを使い、行の読み込みと書き出しを含めて測りました。ビルドから照合、計測まで実行するには `python3 scripts/matched_cpp_rust.py` を使います。直接計算との一致や基底・境界値の確認だけなら、`--check` を付けてください。[実測結果と再現手順](docs/CPP_BENCHMARK.ja.md)

## 2行の混合による再帰条件の検証

[採否条件・探索範囲・階数下界・再現手順](docs/LEVEL4_GATE.md)。

## 入出力形式と用途

[8個のバイナリ特徴の全相互作用](docs/USE_CASES.md)で、整数ヒストグラム・既存マスク・8フィールド入力を同一の出力契約で比較した。[再現手順](results/USE_CASES_REPRODUCTION.md)

## Phase 4 の追試

上流の4ラベル間の相殺と補助軸の自乗を用いると、途中結果を使い回す共有変換を、18軸/行から経路相殺の8軸/行へ減らせた。512独立行の中央値は共有変換0.894 ms、経路相殺0.296 ms、同時に測った通常WHTが0.173 ms。厳密な再帰条件に届かず、この仮説はここで打ち切った。[導出・計数・正確性・測定](docs/PHASE4_ROUTING.md)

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

上流Python版も再現する場合は、次の手順で `references/NextFFTlab` と `.venv` を用意します。同じ版の作業コピーがあれば、取り直す必要はありません。固定コミットのソース、MITライセンス、H8データのApache-2.0個別NOTICEを確認してから実行する。依存環境は [requirements](references/python-requirements.txt) に固定した。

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
