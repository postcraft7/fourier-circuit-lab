# Fourier Circuit Lab

**新しいフーリエ変換の回路を、CPUで実行すると何が変わるのか？**

[English](README.md) · 日本語

OpenAIの2026年11月24日公開の[論文](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/paper.pdf)に着想を得た、独立した非公式の自作・再現研究です。NextFFTlab v0.2.0を参照し、有限体上のウォルシュ・アダマール変換（WHT）をRust/C++20で検証しました。OpenAIの公式実装ではありません。

## 実用分野では何を選ぶか

| 用途 | 現在の実測から判断できること |
|---|---|
| ストリーミング音声 | 今回のM4 ProではAccelerate/vDSPを選ぶ。2,048点・32チャンネル・倍精度で中央値 / p99は **0.235 / 0.302 ms**、Newton8混成は **0.998 / 1.197 ms**。どちらも精度基準に合格。 |
| 有限体WHT | 経路相殺は通常版の **1.55倍（Rust）／1.67倍（C++）**の時間。同じ作業領域に計画表が加わるため、この条件では通常WHTを選ぶ。 |
| フラグ集計 | 1,024×768件でマスクが密なら通常WHT、非ゼロが各8種類なら疎な直接集計が最速。4×5件では総当たりが最速。 |
| 画像の畳み込み | 1,024四方で同じカーネルを再利用する場合、7×7はvImage **2.159 ms**、63×63は従来のvDSP 2D FFT **26.878 ms** が最速。 |

[音声の精度・処理期限・波形専用FIR](docs/AUDIO_BACKENDS.ja.md) · [画像・フラグ・再帰の採用判断](docs/WORKLOAD_STUDY.ja.md) · [当初の採用基準と根拠](docs/APPLICATION_DECISIONS.ja.md)

## 回路の検証で分かったこと

| 正確性 | 回路の削減 | 追加作業領域 |
| :--- | :--- | :--- |
| **131,072 / 131,072** 出力が厳密一致 | **24 → 8軸/行** | **約1 MiB → 1 KiB** |
| Python参照版・直接計算と照合 | NextFFTlab参照回路と経路相殺方式を比較 | 共有変換（18軸）と経路相殺（8軸）の比較 |

**新方式の冗長な計算は減らせました。しかし、実用速度では通常WHTが依然として優位です。** 論文の漸近的な回路上界を実現したわけではありません。

## 1. 速度とRAM：どの実装を選ぶか

![RustとC++20の通常WHT・経路相殺（8軸）の比較。両言語で通常WHTが速い](docs/figures/matched.ja.svg)

256点×512独立行、有限体の法は998,244,353。M4 Proの1スレッドで入出力コピーを含めて計測しました。

| メモリ内訳 | 通常WHT | 経路相殺（8軸） |
|---|---:|---:|
| 入力 / 出力 | 各512 KiB | 各512 KiB |
| 再利用作業バッファ | 1 KiB | 1 KiB |
| 追加計画表 | なし | Rust 1,024 B / C++ 256 B |

この条件では通常WHTを選ぶ方が速く、計画表も不要です。言語一般の優劣やプロセス全体のRAMを示す比較ではありません。

[速度・メモリの詳細](docs/CPP_BENCHMARK.ja.md) · [実測CSV](results/raw/matched-cpp-rust.csv)

## 2. 回路をどう改善したか

![参照回路24軸、共有変換18軸、経路相殺8軸。変換時間と追加作業領域の比較](docs/figures/phase4.ja.svg)

NextFFTlabを再現した回路は、1行あたり24回の軸変換を使います。複数の経路で途中結果を使い回す**共有変換（18軸）**に対し、**経路相殺（8軸）**では、符号が反対で打ち消し合う計算と重複する補助変換を実行前に取り除きます。この2方式を比べると、変換時間は0.894 → 0.296 ms、追加作業領域は1,050,624 → 1,024 Bでした。

ただし、通常WHTと同じ8軸に留まり、節約再帰の必要条件（8軸未満）を満たせませんでした。固定サイズで無駄を減らした結果で、一般のサイズでの再帰は検証していません。

[縮約の導出と実測](docs/PHASE4_ROUTING.md) · [再帰条件と限定的な下界](docs/LEVEL4_GATE.md) · [論文のゲートとCPUの違い](docs/FROM_GATES_TO_RUST.md)

別の有限体上の256点巡回DFT実験でも、出力は厳密に一致しました。ゲート数は通常のradix-2が **2,048**、論文の詰め込み1段が **105,534**、追加探索で子積も再帰させた6方式の最小が **163,130** だった。[巡回DFTの検証結果](docs/CYCLIC_EXACT.ja.md) · [準備込み・反復時の費用](docs/WORKLOAD_STUDY.ja.md)

## 3. どんな用途に使えるか

### 音声の周波数分析（複素FFT）

![48 kHz合成音のスペクトログラム。0.5秒で周波数が切り替わる](docs/audio-stft.svg)

論文由来の幾何Newton分解を8点部分変換として組み込んだ複素FFTで、通常FFTと同じピークを検出できました。処理時間は通常1.007 ms、混成版1.921 ms（90フレーム）。単体分解は64点で相対誤差5.76%に達しました。

**有限体WHTをそのまま音声FFTに適用したのではありません。** WHTと複素DFTは基底が異なります。一般の複素FFTでの高速化・安定性は未確認です。

[音声の精度・時間・メモリ](docs/AUDIO_STFT.ja.md)

[原音とラジオ風フィルターを聴き比べる（MP3）](docs/media/fourier-radio-ab.mp3) · [音声エフェクトの実験・ベンチマーク](docs/AUDIO_EFFECT.ja.md)

### 8ビットフラグの差分・相互作用

| 用途 | 結果 |
|---|---|
| 2群のフラグのXOR差分 | 総当たりと全256セルが一致。有効行APIで順変換2行と逆変換1行だけを処理。 |
| 全バイナリ特徴の相互作用 | 元から1バイトマスクなら、集計込み通常WHTは1.016 → 0.267 ms（8フィールド入力との比較） |

後者は512グループ・各2,048件の合成入力。後からパックする費用は別途必要です。いずれも通常WHTに対する新方式の速度優位を示すものではありません。

[音声とフラグ差分の2例](docs/TWO_APPLICATIONS.ja.md) · [入力形式別ベンチマーク](docs/USE_CASES.md)

## 4. 自分で確かめる

リポジトリのルートで実行してください。Rust/Cargo、C++20対応の`clang++`、Python 3が必要です。実行スクリプトは`clang++`を呼び、記録されたRust版は1.100.0です。上流リポジトリや外部crate・Pythonパッケージは不要です。

```sh
python3 scripts/matched_cpp_rust.py --check
python3 scripts/matched_cpp_rust.py > target/matched-cpp-rust.csv
cargo test --locked --offline --release --all-targets
```

正しさの基準は実行時間ではなく、出力の厳密一致です。

用途別の派生指標と保存済み標本の整合性は、Pythonだけで確認できます。

```sh
python3 scripts/check_application_results.py
```

<a name="phase-4-の追試"></a>
<a name="rust-を再現する"></a>
<a name="上流pythonの再現"></a>
<a name="論文pdfの再取得"></a>

**[全実験の再現手順・上流Python環境・固定版情報](REPRODUCE.ja.md)**

## 5. 実測データと検証方法

| 知りたいこと | 資料 |
|---|---|
| 速度と演算数の全記録 | [ベンチマーク](docs/BENCHMARK_REPORT.md) |
| 論文・Leanとの対応と許諾 | [論文分析](docs/PAPER_ANALYSIS.md) |
| 実装の構造 | [アーキテクチャ](docs/ARCHITECTURE.md) |
| 生データ | [results/raw/](results/raw/) |

<a name="ソースと成果物"></a>
<a name="入出力形式と用途"></a>
<a name="2行の混合による再帰条件の検証"></a>

## 引用・謝辞・ライセンス

OpenAI. *The logarithmic exponent of finite Fourier transforms*. プレプリント、2026年11月24日。[固定版の論文](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/paper.pdf) · [Lean形式化の対象範囲](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/lean/docs/379.md)

論文、原稿ソース、Lean資料を公開したOpenAIの著者の皆さま、再現可能なPython実装とその限界を公開した[so-s1m0nとNextFFTlabの貢献者の皆さま](https://github.com/so-s1m0n/NextFFTlab/tree/cf5de0a83461a0df993ef98908bdf969f246dc2f)に感謝します。定理を引用する場合は原論文、本リポジトリの実装・実測を引用する場合は本リポジトリを区別してください。[引用メタデータ](CITATION.cff)

本プロジェクトの独自部分は [Apache-2.0](LICENSE)。第三者資料には[元のライセンスと表示](THIRD_PARTY_NOTICES.md)が適用されます。[NOTICE](NOTICE)
