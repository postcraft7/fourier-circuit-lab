# Fourier Circuit Lab

**新しいフーリエ変換の理論は、実際のCPUと製品設計で何を変えるのか？**

[English](README.md) · 日本語

OpenAIの[2026年11月24日プレプリント](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/paper.pdf)に着想を得た独立・非公式の実験。NextFFTlab v0.2.0を参照し、Rust / C++20で実装した厳密演算と浮動小数点の処理をApple M4 ProとAMD Ryzen 7 5825Uで検証しています。

**現在の結論。** M4 Proで測った密なWHTと音声処理では従来の変換が最速でした。画像のNewton混成は広いフィルターで空間畳み込みを追い越しますが、同じタイルを使う通常FFTはさらに速く、数値データも少なく済みます。いずれも論文の構成の一部を実装した結果です。

[音声](#audio) · [画像](#images) · [フラグ集計](#flags) · [理論と限界](#theory) · [再現手順](#reproduce)

[Ryzen 7 5825UでのWindowsネイティブ計測](docs/WINDOWS_BENCHMARK.ja.md)には、FFTWによる音声処理、OpenCVによる画像畳み込み、フラグ集計、同一条件のRust/C++ WHTを掲載しています。

<a name="audio"></a>

## 1. 音声 — 必要な出力で処理方式を選ぶ

![2,048点・32チャンネル・倍精度の音声処理。3方式のブロック時間中央値とp99](docs/figures/adoption-audio.ja.svg)

スペクトルと処理後の波形を同時に返すなら、**今回の条件ではvDSPを選ぶ**。精度18条件はすべて合格し、図の条件でNewton8混成はvDSPの4.25倍の中央値でした。10.667 msはホップの処理期限であって、実機の往復遅延ではありません。音声機器を接続した試験と最大チャンネル数の計測は未実施です。

波形だけを返す別の要件（同一513タップFIR）では、vDSPのFFT overlap-saveは0.917 µs/ホップ、時間領域直接FIRは6.417 µs/ホップ。FFT版の準備費用は大きくなります。

[音声ベンチマーク・精度限界・FIR](docs/AUDIO_BACKENDS.ja.md) · [原音とラジオ風処理の聴き比べ](docs/media/fourier-radio-ab.mp3) · [初期のSTFTデモ](docs/AUDIO_STFT.ja.md)

<a name="images"></a>

## 2. 画像 — カーネルの大きさとメモリで選ぶ

![FFTタイルを256四方に揃えたときの、カーネル幅と画像1枚の処理時間](docs/figures/image-hybrid-crossover.ja.svg)

Newton8混成を**画像の行・列の両方**に組み込みました。1,024四方、63四方のカーネル再利用時は、空間直接法 **194.79 ms/枚**、混成 **27.92 ms**、通常Rust radix-2 **19.60 ms**、実数vDSP **7.88 ms**。3つのFFTは同じ256四方タイルです。カーネル幅13種類で方式ごとの最速タイルを比べると、空間法を追い越す区間は実数vDSPで7～9画素、混成で19～21画素でした。同じタイルの通常Rustと混成を比べた64条件では、すべて通常Rustが速く、数値データも320 B少なく済みました。

![4タイルの境界におけるNewton8の実出力と、厳密な空間畳み込みとの差の拡大](docs/figures/image-hybrid-output.ja.svg)

パディングで選択が逆転する例もあります。963四方に幅63を適用すると、タイル混成は **19.37 ms・7.598 MiB**、従来の全画面・全複素vDSPは **26.87 ms・71.090 MiB** でした。同じタイルを実数vDSPに与えると **5.59 ms・7.590 MiB** で済みます。メモリは呼び出し側の入出力を含む数値データ量です。

[混成の実測・メモリ上限・逆転条件](docs/IMAGE_HYBRID.ja.md) · [初回の空間法・全画面FFT比較](docs/WORKLOAD_STUDY.ja.md#image-convolution)

<a name="flags"></a>

## 3. フラグ集計 — 件数・分布・必要な出力で選ぶ

![4種類の入力に対する厳密なXOR差分256セルの方式別時間](docs/figures/adoption-flags.ja.svg)

小さい2群は総当たり、各8マスクの疎な分布は疎法、1,024×768件の密な分布は通常WHTが最速。経路相殺APIは以前の1,024行から有効3行だけに改善しましたが、密な条件でも通常WHTより高速にはなっていません。必要出力を37係数に限る場合、32件では直接集計、2,048件では通常WHTからの抽出が有利でした。

[フラグ集計・37係数・件数上限](docs/WORKLOAD_STUDY.ja.md#flag-counts)

<a name="theory"></a>

## 4. 理論 — どこまで実装・検証したか

原論文が示すのは、有限アーベル群のフーリエ変換の厳密な二入力線形ゲート数について、任意の $\varepsilon>0$ で $O_\varepsilon(n(\log n)^{1/2+\varepsilon})$ という漸近上界です。通常のFFT/WHTの $O(n\log n)$ と異なりますが、ゲート数はCPU命令・メモリ転送・丸め誤差・製品の処理時間と同じ尺度ではありません。今回の実装は下表の限定された構成です。

| 対象 | 確認済み | 未達・未検証 |
|---|---|---|
| 有限体WHT | 固定データ131,072出力の厳密一致、24→8軸/行、実験方式間で作業領域約1 MiB→1 KiB | 通常の8軸未満、節約再帰、通常WHTに対する省メモリ |
| 複素巡回DFT | 幾何Newton分解の8点葉を、音声と画像畳み込みの行・列両方の順変換に組み込む | 漸近的高速構成全体、実用精度での大きな葉 |
| 有限体巡回DFT | 詰め込み8候補で全256基底が厳密一致 | 通常radix-2より少ないゲート数、CPU速度優位 |

![再現回路の軸数・時間・作業領域と通常WHTの比較](docs/figures/phase4.ja.svg)

24→8軸化は再現した回路から冗長な経路を取り除いた成果です。通常WHTも8軸であり、コピー条件を揃えたRust・C++測定でも経路相殺は遅く、同じ1 KiBの作業行に加えて計画表を要しました。

[同条件WHT比較](docs/CPP_BENCHMARK.ja.md) · [縮約の導出](docs/PHASE4_ROUTING.md) · [再帰条件](docs/LEVEL4_GATE.md) · [ゲートとCPUの違い](docs/FROM_GATES_TO_RUST.md) · [巡回DFTの有界探索](docs/WORKLOAD_STUDY.ja.md#recursion-screen)

<a name="reproduce"></a>

## 5. 自分で確かめる

リポジトリのルートで実行します。保存値の照合はPython 3のみ、ビルドにはRust/CargoとC++20対応clang++が必要です。

```sh
python3 scripts/check_application_results.py
cargo test --locked --offline --release --all-targets
python3 scripts/matched_cpp_rust.py --check
```

図の照合・再生成は任意でNode.jsのみ（npm依存なし）：`node scripts/application_figures.mjs --check`（再生成は `--write`）。新しい実機ベンチマークは行いません。

[全再現手順](REPRODUCE.ja.md) · [生データ](results/raw/) · [派生指標](results/derived/) · [実装アーキテクチャ](docs/ARCHITECTURE.md) · [初回の採用レビュー（履歴）](docs/APPLICATION_DECISIONS.ja.md) · [論文分析](docs/PAPER_ANALYSIS.md) · [初期ベンチマーク](docs/BENCHMARK_REPORT.md)

<a name="phase-4-の追試"></a>
<a name="rust-を再現する"></a>
<a name="上流pythonの再現"></a>
<a name="論文pdfの再取得"></a>
<a name="ソースと成果物"></a>
<a name="入出力形式と用途"></a>
<a name="2行の混合による再帰条件の検証"></a>

## 引用・謝辞・ライセンス

OpenAI. *The logarithmic exponent of finite Fourier transforms*. プレプリント、2026年11月24日。[固定版の論文](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/paper.pdf) · [Lean形式化の対象範囲](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/lean/docs/379.md)

論文、原稿ソース、Lean資料を公開したOpenAIの著者の皆さま、再現可能なPython実装とその限界を公開した[so-s1m0nとNextFFTlabの貢献者の皆さま](https://github.com/so-s1m0n/NextFFTlab/tree/cf5de0a83461a0df993ef98908bdf969f246dc2f)に感謝します。定理を引用する場合は原論文、本リポジトリの実装・実測を引用する場合は本リポジトリを区別してください。[引用メタデータ](CITATION.cff)

本プロジェクトの独自部分は [Apache-2.0](LICENSE)。第三者資料には[元のライセンスと表示](THIRD_PARTY_NOTICES.md)が適用されます。[NOTICE](NOTICE)
