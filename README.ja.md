# Fourier Circuit Lab

**新しいフーリエ変換の理論は、実際のCPUと製品設計で何を変えるのか？**

[English](README.md) · 日本語

OpenAIの[2026年11月24日プレプリント](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/paper.pdf)に着想を得た独立・非公式の実験。NextFFTlab v0.2.0を参照し、Rust / C++20で実装した厳密演算と浮動小数点の処理をApple M4 ProとAMD Ryzen 7 5825Uで検証しています。

**現在の結論：** 両機種で試した音声Newton8混成と経路相殺WHTは、同じ出力を返す従来方式に勝てませんでした。画像ではFFT畳み込み・タイル分割・実数格納による大きな実利を確認しましたが、新理論の漸近構成の効果とは区別します。

| 実測環境 | 音声の最速方式 | 画像の検証範囲 |
|---|---|---|
| macOS / Apple M4 Pro | Accelerate/vDSP | vImage・全画面FFT・タイル実数FFT・2D Newton混成 |
| Windows / AMD Ryzen 7 5825U | FFTW 3.3.11 | OpenCV filter2D・明示的DFT・C++空間ループ・FFTWタイル実数FFT |

両機種とも1スレッド。CPU・OS・コンパイラ・ライブラリが異なるため、CPU単体の優劣は判定しません。

[音声](#audio) · [画像](#images) · [フラグ集計](#flags) · [理論と限界](#theory) · [再現手順](#reproduce) · [Windows全実測](docs/WINDOWS_BENCHMARK.ja.md)

<a name="audio"></a>

## 1. 音声 — 必要な出力で処理方式を選ぶ

![両環境の音声FFTバックエンドのp50とp99](docs/figures/platform-audio.ja.svg)

**スペクトル＋処理後波形を返すなら、MacはvDSP、WindowsはFFTW。** 2,048点・32チャンネル・倍精度のNewton8混成は、各環境の最速方式の4.25倍／4.57倍の中央値でした。両機種とも精度18条件がすべて合格し、76,800ブロックの期限超過はそれぞれ0回。10.667 msはこの条件のホップ期限であり、実機往復遅延や最大チャンネル数は未測定です。

波形だけを返す別要件（同一513タップFIR）でもFFT overlap-saveが反復時に有利でした。Macは直接法6.417 → FFT 0.917 µs/ホップ、Windowsは21.100 → 2.100 µs/ホップ。ただし、両環境ともFFTの準備費用は大きくなります。

[Macの音声・精度・FIR](docs/AUDIO_BACKENDS.ja.md) · [Windowsの音声・FIR](docs/WINDOWS_BENCHMARK.ja.md#audio-with-fftw) · [原音とラジオ風処理の聴き比べ](docs/media/fourier-radio-ab.mp3) · [初期STFT](docs/AUDIO_STFT.ja.md)

<a name="images"></a>

## 2. 画像 — カーネルの大きさとメモリで選ぶ

### 全画面方式の比較：macOS / Windows

![両環境の全画面画像畳み込み時間](docs/figures/platform-image.ja.svg)

Windowsの1,024四方・幅63ではOpenCV `filter2D` が25.335 ms、明示的DFTが54.855 ms、C++空間ループが407.643 ms。filter2Dは大きなカーネルで内部的にDFTを使う場合があり、常に空間法とは限りません。128・512四方の幅63では明示的DFTが最速。両OpenCV方式は全画素照合に合格し、計時はPython呼び出しを含みます。

[Windows全サイズ・初回費用・メモリ](docs/WINDOWS_BENCHMARK.ja.md#image-convolution-with-opencv) · [Macの初回比較](docs/WORKLOAD_STUDY.ja.md#image-convolution)

### macOSとWindowsの2D Newton混成・タイル最適化

![FFTタイルを256四方に揃えたときの、カーネル幅と画像1枚の処理時間](docs/figures/image-hybrid-crossover.ja.svg)

Newton8混成を**画像の行・列の両方**に組み込みました。M4 Proで1,024四方、63四方のカーネルを再利用したときは、空間直接法 **194.79 ms/枚**、混成 **27.92 ms**、通常Rust radix-2 **19.60 ms**、実数vDSP **7.88 ms**。3つのFFTは同じ256四方タイルです。カーネル幅13種類で方式ごとの最速タイルを比べると、空間法を追い越す区間は実数vDSPで7～9画素、混成で19～21画素でした。同じタイルの通常Rustと混成を比べた64条件では、すべて通常Rustが速く、数値データも320 B少なく済みました。

![4タイルの境界におけるNewton8の実出力と、厳密な空間畳み込みとの差の拡大](docs/figures/image-hybrid-output.ja.svg)

パディングで選択が逆転する例もあります。963四方に幅63を適用すると、タイル混成は **19.37 ms・7.598 MiB**、従来の全画面・全複素vDSPは **26.87 ms・71.090 MiB** でした。同じタイルを実数vDSPに与えると **5.59 ms・7.590 MiB** で済みます。メモリは呼び出し側の入出力を含む数値データ量です。

Ryzen 7 5825Uでは、同じ1,024四方・63四方カーネル・256四方タイルで、FFTWが **10.51 ms/枚**、通常Rust radix-2が **37.21 ms**、Newton-8混成が **49.19 ms** でした。1,024四方の再利用時ではカーネル幅11から13の間で最速方式がOpenCV `filter2D` からタイルFFTWに変わりました。タイル方式は最初の全画面方式比較とは別のセッションで計測しています。

[M4 Proの混成実測・メモリ上限・逆転条件](docs/IMAGE_HYBRID.ja.md) · [Ryzen 7 5825UでのFFTW・OpenCV比較](docs/IMAGE_HYBRID_WINDOWS.ja.md)

<a name="flags"></a>

## 3. フラグ集計 — 件数・分布・必要な出力で選ぶ

![両機種の4種類のXOR集計における最速方式](docs/figures/platform-flags.ja.svg)

両機種で同じ判断になりました。極小・小規模は総当たり、各8マスクの疎な入力は疎集計、密な1,024×768件は通常WHT。経路相殺の有効行APIは1,024行から3行へ改善しましたが、密な条件で通常WHTを上回っていません。ネイティブ1バイトマスクから37係数だけを返す場合、32件では直接集計、2,048件ではWHTが両機種で有利でした。

[Macの全方式・37係数・件数上限](docs/WORKLOAD_STUDY.ja.md#flag-counts) · [Windowsのフラグ・WHT](docs/WINDOWS_BENCHMARK.ja.md#exact-wht-and-flag-counts)

<a name="theory"></a>

## 4. 理論 — どこまで実装・検証したか

原論文が示すのは、有限アーベル群のフーリエ変換の厳密な二入力線形ゲート数について、任意の $\varepsilon>0$ で $O_\varepsilon(n(\log n)^{1/2+\varepsilon})$ という漸近上界です。通常のFFT/WHTの $O(n\log n)$ と異なりますが、ゲート数はCPU命令・メモリ転送・丸め誤差・製品の処理時間と同じ尺度ではありません。今回の実装は下表の限定された構成です。

| 対象 | 確認済み | 未達・未検証 |
|---|---|---|
| 有限体WHT | 固定データ131,072出力の厳密一致、24→8軸/行、実験方式間で作業領域約1 MiB→1 KiB | 通常の8軸未満、節約再帰、通常WHTに対する省メモリ |
| 複素巡回DFT | 幾何Newton分解の8点葉を、音声と画像畳み込みの行・列両方の順変換に組み込む | 漸近的高速構成全体、実用精度での大きな葉 |
| 有限体巡回DFT | 詰め込み8候補で全256基底が厳密一致 | 通常radix-2より少ないゲート数、CPU速度優位 |

![両環境で通常WHTと経路相殺を比較](docs/figures/platform-wht.ja.svg)

24→8軸化は再現回路内部の冗長経路削減であり、通常WHTも8軸です。両機種・両言語で経路相殺は通常WHTより遅く、同じ作業行1 KiBに加えて計画表を要しました。[軸数・作業領域の詳細図](docs/figures/phase4.ja.svg)

[同条件WHT比較](docs/CPP_BENCHMARK.ja.md) · [縮約の導出](docs/PHASE4_ROUTING.md) · [再帰条件](docs/LEVEL4_GATE.md) · [ゲートとCPUの違い](docs/FROM_GATES_TO_RUST.md) · [巡回DFTの有界探索](docs/WORKLOAD_STUDY.ja.md#recursion-screen)

<a name="reproduce"></a>

## 5. 自分で確かめる

**保存値の検証（両環境）** — Git履歴を含むチェックアウトで、リポジトリのルートから実行。新規計測は不要です。

```sh
python scripts/check_application_results.py
node scripts/application_figures.mjs --check
```

macOSではPythonコマンドが `python3` の場合があります。Node.jsは任意の図の照合・再生成のみ（再生成は `--write`、npm依存なし）。

| 新たに計測する環境 | 手順 |
|---|---|
| macOS / Accelerate | [ビルド・全実験・追試](REPRODUCE.ja.md) |
| Windows / FFTW・OpenCV | [ライブラリ導入・PowerShell手順](docs/WINDOWS_BENCHMARK.ja.md#reproduce-on-windows) |

[生データ](results/raw/) · [派生指標](results/derived/) · [実装アーキテクチャ](docs/ARCHITECTURE.md) · [初回採用レビュー（履歴）](docs/APPLICATION_DECISIONS.ja.md) · [論文分析](docs/PAPER_ANALYSIS.md) · [初期ベンチマーク](docs/BENCHMARK_REPORT.md)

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
