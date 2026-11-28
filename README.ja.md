# Fourier Circuit Lab

**新しいフーリエ変換の理論は、実際のCPUと製品設計で何を変えるのか？**

[English](README.md) · 日本語

OpenAIの[2026年11月24日プレプリント](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/paper.pdf)に着想を得た独立・非公式の実験。NextFFTlab v0.2.0を参照し、Rust / C++20で実装した厳密演算と浮動小数点の処理をApple M4 ProとAMD Ryzen 7 5825Uで検証しています。

**M4 Proでの最新実測。** 8点Newton式を周波数間引き型FFTまで簡約し、実数の対称ビンと段間のメモリ転送を削減した。2,048点の倍精度実数順変換は **5.818 → 2.073 µs**、同じ入出力でvDSPは **2.288 µs**、RealFFTは **2.576 µs**。8,192点ではvDSPと同水準。1,024²画像の畳み込みでは **16.607 → 8.428 ms**、vDSPは **7.942 ms** だった。[数式、精度、全標本、再現手順](docs/FFT_DATAFLOW.ja.md)

初期のmacOS・Windows比較では、音声と画像のNewton8混成および経路相殺WHTで、同条件の従来方式が優勢だった。実数FFTとタイル分割による画像処理の高速化・省メモリは両機種で確認した。以下の両機種比較はその時点の実装である。

**Phase 5・M4 Pro実測。** 固定8点葉・NEON・演算融合で1,024²画像のNewton8混成は **28.322→16.567 ms（41.5%短縮）**。同じ256²タイルで、同等に最適化した通常FFTは **15.828 ms**、realfftは **8.507 ms**、vDSPは **7.607 ms** でした。全画面の単一変換が必須ならNewton8はそのvDSP実装を上回りますが、同条件の通常V4とrealfftはさらに高速です。全65形状で元の画素誤差基準に合格。Windowsの最適化後の実測はマージ後に行います。[実測・速度とメモリの逆転条件・再現手順](docs/PHASE5.ja.md)

| 実測環境 | 初期比較での音声の最速方式 | 画像の検証範囲 |
|---|---|---|
| macOS / Apple M4 Pro | Accelerate/vDSP | vImage・全画面FFT・タイル実数FFT・2D Newton混成 |
| Windows / AMD Ryzen 7 5825U | FFTW 3.3.11 | OpenCV filter2D・明示的DFT・C++空間ループ・FFTWタイル実数FFT・2D Newton混成 |

両機種とも1スレッド。CPU・OS・コンパイラ・ライブラリが異なるため、CPU単体の優劣は判定しません。

[音声](#audio) · [画像](#images) · [フラグ集計](#flags) · [理論と限界](#theory) · [再現手順](#reproduce) · [Windows全実測](docs/WINDOWS_BENCHMARK.ja.md) · [開発支援](#support)

<a name="audio"></a>

## 1. 音声 — 必要な出力で処理方式を選ぶ

![両環境の音声FFTバックエンドのp50とp99](docs/figures/platform-audio.ja.svg)

**初期比較でスペクトルと処理後波形を返した場合、最速はMacがvDSP、WindowsがFFTWだった。** 2,048点・32チャンネル・倍精度のNewton8混成は、各環境の最速方式の4.25倍／4.57倍の中央値でした。両機種とも精度18条件がすべて合格し、76,800ブロックの期限超過はそれぞれ0回。10.667 msはこの条件のホップ期限であり、実機往復遅延や最大チャンネル数は未測定です。

波形だけを返す別要件（同一513タップFIR）でもFFT overlap-saveが反復時に有利でした。Macは直接法6.417 → FFT 0.917 µs/ホップ、Windowsは21.100 → 2.100 µs/ホップ。ただし、両環境ともFFTの準備費用は大きくなります。

[Macの音声・精度・FIR](docs/AUDIO_BACKENDS.ja.md) · [Windowsの音声・FIR](docs/WINDOWS_BENCHMARK.ja.md#audio-with-fftw) · [原音とラジオ風処理の聴き比べ](docs/media/fourier-radio-ab.mp3) · [初期STFT](docs/AUDIO_STFT.ja.md)

<a name="images"></a>

## 2. 画像 — カーネルの大きさとメモリで選ぶ

### 同じタイルで比較：macOS / Windows

![両環境の同条件タイル2D FFTの再利用時間・最速方式の切替区間](docs/figures/platform-tiled-image.ja.svg)

Newton8を画像と準備時カーネルの**行・列両方の順変換**に実装しました。1,024四方・63四方カーネル・256四方タイルの同じ条件では、Macは実数vDSP、Windowsは実数FFTWが最速。Newton8の再利用時中央値は通常Rust radix-2に比べてそれぞれ約1.42倍、1.32倍でした。両機種とも64条件すべてで通常Rustが速く、3方式とも65種類の画像・カーネル・タイル精度条件で全画素照合に合格。Windowsの整数参照チェックサムはMacと一致しました。

幅13種類・方式ごとの最速構成で比較すると、Macは7〜9画素、Windowsは11〜13画素で最速方式が実数FFTへ切り替わりました。これらは今回の非分離カーネルと各機種の実測区間です。OpenCV `filter2D` は大きなカーネルで内部的にDFTを使う場合があります。

[Macの全カーネル幅グラフ](docs/figures/image-hybrid-crossover.ja.svg) · [Windowsの全カーネル幅グラフ](docs/figures/image-hybrid-crossover-windows.ja.svg) · [Mac詳細](docs/IMAGE_HYBRID.ja.md) · [Windows詳細](docs/IMAGE_HYBRID_WINDOWS.ja.md)

### パディングとタイルの費用

![963四方の画像で同じ実数FFTを使った全画面とタイル方式の時間・明示メモリ比較](docs/figures/platform-tiled-padding.ja.svg)

幅63では画像辺長を962から963へ1画素増やすだけで、全画面FFTの辺長は1,024から2,048に倍増します。256四方タイルで処理すると、963四方の画像ではMacのvDSPが42.11 → 5.59 ms、WindowsのFFTWが41.61 → 7.25 ms。同一FFTエンジン内の比較であり、Newton分解の利点ではありません。明示メモリには入出力を含み、非公開ライブラリ領域やプロセス全体のRSSとは異なります。

実測値からカーネルの使い回し枚数・数値データ上限に応じた方式を選ぶツールも用意しました（新規計測不要）。

```sh
python scripts/image_choice.py --side 1024 --kernel 63 --images 4 --memory-mib 16
python scripts/image_choice.py --platform windows --side 1024 --kernel 63 --images 4 --memory-mib 16
```

<details>
<summary>実出力と精度検証（Macの保存画素）</summary>

![4タイル境界でのMac Newton8実出力と厳密解との差の拡大](docs/figures/image-hybrid-output.ja.svg)

Macで保存した単精度画素と整数の空間直接和との差を拡大表示しています。両機種の画像実験ともNewton8の最大相対L2誤差は2.56e-6、合格基準は3e-5。

</details>

<details>
<summary>以前の全画面方式の比較（別セッション）</summary>

![初回の全画面画像畳み込み時間](docs/figures/platform-image.ja.svg)

初回実験の1,024四方・幅63ではMacの全画面vDSP FFTが26.878 ms、Windowsのfilter2Dが25.335 ms。後続タイル実験とは別セッションの値です。WindowsのOpenCV・C++対照の計時にはPython呼び出しを含みます。

[Mac初回](docs/WORKLOAD_STUDY.ja.md#image-convolution) · [Windows初回](docs/WINDOWS_BENCHMARK.ja.md#image-convolution-with-opencv)

</details>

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
| Windows / FFTW・OpenCV | [ライブラリ導入・PowerShell手順](docs/WINDOWS_BENCHMARK.ja.md#reproduce-on-windows) · [画像タイル実験](docs/IMAGE_HYBRID_WINDOWS.ja.md#reproduce-on-windows) |

[生データ](results/raw/) · [派生指標](results/derived/) · [実装アーキテクチャ](docs/ARCHITECTURE.md) · [初回採用レビュー（履歴）](docs/APPLICATION_DECISIONS.ja.md) · [論文分析](docs/PAPER_ANALYSIS.md) · [初期ベンチマーク](docs/BENCHMARK_REPORT.md)

<a name="phase-4-の追試"></a>
<a name="rust-を再現する"></a>
<a name="上流pythonの再現"></a>
<a name="論文pdfの再取得"></a>
<a name="ソースと成果物"></a>
<a name="入出力形式と用途"></a>
<a name="2行の混合による再帰条件の検証"></a>

<a name="support"></a>

## 開発支援

この独立した再現研究や実測が役立った場合は、今後の実装・性能検証・開発環境の維持を任意で支援できます。支援の有無にかかわらず、実装・実験結果は同じライセンスで利用できます。

**Bitcoin (BTC) — Bitcoinメインネットのみ**

```text
33abqrsZxXWFh49yFpPBbwHgJcvaAPyWaL
```

<img src="docs/media/bitcoin-donation.svg" width="148" height="148" alt="上記Bitcoinメインネット受取アドレスのQRコード">

送金前にネットワークとアドレスを照合してください。他の暗号資産や別ネットワークからは送らないでください。

## 引用・謝辞・ライセンス

OpenAI. *The logarithmic exponent of finite Fourier transforms*. プレプリント、2026年11月24日。[固定版の論文](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/paper.pdf) · [Lean形式化の対象範囲](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/lean/docs/379.md)

論文、原稿ソース、Lean資料を公開したOpenAIの著者の皆さま、再現可能なPython実装とその限界を公開した[so-s1m0nとNextFFTlabの貢献者の皆さま](https://github.com/so-s1m0n/NextFFTlab/tree/cf5de0a83461a0df993ef98908bdf969f246dc2f)に感謝します。定理を引用する場合は原論文、本リポジトリの実装・実測を引用する場合は本リポジトリを区別してください。[引用メタデータ](CITATION.cff)

本プロジェクトの独自部分は [Apache-2.0](LICENSE)。第三者資料には[元のライセンスと表示](THIRD_PARTY_NOTICES.md)が適用されます。[NOTICE](NOTICE)
