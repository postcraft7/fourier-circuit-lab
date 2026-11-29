# Fourier Circuit Lab

**数学の新しいアイデアを、実際に速く動くフーリエ変換へ。**

[English](README.md) · 日本語

高速な実数・複素FFT、厳密な有限体WHT、信号処理向けの再利用可能な計画を実装する、独立したRust研究プロジェクトです。依存crateなしのコア、NEON / AVX2+FMA / スカラー経路、公開した比較条件・精度検証・全測定標本を備えます。

**任意長の実数・複素FFTとIFFTを、1次元、バッチ、多次元のそれぞれで独立に呼び出せます。** M4 Proの実数変換は、長さ・精度・方向を組み合わせた148条件中125条件でPR #14の実装より短時間でした。自然順と転置順、vDSPのネイティブ2次元関数、外部ライブラリが勝った条件も掲載しています。[API・実測・再現手順](docs/GENERAL_FFT.ja.md) · [1次元の全比較表](results/general-fft-comparison.csv)

**Windows 実機（Ryzen 7 5825U）の実数 FFT・逆 FFT。** AVX2/FMA 版は 148 条件中 131 条件で PR #15 より高速でした。RealFFT と FFTW MEASURE の両方を上回ったのは 63 条件です。単精度の順変換では、8 点から 1,048,576 点まで、測定した 2 のべき乗の全 18 サイズで両方を上回りました。[Windows 実測と生成命令](docs/GENERAL_FFT.ja.md#ryzen-windows)

OpenAIの[2026年11月24日のプレプリント](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/paper.pdf)の構成要素を検証するところから始まり、NextFFTlab v0.2.0を実装の参照とした非公式・独立の研究です。**論文の新しい漸近上界を実用サイズで実現したという主張ではありません。** 現在は実験用ライブラリで、安定APIや本番リアルタイム動作は保証しません。

[すぐ試す](#quickstart) · [実測結果](#benchmarks) · [GPU](#gpu) · [実用分野](#applications) · [理論と限界](#theory) · [今後の研究](#roadmap) · [再現・貢献](#reproduce) · [BTCで開発支援](#support)

<a name="quickstart"></a>

## すぐ試す

Rust/Cargo 1.100.0で記録しています。コアのビルド・テストは外部crateやFFTWを必要としません（GitとRustツールチェーンは必要）。

```sh
git clone https://github.com/postcraft7/fourier-circuit-lab.git
cd fourier-circuit-lab
cargo test --locked --offline --release --test real_lengths
cargo test --locked --offline --release --test phase5
cargo run --locked --offline --release --example phase5 -- fft 64 2048 v4 newton8 aos
```

最後のコマンドは倍精度の**複素FFT**カーネルのローカル計測で、上の実数FFT表とは異なる契約です。実数FFTは同じ計画・入出力条件で外部ライブラリと比較できます。[サイズ別計測の再現手順](docs/TRANSFORM_RANGE.ja.md#再現とwindows実測)

### コードから利用する

クレート名は `fft_research`。リポジトリのチェックアウトをpath依存として利用できる研究APIです（crates.ioには未公開）。実数FFTは表現可能な正の長さNに対応し、各チャンネルにつき `floor(N/2)+1` 個の非正規化片側ビンを返します。Nyquistビンがあるのは偶数長です。CPU判定は計画作成時、順逆変換で計画と領域を再利用します。

```rust
use fft_research::kernels::{Algorithm, Complex, Cpu, RealPlan};

fn main() {
    let n = 1009; // An odd prime length; no padding of the frequency grid.
    let mut plan = RealPlan::<f64>::new(n, 1, Algorithm::Newton8, Cpu::Auto)
        .expect("valid FFT size");
    let input: Vec<f64> = (0..n).map(|i| (i as f64 * 0.03).sin()).collect();
    let mut bins = vec![Complex::<f64>::default(); n / 2 + 1];
    let mut recovered = vec![0.0; n];
    plan.forward(&input, &mut bins);
    plan.inverse(&bins, &mut recovered);
    assert!(input.iter().zip(&recovered)
        .all(|(a, b)| (a - b).abs() < 1e-10));
}
```

通常方式は `Algorithm::Classical`、明示的SIMDを無効にする場合は `Cpu::Scalar`。最新実装の入口は [RealPlan](src/kernels/real.rs)、[任意長の複素・多次元計画](src/kernels/nd.rs)、[有限体WHT](src/wht_kernel.rs)です。

<a name="benchmarks"></a>

## PR #14でのCPU・GPU実測

![PR #14の両CPUのFFT実測。Mac倍精度順13/15サイズで外部2方式より短時間。Ryzenの2,048点は旧版比3.27倍](docs/figures/range-overview.ja.svg)

[今回の汎用FFT・IFFTの実測](docs/GENERAL_FFT.ja.md)

### 実数FFT：長さ・精度・順逆変換

![両機種の15種類の2冪・2精度・順逆全条件の速度比](docs/figures/range-matrix.ja.svg)

各セルは「外部最速の時間 ÷ 自作Newton8の時間」。1を超えれば自作が高速です。M4 Proの倍精度順変換では **13/15**、逆変換では **11/15** サイズで外部2方式を上回りました。単精度では順逆それぞれ1/15。WindowsはRealFFTとの比較であり、単精度・倍精度・順逆の2冪全60条件でRealFFTが先行しています。

倍精度実数順変換の代表値（µs/変換、4プロセス中央値の中央値、8バッチ/プロセス）。

| 点数 | Mac Newton8 | Mac RealFFT | Mac vDSP | Ryzen Newton8 | Ryzen RealFFT |
|---:|---:|---:|---:|---:|---:|
| 2,048 | 1.877 | 2.567 | 2.350 | 2.788 | 2.746 |
| 8,192 | 9.777 | 12.702 | 10.861 | 17.291 | 14.119 |
| 65,536 | 119.195 | 140.639 | 194.479 | 216.048 | 177.002 |
| 1,048,576 | 3,021.031 | 2,879.365 | 4,388.989 | 6,966.400 | 6,200.600 |

Macの非2冪では127、257、1,009、48,000、65,537点の5サイズで、2精度・両方向・各4プロセスすべてRealFFTより高速。480点、960点などでは負けています。Windowsでは非2冪68条件中2条件でNewton8が先行。複素数用の公開 `Plan` は引き続き2冪用です。

[全サイズの詳細と精度](docs/TRANSFORM_RANGE.ja.md) · [Windows結果](docs/TRANSFORM_RANGE.ja.md#windows-measurements) · [Mac生標本](results/raw/fft-range-powers.jsonl) · [Windows生標本](results/raw/fft-range-windows-powers.jsonl)

<a name="gpu"></a>

### GPU：Apple Metalのバッチ実験

![単精度2,048点FFTを1〜2,048本まとめたときのCPUとMetalの完了時間](docs/figures/range-metal.ja.svg)

単精度2,048点のFFTでは1本ならCPUが圧倒的に速く、512本・2,048本をまとめた条件ではMetalが完了待ち込みでもCPUを上回りました。再測定の512本では自作CPU637.042 µs、vDSP631.354 µs、Metal399.938 µs。2,048本ではそれぞれ2,815.958、2,661.729、1,310.542 µsです。別のGPU対照実験では、12回のディスパッチを1回に融合し、512本の完了待ち込みを393.250 → 182.709 µsへ短縮しました。

GPUは今回の単精度順変換・厳密256点WHTの実験用バックエンドであり、汎用GPUライブラリAPIではありません。GPU実行時間とCPUから見た完了時間を混同しません。入力・出力は共有メモリ上で、計画とバッファを再利用しています。

[Metalの初回・再測定・WHT・再現手順](docs/METAL_STUDY.ja.md) · [GPU集計](results/raw/metal-m4-pro/repeat/measurements.json)

<details>
<summary>以前のPR #11の実測と図（別セッション）</summary>

![PR #11の順変換比較](docs/figures/launch-fft.ja.svg)

![PR #11の実用処理](docs/figures/launch-apps.ja.svg)

[データフロー最適化の詳細](docs/FFT_DATAFLOW.ja.md) · [全実験の履歴](docs/EXPERIMENTS.ja.md)

</details>

<a name="applications"></a>

## 実用分野に何をもたらすか

<a name="audio"></a>

### 音声 — 複数チャンネル、低遅延DSP

48 kHz、2,048点・512サンプルホップの32ch倍精度ストリーム全体で、最新Mac版は **225.135 / 298.125 µs**（p50 / p99）、vDSPは247.292 / 332.000 µs。WindowsではNewton8 443.600 / 588.400 µs、FFTW 432.050 / 611.000 µsと中央値・p99の順位が異なりました。窓、FFT、振幅、EQ、逆変換、重畳加算を含み、計時中のRustヒープ確保は0回。480点や960点などの窓も計測しています。実デバイス往復遅延、最大チャンネル数、電力は未計測。

[最新音声・精度](docs/TRANSFORM_RANGE.ja.md#音声ストリーム) · [Windows音声](docs/TRANSFORM_RANGE.ja.md#windows-measurements) · [音声デモ](docs/media/fourier-radio-ab.mp3)

<a name="images"></a>

### 画像 — 広い非分離フィルターとメモリ予算

1,024四方・63四方カーネル・256四方FFTタイルのPR #11でのMac実測で、Newton由来の全処理は **16.607 → 8.428 ms**。通常Rust版8.336 ms、vDSP 7.942 ms、RealFFT 8.652 ms。自作版はRealFFTに近い水準まで到達しましたが、vDSPにはまだ届きません。再利用可能な領域は約242 KiB増えています。

![Macで保存したNewton混成の実出力と整数参照との差。誤差のみ独立に拡大表示](docs/figures/image-hybrid-output.ja.svg)

初期の両機種実験では、同じ実数FFTで全画面からタイルに切り替えるだけで、963四方の画像に対しMacで42.11 → 5.59 ms、Windowsで41.61 → 7.25 msへ短縮できました。パディング・メモリ配置・準備費用まで含めた実装選択が重要です。

[Macタイル実験](docs/IMAGE_HYBRID.ja.md) · [Windowsタイル実験](docs/IMAGE_HYBRID_WINDOWS.ja.md) · [時間とメモリの比較図](docs/figures/platform-tiled-padding.ja.svg)

<a name="flags"></a>

### 厳密WHT・フラグ集計 — 演算順序の探索

256点WHTの軸順序2,520通りを探索し、同じ計画を2軸に適用する65,536点WHTを実装しました。全係数の厳密一致を維持し、通常16段と同じ1,048,576回の法加減算で以下の結果です（µs/変換）。

| 方式 | M4 Pro | Ryzen 7 5825U |
|---|---:|---:|
| 通常16段 | 118.375 | 196.950 |
| 探索した軸順 | 95.708 | 127.388 |
| 固定反射順 | 97.057 | **118.563** |

探索にはMacで7.259 ms、Ryzenで16.668 msを要し、再利用時の利点と準備費用は別です。Windowsでは固定反射順が最速で、探索が常に有利とは限りません。フラグ集計全体での最新カーネルの効果は別途検証が必要です。

[軸順序・実測・精度](docs/TRANSFORM_RANGE.ja.md#whtの軸順序と65536点への合成) · [Windows](docs/TRANSFORM_RANGE.ja.md#windows-measurements) · [フラグ実験](docs/WORKLOAD_STUDY.ja.md#flag-counts)

<a name="theory"></a>

## 何が高速化を生んだのか

- 128点の部分変換を完結させてから全配列へ書き込み、65,536点倍精度実数FFTで中間読み書き1 MiBを削減。Macの測定サイクルは578,126 → 470,448。これは論理配列の転送量であり、DRAM交通量の実測ではありません。
- 短い奇数長の葉、radix-3/5、Rader、Bluesteinを計画で使い分け、元の周波数格子を保持。偶数長・奇数長の順逆変換を提供。
- GPU実験では同じ段間演算をスレッドグループ内に保持し、ディスパッチと中間値の書き戻しを削減。
- 以前の8点Newton葉は代数的に既知のDIF FFT8に帰着。通常FFT側も最適化しており、最新2,048点倍精度順の通常版は1.869 µs。

原論文の厳密二入力線形ゲートの上界は $O_\varepsilon(n(\log n)^{1/2+\varepsilon})$（任意の $\varepsilon>0$）。現在の実装は既知のFFT・WHT構成とデータ移動の最適化で、通常の $O(n\log n)$ のままです。厳密巡回DFTの詰め込み・再帰候補も、256点では通常回路より多いゲートを要しました。今回の速度差は論文の漸近優位を実証したものではありません。

[最新のサイズ別導出](docs/TRANSFORM_RANGE.ja.md) · [以前のデータフロー導出](docs/FFT_DATAFLOW.ja.md) · [論文分析](docs/PAPER_ANALYSIS.md) · [再帰の必要条件](docs/LEVEL4_GATE.md)

<a name="roadmap"></a>

## 次に目指すもの

高速な葉を作るだけでなく、**演算グラフをCPUに合わせてコンパイルし、演算・配置・転送を同時に最適化できる研究基盤**へ発展させたいと考えています。

| 研究テーマ | 実用上の可能性 |
|---|---|
| 汎用FFT・IFFT単体の最適化、AVX2と単精度の弱点改善 | アプリケーションを問わず変換を高速化 |
| 長さ・バッチ数・CPU/GPU別の比較、冷間費用 | 速い経路を選択し、準備・転送・領域の費用も削減 |
| 畳み込み・フィルター・ストリーミングSTFT計画の拡張 | 繰り返し利用する場面での処理時間を短縮 |
| 自動コード生成・より大きな厳密回路と再帰 | 論文由来の演算削減が実機利益になる条件を探る |

これらは今後の研究目標であり、速度向上・省電力・実デバイス性能の保証ではありません。[詳しい研究計画と評価基準](docs/ROADMAP.ja.md)

<a name="reproduce"></a>

## 再現可能性・研究への参加

PR #14ではサイズ別FFT、音声ストリーム、厳密WHTをM4 ProとRyzen 7 5825Uの両実機で計測しました。デバッグ・リリースでMacは各44テスト、Windowsは各42テストが通過しました。テストには各OS固有のバックエンドの検証が含まれます。 [Windowsの実測と再現手順](docs/TRANSFORM_RANGE.ja.md#windows-measurements)

| 知りたいこと | 資料 |
|---|---|
| サイズ別FFT・WHT軸順序・ハードウェアカウンタ | [測定結果とWindows再現手順](docs/TRANSFORM_RANGE.ja.md) |
| M4 Pro GPUでの一括変換とFFTの段融合 | [Metalの実測と再現](docs/METAL_STUDY.ja.md) |
| 最適化の各段階・過去の比較 | [Phase 5](docs/PHASE5.ja.md) · [実験一覧](docs/EXPERIMENTS.ja.md) |
| Windowsでの従来版実測 | [Windows全体](docs/WINDOWS_BENCHMARK.ja.md) · [タイル画像](docs/IMAGE_HYBRID_WINDOWS.ja.md) |
| 全実験の手順・保存値照合 | [REPRODUCE](REPRODUCE.ja.md) · [生データ](results/raw/) |

保存済みの結果から図を検査するには `node scripts/application_figures.mjs --check`（Node.js、npm依存なし）。最新の図も生ログから再集計します。新しい性能測定ではありません。

**他の環境で試した結果、こちらが負けるケース、精度の反例も歓迎します。** [貢献方法](CONTRIBUTING.ja.md)を確認し、[Issue](https://github.com/postcraft7/fourier-circuit-lab/issues)で共有してください。役に立ったり、今後の研究を追いたいと思ったら、GitHubのStarをいただけると嬉しいです。

<a name="phase-4-の追試"></a>
<a name="rust-を再現する"></a>
<a name="上流pythonの再現"></a>
<a name="論文pdfの再取得"></a>
<a name="ソースと成果物"></a>
<a name="入出力形式と用途"></a>
<a name="2行の混合による再帰条件の検証"></a>

<a name="support"></a>

## 開発支援

Star、再現実験、Issue、PRが研究の支えになります。金銭的な支援も任意で受け付けます。支援の有無で利用条件は変わりません。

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
