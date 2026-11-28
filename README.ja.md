# Fourier Circuit Lab

**数学の新しいアイデアを、実際に速く動くフーリエ変換へ。**

[English](README.md) · 日本語

高速な実数・複素FFT、厳密な有限体WHT、信号処理向けの再利用可能な計画を実装する、独立したRust研究プロジェクトです。依存crateなしのコア、NEON / AVX2+FMA / スカラー経路、公開した比較条件・精度検証・全測定標本を備えます。

**M4 Proの倍精度実数順変換で、2のべき15サイズ中13サイズでRealFFTとvDSPの両方を上回りました。** 計画再利用時に128～524,288点の全サイズで先行し、単精度順変換では2,048点で両者を上回りました。実数FFTは奇数長や合成数長にも対応しています。[サイズ・精度・方向別の測定結果](docs/TRANSFORM_RANGE.ja.md)

![PR #11のM4 Proで2,048点倍精度実数FFTを2.073 µsで計算。vDSPは2.288 µs、RealFFTは2.576 µs。通常Rust版も2.067 µs](docs/figures/launch-fft.ja.svg)

**PR #11では従来の自作実装比で2.81倍、vDSPより9.4%短い処理時間を記録しました。** Apple M4 Pro、2,048点、倍精度実数順変換、1スレッド、計画再利用時の実測です。同じ読み取り専用入力・自然順の呼び出し側出力を返す条件で、独立4プロセスのすべての中央値がvDSPより小さくなりました。同等に最適化した通常Rust FFTも同水準です。

OpenAIの[2026年11月24日のプレプリント](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/paper.pdf)の構成要素を検証するところから始まり、NextFFTlab v0.2.0を実装の参照とした非公式・独立の研究です。**論文の新しい漸近上界を実用サイズで実現したという主張ではありません。** 現在は実験用ライブラリで、安定APIや本番リアルタイム動作は保証しません。

[すぐ試す](#quickstart) · [実測結果](#benchmarks) · [実用分野](#applications) · [理論と限界](#theory) · [今後の研究](#roadmap) · [再現・貢献](#reproduce) · [開発支援](#support)

<a name="quickstart"></a>

## すぐ試す

Rust/Cargo 1.100.0で記録しています。コアのビルド・テストは外部crateやFFTWを必要としません（GitとRustツールチェーンは必要）。

```sh
git clone https://github.com/postcraft7/fourier-circuit-lab.git
cd fourier-circuit-lab
cargo test --locked --offline --release --test phase5
cargo run --locked --offline --release --example phase5 -- fft 64 2048 v4 newton8 aos
```

最後のコマンドは倍精度の**複素FFT**カーネルのローカル計測で、上の実数FFT表とは異なる契約です。実数FFTは同じ計画・入出力条件で外部ライブラリと比較できます。[サイズ別計測の再現手順](docs/TRANSFORM_RANGE.ja.md#再現とwindows実測)

### コードから利用する

クレート名は `fft_research`。リポジトリのチェックアウトをpath依存として利用できる研究APIです（crates.ioには未公開）。実数FFTは表現可能な正の長さNに対応し、各チャンネルにつき `floor(N/2)+1` 個の非正規化片側ビンを返します。Nyquistビンがあるのは偶数長です。CPU判定は計画作成時、順逆変換で計画と領域を再利用します。

```rust
use fft_research::kernels::{Algorithm, Complex, Cpu, RealPlan};

fn main() {
    let n = 2048;
    let mut plan = RealPlan::<f64>::new(n, 1, Algorithm::Newton8, Cpu::Auto)
        .expect("valid FFT size");
    let input = vec![1.0_f64; n];
    let mut bins = vec![Complex::<f64>::default(); n / 2 + 1];
    plan.forward(&input, &mut bins);
    // DC ... Nyquist; reuse plan and buffers for the next frame.
    assert!((bins[0].re - n as f64).abs() < 1e-10);
}
```

通常方式は `Algorithm::Classical`、明示的SIMDを無効にする場合は `Cpu::Scalar`。最新実装の入口は [RealPlan](src/kernels/real.rs)、[複素FFT計画](src/kernels/mod.rs)、[有限体WHT](src/wht_kernel.rs)です。

<a name="benchmarks"></a>

## 最新の実測

11月29日の実験では64～1,048,576点の2冪と非2冪17サイズを、単精度・倍精度の順逆両方向で比較しました。8,192点の倍精度順変換はNewton8が9.777 µs、vDSPが10.861 µs、RealFFTが12.702 µsでした。[全サイズの結果と再現手順](docs/TRANSFORM_RANGE.ja.md)

### PR #11の測定結果

2026年11月28日・M4 Pro・計画再利用。数値は倍精度実数順変換の時間中央値（µs/変換）。4プロセス×24バッチ。短いほど高速です。

| 実数点数 | 旧Newton8 | 最適化Newton由来 | 最適化通常FFT | RealFFT | vDSP |
|---:|---:|---:|---:|---:|---:|
| 256 | 0.657 | 0.197 | **0.196** | 0.251 | 0.253 |
| 2,048 | 5.818 | 2.073 | **2.067** | 2.576 | 2.288 |
| 8,192 | 27.391 | 10.896 | 10.767 | 12.743 | 10.890 |

PR #11の8,192点ではNewton由来とvDSPの測定分布が重なりました。ライブラリ固有の入出力配置を保持する場合は別条件です。

![32ch音声全体、画像畳み込み、厳密WHTのPR #11での比較](docs/figures/launch-apps.ja.svg)

[PR #11の数式・測定分布・精度・再現手順](docs/FFT_DATAFLOW.ja.md) · [順変換の生CSV](results/raw/fft-dataflow-forward.csv) · [実用処理生ログ](results/raw/fft-dataflow-apps.jsonl) · [追加反復ログ](results/raw/fft-dataflow-latency.jsonl)

<a name="applications"></a>

## 実用分野に何をもたらすか

<a name="audio"></a>

### 音声 — 複数チャンネル、低遅延DSP

PR #11では2,048点・48 kHz・512サンプルのホップで、32チャンネルを逐次処理する全パイプラインは **445.646 → 230.041 µs**（同条件vDSP 248.083 µs）。窓、FFT、振幅、EQ、逆変換、重畳加算までを含みます。履歴を3ホップのリングにしたことでコピーも削減しました。余った計算時間を他のエフェクトや解析へ割ける可能性がありますが、実デバイスの往復遅延・最大チャンネル数・消費電力は未計測です。追加の1ch実験ではp99はvDSPと同水準でした。

[音声の初期比較](docs/AUDIO_BACKENDS.ja.md) · [音声デモを聴く](docs/media/fourier-radio-ab.mp3)

<a name="images"></a>

### 画像 — 広い非分離フィルターとメモリ予算

1,024四方・63四方カーネル・256四方FFTタイルのPR #11でのMac実測で、Newton由来の全処理は **16.607 → 8.428 ms**。通常Rust版8.336 ms、vDSP 7.942 ms、RealFFT 8.652 ms。自作版はRealFFTに近い水準まで到達しましたが、vDSPにはまだ届きません。再利用可能な領域は約242 KiB増えています。

![Macで保存したNewton混成の実出力と整数参照との差。誤差のみ独立に拡大表示](docs/figures/image-hybrid-output.ja.svg)

初期の両機種実験では、同じ実数FFTで全画面からタイルに切り替えるだけで、963四方の画像に対しMacで42.11 → 5.59 ms、Windowsで41.61 → 7.25 msへ短縮できました。パディング・メモリ配置・準備費用まで含めた実装選択が重要です。

[Macタイル実験](docs/IMAGE_HYBRID.ja.md) · [Windowsタイル実験](docs/IMAGE_HYBRID_WINDOWS.ja.md) · [時間とメモリの比較図](docs/figures/platform-tiled-padding.ja.svg)

<a name="flags"></a>

### 厳密WHT・フラグ集計 — 演算順序の探索

256点WHTの軸順序2,520通りを探索し、選んだ計画を縦横2軸に適用すると、65,536点のWHTを95.708 µsで計算できました。通常の16段WHTは118.375 µsで、全係数が厳密一致しました。[軸順序の測定と生ログ](docs/TRANSFORM_RANGE.ja.md#whtの軸順序と65536点への合成)

PR #11の256点×512行の有限体WHTでは、経路相殺由来の軸順の追加16プロセス対で15対が通常軸順より短い中央値（85.375対90.667 µs、p99は両者111.625 µs）。局所演算数が同じでもデータのアクセス順序が効く可能性を示します。全131,072出力は厳密一致しました。

初期のフラグ集計では小規模は総当たり、疎な分布は疎集計、密な分布は通常WHTが有利でした。最新WHTカーネルでフラグ処理全体が逆転したかは別途検証が必要です。[フラグ実験](docs/WORKLOAD_STUDY.ja.md#flag-counts)

<a name="theory"></a>

## 何が高速化を生んだのか

- 8点Newton葉の上下三角積を代数的に簡約し、既知のDIF FFT8に帰着。単体9.605 → 2.930 ns（通常葉も2.930 ns）。
- 内部1,024点複素FFTの6段を2段へ融合し、その区間の論理的読み書き192 → 64 KiB。実数対称ビンで回転を共有。
- 2,048点スカラー指定経路でも8.106 → 2.832 µs。明示SIMD以前の仕事量削減が効いています（コンパイラの自動ベクトル化は許可）。
- NEON / AVX2+FMA、音声リング、画像の転置スペクトル共有、有限体WHTの符号・置換の吸収。

原論文の厳密二入力線形ゲートの上界は $O_\varepsilon(n(\log n)^{1/2+\varepsilon})$（任意の $\varepsilon>0$）。現在の実装は固定サイズの構成要素と従来FFTの混合基数最適化で、通常の $O(n\log n)$ のままです。厳密巡回DFTの詰め込み・再帰候補も、256点の範囲では通常回路より多いゲートを要しました。今回の性能は理論の漸近優位や新アルゴリズムの独占的効果ではありません。

[最新の導出](docs/FFT_DATAFLOW.ja.md) · [原論文とコードの対応](docs/PAPER_ANALYSIS.md) · [再帰の必要条件](docs/LEVEL4_GATE.md)

<a name="roadmap"></a>

## 次に目指すもの

高速な葉を作るだけでなく、**演算グラフをCPUに合わせてコンパイルし、演算・配置・転送を同時に最適化できる研究基盤**へ発展させたいと考えています。

| 研究テーマ | 実用上の可能性 |
|---|---|
| サイズ・精度別の比較をWindows AVX2実機に拡大 | 速い条件を特定し、安全に方式を選ぶ |
| WHTの軸順序を他のCPUで検証、FFTのメモリ配置を探索 | キャッシュ負荷、転送、中間領域を減らす |
| 音声・画像の前後工程との融合 | FFT単体でなく製品の処理時間・必要バッファを減らす |
| 自動コード生成・より大きな厳密回路と再帰 | 論文由来の演算削減が実機利益になる条件を探る |

これらは今後の研究目標であり、速度向上・省電力・実デバイス性能の保証ではありません。[詳しい研究計画と評価基準](docs/ROADMAP.ja.md)

<a name="reproduce"></a>

## 再現可能性・研究への参加

サイズ別の性能はM4 Proで測定しました。デバッグ・リリースで各44テストが通過し、音声を70桁の参照値、画像65形状の全画素、WHTの有限体出力を照合しました。Rosetta上のAVX2/FMAで14統合テストが通過し、Windows GNU向けのクロスターゲット型検査も通過しました。Ryzen 7 5825Uのネイティブ実測は初期版のみで、今回版は別PCで測定予定です。

| 知りたいこと | 資料 |
|---|---|
| サイズ別FFT・WHT軸順序・ハードウェアカウンタ | [測定結果とWindows再現手順](docs/TRANSFORM_RANGE.ja.md) |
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

<details>
<summary>BTCで実験・開発を支援する（任意）</summary>

**Bitcoin (BTC) — Bitcoinメインネットのみ**

```text
33abqrsZxXWFh49yFpPBbwHgJcvaAPyWaL
```

<img src="docs/media/bitcoin-donation.svg" width="148" height="148" alt="上記Bitcoinメインネット受取アドレスのQRコード">

送金前にネットワークとアドレスを照合してください。他の暗号資産や別ネットワークからは送らないでください。

</details>

## 引用・謝辞・ライセンス

OpenAI. *The logarithmic exponent of finite Fourier transforms*. プレプリント、2026年11月24日。[固定版の論文](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/paper.pdf) · [Lean形式化の対象範囲](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/lean/docs/379.md)

論文、原稿ソース、Lean資料を公開したOpenAIの著者の皆さま、再現可能なPython実装とその限界を公開した[so-s1m0nとNextFFTlabの貢献者の皆さま](https://github.com/so-s1m0n/NextFFTlab/tree/cf5de0a83461a0df993ef98908bdf969f246dc2f)に感謝します。定理を引用する場合は原論文、本リポジトリの実装・実測を引用する場合は本リポジトリを区別してください。[引用メタデータ](CITATION.cff)

本プロジェクトの独自部分は [Apache-2.0](LICENSE)。第三者資料には[元のライセンスと表示](THIRD_PARTY_NOTICES.md)が適用されます。[NOTICE](NOTICE)
