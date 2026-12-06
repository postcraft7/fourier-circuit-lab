# Fourier Circuit Lab

**数学の新しいアイデアを、実際に速く動くフーリエ変換へ。**

[English](README.md) · 日本語

高速な実数・複素FFT、厳密な有限体WHT、信号処理向けの再利用可能な計画を実装する、独立したRust研究プロジェクトです。依存crateなしのコア、NEON / AVX2+FMA / スカラー経路、公開した比較条件・精度検証・全測定標本を備えます。

**ARMとx86の両実機で高速な汎用FFT・IFFTへ。** 任意長の実数・複素変換、バッチ・多次元、正規化済み逆変換に対応し、計画と作業領域を再利用できます。2種類のCPUで既存の高速ライブラリと単一スレッド実測比較を行いました。

![M4 Proの倍精度2冪順17/18サイズ、Ryzenの単精度2冪順18/18サイズで外部2方式より短い中央値](docs/figures/general-overview.ja.svg)

- **Apple M4 Pro（#15）：** 倍精度実数順変換の2冪18サイズ中17サイズでRealFFTとvDSPの両方を上回り、全148条件中93条件で計測した外部最速方式より高速。
- **AMD Ryzen 7 5825U（#16）：** 単精度実数順変換の2冪全18サイズ（8～1,048,576点）でRealFFTとFFTW MEASUREの両方を上回り、全148条件中63条件で両方より高速、131条件で旧自作版より高速。

それぞれの計測コミットで行った別々の実機試験です。入力保存・呼び出し側出力・逆変換の正規化・計画再利用を揃えています。全サイズ・精度で勝ったわけではありません。[CPU全実測](docs/GENERAL_FFT.ja.md) · [Mac CSV](results/general-fft-comparison.csv) · [Ryzen CSV](results/ryzen-avx2-comparison.csv)

OpenAIの[2026年11月24日のプレプリント](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/paper.pdf)の構成要素を検証するところから始まり、NextFFTlab v0.2.0を実装の参照とした非公式・独立の研究です。**論文の新しい漸近上界を実用サイズで実現したという主張ではありません。** 現在は実験用ライブラリで、安定APIや本番リアルタイム動作は保証しません。

[最新研究](#upstream) · [すぐ試す](#quickstart) · [実測結果](#benchmarks) · [GPU](#gpu) · [実用分野](#applications) · [理論と限界](#theory) · [今後の研究](#roadmap) · [再現・貢献](#reproduce) · [BTCで開発支援](#support)

<a name="upstream"></a>

## 最新の研究：計算構造から見直す (#18)

![EPYC・M4・Ryzenの追試と全変換の速度比](docs/figures/upstream-comparison.ja.svg)

**3環境・30,112件の測定記録。** EPYCの有望候補10件のうちMacで4件、Ryzenで6件が再現。Windowsの新しい列変換は、従来最速の実験経路も含む対照に対して16条件すべてで評価4回とも高速（14条件が1.05倍超）。96点f32複素順は0.457 → 0.330 µs、1,008点f32固定フィルタは17.799 → 14.722 µs。Macの1,008点複素順f32は既存通常経路の1.419倍。一方で短い変換の敗例や、5点式の乗算削減が全体の高速化につながらない例も確認した。

**注意：** 図は各CPU内の通常経路との比較。Macは旧配置、Ryzenは新列変換を含むため同一実装のCPU比較ではない。#15/#16の外部ライブラリ比較とは別の実験で、既定plannerは変更していない。

[3環境の比較・全数値](docs/UPSTREAM_OVERVIEW.ja.md) · [Mac追試](docs/UPSTREAM_M4.ja.md) · [Windows追試](docs/UPSTREAM_RYZEN.ja.md) · [数学的導出](docs/UPSTREAM_OPTIMIZATION.ja.md)

<a name="quickstart"></a>

## すぐ試す

Rust/Cargo 1.100.0で記録しています。コアのビルド・テストは外部crateやFFTWを必要としません（GitとRustツールチェーンは必要）。

```sh
git clone https://github.com/postcraft7/fourier-circuit-lab.git
cd fourier-circuit-lab
cargo test --locked --offline --release --test general_fft
cargo test --locked --offline --release --test real_lengths
cargo test --locked --offline --release --test phase5
cargo run --locked --offline --release --example phase5 -- fft 64 2048 v4 newton8 aos
```

最後のコマンドは倍精度の**複素FFT**カーネルのローカル計測で、上の実数FFT表とは異なる契約です。実数FFTは同じ計画・入出力条件で外部ライブラリと比較できます。[Mac #15の再現手順](docs/GENERAL_FFT.ja.md#測定と再現) · [Ryzen #16の再現手順](docs/GENERAL_FFT.ja.md#ryzen-windows)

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

通常方式は `Algorithm::Classical`、明示的SIMDを無効にする場合は `Cpu::Scalar`。最新実装の入口は [RealPlan](src/kernels/real.rs)、[ComplexPlan / RealNdPlan / ComplexNdPlan](src/kernels/nd.rs)、[ConvolutionPlan / StftPlan](src/kernels/signal.rs)、[有限体WHT](src/wht_kernel.rs)です。従来の `Plan` は引き続き2冪向けAPIです。

<a name="benchmarks"></a>

## CPU実機ベンチマーク（Mac #15 / Windows #16）

### 1次元の実数FFT・IFFT

![2冪の順逆・単精度／倍精度の全条件速度比。各機種72条件](docs/figures/general-powers.ja.svg)

各セルは「計測した外部最速の時間 ÷ 自作Newton8の時間」。1を超えれば自作が高速です。下表は外部最速方式を上回った条件数です（Mac：RealFFT / vDSP、Ryzen：RealFFT / FFTW MEASURE）。

| 長さ | 精度・方向 | Mac #15 | Ryzen #16 |
|---|---|---:|---:|
| 2冪 | f32 順 | 9/18 | **18/18** |
| 2冪 | f32 逆 | 8/18 | 14/18 |
| 2冪 | f64 順 | **17/18** | 7/18 |
| 2冪 | f64 逆 | 14/18 | 12/18 |
| 非2冪 | f32 順 | 12/19 | 4/19 |
| 非2冪 | f32 逆 | 11/19 | 3/19 |
| 非2冪 | f64 順 | 11/19 | 3/19 |
| 非2冪 | f64 逆 | 11/19 | 2/19 |
| **合計** | | **93/148** | **63/148** |

![合成数・素数長の全条件。勝ち負けを含む](docs/figures/general-irregular.ja.svg)

Macの非2冪は今回のradix-2 vDSPアダプターの対象外なので、RealFFTとの比較です。Windowsは全37サイズでFFTW MEASUREも計測しました。CPU単体の優劣を示す集計ではありません。

### AVX2/FMA：最新Windows実機

![RyzenのAVX2最適化前後と外部方式、静的SIMD補助呼出箇所、残る非2冪の弱点](docs/figures/general-avx2.ja.svg)

Windowsでは旧版PR #15より131/148条件で高速化。RealFFTより84/148、FFTW MEASUREより81/148条件で速く、両方より63/148条件で速くなりました。54条件では独立4プロセスすべての中央値で両方式より高速です。64点倍精度順変換は旧自作版比13.06倍。一方、960点倍精度逆変換はなお外部方式より大幅に遅い結果です。

代表的な実数単体変換の中央値（µs/変換、独立4プロセス×8バッチ）。「—」は今回のアダプターでは比較対象外。

| CPU・実験 | 点数・精度・方向 | Rust Newton8 | RealFFT | ネイティブ対照 |
|---|---|---:|---:|---:|
| M4 Pro #15 | 2,048・f64 順 | 1.886 | 2.607 | 2.345 (vDSP) |
| M4 Pro #15 | 32,768・f64 順 | 48.401 | 75.927 | 80.080 (vDSP) |
| M4 Pro #15 | 48,000・f64 逆 | 142.103 | 221.690 | — |
| Ryzen #16 | 64・f64 順 | 0.045 | 0.064 | 0.061 (FFTW) |
| Ryzen #16 | 1,024・f32 順 | 0.474 | 0.817 | 0.568 (FFTW) |
| Ryzen #16 | 1,024・f32 逆 | 0.525 | 0.892 | 0.687 (FFTW) |
| Ryzen #16 | 1,048,576・f64 逆 | 5,262.425 | 5,701.775 | 7,018.500 (FFTW) |
| Ryzen #16 | 960・f64 逆 | 10.452 | 1.589 | 1.143 (FFTW) |

Macの計測実装は `4f24d9b`、Windowsは `4a027c6`。#16後のMac再計測は未実施です。WindowsのFFTW 3.3.11は同じ64バイト境界の配列に `FFTW_MEASURE | FFTW_PRESERVE_INPUT` で計画し、計画作成は計時外。RustFFT 6.4.1 / RealFFT 3.5.0を使用しています。[全実測・再現手順](docs/GENERAL_FFT.ja.md) · [Windowsの詳細](docs/GENERAL_FFT.ja.md#ryzen-windows) · [Mac生標本](results/raw/general-fft-powers.jsonl) · [Ryzen生標本](results/raw/ryzen-avx2-real.jsonl)

### 複素変換・バッチ・多次元

特定アプリの融合パイプラインに依存せず、独立した汎用計画を提供しています。1,024²単精度・自然順実数順変換では、Mac #15が1.420 ms、RealFFT/RustFFTの軸合成が1.825 ms、vDSPネイティブ2Dアダプターが4.677 ms。Ryzen #16では自作1.796 ms、軸合成1.997 msでした。ただしRyzenの複素単体変換ではRustFFTより速かったのは9/40条件です。拡張計測はMac 440条件、Windows 340条件で、対象条件は異なります。

[公開API・精度・拡張測定の詳細](docs/GENERAL_FFT.ja.md)

<a name="gpu"></a>

## GPU：以前のApple Metalバッチ実験（#14）

![単精度2,048点FFTを1〜2,048本まとめたときのCPUとMetalの完了時間](docs/figures/range-metal.ja.svg)

単精度2,048点のFFTでは1本ならCPUが圧倒的に速く、512本・2,048本をまとめた条件ではMetalが完了待ち込みでもCPUを上回りました。再測定の512本では自作CPU637.042 µs、vDSP631.354 µs、Metal399.938 µs。2,048本ではそれぞれ2,815.958、2,661.729、1,310.542 µsです。別のGPU対照実験では、12回のディスパッチを1回に融合し、512本の完了待ち込みを393.250 → 182.709 µsへ短縮しました。

PR #14のGPUは単精度順変換・厳密256点WHTの実験用バックエンドであり、汎用GPUライブラリAPIではありません。GPU実行時間とCPUから見た完了時間を混同しません。入力・出力は共有メモリ上で、計画とバッファを再利用しています。

[Metalの初回・再測定・WHT・再現手順](docs/METAL_STUDY.ja.md) · [GPU集計](results/raw/metal-m4-pro/repeat/measurements.json)

M4 Pro の追加実験では、融合FFT内で SIMD グループのシャッフルを使った。2,048本をまとめると GPU 実行が8.4%、完了待ち込みが5.1%短くなった。[シャッフル版の実測と再現手順](docs/METAL_SHUFFLE.ja.md)

<details>
<summary>以前のCPU実測図（#14・#11、現行CPU計測とは別）</summary>

![PR #14のCPU比較](docs/figures/range-overview.ja.svg)

![PR #14の2冪比較](docs/figures/range-matrix.ja.svg)

![PR #11の順変換比較](docs/figures/launch-fft.ja.svg)

![PR #11の実用処理](docs/figures/launch-apps.ja.svg)

[PR #14詳細](docs/TRANSFORM_RANGE.ja.md) · [PR #11詳細](docs/FFT_DATAFLOW.ja.md) · [全実験の履歴](docs/EXPERIMENTS.ja.md)

</details>

<a name="applications"></a>

## 実用分野に何をもたらすか

<a name="audio"></a>

### 音声 — 複数チャンネル、低遅延DSP

PR #14の実用処理実験では、48 kHz、2,048点・512サンプルホップの32ch倍精度ストリーム全体で、Mac版は **225.135 / 298.125 µs**（p50 / p99）、vDSPは247.292 / 332.000 µs。WindowsではNewton8 443.600 / 588.400 µs、FFTW 432.050 / 611.000 µsと中央値・p99の順位が異なりました。窓、FFT、振幅、EQ、逆変換、重畳加算を含み、計時中のRustヒープ確保は0回。480点や960点などの窓も計測しています。実デバイス往復遅延、最大チャンネル数、電力は未計測。

[PR #14の音声・精度](docs/TRANSFORM_RANGE.ja.md#音声ストリーム) · [Windows音声](docs/TRANSFORM_RANGE.ja.md#windows-measurements) · [音声デモ](docs/media/fourier-radio-ab.mp3)

<a name="images"></a>

### 画像 — 広い非分離フィルターとメモリ予算

1,024四方・63四方カーネル・256四方FFTタイルのPR #11でのMac実測で、Newton由来の全処理は **16.607 → 8.428 ms**。通常Rust版8.336 ms、vDSP 7.942 ms、RealFFT 8.652 ms。自作版はRealFFTに近い水準まで到達しましたが、vDSPにはまだ届きません。再利用可能な領域は約242 KiB増えています。

![Macで保存したNewton混成の実出力と整数参照との差。誤差のみ独立に拡大表示](docs/figures/image-hybrid-output.ja.svg)

初期の両機種実験では、同じ実数FFTで全画面からタイルに切り替えるだけで、963四方の画像に対しMacで42.11 → 5.59 ms、Windowsで41.61 → 7.25 msへ短縮できました。パディング・メモリ配置・準備費用まで含めた実装選択が重要です。

[Macタイル実験](docs/IMAGE_HYBRID.ja.md) · [Windowsタイル実験](docs/IMAGE_HYBRID_WINDOWS.ja.md) · [時間とメモリの比較図](docs/figures/platform-tiled-padding.ja.svg)

<a name="flags"></a>

### 厳密WHT・フラグ集計 — 演算順序の探索

PR #14では256点WHTの軸順序2,520通りを探索し、同じ計画を2軸に適用する65,536点WHTを実装しました。全係数の厳密一致を維持し、通常16段と同じ1,048,576回の法加減算で以下の結果です（µs/変換）。

| 方式 | M4 Pro | Ryzen 7 5825U |
|---|---:|---:|
| 通常16段 | 118.375 | 196.950 |
| 探索した軸順 | 95.708 | 127.388 |
| 固定反射順 | 97.057 | **118.563** |

探索にはMacで7.259 ms、Ryzenで16.668 msを要し、再利用時の利点と準備費用は別です。Windowsでは固定反射順が最速で、探索が常に有利とは限りません。フラグ集計全体での最新カーネルの効果は別途検証が必要です。

[軸順序・実測・精度](docs/TRANSFORM_RANGE.ja.md#whtの軸順序と65536点への合成) · [Windows](docs/TRANSFORM_RANGE.ja.md#windows-measurements) · [フラグ実験](docs/WORKLOAD_STUDY.ja.md#flag-counts)

<a name="theory"></a>

## 何が高速化を生んだのか

- **AVX2の生成命令（#16）：** 旧版の倍精度16点カーネルではRustの汎用 `Fn` を経由し、SIMD補助関数への静的呼出箇所が86個残っていました。AVX2/FMA有効区間に固定長カーネルを直接展開することで、新しいfolded入口でのSIMD補助呼出箇所は0個になり、`vaddpd`、`vsubpd`、`vfmadd231pd` を確認しました。全体へのnative CPUフラグは不要で、計画作成時に命令セットを選択します。
- **データ配置（#16）：** 複素数と回転係数のYMMレーン配置、呼び出し側出力への直接書き込み、大きな倍精度変換のブロック分割。別の6プロセス対比較では16,384点倍精度順変換の直接書き込みが31.711 → 25.700 µs。作業領域に書く最初の候補は旧版より遅くなっていました。
- **汎用順逆変換（#15）：** 短い実数変換の4系列分解、独立したスペクトル入力の逆変換、正規化と出力の融合、Good–Thomas・混合基数・Rader・Bluesteinによる任意長、多次元の自然順／転置順。
- **以前のデータフロー最適化（#11/#14）：** 段融合・対称ビン共有・128点部分変換の局所完結。#14では65,536点倍精度実数FFTの論理的な中間読み書き1 MiBを削減しました（DRAM実測ではありません）。

原論文の厳密二入力線形ゲートの上界は $O_\varepsilon(n(\log n)^{1/2+\varepsilon})$（任意の $\varepsilon>0$）。実装は従来の $O(n\log n)$ のままで、簡約したNewton-8葉は既知のDIF FFT8、短い経路には通常カーネルを共有しています。`Newton8` は計画設定名であり、新アルゴリズムの優位を主張するものではありません。同等に最適化した通常方式も記録しています。厳密巡回DFTの再帰候補で理論上の節約を実現したわけではありません。

[生成命令・データ配置](docs/GENERAL_FFT.ja.md#ryzen-windows) · [以前のデータフロー導出](docs/FFT_DATAFLOW.ja.md) · [論文分析](docs/PAPER_ANALYSIS.md) · [再帰の必要条件](docs/LEVEL4_GATE.md)

### 上流の式・分解・配置の探索 (#18)

同じDAGから厳密検査と5点式のRust生成を行い、Good–Thomasの省メモリ／一括／列変換配置を比較する。5点実乗算は16→10まで削減できるが、演算数だけで採否を決めない。候補は `upstream-experiments` で明示選択する。[詳細と全結果](docs/UPSTREAM_OVERVIEW.ja.md) · [一次資料・証明範囲](docs/UPSTREAM_SOURCES.md)

<a name="roadmap"></a>

## 次に目指すもの

高速な葉を作るだけでなく、**演算グラフをCPUに合わせてコンパイルし、演算・配置・転送を同時に最適化できる研究基盤**へ発展させたいと考えています。

| 研究テーマ | 実用上の可能性 |
|---|---|
| 汎用FFT・IFFTの残る弱点改善：Ryzen非2冪・複素、Mac大規模単精度 | アプリケーションを問わず変換を高速化 |
| 長さ・バッチ数・CPU/GPU別の比較、冷間費用 | 速い経路を選択し、準備・転送・領域の費用も削減 |
| 畳み込み・フィルター・ストリーミングSTFT計画の拡張 | 繰り返し利用する場面での処理時間を短縮 |
| 自動コード生成・より大きな厳密回路と再帰 | 論文由来の演算削減が実機利益になる条件を探る |

これらは今後の研究目標であり、速度向上・省電力・実デバイス性能の保証ではありません。[詳しい研究計画と評価基準](docs/ROADMAP.ja.md)

<a name="reproduce"></a>

## 再現可能性・研究への参加

従来の外部ライブラリ比較の記録ではMac #15はデバッグ・リリース各51テスト、Windows #16は各50テストが通過しています（OS固有のテストを含む）。Windowsではrustdoc 1件・FFTW有効のSTFT 7件も通過。実数単体の最大相対L2誤差はMac f32 2.60e-7 / f64 2.15e-15、Windows f32 2.61e-7 / f64 2.16e-15。両機種の拡張計測区間のRustヒープ確保は0回。いずれも各計測版の記録です。

| 知りたいこと | 資料 |
|---|---|
| 上流最適化 (#18) | [3環境の結果](docs/UPSTREAM_OVERVIEW.ja.md) · [比較図の照合](scripts/upstream_overview.mjs) |
| 最新CPU実測・追試 | [Mac #15](docs/GENERAL_FFT.ja.md#測定と再現) · [Ryzen #16](docs/GENERAL_FFT.ja.md#ryzen-windows) · [Mac CSV](results/general-fft-comparison.csv) · [Ryzen CSV](results/ryzen-avx2-comparison.csv) |
| 以前の#14サイズ別FFT・WHT軸順序・ハードウェアカウンタ | [測定結果とWindows再現手順](docs/TRANSFORM_RANGE.ja.md) |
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
