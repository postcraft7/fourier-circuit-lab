# FFTの長さ・精度・方向とWHTの軸順序

[English](TRANSFORM_RANGE.md) · 日本語

**過去の計測（#14）。** 後続のMac #15とRyzen AVX2 #16の最新実機結果は[GENERAL_FFT](GENERAL_FFT.ja.md)を参照。本資料の値は#14当時の記録であり、現行実装の性能ではない。

![最新の両CPU実数FFT実測](figures/range-overview.ja.svg)

![両CPUの全2冪・精度・方向の速度比](figures/range-matrix.ja.svg)

Apple M4 Proの倍精度実数順変換では、128～524,288点の連続する13個の2冪で、Newton8経路の中央値が同じ入出力契約のRealFFTとvDSPを両方下回った。単精度順変換で両方を下回ったのは2,048点。1,048,576点では倍精度でRealFFT、単精度でvDSPが先行した。[全2冪の生ログ](../results/raw/fft-range-powers.jsonl)

## 測定条件と読み方

2026年11月29日、macOS 26.6.2、Rust 1.100.0、LLVM 23.1.6、単一スレッドの通常のreleaseビルド。比較元はPR #11を含む `1de558c`。今回のFFTコアは `63ea35c`、WHTは `9a8a86a`、範囲計測のハーネスは `3e3febf`、最終音声ビルドは `1d47df7` で追跡できる。全手法が同じアドレスの不変入力・呼び出し元の出力を使う。順変換は自然順の無正規化片側スペクトル、逆変換は独立に生成したスペクトルから計算する正規化済み実数列とした。vDSPのパッキング・係数補正、RealFFTの入力保存・逆方向の正規化も時間に含む。計画構築・正解照合は区間外。RealFFT 3.5.0はRustFFT 6.4.1を使用した。[計測実装](../benchmarks/fft-libraries/examples/real_range.rs) · [Appleの実数FFT形式](https://developer.apple.com/library/archive/documentation/Performance/Conceptual/vDSP_Programming_Guide/UsingFourierTransforms/UsingFourierTransforms.html) · [RealFFTの仕様](https://docs.rs/realfft/3.5.0/realfft/)

各ビルドを独立4プロセスで実行し、基準版と今回版の起動順を交替した。各条件8バッチ、各バッチ直前に同じ計画をウォームアップし、実装の順も回した。2冪は1バッチあたり最低1,048,576サンプル、その他の長さは262,144サンプル。表は各プロセスのバッチ中央値を取り、その4値の中央値を示す。1変換あたりの時間で、CPU周波数・コアは固定していない。全長・両精度・両方向の絶対時間と4プロセスの範囲は `fft_range.py --summarize` で取り出せる。[集計スクリプト](../scripts/fft_range.py)

## 2冪の全サイズ

下表は **速い方の外部実装の時間 ÷ 自作Newton8の時間**。1より大きければ自作の所要時間が短い。右2列は倍精度順変換の絶対時間（µs）。倍精度順の13サイズのうち、11サイズでは4プロセスすべてで両外部実装を上回った。65,536点と262,144点は4プロセスの一部で順位が入れ替わった。

| 実数点数 | f32 順 | f32 逆 | f64 順 | f64 逆 | f64 順 自作 | f64 順 外部最速 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 0.743 | 0.617 | 0.964 | 0.904 | 0.048 | 0.046 (RealFFT) |
| 128 | 0.796 | 0.670 | 1.198 | 1.083 | 0.096 | 0.114 (RealFFT) |
| 256 | 0.629 | 0.577 | 1.277 | 1.066 | 0.196 | 0.250 (RealFFT) |
| 512 | 0.610 | 0.529 | 1.107 | 0.983 | 0.464 | 0.513 (vDSP) |
| 1,024 | 0.894 | 0.828 | 1.146 | 1.049 | 0.982 | 1.125 (vDSP) |
| 2,048 | 1.098 | 1.015 | 1.252 | 1.207 | 1.877 | 2.350 (vDSP) |
| 4,096 | 0.862 | 0.795 | 1.197 | 1.056 | 4.500 | 5.388 (vDSP) |
| 8,192 | 0.829 | 0.720 | 1.111 | 1.122 | 9.777 | 10.861 (vDSP) |
| 16,384 | 0.777 | 0.741 | 1.149 | 0.948 | 24.924 | 28.635 (vDSP) |
| 32,768 | 0.802 | 0.681 | 1.595 | 1.339 | 47.502 | 75.744 (RealFFT) |
| 65,536 | 0.684 | 0.641 | 1.180 | 1.073 | 119.195 | 140.639 (RealFFT) |
| 131,072 | 0.661 | 0.585 | 1.234 | 1.138 | 275.987 | 340.578 (RealFFT) |
| 262,144 | 0.750 | 0.659 | 1.168 | 1.065 | 537.779 | 627.859 (RealFFT) |
| 524,288 | 0.638 | 0.585 | 1.165 | 1.101 | 1,301.734 | 1,516.818 (RealFFT) |
| 1,048,576 | 0.619 | 0.604 | 0.953 | 0.852 | 3,021.031 | 2,879.365 (RealFFT) |

前回と今回を同じハーネスで測ると、2,048点・倍精度順は **2.074 → 1.877 µs**、8,192点は **10.934 → 9.777 µs**。2,048点の今回の通常FFTは **1.869 µs**。今回の8点Newton葉も既知の周波数間引き型の回路で、計測結果はこの実装とデータ配置の比較である。単精度順では2,048～1,048,576点の全10サイズでPR #11より **1.52～1.71倍** 速かった。256点単精度順は **0.175 → 0.179 µs** で小さな後退もある。[8点式の導出](FFT_DATAFLOW.ja.md) · [全標本と誤差](../results/raw/fft-range-powers.jsonl)

### 大きい変換のデータ移動

融合版の内部複素長が1,024以上でSIMDが使えるとき、初段に128点の部分変換を選ぶ。複素長を `128 × S` と書くと、同じ時刻位置の隣接する剰余類をまとめてロードできる。各レーンの8組の16点結果を小さな作業領域に置き、直ちにradix-8で結合する。残りの段が受け取るビット反転順の位置に、完成した128点の行を書き出す。従来の16点とradix-8の間にあった全配列の中間書き込みと読み戻しを省ける。f64実数の65,536点では論理1 MiB、1,048,576点では16 MiBに相当する。128点の中間値はNEONで4 KiB、AVX2で8 KiB。小さい変換とスカラーは16点経路を使い、8点複素変換には単体の葉がある。[128点の実装](../src/kernels/engine.rs) · [適用条件](../src/kernels/mod.rs)

## 任意の正の長さ

`RealPlan::new(n, channels, algorithm, cpu)` はf32/f64の正の長さに対応する。各チャンネルの入出力はNサンプルと `floor(N/2)+1` ビン。偶数長は偶奇サンプルを複素数に詰めて半長変換し、奇数長は全長変換とエルミート対称性を用いる。DCの虚部はゼロ、Nyquistビンが存在するのは偶数長だけである。奇数長の最高ビンの虚部にも信号があり、逆変換で使う。チャンネル間で計画・作業領域を共有する。複素数用の公開 `Plan` は従来の2冪用APIとして使える。[実数計画](../src/kernels/real.rs) · [任意スペクトルからのテスト](../tests/real_lengths.rs)

内部の複素長に3または5の因子があれば、小さな変換とradix-3/5の結合へ再帰分解する。17、257、65,537では3のべきが非零添字を巡回するので、Raderの置換で長さ `p−1` の巡回畳み込みに写せる。その他の大きな残余長にはBluesteinを使う。チャープ、変換済みの畳み込み係数、作業領域を計画に保持するため、同じ計画の順逆実行中は再確保を要しない。利用者が渡した長さの周波数格子を保つ。3、5、7点の葉では入力と鏡像を組にし、2個の出力で偶成分を共有する。[任意長の実装](../src/kernels/length.rs) · [Raderの原論文](https://norbertwiener.umd.edu/Research/papers/prime.pdf)

| 非2冪の実数点数 | f32 順 自作 / RealFFT（µs） | f64 順 自作 / RealFFT（µs） | f64 逆 自作 / RealFFT（µs） |
| ---: | ---: | ---: | ---: |
| 7 | 0.011 / 0.011 | 0.011 / 0.012 | 0.018 / 0.014 |
| 15 | 0.031 / 0.015 | 0.035 / 0.019 | 0.051 / 0.026 |
| 17 | 0.084 / 0.017 | 0.090 / 0.031 | 0.103 / 0.035 |
| 31 | 0.216 / 0.055 | 0.243 / 0.070 | 0.259 / 0.076 |
| 63 | 0.195 / 0.097 | 0.203 / 0.126 | 0.233 / 0.132 |
| 96 | 0.149 / 0.101 | 0.169 / 0.123 | 0.186 / 0.128 |
| 127 | 0.850 / 1.628 | 1.100 / 1.827 | 1.173 / 1.846 |
| 255 | 1.641 / 0.479 | 1.820 / 0.686 | 1.983 / 0.699 |
| 257 | 0.996 / 2.241 | 1.192 / 2.629 | 1.348 / 2.656 |
| 480 | 1.010 / 0.494 | 1.116 / 0.641 | 1.171 / 0.664 |
| 960 | 1.828 / 1.017 | 1.965 / 1.385 | 2.059 / 1.427 |
| 1,000 | 3.170 / 2.480 | 3.153 / 3.025 | 3.326 / 3.048 |
| 1,009 | 5.393 / 11.257 | 10.507 / 13.438 | 10.979 / 13.630 |
| 1,536 | 1.958 / 1.297 | 2.338 / 1.843 | 2.519 / 1.886 |
| 4,410 | 24.559 / 9.254 | 29.963 / 12.067 | 29.824 / 11.887 |
| 48,000 | 148.819 / 158.736 | 174.554 / 224.760 | 184.833 / 224.221 |
| 65,537 | 384.177 / 801.302 | 714.081 / 1,126.734 | 792.112 / 1,156.034 |

2精度・両方向に共通して自作がRealFFTを上回ったのは、今回測った非2冪17長のうち **127、257、1,009、48,000、65,537点**。各条件4プロセスすべてで先行した。480点、960点、4,410点などではRealFFTが速い。255点・倍精度順では、初回試作の **3.925 µs** が短い奇数葉と17点Rader導入後に **1.834 µs** になった。長さを広げても速さの順位は因数分解や精度で変わる。比較に使ったvDSPの `fft_zrip[D]` アダプターは非2冪を対象外として生ログに記録した。[非2冪の全標本](../results/raw/fft-range-other.jsonl) · [短い葉の同一条件比較](../results/raw/fft-range-small-kernels.jsonl)

## 音声ストリーム

48 kHzで、4ホップの解析・再合成窓に対し、各ホップの窓掛け、順変換、全振幅、EQ、逆変換、重畳加算、出力までを測った。ストリームの窓長は4の倍数を取り、正のチャンネル数を指定できる。p50はプロセス中央値の中央値、p99は4プロセス計2,048ホップの99パーセンタイル。各プロセス64ホップの暖機後に512ホップを測った。

| 窓長・精度・チャンネル | 1ホップの時間枠 | Newton8 p50 / p99（µs） | 単チャンネルFFTの計画作成（µs） |
| --- | ---: | ---: | ---: |
| 480・f32・2 ch | 2.50 ms | 5.146 / 12.750 | 6.208 |
| 960・f64・6 ch | 5.00 ms | 32.291 / 118.375 | 8.084 |
| 1,000・f64・3 ch | 5.21 ms | 23.250 / 49.584 | 7.792 |
| 2,048・f64・32 ch | 10.67 ms | 225.135 / 298.125 | 14.375 |

32チャンネルの同条件で、通常FFTは224.104 / 290.584 µs、vDSPは247.292 / 332.000 µs。FFTの準備時間は独立に測っており、4条件すべてでストリーム実行中のRustヒープ確保は0回だった。同じ4条件を移植対応前のビルドでも測った。960点6チャンネルのp50は32.272 µs、p99は47.125 µsで、上表の再測定ではp99が118.375 µsまで変動した。各窓長で、乱数で生成した雑音・インパルス・定数・Nyquist・オフビン等の入力と有限長クリップを70桁Decimalで照合し、波形・振幅まで確認した。[最終音声ビルドの測定と精度ログ](../results/raw/fft-range-audio.jsonl) · [初回の音声測定](../results/raw/fft-range-audio-first.jsonl) · [窓・変換を含む実装](../examples/audio_stft/study.rs) · [独立オラクル](../scripts/audio_reference.py)

## WHTの軸順序と65,536点への合成

256点WHTの8個のビット軸を2個ずつ結合する。ペア内の交換を同一視して段順を区別すると、`28 × 15 × 6 × 1 = 2,520` 通りある。`WhtPlan::tune(cpu, sample)` は全候補を短い接頭部で測り、上位12候補と固定2順を元のバッチで再測定して選ぶ。`WhtPlan::with_schedule(plan.schedule(), cpu)` で計測済みの順を再現できる。推定用と評価用の入力・乱数シードを分け、評価は独立5プロセスで行った。固定順のAPIでも、SIMD幅に満たない余りやスカラー実行にはその軸専用のコードを使う。[軸順の列挙と選定](../src/wht_kernel/schedule.rs) · [全2,520順の直接和検査](../tests/wht_schedule.rs)

| M4 Pro・Auto、各バッチ µs | 既定隣接 | 既定反射 | 同じ専用コードの隣接順 | 同じ専用コードの反射順 | 探索した順 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1行 | 0.197 | 0.241 | 0.195 | 0.243 | 0.166 |
| 4行 | 0.645 | 0.607 | 0.589 | 0.599 | 0.591 |
| 9行 | 1.477 | 1.439 | 1.377 | 1.423 | 1.347 |
| 32行 | 5.046 | 4.669 | 4.610 | 4.633 | 4.574 |
| 512行 | 84.885 | 79.520 | 77.625 | 77.958 | 77.552 |

端数経路を変える前の1行は既定隣接0.968、反射0.970 µs。探索にはAutoで条件別に約2.3～9.7 msかかる。4行では同じ専用コードの隣接順がわずかに速く、512行での同順との差は約0.1%。固定実装、軸ごとの専用コード、実行順序それぞれが時間に影響する。軸順探索が常に最速とは結論できない。[生の反復・選択順・準備時間](../results/raw/wht-axis-schedules.jsonl) · [端数経路変更前の対照](../results/raw/wht-axis-schedules-before-tail.jsonl)

`transform_squares` は同じ256点計画を下位・上位8ビットの各軸に適用し、2回の転置を含めて65,536点の自然順に戻す。独立な通常の16段WHTは118.375 µs、固定隣接の合成101.703 µs、反射順の合成97.057 µs、探索順の合成 **95.708 µs**。探索版は通常1Dに5/5、固定反射に4/5のプロセスで先行。全係数が有限体上で完全一致した。探索設定7.259 ms、転置用256 KiBと内部4 KiBを繰り返し使う。両方式とも法加減算は1,048,576回であり、この再帰構成から漸近指数の改善は導けない。[合成と転置](../src/wht_kernel.rs) · [直接比較の実装](../examples/wht_schedule.rs)

## 実機カウンタ

変換の準備と暖機を済ませてから、Darwinの `proc_pid_rusage(RUSAGE_INFO_V4)` で自プロセスの命令数とサイクル数の差分を取得した。以下は倍精度実数順変換1回当たり、5プロセスの中央値。別のXcode Instruments CPU Counters記録ではメインスレッドの計測区間に完全に入る10 ms区間だけを集計した。L1Dロードミスは1,000サイクル当たり、各条件1トレース。DRAMの転送量は未測定である。[FFTカウンタの全標本](../results/raw/fft-range-counters.jsonl) · [Appleのカウンタ定義](https://github.com/apple-oss-distributions/xnu/blob/main/bsd/sys/resource.h) · [CPU Counters](https://developer.apple.com/documentation/xcode/addressing-cpu-bottlenecks)

| 実数点数 | 命令数 PR #11 → 今回 | サイクル PR #11 → 今回 | vDSP サイクル | L1Dロードミス密度 PR #11 / 今回 / vDSP |
| ---: | ---: | ---: | ---: | ---: |
| 2,048 | 42,939 → 41,966 | 8,380 → 7,608 | 9,184 | 0.176 / 0.149 / 0.444 |
| 65,536 | 1,943,658 → 1,905,287 | 578,126 → 470,448 | 768,980 | 197.028 / 191.757 / 100.209 |
| 1,048,576 | 39,232,426 → 38,613,596 | 14,787,978 → 12,128,538 | 17,627,939 | 203.794 / 221.043 / 104.793 |

65,536点ではPR #11からサイクルが18.6%減り、L1Dロードミス密度も低下した。104万点ではサイクルが18.0%減った一方、ミス密度は上がった。vDSPは同サイズでさらに低いミス密度を記録した。これらの観測だけでキャッシュミスを順位の単一原因に特定することはできない。

256点WHTでは古典順→反射順のサイクル中央値が、7行で **5,153 → 5,472**、32行で **21,686 → 20,023**、512行で **374,049 → 355,355**。512行では命令数も2,682,628 → 2,520,480に減った。端数を含む7行では古典順が有利で、同じ数の法加減算でも負荷と実行順序の組み合わせで順位が入れ替わる。[WHTカウンタの全標本](../results/raw/wht-range-counters.jsonl) · [計測コード](../examples/fft_counters.rs)

<a name="windows-measurements"></a>

## Windowsの実測結果

2026年11月29日（JST）、Ryzen 7 5825U、Windows 11 Pro 26H2、AC接続、バランス電源プランで計測した。Rust/Cargo 1.100.0、`x86_64-pc-windows-gnu`、通常のreleaseビルド、1スレッドを使用。Macと同じ長さ・精度・方向・反復数で、PR #11のマージコミット `1de558c` と今回版を同じハーネスで比較した。単体FFTの外部実装はRealFFT 3.5.0とRustFFT 6.4.1、2,048点の音声ストリームの外部実装はFFTW 3.3.11。上記のInstrumentsとDarwinのカウンタはMacで取得した。 [計測環境とコミット](../results/raw/fft-range-windows-env.json)

### サイズ別の実数FFT

倍精度の順変換、µs/変換。各プロセスで実行順を回した8バッチの中央値を求め、さらに独立4プロセス間の中央値を取った。今回のNewton8は表の4長でPR #11より短かった。2冪の15長・2精度・両方向の全60条件では、RealFFTの中央値がNewton8を下回った。 [2冪の全標本](../results/raw/fft-range-windows-powers.jsonl)

| 実数点数 | PR #11 Newton8 | 今回のNewton8 | 今回の通常FFT | RealFFT |
| ---: | ---: | ---: | ---: | ---: |
| 2,048 | 9.105 | 2.788 | 2.754 | 2.746 |
| 8,192 | 41.942 | 17.291 | 17.625 | 14.119 |
| 65,536 | 435.077 | 216.048 | 238.242 | 177.002 |
| 1,048,576 | 11,941.025 | 6,966.400 | 6,544.775 | 6,200.600 |

非2冪の17長では両精度・両方向の全出力が照合に合格した。Newton8の中央値がRealFFTより短かったのは、68条件のうち7点の単精度順と65,537点の倍精度逆の2条件。2冪と非2冪を合わせた今回版Newton8の最大相対L2誤差は、単精度で約2.60×10⁻⁷、倍精度で約2.15×10⁻¹⁵だった。 [非2冪の全標本](../results/raw/fft-range-windows-other.jsonl)

任意長FFTの初期実装 `4f65799` と別に比較すると、255点・倍精度順のNewton8は24.234 µsから3.388 µsに短縮した。4,410点では109.610 µsから110.158 µsに変わった。 [短い葉の比較標本](../results/raw/fft-range-windows-small-kernels.jsonl)

### 音声ストリーム

48 kHzの全処理を含む1ホップのp50 / p99（µs）。p50は独立4プロセスの中央値の中央値、p99は各512ホップを合わせた2,048標本の99パーセンタイル。全区間で期限超過0回、計時中のRustヒープ確保0回。波形とスペクトルの精度検査にも合格した。計時区間外にあるFFTW計画の作成と解放を直列化した版で再計測した。 [全タイミングとDecimal照合](../results/raw/fft-range-windows-audio.jsonl) · [FFTWのスレッド安全性](https://fftw.org/fftw3_doc/Thread-safety.html)

| 窓長・精度・チャンネル | Newton8 | 通常FFT | FFTW |
| --- | ---: | ---: | ---: |
| 480・f32・2 ch | 11.500 / 17.100 | 11.450 / 13.700 | — |
| 960・f64・6 ch | 67.450 / 95.800 | 67.200 / 96.200 | — |
| 1,000・f64・3 ch | 46.750 / 78.200 | 46.700 / 60.700 | — |
| 2,048・f64・32 ch | 443.600 / **588.400** | 448.225 / 614.500 | **432.050** / 611.000 |

### 厳密WHT

256点×512行の`Auto`では、固定隣接147.475 µs、固定反射141.375 µs、探索順145.825 µsだった。軸順の探索には中央値19.986 msを要した。別途 `phase5` でPR #11と対にして計測した固定順の中央値は、隣接が114.100 µsから144.100 µs、反射が109.600 µsから138.800 µsに増えた。

65,536点では固定反射順の合成が **118.563 µs** で最短だった。探索順の合成は127.388 µs、探索の準備は16.668 ms、通常の16段WHTは196.950 µsだった。`Auto`とスカラーの両方で全係数が厳密一致した。 [5プロセスの軸順・PR #11の対照](../results/raw/wht-axis-schedules-windows.jsonl)

Windowsネイティブのデバッグ・リリースで各42テストが通過した。画像65形状は2方式とも全画素が合格し、最大絶対誤差は2.39×10⁻⁷以下。音声の追加回帰検査12条件も合格した。 [Windowsの画像・音声回帰検査ログ](../results/raw/fft-range-windows-validation.jsonl)

## 再現とWindows実測

Gitのチェックアウト、Rust、Python 3を使う。WindowsではPowerShellで次を実行できる。2つのビルドを同じハーネス、同じCargo.lockで作り、作業ツリーを切り替えずに基準コミットと比較する。外部比較用クレートの初回取得にはネットワークを使用する。出力ファイル名は実行ごとに新しくする。

```powershell
cargo test --locked --release --all-targets
python scripts/fft_range.py --build-baseline 1de558c --out target/ryzen-fft-powers.jsonl --rounds 8 --points 1048576
python scripts/fft_range.py --build-baseline 1de558c --sizes 7,15,17,31,63,96,127,255,257,480,960,1000,1009,1536,4410,48000,65537 --out target/ryzen-fft-other.jsonl --rounds 8 --points 262144
python scripts/fft_range.py --build-baseline 4f65799 --sizes 7,15,63,255,4410 --methods newton8 --direction forward --out target/ryzen-fft-small-kernels.jsonl --rounds 8 --points 262144
python scripts/fft_range.py --summarize target/ryzen-fft-powers.jsonl
git worktree add --detach target/wht-pr11 9c72b0139ab06e91e63c9bc862b402e4dfb78704
python scripts/wht_schedule_study.py --previous target/wht-pr11 --out target/ryzen-wht.jsonl
```

リリースビルドで音声の窓・順逆FFT・EQ・重畳加算までを比較するには、同じチェックアウトで次を実行する。

```powershell
cargo build --locked --release --example audio_stft
python -B scripts/audio_range.py --binary target/release/examples/audio_stft.exe --out target/ryzen-audio.jsonl
```

Windowsで上記のFFT・WHT・音声比較にFFTWは不要。今回の音声実測と同じくFFTWを加える場合は、導入手順に従って変数 `$fftw` をUCRT64のディレクトリに設定し、次を実行する。 [WindowsでのFFTW導入](WINDOWS_BENCHMARK.ja.md#reproduce-on-windows)

```powershell
$env:Path = "$fftw\bin;$env:Path"
cargo rustc --locked --release --example audio_stft --features fftw -- "-Lnative=$fftw/lib"
python -B scripts/audio_range.py --binary target/release/examples/audio_stft.exe --control fftw --out target/ryzen-audio-fftw.jsonl
```

Macで音声とカウンタを再現するコマンドは以下のとおり。基準カウンタを重ねる場合は、PR #11のチェックアウトにも現行の `examples/fft_counters.rs` をコピーして同じ設定でビルドし、スクリプトに `--baseline <基準の実行ファイル>` を渡す。

```sh
cargo build --locked --release --example audio_stft --example fft_counters
python3 -B scripts/audio_range.py --binary target/release/examples/audio_stft --out target/audio-range.jsonl
python3 scripts/fft_counters.py --binary target/release/examples/fft_counters --sizes 64 2048 8192 65536 262144 1048576 --trials 5 --xctrace /Applications/Xcode.app/Contents/Developer/usr/bin/xctrace --trace-sizes 2048 65536 1048576 --out target/fft-counters.jsonl
python3 scripts/fft_counters.py --binary target/release/examples/fft_counters --workload wht --sizes 7 32 512 --trials 5 --xctrace /Applications/Xcode.app/Contents/Developer/usr/bin/xctrace --trace-sizes 512 --out target/wht-counters.jsonl
```

## 精度と移植性

密な入力の片側スペクトルと、独立に作ったスペクトルからの逆変換を全出力で照合した。Newton8の2冪の最大相対L2誤差はf32で1.63×10⁻⁷、f64で6.99×10⁻¹⁶以下。非2冪ではそれぞれ2.60×10⁻⁷、2.15×10⁻¹⁵以下だった。小さい長さには直接DFTを使い、大きい非2冪の参照値には全長の複素Bluesteinと5ビンの独立な直接和を使った。両自作方式で65形状の画像を全画素で照合し、最大絶対誤差は2.39×10⁻⁷以下。音声の有限長クリップでは、波形・振幅を合わせた最大相対L2誤差はf32で1.80×10⁻⁷、f64で4.78×10⁻¹⁶以下だった。[画像・音声の回帰検査ログ](../results/raw/fft-range-validation.jsonl) · [検査スクリプト](../scripts/phase5_coverage.py) · [音声ストリームの照合](../results/raw/fft-range-audio.jsonl)

M4 Proでデバッグ・リリース各44テストが通過した。Rosetta上のx86-64ではAVX2/FMAを有効にしてFFT・WHTの14統合テストが通過した。Windows GNU x86-64向けにはコア・examples・テスト・外部比較クレートがクロスターゲットの型検査を通過した。
