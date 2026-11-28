# 実数FFTの計算とメモリ転送をどこまで削れたか

[English](FFT_DATAFLOW.md) · 日本語 · [概要](../README.ja.md)

2026年11月28日、Apple M4 Pro・macOS 26.6.2・1スレッドで、`main` の `65363b7` と最適化版を比較した。2,048点の倍精度実数順変換で、Newton8由来の経路は **5.818 → 2.073 µs**、同じ入出力を渡すvDSPは **2.288 µs** だった。8,192点では **10.896 µsと10.890 µs** で分布が重なる。1,024²画像の畳み込みではvDSPがなお速い。以下のNewton8は、元の8点式を代数的に簡約したV4を指す。[順変換の全標本](../results/raw/fft-dataflow-forward.csv) · [アプリの全標本と実行ファイルのハッシュ](../results/raw/fft-dataflow-apps.jsonl)

![最新の同条件実数FFT比較](figures/launch-fft.ja.svg)

## 8点のNewton式を最後まで展開する

8点入力の多項式を `P(t) = Σ xⱼ tʲ`、`q = exp(−iπ/4)` とする。偶数番の出力では `t⁴ = 1` なので、`xⱼ + xⱼ₊₄` の4点DFTで4ビンが決まる。奇数番では `t⁴ = −1` なので、`dⱼ = xⱼ − xⱼ₊₄` を係数とする3次式 `D(t)` だけが残る。

元のNewton評価を1次の差分まで残すと、`D[1,q] = d₁+d₂+d₃ + q(d₂+d₃) + q²d₃`。これを `D(1) + (q−1)D[1,q]` に戻すと項が消え、`q² = −i` から次の2組が得られる。

```
X₁, X₅ = (d₀ − i d₂) ± q  (d₁ − i d₃)
X₃, X₇ = (d₀ + i d₂) ± q³ (d₁ + i d₃)
```

非自明な定数乗算は2回の45度系回転に含まれる **実数乗算4回**。元の上下の三角積と係数表を両方省ける。残った回路は周波数間引き型の8点FFTで、通常版は入力を偶奇に分ける時間間引き型を使う。単体の倍精度8点葉は、連続する256行のバッチで **9.605 → 2.930 ns/行**、通常版も **2.930 ns/行**。8点Newton8計画の数値ヒープは **2,176 → 0 B**。元のNewton分解を調べるには `Variant::Reference`、`Fixed`、`Within`、`Across` を使える。この結果から独自の漸近的優位を帰結させることはできない。[8点葉の実装](../src/kernels/leaf.rs) · [計画と経路選択](../src/kernels/mod.rs)

## 2,048点で消えた処理

| 処理 | `main` | 最適化版 |
|---|---|---|
| 内部の1,024点複素FFT、16点葉の後 | radix-2を6段 | radix-8を2段 |
| その区間のデータ配列の論理的な読み＋書き | 192 KiB | 64 KiB |
| その区間の枝を回す係数の適用箇所 | 3,072 | 1,792 |
| 実数の内側1,023ビンの復元 | 各ビンで独立に回転 | 511組で回転を共有、中央1件は共役のみ |
| 読み取り専用の時間入力 | 作業配列に複素数を組み立てる | 隣り合う実数を1複素数として読み、最初の結果を出力に書く |

`M=N/2`、`A=Z[k]`、`B=conj(Z[M−k])`、`W=exp(−2πik/N)` と置く。`S=(1−iW)/2` を計画時に作ると、`T=S(A−B)` から `X[k]=B+T` と `X[M−k]=conj(A−T)` の両方が得られる。各組で平均を取り直す演算も消える。逆変換は同じ組に共役係数を使う。DCとNyquistは実数の和差、中央ビンは共役で処理した。RealFFTの半長化とビン共有を起点に、読み取り専用入力、同じ出力バッファ、逆向きの列まで整えた。[実数FFT実装](../src/kernels/real.rs) · [RealFFTの偶数長実装](https://github.com/HEnquist/realfft/blob/d0d4eee0525fd27c96c8a046d6d107acd5ed84a6/src/lib.rs)

段ごとの回転係数を各枝に連続配置した。残り16枝では `4×4` を使い、大きい配列上の最後のradix-2を避けた。インプレース複素変換では最終段が呼び出し元の配列へ直接書き、逆変換の共役と正規化もその書き込みで行う。表の転送量は各段で `1,024 × 16 B` を1回読み、1回書く計算。葉、係数、実数後処理は表の転送量に含めていない。実際のDRAM交通量は未計測である。[混合基数の実装](../src/kernels/engine.rs) · [RustFFTのNEON radix-4](https://github.com/ejmahler/RustFFT/blob/4758ab0dd6f256c50ac8987c75c9cb96152dc2ca/src/neon/neon_radix4.rs) · [FFTW3の分解とメモリ配置](https://www.fftw.org/fftw-paper-ieee.pdf)

このAPIで任意の倍精度2,048入力から自然順の全出力を返すには、入力16,384 Bを参照し、出力配列16,400 Bを定義する必要がある。これは論理的な入出力の下限である。実行時間にはキャッシュ、レジスタ、演算依存、命令の並行発行も効く。2×2ユニタリゲートに対する `Ω(N log N)` など、既知の回路下界には演算モデルの仮定がある。M4 Pro上の2.073 µsが絶対的な下限だという証明は得ていない。[Ailonの下界と計算モデル](https://arxiv.org/abs/1305.4745)

### 分解を選んだ根拠

2,048点の予備実験では、元の実装 **5.722 µs**、実数ビンの共有・配置変更・radix-4を入れてNewtonの三角積を温存した段階 **3.618 µs**、最初の4出力だけNewton評価 **3.170 µs**、1出力だけNewton評価 **2.922 µs**、その入力多項式を3次に縮約 **2.826 µs**、16点の読み出しと固定回転を整理 **2.404 µs**、広い段にradix-8を導入 **2.250 µs** となった。連続入力を先に読んで出力側へビット反転を移した試作は **3.143 µs** だった。追加のキャッシュ用タイル分割は2,048点で **2.250 → 2.243 µs**、8,192点で **11.422 → 11.550 µs** となり、採用を見送った。各段階は1プロセス・24バッチで方式ごとに出力領域が異なる。最終比較は次節の共通バッファで取り直した。[候補ごとの全バッチ](../results/raw/fft-dataflow-search.json)

## 倍精度実数順変換

単位はµs/変換。各セルは中央値。自作は同じ自動SIMD、RealFFTは3.5.0、内部のRustFFTは6.4.1。対照ライブラリの値は最適化版と同じプロセスの標本を採った。

| 実数点数 | `main` Newton8 | 最適化版 Newton8 | 最適化版 通常FFT | RealFFT | vDSP | `main` 比 |
|---:|---:|---:|---:|---:|---:|---:|
| 256 | 0.657 | **0.197** | 0.196 | 0.251 | 0.253 | 3.34倍 |
| 2,048 | 5.818 | **2.073** | 2.067 | 2.576 | 2.288 | 2.81倍 |
| 8,192 | 27.391 | **10.896** | 10.767 | 12.743 | 10.890 | 2.51倍 |

2,048点の第1〜第3四分位はNewton8 **2.052–2.106 µs**、vDSP **2.250–2.338 µs** で、4プロセスすべてでNewton8の中央値が小さかった。8,192点は **10.752–11.150 µs** と **10.753–11.089 µs** で、各方式が2プロセスずつ先行した。2,048点を `Cpu::Scalar` に固定しても **8.106 → 2.832 µs**。明示的なSIMDを使う前から仕事量の削減が効いている。コンパイラの自動ベクトル化は許可した。[計測コード](../benchmarks/fft-libraries/examples/real_forward.rs) · [各プロセスの標本](../results/raw/fft-dataflow-forward.csv)

各方式は同じ変更不可の入力と同じアドレスの出力を受け取り、自然順・非正規化の片側全ビンを返す。vDSPは偶奇の分割、特殊配置の両端の展開、0.5倍を含む。RealFFTは変更可能な作業入力へのコピーを含む。計画と領域は再利用した。ライブラリ固有のバッファを前後工程でも保持する場合は別条件になる。[Appleの実数FFTの配置と倍率](https://developer.apple.com/library/archive/documentation/Performance/Conceptual/vDSP_Programming_Guide/UsingFourierTransforms/UsingFourierTransforms.html)

## 音声、画像、有限体WHT

![実用処理・追加WHT反復比較](figures/launch-apps.ja.svg)

全処理1回の中央値 / p99。音声は48 kHz、2,048点、512サンプルの1ホップで、窓、順変換、振幅、EQ、逆変換、重畳加算を含む。画像は単精度1,024²、63²カーネル、256²タイル。カーネルのスペクトルを再利用し、タイルの充填から有効画素の書き戻しまでを測った。

| 処理 | `main` | 最適化版 | 同条件の対照 |
|---|---:|---:|---:|
| 音声 Newton8、1 ch（µs） | 13.584 / 38.500 | **7.125 / 31.917** | vDSP 7.500 / 16.000 |
| 音声 Newton8、32 chを順に処理（µs） | 445.646 / 528.333 | **230.041 / 271.208** | vDSP 248.083 / 308.083 |
| 音声 Newton8、32 chを一括処理（µs） | 522.500 / 619.875 | **240.791 / 300.417** | 通常FFT一括 241.958 / 300.500 |
| 画像 Newton8（ms） | 16.607 / 21.933 | **8.428 / 9.006** | vDSP 7.942 / 8.514、RealFFT 8.652 / 9.322 |
| 画像 通常FFT（ms） | 16.048 / 16.839 | **8.336 / 8.905** | 同上 |
| WHT 経路相殺、256点×512行（µs） | 157.854 / 195.583 | **83.416 / 109.042** | 通常WHT 90.188 / 193.458 |

- **音声**　過去3ホップの入力と重畳加算の履歴を循環させ、ホップごとの履歴シフトを除いた。チャンネル順のデータをそのまま使うため、一括変換でも半長計画を共有できる。32 chの一括計画は **609,280 → 41,968 B**、計画・ストリーム・入出力を合わせた既知の数値領域は **3,260,168 → 2,430,712 B**。1 chの逆変換単体も16回バッチで **4.904 → 2.220 µs**、同条件のvDSPは2.331 µsだった。[音声処理](../examples/audio_stft/study.rs)
- **画像**　各行の偶奇サンプルを半長の実数FFTへ直接渡し、複素スペクトルの転置状態を列変換、周波数積、逆列変換の間で共有する。転置器は4行×最大16列ずつ扱う。Newton8の明示的な使用量は **8,956,676 → 9,204,092 B**。再利用する平面のため約242 KiB増えた。計測終了後に各工程を分けて計った4回の中央値は、順変換 **3.593 ms**、逆変換 **3.855 ms**。vDSPはそれぞれ **3.143 ms** と **3.057 ms** で、残る時間差は両変換に現れた。[画像の変換と転置](../examples/image_hybrid/rust_fft.rs) · [各工程の計時](../results/raw/fft-dataflow-apps.jsonl)
- **WHT**　法998244353の4点反射は、全入力の和から逆順の各入力の2倍を引く。入出力の `diag(1,1,1,−1)` と中央2出力の交換を各4点ブロックに吸収すると、局所作用素は `H₂ ⊗ H₂` になる。1ブロックの法加減算は **11 → 8回**。全体の符号処理と出力の上位・下位4ビットの交換も消える。通常版は隣接する軸、経路相殺版は軸 `j` と `j+4` を組み合わせる。両者の局所算術量は同じである。[有限体WHT](../src/wht_kernel.rs)

短い処理はプロセスによって裾が振れた。上の4対では通常WHTのp99が **180.292 → 193.458 µs** に増えた。同じ実行ファイルを追加で16対起動したところ、通常WHTのp99は **141.875 → 111.625 µs**、Newton8音声1 chは **22.167 → 13.709 µs**、同じ新版ストリームのvDSPは **13.666 µs**。各音声方式8,192ホップ、各WHT方式1,616回を集計した。1 chの裾の順位は安定せず、リアルタイムの最悪値はこの測定からは決められない。[追加16対の全標本](../results/raw/fft-dataflow-latency.jsonl)

## 命令セットと検証

M4 ProのNEON実行では、倍精度の実数後処理は1回のループで2組・4ビンを出す。計測バイナリの順方向のループは分岐を含む21命令で、`ld2.2d` が3個、`fmul.2d` が2個、`fmla.2d` と `fmls.2d` が各1個。融合16点段の倍精度Newton8プローブは **1,438 → 505静的命令**、スタック相対ロード・ストアは **356 → 39箇所**。単精度Newton8も **1,005 → 516命令**。単精度の通常版プローブは逆に **341 → 540命令** で、個々の静的命令数とアプリの処理時間は別途確認する必要がある。プローブには関数の退避・復帰や境界検査も含む。[命令列・計数・バイナリハッシュ](../results/raw/fft-dataflow-simd.json) · [集計手順](../scripts/phase5_assembly.py)

x86-64のAVX2+FMA経路は、連続する2本の256ビットロードから実部・虚部を並べ、逆順の書き戻しにも連続ストアを使う。実数後処理の順方向ループは専用化の前後でf64 **60 → 48命令**、f32 **68 → 48命令**。RosettaのAVX2+FMA経路とスカラー経路でそれぞれ統合テスト7件に合格し、Windows x86-64向けのコンパイルも確認した。x86実機の実行時間は未計測。[SIMD実装](../src/kernels/lanes.rs) · [x86-64の命令列](../results/raw/fft-dataflow-simd.json)

- 実数順変換は3サイズすべてで全ビンを独立な直接DFTと照合した。最適化版Newton8の最大相対L2誤差は **2.57×10⁻¹⁵以下**、最大絶対誤差は **1.54×10⁻¹²以下**。任意の片側スペクトルからの逆変換、DC・中央・Nyquist、複数チャンネルとSIMD端数にも独立テストがある。[順変換の誤差](../results/raw/fft-dataflow-forward.csv) · [統合テスト](../tests/phase5.rs)
- 音声は70桁参照に対して2精度×3サイズ×2方式×10ケースを検証した。順逆・往復・有限長の波形・振幅を通じた最大相対L2誤差はf32 **1.93×10⁻⁷以下**、f64 **4.24×10⁻¹⁶以下**。画像は65通りの画像・カーネル・タイルの組合せを両方式で全画素照合した。最大絶対誤差は **2.39×10⁻⁷以下**。有限体WHTは参照ファイルの **131,072値** と完全一致し、全256基底の符号も検査した。アプリ、WHT、8点葉の計時中のRustヒープ確保は0回だった。[全精度記録](../results/raw/fft-dataflow-accuracy.jsonl) · [70桁参照の生成](../scripts/audio_reference.py)

## 再現

macOSのAccelerate、Rust、Python 3を使う。計測機はrustc 1.100.0、LLVM 23.1.6。リリースの既定フラグを使用し、CPUコア固定・周波数固定は行っていない。ルートのRustクレートは外部クレートに依存しない。AArch64の計測版は `a897818`。x86専用の変更を含む `555895c` で再ビルドし、計測した最適化版5実行ファイルのSHA-256がすべて一致した。ライブラリ利用時は `RealPlan::new(n, channels, Algorithm::Newton8, Cpu::Auto)` で計画を再利用する。通常FFTは `Algorithm::Classical`、複素FFTの高速版は `Variant::Fused` を指定する。

```sh
mkdir -p target
base_dir=$(mktemp -d "$PWD/target/fft-main.XXXXXX")
git archive 65363b761d5baca5f10ccf53cce8d61e95fed92d | tar -x -C "$base_dir"
mkdir -p "$base_dir/benchmarks/fft-libraries/examples"
cp benchmarks/fft-libraries/examples/real_forward.rs "$base_dir/benchmarks/fft-libraries/examples/"
cp examples/audio_stft/accelerate.rs "$base_dir/examples/audio_stft/"

cargo build --locked --release --manifest-path "$base_dir/Cargo.toml" --examples --target-dir "$PWD/target/main-baseline"
cargo build --locked --release --manifest-path "$base_dir/benchmarks/fft-libraries/Cargo.toml" --example real_forward --target-dir "$PWD/target/main-matched"
cargo build --locked --release --examples
cargo build --locked --release --manifest-path benchmarks/fft-libraries/Cargo.toml --examples --bins --target-dir "$PWD/target/final-external"

python3 -B scripts/fft_dataflow_bench.py \
  --baseline target/main-baseline/release/examples --candidate target/release/examples \
  --baseline-forward target/main-matched/release/examples/real_forward \
  --candidate-forward target/final-external/release/examples/real_forward \
  --libraries target/final-external/release/phase5-fft-libraries --out target/fft-dataflow-raw
cargo test --locked --all-targets
cargo test --locked --release --all-targets --features assembly-audit
python3 -B scripts/phase5_assembly.py --run
```

基準側へのコピーは、比較用プログラムとvDSPアダプターの共通 `Complex` 型インポートを揃えるために行う。各点数・各方式で64回ウォームアップし、`1,048,576 / N` 変換をまとめたバッチを24回、方式の順を回して計時する。基準版・最適化版を新しいプロセスで4対、先に起動する側を交替して測る。1D表の各セルは96バッチ平均の中央値。アプリのp99は個別に測った時間を併合し、小さい順で `ceil(0.99 × 標本数)` 番目を採った。計画作成、冷キャッシュ、並列実行には別の測定が必要になる。[測定スクリプト](../scripts/fft_dataflow_bench.py) · [ライブラリの依存バージョン](../benchmarks/fft-libraries/Cargo.lock)
