# 音声STFTと8点の幾何Newton分解

[English](AUDIO_STFT.md) · 日本語 · [プロジェクト](../README.ja.md)

48 kHzの合成音を短い区間に分け、周波数の変化を追いました。通常の複素radix-2 FFTと、8点の部分変換だけに論文由来の幾何Newton分解を使う実装を比べると、どちらも同じピークを捉えました。90フレームを処理した時間の中央値は、通常版が **1.007 ms**、ハイブリッド版が **1.921 ms** でした。

![375 Hzの定常音と0.5秒で1000 Hzから1500 Hzへ変わる音のスペクトログラム](audio-stft.svg)


![音声STFTの実行時間とNewton分解の誤差](figures/audio.ja.svg)

## 周波数の変化を追う

振幅0.60の375 Hz音と、振幅0.32で0.5秒に1,000 Hzから1,500 Hzへ切り替わる音を1秒間合成した。周期Hann窓2,048点（42.667 ms）と512点ホップ（10.667 ms）で、末尾をパディングせず90フレームを処理した。ビン間隔は **23.4375 Hz**。Hann窓では1音の成分が複数ビンに広がり、近い2音を識別できる間隔には窓の影響もある。

- 中心時刻0.234667秒では **375 Hzと1007.8125 Hz**（ビン16・43）。1,000 Hzはビンの間にある。
- 中心時刻0.768000秒では **375 Hzと1500 Hz**（ビン16・64）。1,500 Hzはビン中心にある。

計測には、非負の周波数に対応する1,025ビンすべての振幅計算を含めています。図とCSVには、ハイブリッド版の出力のうち2.4 kHz以下を載せました。dBFSはピーク振幅1を基準にし、Hann窓による振幅の減衰を補正しています。[スペクトログラムCSV](../results/raw/audio-stft.csv)

## 有限体WHTとの違い

有限体版は $\mathbb F_{998244353}$ 上で、二進群 $(\mathbb Z/2)^8$ の指標 $(-1)^{\operatorname{popcount}(j\,\&\,k)}$ を計算する。音声FFTは複素数上の巡回群 $\mathbb Z/N$ の指標 $e^{-2\pi i jk/N}$ を使います。有限体を浮動小数点に置き換えてもWalsh係数のままで、音声の周波数ビンにはならない。[固定WHTの分析](PHASE4_ROUTING.md)

固定版論文の§§6–8と定理8.1は、幾何評価を通じて複素巡回DFTも含む。上界が数えるのは、任意の体係数を使う厳密な二入力線形ゲート $au+bv$。実WHTの安定性に関する命題は固有の仮定を持ち、一般の複素DFTで別途検証が必要になる。[固定版原論文](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/paper.pdf)

今回のハイブリッドは幾何Newton評価を、対角スケーリングと上・下三角Toeplitz積の組合せで実装した。2,048点の最初の3段をフレームあたり256個の8点葉で置き換え、残りはCooley–Tukeyで合成する。較正と波形の再構成に使った逆変換は、どちらも通常のradix-2 FFTです。NextFFTlab v0.2.0のMIT実装を式の照合に用いた。[実装](../examples/audio_stft/newton.rs) · [上流実装](https://github.com/so-s1m0n/NextFFTlab/blob/cf5de0a83461a0df993ef98908bdf969f246dc2f/nextfft_lab/complex_geometric.py) · [上流精度データ](https://github.com/so-s1m0n/NextFFTlab/blob/cf5de0a83461a0df993ef98908bdf969f246dc2f/results/complex-geometric-a5.json)

## 精度・時間・メモリ

Apple M4 Pro、macOS 26.6.2、Rust 1.100.0 release、1スレッド。各21標本を交互に測定。計時範囲は窓掛け、変換、片側振幅出力まで。入力生成・係数準備・正解照合・逆変換・ファイル出力は別。

| 項目 | 通常radix-2 | Newton 8点ハイブリッド |
|---|---:|---:|
| 90フレーム中央値 | 1.007 ms | 1.921 ms |
| Q1–Q3 | 0.926–1.103 ms | 1.794–2.013 ms |
| 窓付きフレームの往復最大絶対誤差 | $4.73\times10^{-16}$ | $5.68\times10^{-15}$ |
| オーバーラップ加算後の最大絶対誤差 | $7.77\times10^{-16}$ | $6.33\times10^{-15}$ |

通常FFTと短い64点直接DFTの最大絶対誤差は $1.12\times10^{-14}$。実際の2,048点フレームの6ビンを直接計算した差は最大 $2.65\times10^{-13}$。全184,320複素係数のハイブリッド対通常FFTの最大絶対誤差は $2.78\times10^{-13}$、相対 $L_2$ 誤差は $2.39\times10^{-15}$。再構成は、窓二乗重みが0.1以上の46,837点で検証した。

単体の幾何Newton分解を独立DFTと比べた相対 $L_2$ 誤差は、8点 $2.43\times10^{-15}$、16点 $1.50\times10^{-13}$、32点 $8.29\times10^{-10}$、64点 **5.76%**。音声処理には8点だけを使った。

共通の明示バッファは入出力込み **1,187,536 bytes**（入力384,000、振幅出力738,000、窓・回転係数各16,384、再利用フレーム32,768）。ハイブリッドで **係数384 bytesと葉の一時領域256 bytes**が増える。逆変換の検査は別途761,856 bytes。単発の準備実測は共通45.7 µs、Newton係数の追加0.583 µs。観測RSSは3,584 KiB。[生データ・演算バッファ](../results/raw/audio-stft.json) · [実行ログ](../results/raw/audio-stft-rss.txt)

この試作は論文の部品を通常FFTに組み込んだもので、実測は約1.91倍の時間を要した。一般の回路上界を実用化するには、係数と補助変換を具体的に実装し、幅や入力に対する有限精度の安定性を確認し、同じ音声処理で速度・RAMを比較する必要がある。Accelerateと一般サイズの安定性は未検証。

## 再現

プロジェクトのルートで実行してください。必要なのはCargoとPythonの標準ライブラリだけです。

```sh
cargo build --locked --offline --release --example audio_stft
python3 scripts/bounded.py --seconds 30 --output target/audio-stft.json -- target/release/examples/audio_stft target/audio-stft.csv
python3 scripts/audio_stft_svg.py target/audio-stft.csv target/audio-stft.svg
cargo test --locked --offline --release --all-targets
```
