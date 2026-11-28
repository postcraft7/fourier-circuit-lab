# Ryzen 7 5825UでのWindowsネイティブ計測

[English](WINDOWS_BENCHMARK.md) · 日本語 · [プロジェクト](../README.ja.md)

2026年11月28日（JST）、HP Pavilion Aero 13-be1xxxで実測。AMD Ryzen 7 5825U（8コア16スレッド）、Windows 11 Pro 26H2（build 26300.10075）、OS認識メモリ15.34 GiB、AC接続、バランス電源プラン、各ワーカー1スレッド。Rust 1.100.0（`x86_64-pc-windows-gnu`、LLVM 23.1.5）、Clang 21.1.5（LLVM-MinGW UCRT）、FFTW 3.3.11（MSYS2 UCRT64）、Python 3.13.17、OpenCV 4.13.0（opencv-python-headless 4.13.0.92）、NumPy 2.4.2を使用。プロジェクト側のCPU固有最適化フラグはなく、ライブラリの内部CPUディスパッチは有効です。

[全標本・測定環境](../results/raw/windows-benchmark.jsonl) · [派生指標](../results/derived/windows-benchmark.json)

**音声・WHT・フラグ集計ではMacと同じ方向の判断が得られました。** 音声では環境に合う実数FFT、密なフラグ集計・有限体WHTでは従来方式が優位です。画像の選択はカーネル幅と実装によって異なります。CPU・OS・コンパイラ・ライブラリの差を含む実装全体の比較であり、CPU単体の性能差ではありません。Windowsでは[後続のMacタイルNewton実験](IMAGE_HYBRID.ja.md)は未実施です。

[音声](#audio-with-fftw) · [画像](#image-convolution-with-opencv) · [WHT・フラグ](#exact-wht-and-flag-counts) · [再現](#reproduce-on-windows)

<a name="主な結果"></a>
<a name="audio-with-fftw"></a>

## 音声：FFTWを使ったストリーミング

![両環境の音声p50とp99](figures/platform-audio.ja.svg)

[Macの音声実験](AUDIO_BACKENDS.ja.md)と同じRustパイプライン、入力生成、独立Decimal参照を使用。3つの単精度照合fixtureはMacとハッシュ一致し、倍精度fixtureはバイト列が異なったため各環境で独立な参照に照合しました。計時用Rust入力は同じseed生成器。FFTWは単精度・倍精度の実数変換をアライン済みバッファと `FFTW_ESTIMATE` 計画で実行。パック・コピー・スケーリング・窓・スペクトル・波形出力までを計時。1条件は5プロセス×512ブロックで、実機入出力や待ち時間は含みません。

精度18条件がすべて合格し、10種類のサイズ・精度・チャンネル構成すべてでFFTWが最小中央値。2,048点・32チャンネル・倍精度ではFFTWはRust radix-2の約3.53倍、Newton8の約4.57倍の速度（中央値の比）。同条件のFFTW計画2個とバッファ準備は中央値2.927 ms。Windows全76,800ブロックで処理期限超過0回でした。

| 方式（2,048点・32ch・倍精度） | Windows p50 / p99 (ms) | Mac p50 / p99 (ms) |
|---|---:|---:|
| FFTW / vDSP | **0.435 / 0.615** | **0.235 / 0.302** |
| Rust radix-2 | 1.534 / 2.112 | 0.699 / 1.564 |
| Newton8混成 | 1.987 / 3.024 | 0.998 / 1.197 |

波形のみの別要件では、同一513タップFIR・512フレームのホップでFFTW overlap-saveが **2.100 µs**、C++直接法が **21.100 µs**。どちらも波形・周波数応答の照合に合格しました。FFTW準備は2.733 ms。MacはFFT 0.917 µs・直接法6.417 µs/ホップ。[FIRの共通条件](AUDIO_BACKENDS.ja.md#波形だけを返す帯域制限)

<a name="image-convolution-with-opencv"></a>

## 画像：OpenCVの全画面方式

![両環境の全画面画像比較](figures/platform-image.ja.svg)

[Macの初回実験](WORKLOAD_STUDY.ja.md#image-convolution)と同じseedの単精度入力・空間ループ・ゼロ境界・線形畳み込み中央の入力サイズ出力を使用。OpenCV `filter2D` には反転カーネルを与えて真の畳み込みにし、大きいカーネルでは内部でDFTを使用する場合があります。明示的DFTは2のべきへのパディング、準備済みカーネルスペクトル、変換・積・正規化・クロップを含みます。常駐配列へのPython呼び出し（C++空間ループはctypes）を計時し、OpenCLは無効。3プロセス×5反復で、初回は計画生成を含み、入出力は確保済み。明示バッファはOpenCV非公開領域を含まず、Windowsのサンプリングworking setにはPythonも含まれます。

両OpenCV方式で全画素が合格。全検証条件で最大絶対誤差1.79e-7、最大相対L2誤差2.00e-7。ゼロ入力も厳密ゼロ。以下はカーネル再利用時の中央値（ms/枚）。

| 画像 | カーネル | C++空間ループ | OpenCV filter2D | OpenCV明示的DFT |
|---:|---:|---:|---:|---:|
| 128² | 7² | 0.152 | **0.038** | 0.324 |
| 128² | 63² | 6.287 | 0.915 | **0.330** |
| 512² | 7² | 1.395 | **0.360** | 7.147 |
| 512² | 63² | 105.648 | 7.189 | **6.877** |
| 1024² | 7² | 5.703 | **1.486** | 52.602 |
| 1024² | 63² | 407.643 | **25.335** | 54.855 |

7²の全3画像と1,024²/63²ではfilter2D、128²・512²/63²では明示的DFTが最速でした。1,024²/63²のfilter2D初回は26.124 ms、明示領域8,420,360 B（明示的DFTは75,513,348 B）。対応するMac初回実験は7²の全3画像でvImage、63²の全3画像で全画面vDSP FFTが最速でした。タイル実数FFTを加えた後続Mac実験とは分離して評価します。[OpenCV仕様](https://docs.opencv.org/4.x/d4/d86/group__imgproc__filter.html)

<a name="exact-wht-and-flag-counts"></a>

## 有限体WHTとフラグ集計

![両環境のWHT方式別時間](figures/platform-wht.ja.svg)

[同条件Rust/C++ WHT](CPP_BENCHMARK.ja.md)は有限体F998244353上の256点×512独立行。固定fixture・直接偶奇和に対して131,072出力を照合し、3ラウンド×31標本で言語順を交互に計測。通常WHTは両環境・両言語で経路相殺より短い中央値でした。単位はµs/バッチ、準備・変換・合計の標本は別計測です。

| 方式 | Windows再利用 (Q1–Q3) | Windows準備 | Windows準備＋変換 | Mac再利用 |
|---|---:|---:|---:|---:|
| Rust 通常WHT | **276.100** (271.000–281.200) | 80.800 | 356.400 | 189.417 |
| Rust 経路相殺 | 434.400 (431.900–439.200) | 79.600 | 515.000 | 294.334 |
| C++ 通常WHT | **239.900** (234.800–249.100) | 5.600 | 247.900 | 132.500 |
| C++ 経路相殺 | 450.000 (440.200–456.200) | 5.600 | 456.700 | 220.792 |

![両環境のフラグ集計最速方式](figures/platform-flags.ja.svg)

[フラグ集計](WORKLOAD_STUDY.ja.md#flag-counts)は同じ合成入力・方式順ローテーション・反復数を用い、全セルを総当たりまたは独立偶奇和に照合。Windowsで4×5件と32×48件は総当たりが0.050 / 0.531 µs、各8マスクは疎法1.275 µs、密な1,024×768件は通常WHT 2.800 µsで最速。ネイティブ1バイトマスクから37係数だけを返すと、32件では直接集計112.5 ns対WHT331.25 ns、2,048件ではWHT818.75 ns対直接集計6,587.5 nsでした。

<a name="再現手順"></a>
<a name="reproduce-on-windows"></a>

## Windowsで再現する

測定時のソースハッシュを確認するため、Git履歴を含むチェックアウトを使ってください。[Rust（rustup）](https://rust-lang.org/tools/install/)、[Python 3](https://www.python.org/downloads/windows/)、[x64 UCRT LLVM-MinGW](https://github.com/mstorsjo/llvm-mingw/releases/tag/20251104)、[MSYS2 UCRT64 FFTWパッケージ](https://packages.msys2.org/packages/mingw-w64-ucrt-x86_64-fftw)を用意します。FFTWは `ucrt64` の下にbin、include、libが来るように展開。Rustの同梱GNUリンカーと競合しないようLLVM-MinGWをPATHに追加せず、CXXにclang++.exeの絶対パスを指定します。

リポジトリのルートでPowerShellを起動し、2つのパスを環境に合わせて変更してください。

```powershell
rustup toolchain install 1.100.0-x86_64-pc-windows-gnu --profile minimal
$env:RUSTUP_TOOLCHAIN = '1.100.0-x86_64-pc-windows-gnu'
$env:CXX = 'C:\tools\llvm-mingw-20251104-ucrt-x86_64\bin\clang++.exe'
$fftw = 'C:\tools\ucrt64'

python -m venv .venv
.\.venv\Scripts\python.exe -m pip install numpy==2.4.2 opencv-python-headless==4.13.0.92
cargo test --locked --offline --release --all-targets
.\.venv\Scripts\python.exe scripts/windows_benchmark.py --run --fftw $fftw
.\.venv\Scripts\python.exe scripts/check_application_results.py
```

新規標本と集計の出力先は `target/windows-benchmark/`。一括検証は保存済みデータを確認します。各ワーカーは60秒の壁時計上限、900 MiBのサンプリングworking-set停止線で実行します。図だけを照合する場合は、Node.jsで `node scripts/application_figures.mjs --check` を実行してください。
