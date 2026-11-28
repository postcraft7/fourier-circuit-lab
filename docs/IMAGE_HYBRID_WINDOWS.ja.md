# Ryzen 7 5825Uでの画像タイル畳み込み

[English](IMAGE_HYBRID_WINDOWS.md) · 日本語 · [M4 Proの結果](IMAGE_HYBRID.ja.md)

[両環境の同条件タイル比較図](figures/platform-tiled-image.ja.svg) · [両環境のパディング・メモリ比較図](figures/platform-tiled-padding.ja.svg)

M4 Pro版と同じ画像サイズ、カーネル幅、FFTサイズ、反復数でWindowsネイティブ計測を行いました。Rustの通常radix-2、Newton-8混成、FFTWの単精度実数FFTには共通のoverlap-save処理を使い、C++空間ループ、OpenCV `filter2D`、OpenCVの全画面DFTも計測しました。`filter2D` はカーネルが大きいと内部でDFTを使う場合があります。 [生データと計測環境](../results/raw/image-hybrid-windows.jsonl) · [再集計結果](../results/derived/image-hybrid-windows.json)

3つのFFT方式は65種類の画像・カーネル・タイル条件で整数の空間畳み込みと全画素を照合し、ゼロ入力、角やタイル境界のインパルス、チェッカーボードを含めて合格しました。参照値のチェックサムはMac版と一致しました。OpenCVの2方式も19条件すべてで全画素の検証に合格しました。

## 計測結果

2026年11月28日（JST）に、Ryzen 7 5825U、Windows 11 Pro 26H2、AC接続で計測しました。249条件を各5プロセスで実行し、ウォーム時の画像6,225枚を計時しました。1,024四方では、最速の中央値がカーネル幅11の `filter2D`（3.42 ms）から幅13のFFTW（5.99 ms）に切り替わりました。 [13種類のカーネル幅の結果](IMAGE_HYBRID_WINDOWS.md#kernel-width-and-tile-size)

| 1,024四方・63四方カーネル | 初回 (ms) | 再利用時 (ms/枚) |
|---|---:|---:|
| FFTW実数FFT、256四方タイル | **15.62** | **10.51** |
| Rust radix-2、256四方タイル | 37.53 | 37.21 |
| Newton-8混成、256四方タイル | 50.59 | 49.19 |
| OpenCV `filter2D` | 25.51 | 25.09 |
| C++空間ループ | 405.20 | 398.64 |

同じタイルや全画面FFT条件で比べると、Newton-8混成の再利用時中央値は通常radix-2より64条件すべてで長く、1.20〜1.38倍でした。初回中央値では63条件で通常radix-2が短くなりました。

幅63のカーネルでは画像の辺が962から963になると、全画面FFTに必要な辺が1,024から2,048に増えます。963四方ではFFTWの256四方タイルが全画面方式の **41.61 ms・39.122 MiB** を **7.25 ms・7.594 MiB** に抑えました。ここでのメモリは呼び出し側の入出力を含む明示領域です。 [初回、再利用、メモリの比較](IMAGE_HYBRID_WINDOWS.md#padding-first-image-and-memory)

![カーネル幅とWindowsでの畳み込み時間。3つのFFTは256四方に固定](figures/image-hybrid-crossover-windows.ja.svg)

<a name="reproduce-on-windows"></a>

## 再現手順

前回と同じ [Rust、Clang、FFTW、OpenCVの導入手順](WINDOWS_BENCHMARK.ja.md#reproduce-on-windows)を使います。計測は1スレッドで、Windows上の初回時間、準備済みカーネルの再利用時間、明示バッファ、プロセスのピークworking setを記録します。OpenCVと空間ループの時間にはPython呼び出しが含まれます。

```powershell
.\.venv\Scripts\python.exe scripts/image_hybrid_study.py --run --fftw $fftw
.\.venv\Scripts\python.exe scripts/image_hybrid_study.py --check
.\.venv\Scripts\python.exe scripts/image_choice.py --platform windows --side 1024 --kernel 63 --images 4 --memory-mib 16
```

新規計測の出力先は `target/image-study-windows/` です。 `--check` は保存済みのMac・Windows両結果を検証します。 [計測条件と数値領域の内訳](IMAGE_HYBRID_WINDOWS.md#timing-and-accuracy)
