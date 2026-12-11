# M4 Pro の Metal FFT を SIMD グループ内シャッフルで高速化

[English](METAL_SHUFFLE.md) · 日本語

16コアGPUの M4 Pro Mac mini で、2,048点の単精度実数FFTを2,048本まとめた。既存の融合カーネルに対し、SIMD 版の GPU 実行時間は 186.042 → 170.354 µs（8.4%減）、投入と同期完了待ちを含む時間は 312.292 → 296.271 µs（5.1%減）。両方の短縮を4プロセスすべてで確認した。倍精度の参照値に対する最大行相対L2誤差は3方式とも 1.34 × 10⁻⁷ 以下だった。[生標本と環境](../results/raw/metal-m4-pro/shuffle)

## カーネル

既存版は1行を256スレッドで処理する。偶数・奇数の実入力を複素数に詰め、ビット反転順で8 KiBのスレッドグループメモリに置く。1,024点複素FFTの radix-2 変換10段をその配列で行い、入力配置直後と各段の後で同期する。行全体で11回のバリアがある。

新方式では、radix-4 の計算に必要な4複素数を各レーンのレジスタに直接読み、最初の2段を計算する。続く5段は、同じ32レーンのグループで `lane ^ mask` の相手と値を交換する。ここで各 SIMD グループの128点FFTが終わる。最初のバリアで8組の出力を共有し、添字が128ずつ離れた8値を1スレッドが担当して残り3段をレジスタ上で処理する。2回目のバリアで共役ペアを読めるようにし、片側の1,025複素ビンを自然順で出力する。両方式とも1ディスパッチ、スレッドグループメモリは8 KiB。[既存カーネル](../benchmarks/metal/kernels.metal) · [シャッフル版](../benchmarks/metal/shuffle.metal)

Dougall Johnson の G13 解析は SIMD グループ全体と4レーンの quad の交換命令を区別している。これを手がかりに、5段すべてで `simd_shuffle_xor` を使う SIMD 版と、quad 内で完結するマスク1・2の2段だけ `quad_shuffle_xor` を使う quad 版を比較した。M4 Pro 実機の実行幅は32レーンで、ベンチマークはパイプライン生成時にその値を確認する。[G13 命令仕様](https://dougallj.github.io/applegpu/docs.html#simd_shuffle) · [G13 の命令定義](https://github.com/dougallj/applegpu/blob/28dd80468d4a6c94fa4dac34ed488196f5fedc5f/applegpu.py#L4263-L4346) · [Metal の実行幅](https://developer.apple.com/documentation/metal/mtlcomputepipelinestate/threadexecutionwidth)

Metal のランタイムコンパイラは、3カーネルとも M4 Pro 用のバイナリアーカイブを生成した。`applegpu` の `28dd804` では計算シェーダーを抽出できたが、G13 用の逆アセンブラは未認識データとオペランドのデコードエラーで停止した。バリア数はソース上の数であり、M4 Pro の命令符号化や、両イントリンシックをコンパイラが同じ命令に変換したかは未確認。[逆アセンブルと抽出のツール](https://github.com/dougallj/applegpu/tree/28dd80468d4a6c94fa4dac34ed488196f5fedc5f)

## 実測

単位はバッチ全体の µs。4プロセスで9回暖機し、各31標本の中央値からさらに中央値を取った。バッチ内ではカーネル順を巡回させ、入力・出力・回転係数には同じ共有バッファを使った。1標本は1コマンドバッファ、1ディスパッチ。GPU実行時間には Metal のタイムスタンプを使い、完了待ち込み時間はコマンドバッファの取得前から同期完了までとした。コンパイル、バッファ準備、参照計算、数値検証は計時外。[計測コード](../benchmarks/metal/bench.mm) · [集計と各プロセス中央値](../results/raw/metal-m4-pro/shuffle/measurements.json)

| FFT 本数 | 既存 GPU | SIMD GPU | Quad GPU | 既存 完了待ち | SIMD 完了待ち | Quad 完了待ち |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 7.583 | 6.708 | 6.750 | 114.334 | 114.416 | 113.875 |
| 8 | 12.062 | 10.625 | 10.729 | 119.125 | 115.375 | 115.604 |
| 32 | 8.104 | 7.208 | 7.354 | 122.500 | 118.792 | 119.479 |
| 128 | 15.937 | 15.167 | 15.125 | 116.855 | 117.374 | 114.334 |
| 512 | 50.500 | 46.667 | 46.771 | 147.584 | 144.020 | 144.875 |
| 2,048 | 186.042 | 170.354 | 170.521 | 312.292 | 296.271 | 295.459 |

GPU実行は両シャッフル版とも全バッチサイズ、全プロセスで短縮した。SIMD 版と quad 版の GPU 中央値の差はおおむね2%以内で、プロセスごとの順位は一定しなかった。512本で SIMD 版の GPU 実行は7.6%、完了待ち込みは2.4%短縮した。1本と128本では SIMD 版の完了待ち込み中央値がわずかに増えた。少量バッチではプロセス間の絶対時間にばらつきがあり、GPUクロックと温度は記録していない。

乱数入力の全ビンを、実入力に対する独立した倍精度複素FFTと照合した。計時外の6行ではゼロ、偶数位置と奇数位置のインパルス、定数、交互符号、正弦と余弦の混合も検査した。検証前には出力を NaN で埋め、ゼロ行の厳密一致、DC・Nyquist の虚部ゼロ、各行の相対誤差を確認した。[倍精度の参照実装](../benchmarks/metal/cpu.rs)

## 再現

macOS 26.6.2（25G83）、Apple Clang 21、macOS 26.5 SDK、Metal の `MTLMathModeSafe` を使用した。Metal にアクセスできる Mac で、リポジトリのルートから実行する。

```sh
python3 scripts/metal_study.py record --shuffle target/metal-shuffle-local
python3 scripts/metal_study.py verify target/metal-shuffle-local
```

公開した生標本のハッシュ、計測条件、数値検証結果、中央値はGPUなしで検算できる。

```sh
python3 scripts/metal_study.py verify results/raw/metal-m4-pro/shuffle
```
