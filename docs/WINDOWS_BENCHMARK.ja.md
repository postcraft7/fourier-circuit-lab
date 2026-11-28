# Ryzen 7 5825UでのWindowsネイティブ計測

[English](WINDOWS_BENCHMARK.md) · 日本語 · [プロジェクト](../README.ja.md)

HP Pavilion Aero 13-be1xxx（AMD Ryzen 7 5825U、8コア16スレッド）で、Windows 11 Pro 26H2、AC接続、バランス電源プラン、1スレッドの条件で実測しました。音声にはFFTW 3.3.11、画像にはOpenCV 4.13.0を使用し、Mac版と共通の入力・出力条件で検証しました。MacとWindowsの比較には、CPU、OS、コンパイラ、ライブラリの違いが含まれます。 [全標本と実行環境](../results/raw/windows-benchmark.jsonl) · [再集計結果](../results/derived/windows-benchmark.json)

## 主な結果

- **音声ストリーミング**。精度18条件がすべて合格し、計測した10構成でFFTWが最短の中央値でした。2,048点・32チャンネル・倍精度では、1ブロックあたりFFTWが **0.435 ms**（p99は0.615 ms）、Rustのradix-2が1.534 ms、Newton-8混成が1.987 msでした。同じ条件のMac版vDSPは0.235 msでした。音声機器を使わず、メモリ上で計測しています。 [音声の比較表](WINDOWS_BENCHMARK.md#audio-with-fftw)
- **波形のみのFIR**。同じ513タップ、512フレームのホップで、FFTWのoverlap-saveは **2.100 µs**、C++の直接畳み込みは21.100 µsでした。
- **画像畳み込み**。同じ入力・ゼロ境界・同じサイズの出力で全画素を照合しました。1,024²画像のOpenCV `filter2D` は7²カーネルで **1.486 ms**、63²で **25.335 ms**。63²の128²・512²画像では、カーネルのスペクトルを再利用する明示的なDFTの中央値が短くなりました。`filter2D` 自体も大きいカーネルでは内部でDFTを使います。 [全サイズと初回コスト](WINDOWS_BENCHMARK.md#image-convolution-with-opencv)
- **有限体WHTとフラグ集計**。同じ131,072個の出力が厳密に一致し、Rust・C++とも通常WHTが経路相殺版より速い結果でした。フラグ集計でもMacと同様に、小さいコホートは直接列挙、疎な入力は疎な集計、密な入力は通常WHTが最速でした。 [WHTとフラグ集計の比較](WINDOWS_BENCHMARK.md#exact-wht-and-flag-counts)

## 再現手順

[Windows用のセットアップとPowerShellコマンド](WINDOWS_BENCHMARK.md#reproduce-on-windows)に、RustとClang、FFTW、OpenCVのバージョンと実行手順を載せています。再計測の結果は `target/windows-benchmark/` に出力します。
