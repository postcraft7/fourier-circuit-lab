# 実験一覧

[English](EXPERIMENTS.md) · [概要](../README.ja.md)

時系列と測定条件を分けています。異なるセッションの数字を同条件のベンチマークとして合成しないでください。

| 段階 | 主な成果と資料 |
|---|---|
| 上流の式・分解・配置（#18、3環境） | [比較と全数値](UPSTREAM_OVERVIEW.ja.md) · [EPYC原報](UPSTREAM_OPTIMIZATION.ja.md) · [M4追試](UPSTREAM_M4.ja.md) · [Ryzen列変換](UPSTREAM_RYZEN.ja.md) |
| Ryzen実機AVX2/FMA（#16） | [実数順逆・FFTW MEASURE・生成命令・拡張測定](GENERAL_FFT.ja.md#ryzen-windows) |
| 汎用FFT・IFFT（#15） | [M4 Proでの実数・複素単体、バッチ、多次元、畳み込みの比較](GENERAL_FFT.ja.md) |
| Apple MetalのFFT・WHT一括処理 | [CPUとの完了時間比較・段融合の対照・初回と再測定](METAL_STUDY.ja.md) |
| サイズ別FFTとWHTの軸順序 | [M4 Proの時間と実機カウンタ](TRANSFORM_RANGE.ja.md) · [Windows Ryzen 7 5825U](TRANSFORM_RANGE.ja.md#windows-measurements) |
| データフロー最適化（#11） | [M4 Proの数式・実測・精度](FFT_DATAFLOW.ja.md) · [Windowsでの#11との比較](TRANSFORM_RANGE.ja.md#windows-measurements) |
| Phase 5（#10） | [固定長・SIMD・レイアウト・融合](PHASE5.ja.md) — M4 Pro |
| 初期の両機種タイル実験（#5・#8） | [Mac](IMAGE_HYBRID.ja.md) · [Windows](IMAGE_HYBRID_WINDOWS.ja.md) · [同条件比較図](figures/platform-tiled-image.ja.svg) · [パディング](figures/platform-tiled-padding.ja.svg) |
| 初期の音声・画像・フラグ・WHT（#3・#6） | [音声](AUDIO_BACKENDS.ja.md) · [Windows](WINDOWS_BENCHMARK.ja.md) · [画像・フラグ](WORKLOAD_STUDY.ja.md) · [WHT同条件](CPP_BENCHMARK.ja.md) |
| 固定回路の検証 | [縮約](PHASE4_ROUTING.md) · [再帰条件](LEVEL4_GATE.md) · [厳密巡回DFT](CYCLIC_EXACT.ja.md) · [論文分析](PAPER_ANALYSIS.md) · [アーキテクチャ](ARCHITECTURE.md) · [ゲートからRust](FROM_GATES_TO_RUST.md) |
| 初期の実用デモ | [STFT](AUDIO_STFT.ja.md) · [音声効果](AUDIO_EFFECT.ja.md) · [フラグ・精度](TWO_APPLICATIONS.ja.md) · [入力形式](USE_CASES.md) |
| 当初の評価 | [採用レビュー（履歴）](APPLICATION_DECISIONS.ja.md) · [初期ベンチマーク](BENCHMARK_REPORT.md) |

## 最新CPU実測図（#15・#16）

![CPU代表値](figures/general-overview.ja.svg)

![全2冪条件](figures/general-powers.ja.svg)

![全非2冪条件](figures/general-irregular.ja.svg)

![Ryzen AVX2](figures/general-avx2.ja.svg)

## 以前の図（#14）

![代表値](figures/range-overview.ja.svg)

![全条件](figures/range-matrix.ja.svg)

![Metal](figures/range-metal.ja.svg)

## 過去の図

<details>
<summary>初期のmacOS・Windows比較（最新最適化版ではありません）</summary>

![音声](figures/platform-audio.ja.svg)

![全画面畳み込み](figures/platform-image.ja.svg)

![フラグ集計](figures/platform-flags.ja.svg)

![WHT](figures/platform-wht.ja.svg)

![固定回路の縮約](figures/phase4.ja.svg)

</details>

[再現手順](../REPRODUCE.ja.md) · [生データ](../results/raw/) · [派生指標](../results/derived/) · [今後の研究](ROADMAP.ja.md)
