# 新しいWalsh変換の固定回路をどこまで軽くできたか

[English](PUBLIC_SUMMARY_DRAFT.en.md) · [プロジェクト](../README.ja.md)

OpenAIの論文を参考にした独立・非公式の再現研究です。固定256点×512行で、全131,072出力がPython参照実装と直接計算に厳密に一致しました。

## 成果と限界

![軸数と処理時間の削減](figures/phase4.ja.svg)

- 上流相当の24軸から共有18軸、さらに相殺で8軸へ削減（Level 3）。
- 通常WHTも8軸。節約再帰に必要な厳密な不等式は成立しませんでした。
- 固定軸・アドレス非依存の行混合・階数1変換のモデルについて、別途限定的な下界を確認しました。

[基準計数](BENCHMARK_REPORT.md) · [相殺の詳細](PHASE4_ROUTING.md) · [限定的な下界](LEVEL4_GATE.md)

## CPU上の選択

![同条件のRustとC++の比較](figures/matched.ja.svg)

通常WHTが両言語で速く、追加計画表も不要でした。共有変換（18軸）に対する作業領域の削減は、通常WHTよりRAMが少ないという意味ではありません。[同条件の測定](CPP_BENCHMARK.ja.md)

## 論文との関係

OpenAIの論文は、任意係数の二入力線形ゲート数について対数の指数を下げる上界を示す。本研究でこの上界を達成する実行可能な再帰や、一般の複素FFTでの高速化は未検証である。Jacob Sussmanの研究は別の小回路を組み合わせて $N\log_2 N$ の係数を改善する。著者が報告した上界は、加減算と定数倍を各1と数えると $N=8^j$ で $(5/6)N\log_2N+N$、定数倍付き加減算を1と数える規約では $N=2^k$ で $(3/4)N\log_2N+N/4$。これらは軸呼出し数とは異なる単位で、同一Macでの直接の速度比較は未実施である。[OpenAI原論文](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/paper.pdf)・[Sussmanの固定版と計数規約](https://github.com/jacobalansussman/wht-fewer-operations/blob/bbb7f830d8c5612465a9922ace566750ce6d09d2/README.md)

## 再現性と帰属

再現の基準は `e888e31`、経路消去版は `5681577`。同梱fixtureとRust/Cargo 1.100.0でオフライン検証できる。NextFFTlab独自部分はMIT、Sussman由来のH8回路データ2点は個別にApache-2.0で、この256点回路には使用していない。Sussmanリポジトリの第三者由来部分には個別のNOTICEがある。[再現手順](../REPRODUCE.ja.md)・[出典と許諾](PAPER_ANALYSIS.md)・[H8データの帰属](https://github.com/so-s1m0n/NextFFTlab/blob/cf5de0a83461a0df993ef98908bdf969f246dc2f/results/record-circuits/NOTICE.md)・[SussmanのNOTICE](https://github.com/jacobalansussman/wht-fewer-operations/blob/bbb7f830d8c5612465a9922ace566750ce6d09d2/NOTICE)
