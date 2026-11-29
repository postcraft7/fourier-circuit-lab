# Ryzen 7 5825U で測った Good–Thomas FFT の列変換

[3環境の比較・全数値](UPSTREAM_OVERVIEW.ja.md) · 新しい列変換はRyzenで測定済みだが、先行するMac測定には含まれない。

96 点の単精度複素 FFT は、列を同じ作業配列上で変換すると順方向が **0.457 → 0.330 µs**、逆方向が **0.450 → 0.331 µs** になった。各条件で事前に選んだ従来最速の候補に対してそれぞれ **1.374 倍、1.357 倍**。準備済みの 1,008 点単精度フィルタも **17.799 → 14.722 µs（1.211 倍）** になった。複素 FFT 12 条件とフィルタ 4 条件すべてで評価 4 回とも新配置が速く、14 条件で速度比の中央値が 1.05 倍を超えた。[English](UPSTREAM_RYZEN.md) · [全条件の集計](../results/raw/upstream-pipeline-ryzen-5825u-20261129/summary.json)

## 測定条件と対照

2026 年 11 月 29 日、Ryzen 7 5825U、Windows 11 26H2 ビルド 26300.10075、AC 電源、バランス設定。Rust 1.100.0、LLVM 23.1.5、`x86_64-pc-windows-gnu` の release ビルドを使用し、追加の `RUSTFLAGS` は空。Auto は AVX2/FMA を検出した。各プロセスは 1 スレッドで順番に実行した。周波数と CPU アフィニティは OS に委ねた。[実行環境とソースハッシュ](../results/raw/upstream-pipeline-ryzen-5825u-20261129/manifest.json)

| 測定 | 条件 × プロセス | 記録数 |
|---|---:|---:|
| PR の 5 点コードレットと互いに素な分解の追試 | 1,496 × 4 | [5,984](../results/raw/upstream-ryzen-5825u-20261129) |
| 最適化前の複素・実数 FFT と固定フィルタ | 488 × 8 | [3,904](../results/raw/upstream-pipeline-ryzen-5825u-before-20261129) |
| 新配置を同じ計時順に加えた全体測定 | 544 × 8 | [4,352](../results/raw/upstream-pipeline-ryzen-5825u-20261129) |

以下の表はすべて最後の測定による。候補、同じ因子・CPU の Batched、通常の Classical/Newton8 × Scalar/Auto を同一入力で順番を回して計った。前半 4 プロセスで新配置と従来経路を独立に選び、後半 4 回は選択を固定した。「従来」にはその条件で利用できる生成 5 点式や従来の Good–Thomas 配置も含む。時間はウォームキャッシュでの 1 呼び出し当たりの中央値。速度比は各評価プロセスの「従来時間 ÷ 新配置時間」の中央値で、表の時間はそれぞれ独立に丸めた。計画作成とフィルタ応答の準備は計時外。[計時コード](../examples/upstream_pipeline.rs) · [選択・再集計コード](../scripts/upstream_pipeline.py)

## 複素 FFT

各欄の 2 値は順変換 / 正規化逆変換の順。入出力はともに自然順。右端は因子の順序と CPU を固定し、列を転置してから一括変換する従来配置と比較した速度比。[全プロセスの速度比と選択経路](../results/raw/upstream-pipeline-ryzen-5825u-20261129/summary.json)

| 点数 | 精度 | 新配置の因子・CPU | 従来 µs | 新配置 µs | 従来比 | 同じ因子の Batched 比 |
|---:|---|---|---:|---:|---:|---:|
| 96 | f32 | 3×32 Auto | 0.457 / 0.450 | 0.330 / 0.331 | 1.374 / 1.357 | 1.429 / 1.416 |
| 96 | f64 | 3×32 Auto | 0.282 / 0.288 | 0.257 / 0.267 | 1.101 / 1.087 | 1.177 / 1.123 |
| 120 | f32 | 5×24 Auto | 0.593 / 0.627 | 0.522 / 0.519 | 1.134 / 1.206 | 1.247 / 1.244 |
| 120 | f64 | 5×24 Auto | 0.440 / 0.449 | 0.407 / 0.417 | 1.082 / 1.078 | 1.118 / 1.109 |
| 1,008 | f32 | 7×144 Scalar | 7.946 / 8.627 | 7.470 / 7.801 | 1.059 / 1.101 | 1.061 / 1.285 |
| 1,008 | f64 | 7×144 Scalar | 8.342 / 8.912 | 8.136 / 8.525 | 1.019 / 1.043 | 1.019 / 1.201 |

1,008 点の倍精度は順 1.019 倍、逆 1.043 倍で、どちらも 5% の目安を下回った。順方向の評価 4 回は 1.007–1.030 倍だった。一方、96・120 点では両精度とも Auto の新配置が選ばれた。これらを明示的に試せるよう、`upstream-experiments` の `CoprimePlan::with_layout` に `CoprimeLayout::InPlaceColumns` を追加した。[実装](../src/kernels/coprime_experiment.rs)

## 固定複素フィルタ

フィルタ応答を一度準備して繰り返す周期畳み込みで、順変換・周波数ごとの複素積・正規化逆変換をまとめて測った。時間欄の従来経路は全候補から選んだ。ヒープ欄は因子・CPU・周波数を内部順に保持する条件をそろえた従来フィルタと新配置の保持量である。[フィルタの全測定](../results/raw/upstream-pipeline-ryzen-5825u-20261129)

| 点数 | 精度 | 因子・CPU | 従来 → 新配置 µs | 従来比 | 同じ因子の保持ヒープ B |
|---:|---|---|---:|---:|---:|
| 120 | f32 | 24×5 Auto | 1.264 → 1.110 | 1.152 | 3,840 → 2,880 |
| 120 | f64 | 24×5 Auto | 0.910 → 0.764 | 1.187 | 6,720 → 4,800 |
| 1,008 | f32 | 7×144 Scalar | 17.799 → 14.722 | 1.211 | 34,560 → 26,440 |
| 1,008 | f64 | 7×144 Scalar | 18.442 → 16.099 | 1.147 | 60,784 → 44,544 |

長さ `N = P × Q` の行 FFT の後、隣り合う列をまとめて P 点変換する。7 点の列では対称な入力の和差を再利用する。周波数 k の位置は `(k % P) * Q + k % Q`。固定フィルタはこの順のまま積を取り、同じ配列で列の逆変換に入る。これで従来の内部順フィルタにあった往復の転置と、N 個の複素数を持つ第 2 バッファを省けた。1,008 点倍精度の保持量は **60,784 B → 44,544 B**。FFT 単体では最後に自然順へ書き戻す。[列の計算](../src/kernels/leaf.rs) · [変換とフィルタ](../src/kernels/coprime_experiment.rs)

## PR の追試で分かったこと

- 元の Newton8 の比較では、全 56 ブロックで事前選択された通常経路が Scalar だった。EPYC で「評価 2 回とも勝ち、中央値が 1.05 倍超」だった 10 候補を因子・配置・CPU ごと凍結して Ryzen で測ると、同じ基準に届いたのは 6 候補だった。[EPYC からの移植結果](../results/derived/upstream/epyc-to-ryzen-5825u.json)
- 960 点単精度順変換では、圧縮した 5 点式を組み込んだ経路は通常経路に対して複素 1.452 倍、実数 1.097 倍だった。同じ CPU・配置の生成 16 乗算式との比は 1.000 倍、1.002 倍で、式の乗算数を減らした分の上積みは小さかった。[5 点式を組み込んだ全変換の対照](../results/raw/upstream-pipeline-ryzen-5825u-20261129/summary.json)
- 新配置を含む 4,352 件は、複素・実数 FFT の全出力を直接 DFT と、フィルタの全出力を時間領域の直接畳み込みと照合した。最大相対 L2 誤差は単精度 `2.383e-7` 未満、倍精度 `1.280e-15` 未満。3 測定で計時中の Rust ヒープ割当は全件 0。元の追試の 4,800 点だけは独立 DFT が 32 ビンで、既存 FFT とは全出力を比較した。速度の適用範囲はこの実機での準備済みプランの反復実行である。[パイプラインの生データ](../results/raw/upstream-pipeline-ryzen-5825u-20261129) · [元の追試の生データ](../results/raw/upstream-ryzen-5825u-20261129)

## 再現

取得した PR 先端 `de6a0b9` と基準測定版 `36a218d` の Rust ソースは同一。基準版では Windows の生記録を LF で保存し、Git から取得した後も SHA-256 を検査できるようにした。最適化版 `8dd2cf5` は Ryzen 上で release all-targets の標準 50 件・実験機能込み 60 件、doctest 1 件、厳格な Clippy、rustfmt、生成した 5 点式の一致検査を通過した。既存の厳密検査も 5 点式 3 候補の各 100 係数、CRT の 45 因子組・151,595,543 個の指数合同、誤りを入れた対照を再検査した。[数値テスト](../tests/coprime_experiment.rs) · [CRT 検査](../scripts/coprime_certificate.py)

リポジトリのルートから、測定時のコードと保存結果のハッシュを照合する。

```sh
git worktree add --detach target/pr18-ryzen-baseline 36a218d0c1cbef2766676c90158096090adca3d1
git worktree add --detach target/pr18-ryzen-columns 8dd2cf5193426b45899085a403f832263c56600f
python target/pr18-ryzen-baseline/scripts/upstream_study.py --verify results/raw/upstream-ryzen-5825u-20261129 --check-source
python target/pr18-ryzen-baseline/scripts/upstream_pipeline.py --verify results/raw/upstream-pipeline-ryzen-5825u-before-20261129 --check-source
python target/pr18-ryzen-columns/scripts/upstream_pipeline.py --verify results/raw/upstream-pipeline-ryzen-5825u-20261129 --check-source
python scripts/upstream_transfer.py results/raw/upstream-epyc-20261129 results/raw/upstream-ryzen-5825u-20261129 results/derived/upstream/epyc-to-ryzen-5825u.json --verify
```

同じ環境で再計測する場合は、未作成の保存先を指定して以下を順番に実行する。

```sh
python target/pr18-ryzen-baseline/scripts/upstream_study.py --record target/new-ryzen-grid --trials 4 --cpu-label "AMD Ryzen 7 5825U"
python target/pr18-ryzen-baseline/scripts/upstream_pipeline.py --record target/new-ryzen-before --cpu-label "AMD Ryzen 7 5825U"
python target/pr18-ryzen-columns/scripts/upstream_pipeline.py --record target/new-ryzen-columns --cpu-label "AMD Ryzen 7 5825U"
```
