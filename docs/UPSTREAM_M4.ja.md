# PR #18 の Apple M4 Pro 追試

[3環境の比較・全数値](UPSTREAM_OVERVIEW.ja.md) · 新しいWindows列変換はこのMac計測より後の実装で、未計測。

2026年11月29日、macOS 26.6.2、Apple M4 Pro、arm64、Rust 1.100.0、release既定、1スレッド。

**このMacで採用候補に残ったのは、1,008点複素FFTのGood–Thomas分解と、同じ長さの固定複素フィルタだった。** 既存のClassical・Newton8、Scalar・Autoの4通りから選んだ対照に対し、1,008点の複素FFTは1.162〜1.419倍、固定フィルタは約1.29倍。精度と方向の各条件で、候補選択後の4プロセスすべてで勝った。96・120点のGood–Thomasと、960点実数FFTの5点式置換には、同じ採用根拠が得られなかった。[追加実験の全結果](../results/raw/upstream-pipeline-m4-pro-20261129/summary.json)

## EPYCで選んだ候補をそのままMacで測る

PR先端 `a34109c` のコードで、1,496条件を4回、新しく計測した。EPYCの測定版 `c349f23` とPR先端は、計測対象の全ソースのSHA-256が一致する。公開済みEPYCと新しいMacの記録は、それぞれ5,984件。既存のScalarとAutoは各比較ブロックで両方を測る。速度比は各評価プロセスの「既存対照の時間 ÷ 候補の時間」の中央値。1を超えると候補が速い。[PR #18](https://github.com/postcraft7/fourier-circuit-lab/pull/18) · [Macの測定記録](../results/raw/upstream-m4-pro-20261129) · [EPYCの測定記録](../results/raw/upstream-epyc-20261129)

下表はEPYCの前半で選んだNewton8の候補を、CPU設定・因子の向き・配置まで固定してMacへ移した結果。対照は各ホストの前半2回で選んで後半2回に固定した。ここでの既存対照は、EPYCでは全ブロックでScalar、Macでは全ブロックでAutoになった。Macで別の候補を選び直した場合の値も全56条件について保存した。[ホスト間比較](../results/derived/upstream/epyc-to-m4.json) · [再集計コード](../scripts/upstream_transfer.py)

| 複素FFT | EPYCで選んだ候補 | EPYC | 同じ候補をM4で評価 |
|---|---|---:|---:|
| 96点 f32 順／逆 | Auto、32×3、Batched | 1.071／1.082 | 0.833／0.838 |
| 120点 f32 順／逆 | Auto、24×5、Batched | 1.112／1.190 | 0.811／0.804 |
| 120点 f64 順／逆 | Auto、24×5、Batched | 1.239／1.254 | 0.795／0.764 |
| 1,008点 f32 順 | Scalar、144×7、Compact | 1.216 | 1.245 |
| 1,008点 f32 逆 | Scalar、16×63、Batched | 1.106 | 1.102 |
| 1,008点 f64 順 | Scalar、7×144、Batched | 1.170 | 1.223 |
| 1,008点 f64 逆 | Scalar、63×16、Compact | 1.104 | 1.067 |

EPYCで両回勝ちかつ中央値1.05倍超だった10条件のうち、M4でも同じ基準に届いたのは1,008点の4条件。M4で候補を選び直したPR方式では、Auto候補28条件の速度比中央値は0.804、Scalar候補28条件は0.685。両回勝ったのはそれぞれ4条件で、すべて1,008点だった。480点・f64順では選び直したAuto候補でも0.819倍、960点・f64順でも0.802倍だった。[M4の独立評価](../results/raw/upstream-m4-pro-20261129/summary.json)

## 分解・配置・CPU設定を一緒に選ぶ

追加実験では、各条件で候補と4つの既存対照を**同じプロセス、同じ入力、同じ計時順序のローテーション**に入れた。96・120・1,008点ではPRの全因子、両方向、Compact/Batched、Scalar/Autoを比較した。前半4プロセスで候補と対照を別々に選び、後半4プロセスだけで評価。下表の4条件はすべて候補がAuto、既存対照がClassicalのAutoである。[実験コード](../examples/upstream_pipeline.rs) · [集計コード](../scripts/upstream_pipeline.py)

| 1,008点複素FFT | 分解と配置 | 既存 µs | 候補 µs | 速度比 | 評価4回の速度比範囲 |
|---|---|---:|---:|---:|---:|
| f32 順 | 7×144 Batched | 5.072 | 3.578 | 1.419 | 1.417–1.429 |
| f32 逆 | 63×16 Batched | 5.103 | 4.230 | 1.206 | 1.205–1.213 |
| f64 順 | 7×144 Batched | 5.394 | 4.255 | 1.266 | 1.203–1.274 |
| f64 逆 | 7×144 Batched | 5.412 | 4.656 | 1.162 | 1.152–1.163 |

1,008点・f64順では保持ヒープが40,848 Bから52,720 Bに増える。96点のGood–Thomasは4条件で0.819〜0.936倍、120点は0.751〜0.842倍。いずれも評価4回すべてで既存対照が速かった。既存方式も候補に含めた選択結果を全条件分保存してある。[計画サイズ・各回の速度比](../results/raw/upstream-pipeline-m4-pro-20261129/summary.json)

## 5点式の圧縮は変換全体にどれだけ届くか

PRの厳密な計算グラフに各乗算の定数を保持させた。3候補それぞれの100個の係数を独立に構成した5点DFTと照合し、その同じノード列からRustの加減乗算と符号操作を生成する。定数は根号から80桁と160桁で評価し、f64リテラルの一致を検査した。生成物には16M/32A、12M/32A、10M/34Aの3候補があり、通常のプランも実物を対照として測った。[生成器](../scripts/generate_radix5.py) · [生成したRust](../src/kernels/radix5_generated.rs) · [厳密係数の検査](../scripts/radix5_certificate.py)

120・240点の通常分解は3×40・3×80で、5点式は短いGood–Thomasの子の中にある。480・960点では途中のradix-5結合にある。960点実数FFTでは半長480点の子を差し替え、実数入力から自然順481ビンまで、逆は481ビンから正規化された960サンプルまでを計った。生成16M対照は同じロード・書き出し・バッチ構造を通る。特に通常のScalarのmixed結合はプランの係数表を使うので、生成16M対照と元の本流は個別に残した。[複素プラン](../src/kernels/length.rs) · [実数プラン](../src/kernels/real.rs)

| f64 の測定対象 | 対照 | 圧縮候補 | 対照 ÷ 候補 |
|---|---:|---:|---:|
| 5点の葉、順、512個バッチ、Auto | 現行 2.202 ns/個 | 12M 2.093 ns/個、10M 2.096 ns/個 | 1.052、1.051 |
| 480点複素・順 | 既存 1.433 µs | 12M 1.436 µs | 0.998 |
| 960点複素・順 | 既存 2.796 µs | 12M 2.790 µs | 1.003 |
| 960点実数・順 | 既存 1.614 µs | 12M 1.617 µs | 0.999 |
| 960点実数・逆 | 既存 1.636 µs | 12M 1.642 µs | 0.997 |

葉の行はPR追試4回の中央値、それ以外は追加実験の評価4回。全体20条件で、選択した圧縮式は同じCPU・同じ配置の生成16Mに対し中央値1.004〜1.023倍。4つの既存対照から選んだ方式に対しては0.943〜1.003倍で、1.05倍に届いた条件は0件だった。算術の削減は厳密に確認でき、実測からは5点式の一律置換を見送る判断になる。[葉の全標本](../results/raw/upstream-m4-pro-20261129/summary.json) · [全体の全標本](../results/raw/upstream-pipeline-m4-pro-20261129)

## 固定フィルタで周波数の並べ替えを省く

複素の周期畳み込みで、フィルタ応答と信号を同じCRT順に置き、各位置で複素積を取る。逆側は列FFTから行FFTへ逆順に戻す。正規化は各軸の逆変換が担当する。時間領域の入力と全N出力は自然順。比較相手には同じ因子・Batched配置・CPU設定で途中を自然順に戻す実装、および通常の複素FFTを使う既存4経路を入れた。独立した時間領域の直接畳み込みと全点を比較した。[実装](../src/kernels/coprime_experiment.rs) · [検査と計時](../examples/upstream_pipeline.rs)

| 固定複素フィルタ | 既存 µs | 内部順保持 µs | 既存比 | 同じGood–Thomasで途中を自然順に戻す対照との比 |
|---|---:|---:|---:|---:|
| 120点 f32、24×5 | 0.484 | 0.522 | 0.927 | 1.125 |
| 120点 f64、24×5 | 0.552 | 0.608 | 0.908 | 1.156 |
| 1,008点 f32、7×144 | 10.492 | 8.112 | 1.293 | 1.057 |
| 1,008点 f64、7×144 | 11.228 | 8.677 | 1.294 | 1.079 |

1回の畳み込みから、順変換の末尾と逆変換の先頭の全長コピーを各1回省いた。読み書きの合計は論理上 `4N × sizeof(Complex<T>)` 減る。準備済みフィルタからN要素の複素バッファとN要素の添字表も1本ずつ省ける。1,008点f64では同じGood–Thomas対照の保持ヒープ84,976 Bが60,784 Bになり、既存対照の73,104 Bも下回った。120点ではコピー削減の利得があっても、分解を含めた総時間は既存の方が短い。フィルタ準備は計時外で、同じ応答を再利用する条件である。[フィルタの保持領域と全評価プロセス](../results/raw/upstream-pipeline-m4-pro-20261129/summary.json)

## どの段で時間を使ったか

f64複素順変換のNewton8を固定した。macOSのプロセスカウンタで32,768回の呼出当たりの命令数・サイクル数を読み、1回分に換算した。各値は4プロセスの中央値。Good–Thomasは120点で24×5、480点で15×32、1,008点で7×144のBatchedを固定した。[カウンタの実装](../examples/fft_counters.rs) · [カウンタと段計時の生データ](../results/raw/upstream-diagnosis-m4-pro-20261129.json)

| 点数 | 既存Auto 命令数／サイクル | 既存Scalar 命令数／サイクル | Good–Thomas Auto 命令数／サイクル |
|---|---:|---:|---:|
| 120 | 7,159／1,001 | 10,128／1,206 | 9,310／1,226 |
| 480 | 32,644／5,756 | 54,852／7,706 | 54,633／7,390 |
| 1,008 | 129,098／22,126 | 153,719／24,064 | 114,137／16,298 |

段計時ではPR先端の一時ビルドにタイムスタンプを挿入し、通常の実装の処理境界で測った。1,008点の既存Autoは最上段のgatherと再帰子FFTが4.930 µs、最後のradix-3結合が0.514 µs。7×144のAutoでは入力gather 0.285、144点行FFT 2.290、転置0.375、7点列FFT 0.921、出力scatter 0.292 µsだった。同じ7×144のScalarは行FFTが2.648 µs、列FFTが0.925 µsで、CPU設定による差の多くがこの行FFT区間に現れた。

120点の24×5では、Autoの入力gather・転置・出力scatterだけで0.038＋0.058＋0.043 µs。既存Autoのgatherと子FFT全体は0.183 µs、最終結合は0.070 µsだった。計器だけを呼ぶ空の各区間も約12〜25 nsあるので、短い区間の絶対値は特に粗い。段の値は計器を入れた実行の内訳であり、採用の速度比には通常のバイナリによる計時を使った。EPYCの遅さを支配する命令やキャッシュ挙動は、このMacの測定からは決められない。[計器を挿入する位置と再現コード](../scripts/upstream_diagnosis.py) · [空区間を含む全結果](../results/raw/upstream-diagnosis-m4-pro-20261129.json)

## 正しさと適用範囲

- PRの5点式は3候補×100係数が一致した。CRTは45組、151,595,543個の指数合同と91,246個の逆写像要素を再検査した。誤りを入れた対照の検出を含め、両スクリプトの出力は公開された証明記録とバイト単位で一致した。[5点式の記録](../results/derived/upstream/radix5-certificate.json) · [CRTの記録](../results/derived/upstream/coprime-certificate.json)
- このMacでのrelease all-targetsはPR先端で標準51・実験込み59件、追加実装後で標準51・実験込み61件が通った。Macでは音声と画像のネイティブ形式を調べるテストが1件ずつ有効になる。追加実装の整形、厳格Clippy、生成Rustの一致、doctestも成功した。[検証記録](../results/derived/upstream/m4-validation.json)
- 追加実験の488条件×8プロセス＝3,904件は、全て独立した直接計算と全出力を照合した。最大相対L2誤差はf32で `2.39e-7` 未満、f64で `1.28e-15` 未満。PR追試・追加実験とも計時中のRustヒープ割当は全件0。PR追試の4,800点のみ、独立DFTは32ビン、既存実装とは全出力比較という元の検証範囲を引き継ぐ。[追加実験の全生標本](../results/raw/upstream-pipeline-m4-pro-20261129) · [PR追試の全生標本](../results/raw/upstream-m4-pro-20261129)
- 速度はウォームキャッシュのバッチ平均で、CPUアフィニティ・周波数は固定していない。候補選択と評価を分けてもホストは1台で、評価回数は追試2・追加実験4。0.3%程度の差から既定経路を決める根拠は乏しい。外部ライブラリ、画像全体、単発遅延、Ryzenへの性能の一般化は別の測定を要する。厳密に照合した対象は線形写像と添字で、IEEE 754の全入力やRustコンパイラまでを機械証明したものではない。
- 今回のIRは5点の3式から検査とRust出力を結び付けたもの。一般の書換え規則の探索、scaled split-radix、一般化Rader、出力の枝刈りは今回の実測範囲外。M4で固定経路を検討する際は1,008点の精度・方向・入出力契約まで条件に含める。

## 再現

元のPRと拡張版には異なるソース照合先がある。以下は、この報告を含むブランチのルートから実行する。計測時の追加実装は `11ced061`。PR追試・追加実験・診断のそれぞれにソースまたはビルドのダイジェストを収録した。

```sh
git worktree add --detach target/pr18-source a34109c07c72fe3566ff526fc73619aa6abdd112
git worktree add --detach target/pr18-m4-pipeline de6a0b94aced31f72d8424c59bc8f82081866ab3
python3 target/pr18-source/scripts/upstream_study.py --verify results/raw/upstream-m4-pro-20261129 --check-source
python3 target/pr18-source/scripts/upstream_study.py --verify results/raw/upstream-epyc-20261129 --check-source
python3 scripts/upstream_transfer.py results/raw/upstream-epyc-20261129 results/raw/upstream-m4-pro-20261129 results/derived/upstream/epyc-to-m4.json --verify
python3 target/pr18-m4-pipeline/scripts/generate_radix5.py --check
cargo test --manifest-path target/pr18-m4-pipeline/Cargo.toml --locked --offline --release --all-targets --features upstream-experiments
python3 target/pr18-m4-pipeline/scripts/upstream_pipeline.py --verify results/raw/upstream-pipeline-m4-pro-20261129 --check-source
python3 target/pr18-m4-pipeline/scripts/upstream_diagnosis.py --verify results/raw/upstream-diagnosis-m4-pro-20261129.json --check-source
```

新しく測る場合は未作成の出力先を使う。最後の診断はmacOSのプロセスカウンタを使用する。

```sh
python3 target/pr18-source/scripts/upstream_study.py --record target/new-pr18 --trials 4
python3 target/pr18-m4-pipeline/scripts/upstream_pipeline.py --record target/new-pipeline --cpu-label 'Apple M4 Pro'
python3 target/pr18-m4-pipeline/scripts/upstream_diagnosis.py --record target/new-diagnosis.json
```
