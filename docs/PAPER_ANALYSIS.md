# 有限フーリエ変換の対数指数と固定 WHT の検証範囲

2026-11-28 に、指定版の原論文 PDF 41 ページと同じコミットの TeX 原稿・Lean ソースを照合した。今回の実験で検証できるのは、有限体上の固定サイズ変換が指定の入力から正しい出力を生成することと、そのプログラムの費用である。下記の数式における対数の底は 2。

## 一次資料と許諾

| 資料 | 確認した対象 |
|---|---|
| OpenAI, *The logarithmic exponent of finite Fourier transforms*, 2026-11-24 edition | [原PDF][pdf] 613,207 bytes、SHA-256 `275bf75a814d5dcffb57ee906e5b7b90d817fbfb0eef66dfd89940b118047523`。手元に保存する場合は `references/paper.pdf`（配布物には含めない）。取得時の main と指定コミット `3344da59991ed94f9ba711217b29c1d760badfa6` は一致。[同版の原稿][tex]、[リポジトリの Apache-2.0][oailicense]。 |
| OpenAI Lean | 同じコミットの [379.md][scope]、[Comparator の課題文][comparator]、[単独の証明][leanone]、[バッチの証明][leanbatch]。定理表明と実装エントリを読んだ。ローカル Lean カーネルによる再ビルドや公理依存の再監査は未実施。 |
| so-s1m0n/NextFFTlab | 取得時の main とタグ v0.2.0 は `cf5de0a83461a0df993ef98908bdf969f246dc2f`。[実装と論文との対応][map]、[再帰条件の自己評価][rec]、[固定回路のソース][sq]を確認。独自コードと文書は [MIT][lablicense]。 |
| 上流の H8 回路データ | 上流の `results/circuits/sussman-h8.json` と `results/record-circuits/h8_19_gate.json` は Jacob Sussman (2026) の `bbb7f830d8c5612465a9922ace566750ce6d09d2` 由来。個別に Apache-2.0 が指定されている。今回扱う 256 点テンプレートはこの H8 回路を用いない。[上流 NOTICE][notice]。 |

## 定理1.1が数えるもの（pp. 1–2）

共通の位数 $N\ge2$ をもつ有限アーベル群 $G_j$ について、体 $K$ で $N$ が可逆であり、各群の指数（全元の位数の最小公倍数）を位数とする原始根があるとする。順変換または正規化された逆変換を独立に選んだ $J\ge1$ 個の直和の最小ゲート数 $C_K(T)$ は、任意の $\varepsilon>0$ について

$$
cJN\sqrt{\log N}\;\le C_K(T)\;\le C_\varepsilon JN(1+\log N)^{1/2+\varepsilon}.
$$

$c$ は絶対定数、上側の定数は $\varepsilon$ に依存する。$\varepsilon=0$ での上界は未解決。バッチ内でゲートを共有しても下界が成立する。定理1.2は一意に解けるフィードバック系・代数閉包上の Zariski 極限と許容された低ランク・疎誤差まで下界を拡張する。§§2–3 はその証明であり、速度測定に使うバックエンドを与える部分ではない。[序論][intro]

| 単位 | 計数と解釈 |
|---|---|
| 論文の二入力線形ゲート | 既出の2線から $au+bv$ を一つ生成する。定数係数は任意、再利用が可能。出力で一つの線を選んでスケールすることも許される。古典 WHT の通常の回路は $k=\log N$ のとき1行 $Nk$ ゲート。これは特定回路の費用であり最小値とは限らない。 |
| 実装の体演算 | 一般の $au+bv$ を素朴に実行すると定数乗算2回と加算1回。係数が $0,1,-1$ なら処理が変わる。古典バタフライでは1行あたり加算・減算それぞれ $Nk/2$。条件付き剰余補正と `%`、分岐、ロード、ストアの区別が必要。 |
| 軸呼出し | §5 は $\ell^{Af}$ 要素の1作業行に対する全ファイバーの $f$ 桁変換を1回と数える。個々のバタフライ、4要素の対カーネル、物理的な関数呼出しとは単位が異なる。 |
| 実時間・メモリ | リリース版の測定対象。係数と置換表の生成、再利用可能な計画、行の複写・割当・キャッシュ挙動、入力検査を含めた境界が必要。定理の定数から今回のサイズの速度比は求められない。 |

素数基数を固定した定理5.1は、正確な環演算（定数乗算を含む）と $O(k+1)$ ビットのアドレス語の演算にも上界を与える。整数演算・比較・表引き・桁抽出を1単位とするモデルで、$\ell,\alpha$ を固定する。実機における係数の配置やキャッシュミスの実測は別途必要になる。[定理5.1][kernel]

## 予測・訂正から WHT へ（§§4–5）

1. **スペクトル上の積。** $m$ 個の可換な $Q_j$ は共通基底で固有値 $\zeta^{k_j(\nu)}$ をもつ。行シフト $\beta$ の全種を等数ずつ割り当てると整数 $c=\sum_j ((k_j+\beta_j)\bmod\ell)$ の集中を使える。窓 $[u,v]$ 内で $(1+T)^{c-u}$ の係数を次数 $v-u$ までとり、$T=\zeta-1$ を代入して位相を戻すと積の固有値になる。係数を整数二項係数で作るので正標数でも使える。[補題4.2][repair]
2. **入力間で並行する多項式評価。** $b$ を次数以上の $\ell$ 冪として、多項式 $P$ からアフィン線形形式の行列 $L$ を作り $L^b=PI$ を得る。同じ入力を複製する代わりに、各座標に異なる入力行を入れられる。単項式を $h$ 個の積として明示的にテンソル化する構成では行列の次元が $b^h$ になる。段数だけで係数表・作業行量は決まらない。[補題4.3][repair]
3. **非ゼロ例外。** 周波数ごとに目標 $z$ と予測 $p_i$ の食い違い得る集合 $J_\nu$ が既知で $|J_\nu|\le s$。Vandermonde 検査 $H$ を使い $HX,HPX$ の $2s$ 行を順変換し、既知の列部分行列で誤差を回収する。$g(y)=y-y(y^\ell-1)/\ell$ は $g(z)=z,g'(z)=0$ を満たす。周波数表が返す2組の検査値を逆変換して固定の持ち上げで $Z,FZ$ を作り、$g(P)X-PZ+FZ$ が全行で一致する。最大 $\ell+2$ 回の予測、両方向合計 $4s$ 行変換を要する。標準窓の定理では $s\le W/(2m^3)$。狭い任意窓に同じ割合の保証はない。[定理4.1・補題4.4][repair]
4. **積から WHT。** $d=m+D-1$, $A=2d$。各半分に $m$ 本の専用軸と $D-1$ 本の共有軸。$m\equiv1\pmod\ell$ により共有軸が積で正しく残る。二進では1桁対の $Q$ の行列要素は $(-1)^{(x-s)(t-y)}/2$。入力に $(-1)^{x\cdot y}$ を掛け、積の後で出力の両半分を交換し、出力位相と $2^{df}$ を掛けると非正規化 WHT になる。直接和 $y_i=\sum_x(-1)^{\mathrm{popcount}(i\mathbin{\&}x)}a_x$ と、逆変換 $H/N$ が独立な検査を与える。[§5.1][kernel]
5. **共有ルーティング。** ラベル間の恒等行列を重み付き長方形の和に分解する。課金長方形はクエリごとに計算し、直交する長方形は共通の部分フーリエ変換を送信元・受信先で共有する。長方形の和が宛先を復元して初めて独立した行の変換になる。四つのラベルすべてに同一入力を渡す試験だけでは誤配線を見逃す。[§5.2–5.3][kernel]

### 定理・実装・テストの対応

| 原論文 | 上流 v0.2.0 と今回の照合箇所 | 残る検証 |
|---|---|---|
| 定理1.1–1.2、定理2.1–2.2、補題2.3、命題2.4、補題3.1–3.3 | 単独・バッチの Lean 証明から参照される下界。Rust の `direct` は具体的な行列を照合する。 | 特定 Rust プログラムの最小ゲート数やデータ転送量は導かれない。 |
| 定理4.1、補題4.2–4.4 | 上流 `query_polynomial.py`, `matrix_pencil.py`, `binary_repair.py`、`tests/test_binary_repair.py`。固定正規窓では多項式が全符号上で $Q_0Q_1Q_2$ に一致し、例外は0件。 | 非ゼロ例外と全体ルーティングを同時に通す節約テンプレート。系4.5の同時スワップは別用途。 |
| 定理5.1、命題5.2(1) | 上流 `binary_template.py`（元の次数上限）と `compact_template.py`（次数3を使う小さい行列根）。Rust の `FixedPlan` と [独立検査](../tests/exact.rs) が固定バッチ出力を照合する。 | 全 $f$ に対する再帰および厳密な呼出し削減。 |
| 命題5.2(2) | 偶数 $k$ の正規化された実 WHT。各ゲート出力に相対摂動 $\lvert \delta_g\rvert\le u$、$u\le c(1+k)^{-B}$ ならユークリッド作用素ノルム誤差が $Cu(1+k)^B$ 以下。 | Rust 有限体演算の一致から実数・浮動小数点や一般複素 FFT の誤差境界は得られない。 |
| 補題6.1–6.4、定理7.1、補題7.2–7.4、系7.5、定理8.1、系8.2 | 上流の `shear_word`, `geometric`, `occupied`, `fiber_schedule`, `rational_deformation`, `extension_research` 等に有界パラメータの一部分がある。上流のモジュール・試験別索引を参照。[構成対応表][map] | 今回の Rust 実験外。公式 Lean は形式多項式積の上界を含む。独立積の下界は公式説明で未形式化。 |

### 固定標本でわかること

$K=\mathbb F_{998244353}$ では 2 と $N=2^k$ が可逆で $-1$ が位数2。$(\mathbb Z/2)^k$ の全指標を使える。固定標本は $m=3,L=q=2,D=2,A=8,f=1$。1行256要素、既定バッチは4ラベル各128行の512独立行であり、`u32` 入力だけで524,288 bytesとなる。固定窓は $[-4,7]$、実際の $c$ は $0,1,2,3$。元の行列根の $b=16$ に対し、上流 compact 版は同じ符号キューブ上で次数3を使い $b=4$ にできる。式どおり全 $f$ に使えることや非ゼロ例外の発生は、この標本では確認できない。[固定版][sq]・[compact 版][compact]

## 再帰の判定とメモリの打ち切り（pp. 23–25）

素数 $\ell$ と $\theta>1/2$ を固定し、$0<\eta<\min(1,\theta-1/2)$、$t=\lfloor L/\ell\rfloor$、$(\ell-1)/(L-t)<\eta$ とする。大きな $m\equiv1\pmod\ell$ に対し、$m^{1/(L-t)}$ の定数倍の2冪 $q$ を選ぶ。ラベルの Gram 行列の階数 $D$ と矩形の個数で行列束1段あたりを抑え、$O_\ell(\sqrt{m\log m})$ 段と訂正のコストの合計を1行あたり $o(A^\theta)$ にする。拡大環の基底に展開すると、呼出し数と独立入力行数は同じ係数倍になる。[§5.4][kernel]

実装の判定には固定した $A,W,\sigma$ が全 $f\ge1$ で正確であること、軸呼出し・訂正・変換をすべて算入した $\sigma/W<A^\theta$、軸の外は1要素あたり有界な仕事、のすべてが必要。次に $b=(\sigma/W)(1+W/\ell^r)<A^\theta$ を満たす詰め物用 $r$ を選ぶ。子幅 $f=\lfloor(k-r)/A\rfloor$ が正なら残り $k-Af$ 桁が独立行を供給し、不足行に0を入れる。残余桁と小さい基底を直接処理すると、要素あたり仕事は $T(k)\le C+bT(f)$。古典法を指数の意味で改良するには $1/2<\theta<1$ をとる。今回のRust共有版は $9216/512=18$。独立の[狭窓のHermite訂正](../examples/repair.rs)では各周波数2例外を全64入力基底で検証した。[確認ログ](../results/raw/rust-repair.txt)。この小例から一般の再帰条件は導かれない。上流 compact 固定版は $\sigma/W=12288/512=24$。$24>8\ge8^\theta$ なので、この回路をそのまま反復する候補は最初の不等式で棄却できる。メモリの削減や単発の速度改善だけではこの商は変わらない。[§5.4][kernel]・[上流判定][rec]

補題4.2の窓を独立に整数計算した。二進・奇数 $m$ で $r=\lceil\log_2(2m)\rceil$、$B=\lceil\sqrt{2mr}\rceil$。窓は $[\lfloor m/2\rfloor-B,\lceil m/2\rceil+B]$。奇数 $3\le m\le63$ を走査すると、$m=15$ で $[-6,21]$、61 で $[0,61]$、最初に $[0,m]$ を覆わない 63 で $[1,62]$ となる。$A\ge2m$ のため $f=1$ の4バイト明示配列は1行だけで $4\cdot2^{126}=2^{128}$ bytes に達する。さらに、全 $2^m$ 個の行シフトと $q^L\ge4$ 個のラベルの入力だけを同時に実体化するなら少なくとも $2^{3m+4}$ bytes、すでに $m=9$ で2 GiBである。これは特定の明示配置の計算であり、圧縮・暗黙アドレス・別構成一般への下界ではない。メモリ割当や再帰実行をせずに判定できる。[補題4.2][repair]・[定理5.1][kernel]

## 複素 DFT と Lean の位置づけ

複素数ではすべての有限位数の原始根がある。巡回群の $N$ 点 DFT は幾何 Vandermonde 行列であり、一般の有限アーベル群は巡回因子のテンソル積に分解する。§§6–8 は Newton・Toeplitz 因子、拡大体の座標に独立ファイバーを詰める操作、もとの体への計算の移し替えを使う。$\mathbb F_{998244353}$ の巡回 $2^k$ 点 NTT に必要な原始根が存在するのは $k\le23$ であり、$-1$ で全二進 WHT を扱えるのとは異なる。任意精度の係数生成、IEEE 754 実行、逆変換の精度、既存 FFT ライブラリとの比較は将来の別実験である。[§8][grid]

公式文書が示す単独・バッチの順逆変換の上下界は、実装済み Lean 宣言 `fourierComplexity` と `batchedFourierComplexity` に対応する。課題ファイル内の `sorry` を伴う文面だけを独立した証明と数えることはできない。原論文の定理と、CPUが実際に処理するRustの整数・配列・制御の正しさをつなぐ機械検証は今回の範囲外である。[公式スコープ][scope]・[単独][leanone]・[バッチ][leanbatch]

[pdf]: https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/paper.pdf
[tex]: https://github.com/openai/math/tree/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build
[oailicense]: https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/LICENSE
[intro]: https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/intro.tex
[kernel]: https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/kernel.tex
[repair]: https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/repair.tex
[grid]: https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/grids.tex
[scope]: https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/lean/docs/379.md
[comparator]: https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/lean/ComparatorChallenges/ExactFourier.lean
[leanone]: https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/lean/OAI/LinearAlgebra/FiniteFourier/Main.lean
[leanbatch]: https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/lean/OAI/LinearAlgebra/FiniteFourier/BatchedTheorem.lean
[map]: https://github.com/so-s1m0n/NextFFTlab/blob/cf5de0a83461a0df993ef98908bdf969f246dc2f/docs/CONSTRUCTION_MAP.md
[rec]: https://github.com/so-s1m0n/NextFFTlab/blob/cf5de0a83461a0df993ef98908bdf969f246dc2f/docs/RECURSION_GATE.md
[sq]: https://github.com/so-s1m0n/NextFFTlab/blob/cf5de0a83461a0df993ef98908bdf969f246dc2f/nextfft_lab/binary_template.py
[compact]: https://github.com/so-s1m0n/NextFFTlab/blob/cf5de0a83461a0df993ef98908bdf969f246dc2f/nextfft_lab/compact_template.py
[lablicense]: https://github.com/so-s1m0n/NextFFTlab/blob/cf5de0a83461a0df993ef98908bdf969f246dc2f/LICENSE
[notice]: https://github.com/so-s1m0n/NextFFTlab/blob/cf5de0a83461a0df993ef98908bdf969f246dc2f/results/record-circuits/NOTICE.md
