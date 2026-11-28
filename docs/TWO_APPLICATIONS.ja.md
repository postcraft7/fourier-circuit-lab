# 有限体でフラグ差分を数え、複素DFTで音声の精度を調べる

[English](TWO_APPLICATIONS.md) · 日本語 · [プロジェクト](../README.ja.md)

フラグの差分は、有限体のウォルシュ・アダマール変換（WHT）を使って整数で数えます。音声では複素DFTで周波数を調べ、論文由来の分解を使ったときに、どの段階で丸め誤差が大きくなるかを確かめます。[音声STFTの全報告](AUDIO_STFT.ja.md)

## 8ビットのフラグを2群で比べる

`A = [0x31, 0x31, 0x33, 0x11]`、`B = [0x31, 0x31, 0x31, 0x33, 0x11]` とします。AとBから観測を1件ずつ選ぶと、取り方は全部で20通りあります。各ペアのXORを取り、256通りの差分パターンに振り分けます。同じ値が複数回現れたら、その回数分を数えます。たとえば `0x02` は、下位から0番、1番と数えたときに1番のビットだけが異なるペアです。

| XOR差分 | 件数 |
|---|---:|
| `0x00` | 8 |
| `0x02` | 5 |
| `0x20` | 5 |
| `0x22` | 2 |

合計は20ペアで、残る252パターンは0件でした。各群の観測を総当たりで組にしているので、同じ時刻の記録を一対一で比べたい場合や、差が出た原因を調べたい場合には、別の方法が必要です。

ヒストグラムに対して $C[d]=\sum_x A[x]B[x\oplus d]$ を求めます。WHT後は同じ添字同士の積になり、有限体 $p=998244353$ で積を取って逆WHTをかけると自然順の256セルに戻ります。和とペア総数をチェック付き算術で計算し、総数が $p$ 未満の場合だけ処理します。各セルの非負整数カウントも $p$ 未満なので、標準代表をそのまま件数として読めます。

直接カウント・通常WHT・経路相殺（8軸）の結果は全256セルで一致しました。従来の512行固定APIを使った例は1,024行・8,192軸を実行していました。現在は入力ヒストグラム2行と積の逆変換1行の計3行・24軸を実行し、作業行1,024 Bと計画表1,024 Bを再利用します。入力イベントから自然順の全256セルまでを4方式で実測しました。[総当たり・疎法・WHTの比較](WORKLOAD_STUDY.ja.md) · [Rust実装](../examples/flag_xor.rs) · [全セルの出力](../results/raw/flag-xor.json)

ルートから実行してください。Rust側に外部依存はありません。

```sh
cargo build --locked --offline --release --example flag_xor
python3 scripts/bounded.py --seconds 30 -- target/release/examples/flag_xor
cargo test --locked --offline --release --example flag_xor
```

## 128点の音声窓で精度低下を診断する

48 kHzで440 Hzと振幅0.6の1,750 Hzを128点合成し、対称Hann窓を掛けました。$q=e^{-2\pi i/128}$ をbinary64に丸め、その実部・虚部を `Decimal.from_float` で厳密に昇格する。同じ $q$ で二重の下三角Toeplitz積・逆順・対角掛けをbinary64とDecimal40で実行しました。参照は丸め済みの $q$ に対する100桁の直接Horner評価。高精度の理想 $q$ でのHorner評価との差も計算しました。

| 比較 | 相対 $L_2$ 差 |
|---|---:|
| binary64分解と丸め済み $q$ のHorner | $1.4123\times10^{15}$ |
| Decimal40分解と丸め済み $q$ のHorner | $1.3841\times10^{-9}$ |
| $q$ の丸めだけを変えたHorner同士 | $7.0702\times10^{-14}$ |

この入力では、根の丸めだけによる差は約 $7\times10^{-14}$ で、分解をbinary64で適用する過程で誤差が大きく増幅しました。2,048点STFTの実験ではNewton評価を8点葉に限定し、通常のCooley–Tukeyで全体を合成しました。この診断は1信号と直接Toeplitz版を対象とします。

この精度診断を再現するときだけ、固定版のNextFFTlab v0.2.0のPython環境が必要です。[診断スクリプト](../scripts/audio_newton_precision.py) · [生データ](../results/raw/audio-newton-precision.json) · [上流環境の準備](../REPRODUCE.ja.md#上流pythonの再現)

```sh
python3 scripts/bounded.py --seconds 30 -- .venv/bin/python scripts/audio_newton_precision.py
```
