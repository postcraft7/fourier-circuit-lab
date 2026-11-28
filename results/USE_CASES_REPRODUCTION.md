# 全相互作用ベンチの再現

作業ディレクトリはこのリポジトリのルート。Rust 1.100.0 (Homebrew) と macOS 26.6.2 (25G83) の Apple M4 Pro/arm64 で標準releaseを使用。ベンチは外部クレート不要。有限体の照合データは `results/raw/python-{input,output}.u32le`。整数の観測はxorshift64、seed 20261128、各状態の下位8ビットから合成した。

```sh
cargo test --offline --locked --release --all-targets
cargo build --offline --locked --release --example interactions
python3 scripts/bounded.py --seconds 50 -- target/release/examples/interactions --check
python3 scripts/bounded.py --seconds 50 --output results/raw/use-cases-local.csv -- target/release/examples/interactions
```

`--check` は測定なしで同じ参照照合を行う。測定時も厳密一致を先に確認する。512行を1単位とし、各方式について21標本を時系列順に `samples_ns` へ `|` 区切りで保存する。q1/median/q3 は昇順の6/11/16番目。通常有限体版の `classical_staged` は統合版と同じ1行分のscratchを使い、入力と出力への転送を両方含む。通常の整数版は固定4点バタフライを使用する。

入力生成やI/Oは除外。観測行を1件ずつ読む場合は、ゼロ化・パッキングが必要ならその場でのパッキング・集計・全出力までを計上する。別バッファに書き出すパック単独測定も収録した。高水位RSSは `resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss`、停止ガードは `scripts/bounded.py` の900 MiBサンプルRSSと50秒壁時計。最大観測入力は512×2,048×8 bytes。結果とパイロットは [raw](raw) に保存した。方式と式の詳細は [実験報告](../docs/USE_CASES.md)。
