# Fourier Circuit Labへの貢献

[English](CONTRIBUTING.md) · 日本語 · [README](README.ja.md)

独立した追試、遅くなる条件、数値的反例、実装の改善を歓迎します。高速化できなかった結果にも価値があります。

```sh
cargo test --locked --offline --release --test phase5
cargo test --locked --offline --release --all-targets
```

[再現ガイド](REPRODUCE.ja.md)・[最新計測手順](docs/FFT_DATAFLOW.ja.md#再現)を参照してください。外部ライブラリ比較は独立したCargo manifestを使います。

測定結果のIssueにはコミットSHA、CPU、OS、コンパイラ・ライブラリの版、フラグ、スレッド数、可能なら電源・温度条件、入力・出力契約、サイズ・精度・準備・割当の扱い、計時区間、独立プロセスの標本と精度を記載してください。中央値だけでなく裾の値も歓迎します。個人情報・秘密情報・プライベートパスを含むログは公開しないでください。

変更時は過去の生データを上書きせず、まずtarget/へ新しい計測を出力します。同じ出力を求める通常方式も最適化し、独立の精度検証と追加のメモリ・演算・配置の差を記録してください。SIMDはCPU機能ガード、スカラー経路、端数・アラインメントを検証します。

図は `node scripts/application_figures.mjs --check` で再生成結果を確認できます。[実験一覧](docs/EXPERIMENTS.ja.md) · [研究計画](docs/ROADMAP.ja.md)

独自の貢献は [Apache-2.0](LICENSE)。第三者ライセンス・表示は維持してください。上流の公式成果と独立実験を区別します。
