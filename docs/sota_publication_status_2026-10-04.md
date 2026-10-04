# MinTx 0.2.0公開時点の状態

SOTAは未達成である。出力を保つ資源改善と、既定OFFの局所補正・thread-gap・
graph修復・fragment検証、品質・証拠の検査ツールを公開対象にまとめた。
保存形式と既存entrypointは維持し、全8 workspace packagesを0.2.0へそろえた。

## 採用した改善と保留した候補

- 出力を保つv10の資源改善は採用済み。開発用1Mの交互3回比較でpeak RSS中央値が
  1.998→1.789GB（10.5%減）となり、全8出力と非時間reportが一致した。
  同じ比較のwall timeは102.02→101.65秒で、速度向上の主張はしない。
- uniform admission候補の発現bi90はOFF466→ON467、rnaSPAdesは610。
  元productionから7 gain / 2 lossがあるため採用保留。
- 短いClass phase候補選択はOFF466→ON466で回収増0、元productionから
  7 gain / 3 lossがあり採用保留。実データ9領域の局所修復も認証候補0だった。

測定条件、分母、過去の失敗と各候補の境界は[進捗](sota_progress_2026-10-02.md)、
[資源比較](sota_neutral_resources_2026-10-03.md)、
[証拠プロトコル](sota_evidence_protocol.md)を参照。
今回のcommit/pushは、独立panelでの新しい性能比較やSOTA認定を追加するものではない。

## 全入力QCの確認

2026-10-04 12:31 UTC（21:31 JST）の読み取り確認と、その直後のinner commit SHA照合で、
6 jobsすべての保存済み実Slurm終了状態がCOMPLETED、ExitCode0:0だった。
各outerの完了・child rc0・postguard・source前後一致と、inner commitの実SHAを確認した。
全入力gzip CRC/EOF、mate IDの一致・一意性・単調性、出力mode/inode/fsync/readbackも通過した。
終了後にSlurmがjob IDを返さなくなったことから状態を推測したものではない。

| 試料 | Job | 実read pairs | 各mateの長さ |
| --- | --- | ---: | --- |
| SRR33339778 | 41690 | 37,598,149 | 150bp |
| SRR30855151 | 41691 | 27,902,290 | 可変長。単一長に丸めない |
| SRR32139880 | 41692 | 25,923,406 | 150bp |
| SRR7741229 | 41693 | 40,450,715 | 51bp |
| SRR32903297 | 41694 | 28,330,319 | 150bp |
| SRR31588239 | 41695 | 40,950,228 | 50bp |

小さな[照合結果の要約](evidence/holdout_input_qc_2026-10-04.json)に、
実inner commit、outer complete、postguard、terminal observerのSHAを記録した。
これは外部保管された証拠の要約であり、元receipt自体をGitへ同梱したものではない。
各QCのsampleは100,000 pairs、seedは20261003。
正確なstrand方向とformal holdout適格性はnull、physical molecule認証はfalseを維持する。
過去の開発利用の完全な除外、独立panel凍結、6試料のreference/index/alignment・
assembly・品質比較は未完了であり、入力QCの成功から品質改善を推定しない。

## 公開前の検証

ローカルのRust1.99.0 / macOS ARM64で次を通過した。

- `cargo fmt --all -- --check`
- `cargo test --locked --workspace --all-targets`：705件成功
- `cargo build --locked --release`
- `cargo build --locked --release --workspace --bins`
- 両CLIの`--help`起動と全8 packageの0.2.0 metadata確認

Python3.12.14で`python -m compileall bench`と
`python -m unittest discover -s bench -p 'test_*.py'`が通過し、1,157件すべて成功した。
CI指定Python3.11については428 scriptsの構文と新helperの依存/APIを静的確認した。
このローカル検証では実Python3.11 runtimeを実行していない。
新しい外部assembler比較や独立panel品質評価は実行していない。

## 保管先と証拠リンク

大きな入力・実験成果物はQNAP `/mnt/benchmark-storage/user/mintx-archive`、計算とruntime receiptは
Audrey1 `/opt/benchmark/storage/mintx-archive` に保管する。
[転送・実行記録](sota_benchmark-storage_migration_plan_2026-10-03.md)に由来と保存範囲を記録した。
QC完了receiptの追加NAS保存は、この読み取り確認だけで完了とは扱わない。

各診断資料の `work/` とmachine-absolute pathへのリンクは、ローカルまたはQNAPの
実験証拠を指す。`work/` はGit管理対象外で、GitHubの閲覧だけでは元証拠を開けない。
本公開はソース・テスト・診断記録と小さな要約に限り、FASTQ、ELF、巨大cacheは含めない。
過去のR12 mirrorやSHA固定packetは当時のsnapshotとして保持する。
今回更新したGit checkoutがAudrey1/QNAPへ同期済みという意味ではない。
