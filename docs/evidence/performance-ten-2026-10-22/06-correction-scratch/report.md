# 案06：補正ワーカーの作業領域再利用

判定は **採用見送り（保留）**。出力互換性は確認できたが、今回の実RNAパネルでは全工程の速度・RAM改善を示せなかった。

## 仮説と試作

`correct_isolated_substitutions`はreadごとにwindows、coverage_delta、correctionsを確保する。`CorrectionWorkspace`に3本のVecを持たせ、直列loopまたは各workerの存続期間中に再利用した。旧public関数はwrapperで維持し、補正の候補順・判定・返却sequence、quality/anchor処理は変更していない。

Rustの[Vec容量仕様](https://doc.rust-lang.org/std/vec/struct.Vec.html#capacity-and-reallocation)と[clear](https://doc.rust-lang.org/std/vec/struct.Vec.html#method.clear)に基づく仮説であり、文書から速度向上を推定していない。容量は維持できる一方、各readでscratchの内容をリセットする処理は必要。

## 実RNA：100kペア・balanced・8 threads

| 指標 | baseline中央値 | candidate中央値 | 観測差 |
|---|---:|---:|---:|
| wall time | 14.4347 s | 14.6970 s | 1.82%増 |
| peak RSS | 333,479,936 B | 361,234,432 B | 8.32%増 |
| primary correction ingest | 1,645 ms | 1,578 ms | 4.07%減 |
| low-k correction ingest | 1,623 ms | 1,762 ms | 8.56%増 |

共通harnessでwarmupを1組除外し、順序を交互にした3組を測定。wallは3組とも候補が遅く、対照比の増加は2.05%、1.82%、2.63%。ただし共有ホストに外部負荷があり、他環境での普遍的な遅化まで主張しない。RSSの大きな変動をscratch単独の因果効果とは認定しない。

全8実行のFASTA・confidence・各tier出力SHA-256が完全一致。reportの非時間177項目もすべて一致した。入力hash・binary hash・コマンド・各回時間/RSSは[raw.json](ab100k/raw.json)、集計は[summary.json](ab100k/summary.json)に保存。

## 補正単体と保持容量

12,000本の合成read（k27、長さ12/101/151/1000、無誤り・置換・N混在）を旧関数の固定コピーと試作で交互に比較。warmup除外後7組の中央値は28.992→28.574 msで1.44%減だったが、範囲が重なり、明確な局所改善とも断定しない。全回のchecksumと補正数は一致した。[micro-summary.json](micro-summary.json) / [micro-raw.jsonl](micro-raw.jsonl)。初回の予備測定では約4%差だったが、最終測定で再現しなかったため採否の根拠にしていない。

100,000塩基readの後に101塩基readを処理するテストでは、workspaceは5,198,756 Bの容量を保持した。8-thread設定の補正worker数は6なので、同様の長鎖readを各workerが処理すると計31,192,536 Bがworker終了まで保持され得る。これは保持allocationの計算であり、追加のprocess peak RSSの実測値ではない。短鎖100kパネルから長鎖混在入力へ有効性を一般化できない。

## 検証と再現

- `cargo test --locked -p mintx-kmer -p mintx-v2 --all-targets -- --nocapture`：137件成功。
- 新規差分テスト：有効kの3/5/27/31/32/33/63、無効塩基、混在大小文字/U、空/短read、無効補正options、長→短、k変更を固定referenceと比較。
- 長read後の保持容量と短readへのresetを確認。
- `cargo fmt --all -- --check`：成功。
- 最初の追加test fixtureはExactKmerSetの非対応k1/k2で失敗したため、有効k3–63の代表値へ修正。算法の失敗ではない。初回logも保持。
- 100kで有効性を示さなかったため1M追加測定は省略。

source commitは`cdae89a3aa56bc2cda92ac84e33de74808d9d3a1`。macOS arm64、Rust1.99.1、release/thin LTO/codegen-units1。製品ソースは未変更。専用copy `/tmp/mintx-perf-20261022/candidate-06`のみで試作した。[candidate.patch](candidate.patch)と[reproduce.sh](reproduce.sh)、[scratch_bench.rs](scratch_bench.rs)を保存した。共通lockは本調査のbuildと計測を直列化するが、他のユーザージョブは停止していない。

現状では、補正内部の小さなallocation削減のために新しいstateと長read後の保持容量を導入する利益を実証できていない。全工程の改善が再現する別の負荷条件が見つかるまで採用しない。
