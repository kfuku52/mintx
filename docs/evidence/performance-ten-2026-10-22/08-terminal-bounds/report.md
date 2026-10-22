# 案08: mate末端検索の範囲限定

**判定: 条件付き採用候補。** 100k実RNAでは対象stageの短縮を全3組で確認し、全体も3組すべてで短くなった。1Mスケールと別負荷条件の確認は親エージェントへ引き継ぐ。製品コードには未適用。

## 変更と根拠

`mate_maps_near_terminal` はmateから最大8個のk-merを採り、それぞれを転写産物の全長から探してから、見つかった位置が許可された末端範囲かを判定していた。試作は同じ許可範囲を先にsliceとして作り、そこだけから同じk-merを探す。sample offset、最小一致数、完全一致判定、mate geometryの条件は維持した。

転写産物長L、k-mer長k、最大fragment距離Mに対する許可startは、prefixが `start <= M`、suffixが `start + k + M >= L`。したがって探索sliceはprefixの `[..min(L, M.saturating_add(k))]`、suffixの `[L.saturating_sub(k).saturating_sub(M)..]` になる。既存の長さguardでL>=kなので、suffixのsaturating条件も同値。`usize::MAX`のM、ゼロ距離、境界の直内・直外で旧処理と差分検証した。

Rustの[`slice::windows`](https://doc.rust-lang.org/std/primitive.slice.html#method.windows)はslice内の連続windowを列挙する。短いsliceの利用は、元から許されないwindowの比較を省く直接的な方法である。追加の索引やheap bufferは作らない。文献上の別アルゴリズムの速度を、本試作の測定値へ転用していない。

## 比較条件

- ソース: `cdae89a3aa56bc2cda92ac84e33de74808d9d3a1`。
- 専用試作: `/tmp/mintx-perf-20261022/candidate-08`。原リポジトリは変更しない。
- Darwin arm64、Rust 1.99.1、標準release設定、v2 balanced、8 threads。
- 同一100kペアのDRR016127 FASTQ.gz、同一入力SHA-256、同一構成。
- baseline/candidate各1回のwarmupを除外し、順序を交互にした3組。
- CPUを使う本調査内の処理は共通flockで直列化。別ユーザージョブは稼働しているため、小幅な全体差とRSS差には不確実性が残る。

## 実RNA全工程

| 測定 | baseline | candidate | 観測差 |
|---|---:|---:|---:|
| wall中央値 | 15.0944 s | 13.8429 s | 8.29%短縮 |
| wall範囲 | 13.8873–15.1357 s | 13.8325–14.4884 s | 範囲は重なる |
| paired terminal stage中央値 | 1,285 ms | 1,022 ms | 20.47%短縮 |
| RSS中央値 | 333,152,256 B | 334,462,976 B | 0.39%増加、改善主張なし |

| 組 | wall baseline→candidate | wall短縮率 | 対象stage baseline→candidate |
|---|---:|---:|---:|
| 1 | 13.8873→13.8325 s | 0.39% | 1,285→980 ms |
| 2 | 15.0944→13.8429 s | 8.29% | 1,331→1,022 ms |
| 3 | 15.1357→14.4884 s | 4.28% | 1,208→1,040 ms |

各組のwall短縮率の中央値は4.28%。8.29%は「wall中央値の比」であり、この差を普遍的な確定速度向上とは扱わない。他stageにも変動があり、全工程の信頼区間や独立ホストの再現性はまだ評価していない。一方、変更対象stageの短縮率は13.9–23.7%で全組一貫している。

全8実行でFASTA・confidence・tier出力のSHA-256が一致。時間以外のreport 177項目もすべて一致した。したがって、この100k入力で組立て配列、信頼度、選抜出力の劣化はない。

## 単体測定

元関数と試作関数を同一Rustバイナリに入れ、同じ固定配列で順序を交互にした7組を計測（別途1組warmup）。k=27、M=700、101 bp mate、最小2一致。

| 転写産物長 | シナリオ | 旧→新・1回あたり中央値 | 局所倍率 |
|---|---|---:|---:|
| 512 bp | prefix miss | 6,152→6,168 ns | 同等 |
| 512 bp | suffix hit | 1,321→1,343 ns | 同等 |
| 4,096 bp | prefix/suffix miss | 約49,500→8,800 ns | 約5.6倍 |
| 4,096 bp | suffix hit | 12,311→1,999 ns | 約6.2倍 |
| 65,536 bp | prefix/suffix miss | 約803,000→8,700 ns | 約92倍 |
| 65,536 bp | suffix hit | 201,594→1,956 ns | 約103倍 |

prefixの最初で見つかるcaseでは旧処理も即終了し、sliceの算出分だけ約3–5 ns遅くなる。この局所の長配列倍率を全工程の倍率とは扱わない。単体の全caseで真偽値・hit数が一致した。

## 検証と限界

- `cargo test --locked -p mintx-v2 --all-targets`: **119件成功、失敗0**。追加したfrozen full-scan referenceとの差分テストを含む。
- 差分case: k=1/3/7/27/63、空・短・長配列、ランダム/繰返し/N mate、両末端、距離0/境界/700/usize::MAX、最小一致数0/1/2/8/9、許可範囲の直内・直外。
- `cargo fmt --all -- --check`: 成功。
- 最初の追加test compileで整数型の曖昧さを検出し、testの長さliteralをusizeに修正して全targetを再実行した。最終tests.logが成功した結果。
- 新規依存、public API変更、heap allocation追加はない。短い転写産物では利益がほとんどない。
- 1M全工程・独立データ・専用無負荷ホストは未実施。1Mは親エージェントが追加確認する。100kの改善だけで全入力へ一般化しない。

再現手順は `reproduce.sh`。試作差分は `candidate.patch`、集計は `result.json`、全工程の生データは `ab100k/raw.json`、単体の生データは `micro-raw.csv`。
