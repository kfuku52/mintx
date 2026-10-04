# 出力を保つ資源改善 v10 の反復測定

実験証拠の `work/`・machine-absolute pathはGit管理対象外のローカル／QNAP記録を指す。GitHubには元証拠を同梱していない。[保管先と現在の状態](sota_publication_status_2026-10-04.md)を参照。

SOTAは未達成。固定v9と、候補経路の内部保存・解放順序・count配列の割当だけを
変えたv10を比較した。開発用DRR016127の100kと1Mでpeak RSSが減り、速度差は
小さかった。生物学的な回収精度の改善や、外部assemblerに対する優位性は示さない。
補正・gap・LOW・adaptive/sparseの動作検証とnative Linux検証を終え、3ファイルだけを
本体へ取り込んだ。通常チェックと実際の本体binaryの100k出力検査も通過した。

## 比較条件と出力検証

同じMac ARM host、Rust 1.99.0、Cargo.lock、release profile、build環境、入力、
8 threads、balanced設定で測定した。primary evidence補正・thread gap・LOW gapは
無効の既存対照commandを使い、通常のcount補正とadaptive設定は対照のまま保った。
各armで両版1回ずつwarmup後、control/candidate、candidate/control、control/candidateの
3組を計測した。全agentの重い作業とsource/helper編集を止め、各開始時に他の対象host job
とactive containerがないことを確認した。

両入力の各8実行すべてで、assembly FASTA、confidence、GFA、5種のtier FASTAが
固定v9とbyte単位で一致した。reportは `_ms` の時間項目だけを除いて全項目一致し、
count一時ファイルの残留は0だった。source・binary・入力・helperのhashを検査した。

## 測定結果

GBはdecimal。RSSは各実行の最大resident setの中央値で、範囲は3回の最小〜最大。

| 入力 | 指標 | 固定v9対照 | v10候補 | 中央値の変化 |
|---|---|---:|---:|---:|
| 100k pairs | wall time | 11.76秒 (11.62–11.85) | 11.85秒 (11.84–11.86) | +0.8% |
| 100k pairs | peak RSS | 0.355GB (0.351–0.386) | 0.332GB (0.325–0.335) | −6.5% |
| 1M pairs | wall time | 102.02秒 (100.30–103.23) | 101.65秒 (101.45–104.44) | −0.4% |
| 1M pairs | peak RSS | 1.998GB (1.872–2.003) | 1.789GB (1.705–1.814) | −10.5% |

RSSは両入力で3組すべて候補版が低かった。wall timeは入力・組によって増減するため、
速度改善が確立したとは扱わない。この複合変更の測定から各変更の寄与も分離できない。
以前の改善率と掛け合わせず、同じ時期に実行していない外部ツールとも比較しない。

## 実装の範囲

- nominated candidateだけのpathを、通常のunitig IDでは4-byte/tokenで保存する。
  大きいIDでは従来の表現を保ち、論理順序・hash・reverse complement・dedupを維持する。
  public transcript、graph、evidence、seedのpath形式は変えない。
- 全nomination後にwhole-path witnessを解放し、materialization後・EM前に短いphase索引の
  両ownerを解放する。観測された統計は解放前に保持する。
- primary graphのcompact化とDBG解放を先に終えてから、独立したLOW inferenceを行う。
  初回count entriesの早期解放はadaptiveとsparse recountの両方が無効の場合だけ行う。
- count bucketを結合する前に必要量だけreserveし、到着順による余剰容量を抑える。
  exact count、quality、invalid window、補正・retryの入力は維持する。

新しい分岐選択、候補数の上限拡大、adaptive retry索引の変更、ペアread末端処理の
並列化は、このv10測定には含めない。既存のconfidence、hard gate、EM、公開API、
CLI、保存形式、最終writerの契約も変えない。

## buildの同一性と証拠

最初のcontrol buildでは、共有Cargo targetと古いsource mtimeの組合せにより
候補版のartifactが再利用された。比較実行前に同じbinary hashを検出し、そのcontrolを
無効化した。失敗時のlog・provenanceは `invalid-r1-control-artifacts/` に保存した。
r2では各roleのlocal package release cacheを消し、8 packageが実際に再compileされた
JSON artifactと正しいmanifest/source pathを検証してからbinaryを固定した。

- control binary SHA256: `039f97087be8df4bc48beeac7315179d912189306eb911d80e6c7bfcd68caeab`
- candidate binary SHA256: `eee675aea80c3d6434d6f7a19ec81a894d943a63ed7fc964da84387bdf840536`
- [100k execution](../work/sota-20261002/neutral-resources-ab-v10-100k-r2/execution.json)
- [1M execution](../work/sota-20261002/neutral-resources-ab-v10-raw1m-r2/execution.json)
- [両測定の検査済み集計](../work/sota-20261002/neutral-resources-v10-measurement-summary-r2.json)
- [候補版provenance](../work/sota-20261002/neutral-resources-combined-v10/binary-provenance-r2.json)
- [対照版provenance](../work/sota-20261002/neutral-resources-combined-v10/control/binary-provenance-r2.json)
- [動作検証plan](../work/sota-20261002/neutral-resources-combined-v10/equivalence-and-guards-plan-r2.json)
- [Mac/native最終動作検証](../work/sota-20261002/neutral-resources-combined-v10/completed-checks-r2.json)
- [本体への取り込みと通常チェック](../work/sota-20261002/neutral-resources-v10-production-adoption-r1/adoption.json)
- [本体binaryのprovenance](../work/sota-20261002/neutral-resources-v10-production-adoption-r1/binary-provenance-r1.json)
- [本体binaryの100k出力検査](../work/sota-20261002/neutral-resources-v10-production-raw100k-r1/execution.json)

Macでは3種の1M経路と6実行のadaptive/sparse条件、Linuxではraw/補正＋gapの各LOW
off/onの4経路が、全8出力・全非時間reportで一致した。各実行はexit 0、count tmp 0、
入力・source・binaryの前後hash一致、LinuxのOOM event増加0だった。
MacとLinuxで各705 workspace tests、native準備17 fixturesも通過した。
Linuxは実8 CPU/7GiB/swap 0/network noneで検証し、同時開発中の時間やRSSから
native性能改善は判定していない。

本体の37-file sourceは検証済みprivate v10と一致し、infer/kmer/v2の3ファイルだけを
更新した。本体manifestの8 local packagesがfresh:falseで実compileされたことを確認し、
Rust 705件、Python bench 1,157件、fmt、compileall、release workspace buildが通過した。
そのbinaryはquiet比較のv10対照binaryとSHA256が同じで、100kでも全8出力・非時間reportが
一致した。末端read並列化は本体に含めない。別の実データと大きなunitig IDの実graphは
未検証で、開発試料のRSS減少を一般的なSOTA達成の証拠にはしない。
