# 末端read処理の並列化比較

実験証拠の `work/`・machine-absolute pathはGit管理対象外のローカル／QNAP記録を指す。GitHubには元証拠を同梱していない。[保管先と現在の状態](sota_publication_status_2026-10-04.md)を参照。

SOTAは未達成。出力を保つv10を対照に、ペアread末端処理だけを並列化したv11と、
選ばれた候補の単一read末端処理も並列化したv12を比較した。1Mでは時間が短くなる一方、
peak RSSが増えた。両候補はwork内の試作として保持し、productionへの採用は保留する。

## 条件と出力

同じMac ARM host、Rust 1.99、Cargo.lock、release profile、build環境、8 threadsで、
DRR016127の固定100k/1M pairsを使った。primary evidence補正・thread gap・LOW gapは
無効の既存commandである。各入力で3版を1回ずつwarmup後、
control/paired/all-terminal、paired/all-terminal/control、all-terminal/control/pairedの
順で3反復した。全agentのbuild・test・assembly・audit・source/helper編集を停止し、
各開始時に他の対象host jobsとactive containersが0であることを確認した。

全24実行で8ファイルのFASTA・GFA・confidence・tierが固定v9とbyte単位で一致した。
reportは時間項目のsuffix `_ms` だけを除いて一致し、count一時ファイルの残留は0。
完了後にも全出力、command、input、source、binary、provenanceのhashを再検査した。

## 結果

表は3反復の中央値。GBはdecimal、RSSは各runの最大resident setである。

| 入力 | 指標 | v10対照 | ペアのみv11 | ペアと単一read v12 |
|---|---|---:|---:|---:|
| 100k pairs | wall time | 12.10秒 | 11.62秒 (−4.0%) | 11.54秒 (−4.6%) |
| 100k pairs | peak RSS | 0.336GB | 0.325GB (−3.3%) | 0.333GB (−0.9%) |
| 1M pairs | wall time | 101.89秒 | 97.16秒 (−4.6%) | 96.40秒 (−5.4%) |
| 1M pairs | peak RSS | 1.679GB | 1.818GB (+8.2%) | 1.770GB (+5.4%) |

1Mのwall time範囲は対照101.33–103.11秒、v11は96.55–102.67秒、
v12は96.33–97.06秒。v11の最終反復は102.67秒だった。1MのRSS範囲は
対照1.673–1.814GB、v11は1.787–1.823GB、v12は1.764–1.779GBだった。
100kのwall time範囲は対照11.83–12.23秒、v11は11.59–11.66秒、
v12は11.52–11.60秒。入力規模でRAMへの効果が変わるため、速度だけで採用しない。

v12のv11に対する中央値の追加短縮は100kで0.08秒、1Mで0.76秒だった。
この測定の対照v10のRSSを、別期間のv9対v10測定のRSSと直接比較しない。
以前の改善率と掛け合わせたり、外部ツールへの優位性として使ったりしない。

## 実装と未確認の範囲

ペアは最大2,048 recordsごとにworkerへ分配し、bounded channelと入力順commitで
元の順序・飽和count・観測を維持する。単一read側は最大2,048 recordsまたは
logical input 1MiBのbatchを使い、最大の1 record分の超過だけを許す。
1 threadでは元のserial collectorを使い、入力のread回数は増やさない。
元の関数全体をliteralに保存したtest oracleで、複数batch、末尾、alias、N、方向、
mask、thread数、巨大record、遅いparse failureを比較した。公開API・CLI・保存形式・
confidence・分岐gate・EMは維持する。

v11は707、v12は709 workspace testsとfmt/release buildを通過した。
private copyと共有Cargo targetのmtime混同を避け、各roleの8 local packagesの
actual fresh:false JSON compiler artifactsとmanifest/source pathsを検査した。
v12のraw 100k、raw 1M、補正＋gap 1Mも全8出力・非時間reportが一致した。
native Linuxとadaptive/sparse・LOW guardの追加検証は未完了で、採用済みとは扱わない。

- [24実行の検査済み集計](../work/sota-20261002/terminal-three-profile-measurement-summary-r1.json)
- [100k実行記録](../work/sota-20261002/terminal-three-profile-100k-r1/execution.json)
- [1M実行記録](../work/sota-20261002/terminal-three-profile-1m-r1/execution.json)
- [単一read候補の動作検証](../work/sota-20261002/terminal-streaming-v12-verification-summary-r1.json)
- [全出力を保つv10の資源測定](sota_neutral_resources_2026-10-03.md)
