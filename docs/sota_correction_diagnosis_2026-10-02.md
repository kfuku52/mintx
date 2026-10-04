# 補正前後の試料配列支持 — 2026-10-02

実験証拠の `work/`・machine-absolute pathはGit管理対象外のローカル／QNAP記録を指す。GitHubには元証拠を同梱していない。[保管先と現在の状態](sota_publication_status_2026-10-04.md)を参照。

開発用100万ペアで、rnaSPAdesのみが回収した225件の実際の配列を、補正前後の
readに照合した。**補正による支持消失は一部で確認したが、この集団の低回収全体を
説明する主因という証拠は得られなかった。** count 2以上の連続経路のready対象は
失われず、1件増えた。次の優先診断は、現在のグラフに表現された経路が候補生成・
選択のどこで失われるかである。

相手の配列は診断仮説であり、truthではない。これらの配列、ID、参照情報を
productionの補正・graph・推定には渡していない。

## 再現した処理

固定DRR016127 seed20260720の左右100万ペアを二回読む。一回目にproductionと
同じk27/count3、Q30のexact counterを作り、二回目に同じ
`correct_isolated_substitutions`、min gain 2、min solid windows 2を適用する。
R2はcount/correctionの既存契約に従って一回RCする。入力のmate IDと同時EOFを検査した。

補正前後それぞれのk27とk28について、occurrence countとdistinct input-pair countを
別々に保存する。後者は同じpair内の両mate・繰返しを1票に畳むが、PCR独立な分子や
長いpathのphasingを証明しない。診断hypothesisは照会キーを決めるだけで、補正の
モデルや結果を変更しない。

再現されたinput pair数は1,000,000、initial observationsは149,995,987、initial
solid keysは7,537,102、corrected readsは158,171、corrected basesは190,570、
mercy readsは103,128だった。baselineの保存reportと対応する5値が完全一致した。
raw側は既存native auditの349,485行について、座標・順序と6つのcount/state列を
全件照合した。状態名の明示的な対応を除き値は同じである。

## 位置別の増減

以下は225仮説中の有効なwindow開始位置を数える。重複するcanonical keyが複数の
位置にある場合は各位置を数えるため、unique key数や独立した損傷数ではない。

| occurrence count | 有効位置 | 不変 | 増加 | 減少 | 観測あり→0 |
|---|---:|---:|---:|---:|---:|
| k27 | 343,599 | 272,942 | 70,096 | 561 | 491 |
| k28 transition | 343,373 | 271,993 | 70,803 | 577 | 510 |

k27の観測消失を持つ対象は17件だった。count 2以上から2未満へ下がった位置は
k27で220、k28で217、該当対象はそれぞれ10件。count 3以上から3未満へ下がった
位置はk27で2、k28で1だった。増加も同時に起こるため、この位置数だけで長い
経路の復元可否は判定しない。

## 連続経路への影響

各対象で、k27と隣接k28がともに閾値を満たす最長の連続runを計算した。両者の
間が切れればrunを分割する。90%は対象全長に対するrunの長さであり、bi90の
alignment結果や実際のassembly回収数ではない。Nを含む対象はreadyから除いた。

| 支持の単位・閾値 | rawで90%以上 | 補正後で90%以上 | 新規ready | lost ready |
|---|---:|---:|---:|---:|
| occurrence count ≥1 | 147 | 140 | 0 | 7 |
| occurrence count ≥2 | 29 | 30 | 1 | 0 |
| occurrence count ≥3 | 20 | 21 | 1 | 0 |
| distinct input pairs ≥3 | 19 | 20 | 1 | 0 |

count ≥2の新規readyはAT4G11260.1、count ≥3の新規readyはAT5G17760.1。
count ≥1のlost readyはAT2G43945.1、AT3G18820.1、AT4G01100.1、AT4G31860.1、
AT4G33010.1、AT5G19990.3、AT5G58710.1だった。これらは診断対象の識別子であり、
特定IDを復元するproduction処理は作らない。

ここで測った補正後countは、補正済みreadの**未filter観測数**である。productionの
window quality、二側anchorによるrescue、corrected count閾値、low-k統合、tip prune
までの残存は未計測であり、readyを既存graph pathや採用可能な証明と読み替えない。
[短い区間のgraph照合](sota_flank_graph_diagnosis_2026-10-02.md)は、その別段階を
実際のgraph上で確認している。

## 検証と成果物

診断用Rust crateは`work/sota-20261002/correction-target-probe/`に保存した。
既存public APIやproductionの補正処理は変更していない。固定v2 binaryのSHA-256は
`61bb8a47676aad99dd4492f0eb0d4706ef4c68995ea87e9bf767835253902f06`。
完成したbuildからbinaryとsourceを凍結し、run中のsource不変と入力hashを検査した。
v1はformat前buildのsource provenanceが不完全だったため、保存してv2で再実行し、
summaryと全positionsがbyte単位で同じことを確認した。性能比較の実行ではない。

- `work/sota-20261002/correction-primary-probe-v2-command.json`: CLI、入力・source・binary hash。
- `work/sota-20261002/diagnostic/correction-primary-k27-v2/`: summary、positions、analysis、対象別TSV。
- `work/sota-20261002/analyze_correction_probe.py`: raw全件比較、baseline統計比較、連続run集計。

集計fixtureは連続run、transition欠落、N、閾値境界を検証した。既存native集計の
raw longest-runを225件×count1/count3で照合した。次の修正判断では、消失位置が
競合copy・誤読・真の低頻度variantのどれかをraw品質とfragmentで検証し、
全体の補正を弱める根拠にはしない。
