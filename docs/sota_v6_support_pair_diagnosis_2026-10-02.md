# v6: 同一候補のpair support 2→1を実ペアで追跡

実験証拠の `work/`・machine-absolute pathはGit管理対象外のローカル／QNAP記録を指す。GitHubには元証拠を同梱していない。[保管先と現在の状態](sota_publication_status_2026-10-04.md)を参照。

AT3G26900.1を回収していた同じ965bp候補の支持減少は、**raw R1とprimary graphの
1塩基差によってexact internal-gap threadingが経路を分割したため**だった。
座標は整合しており、false coordinate bridge、長いclassへの配分、RC、tieによる
差ではない。その塩基差がsequencing errorか生物学的variantかは未確定である。

control `MinTx_v2_tx37382` とv6 gap-on `MinTx_v2_tx37902` はcanonical sequence SHA
`ae5c73545c05b2b2173731905af5663840b0da763735f6d8b62ed1b2f6a6a791`が同じである。
両方all-tierに存在し、read support=2。pair support=2→1により、非Highの
`reads>=8 OR pairs>=2`出力条件を通らなくなった。EMによる候補削除ではない。
正式評価signatureは`64ab9837c8b7db24a3027d5b9632da380b95198b3f29fe06dd77ad8105babe4a`。

## 一度の限定raw scan

凍結v6 sourceを`include!`するignored observerだけを使用し、production sourceは
変更していない。既存primary GFAを1回ロードし、productionと同じglobal placement
indexを構築してraw 1M paired FASTQを1回走査した。全ペアのnormalized IDsが一致した。
診断候補は観測componentの選択と事後loggingにだけ使用した。通常のseed nominationの
生成・rankingへ候補配列や参照IDを渡していない。assembler/全EMを再実行していない。

GFA SHAはcontrol/gap-on共通の
`9db119fe70c3cb635218920727f5e29afc725311351a687fda777d772663890c`。
229,812 unitigs、global unique k27 keys=10,468,152の索引を保持し、component内だけで
索引を作り直して曖昧なkeyをunique化する操作はしていない。
対象componentは3 unitigs、1,180 canonical keys、選択されたphysical input pairsは77。
pair decisionはaccepted→accepted 71、accepted→ambiguous 1、ambiguous→accepted 1、
ambiguous→ambiguous 4だった。

primary graphのcount/edge-pruneは`correction_solid`を使うが、v6 primary threadingは
config.left/rightを読み直す**raw_uncorrected** surfaceである。R1はそのまま、R2は
rawでthreadした後、凍結productionの関数で一度だけfragment方向へ反転した。
対象2-token coreはcanonical path `u133563- → u133565+`、長さ953bp、unitig長100/880、
overlap k27。最終965bp候補には計12bpの末端extensionがある。

## 2つのpairと2つのreadを識別

| Input pair index（1-based） | Physical input pair ID | Control core class | Gap-on core class |
| ---: | --- | --- | --- |
| 123427 | DRR016127.1403788 | pairs=1 | pairs=0、単unitig classへ移動 |
| 151499 | DRR016127.1722462 | pairs=1 | pairs=1、変化なし |
| 337014 | DRR016127.3835712 | reads=1 | reads=1、変化なし |
| 699510 | DRR016127.7956487 | reads=1 | reads=1、変化なし |

各physical recordからproduction `add_pair`で得たclassの和が、保存されたcomponent
classと完全一致した。core classはreads=2/pairs=2→reads=2/pairs=1。
通常のconservative seed nominationも同じ支持でcoreを生成し、最終metadataと一致する。
この限定caseではcontrolのpair support=2が実際に2つの異なるinput pair由来だったことを
確認できた。input record IDはPCR duplicateを除いた独立分子の証明ではない。

expanded nominationには単unitig seed由来の同じcore、pairs=55も出るが、productionの
flow alternative selectorは既存baselineと同じpathを除外する。これをbaselineのpairsに
加算して「本来pairs=57」と扱ってはいけない。本診断はcoverage-flow/pair-rescueや
full flow/EMを再演しておらず、その中間結果までは直接観測していない。

## 消えたpairで、座標とliteral baseを分離

pair #123427のR1は100bp。全unique placement startsは以下の2 runだった。
座標はすべて0-basedで、区間はhalf-openとする。

| Anchor | Unitig | Read k-mer starts | Oriented unitig starts | Exact covered read bases |
| --- | --- | --- | --- | --- |
| 先行 | u133563- | 0..17 inclusive | 49..66 inclusive | [0,44)、44bp |
| 後続 | u133565+ | 45..73 inclusive | 21..49 inclusive | [45,100)、55bp |

2番目unitigのcore開始位置は100−27=73。両anchorが示すreadのcore開始位置は49で一致し、
anchor startのadvanceもread/graphの両方で28bpである。globally unique placementがない
k-mer start位置は[18,45)の27個、anchorで覆われないread塩基は[44,45)の1個であり、
これらを「28bpの欠損配列」やraw key countの0と混同しない。

raw R1とcore[49,149)の直接比較は**99/100bp一致、差はread offset44のTと
graph core offset93のCだけ**だった。この位置は先行anchorの直後であり、v6の
`resolve_exact_gap`がliteral comparisonで歩行を破棄する場所と一致する。
raw qualityは全位置Phred33 Q30固定なので、当該Tが誤読である独立証拠にはならない。
参照を真値とした訂正、target配列のproduction入力は行っていない。

legacy left threadは`u133563- → u133565+`、read span=100bp。
gap-onはattempted=1/missing=1で、resolved/coordinate_rejected/ambiguous/budget/zero-progress
はすべて0。接続できなかった後に55bpの後半anchorを選び、`u133565+`だけを返す。
55bp>44bpなのでtie-breakではない。

同pairのR2 thread、反転後coordinates、pair decisionは不変である。
旧・新ともaccepted、fragment span=172、pair-deciderのendpoint anchorsも
`u133565+ / u133565+`。ただし旧R1に付いていた先行unitigが新threadから消えるので、
受理されたpairのclassは2-token→1-tokenになる。pairそのものの棄却や長いclassへの
転送ではない。残るpair #151499は両modeとも2-token accepted、fragment span=326。
これらのfragment spansは953bp core全体を一分子が覆った長さを意味しない。

## 同じinitial-solid modelでのcounterfactual

local_repair agentは保存済みのfull initial-solid k27/count3モデル（7,537,102 keys）を
再ロードし、この保存済みpairだけをprobeした。追加FASTQ scanはない。
graph-countと同じgain2/windows2のモデルが、R1 offset44のT→Cの1塩基だけを変更した。
当該位置を覆うmodel-solid windowsのscoreはA=0/C=21/G=0/T=0。
**21はsolid window membership数であり、raw occurrence数やdistinct physical pair数ではない。**

R1の新thread spanは55→100bp、missing gapは1→0、pathとfirst/last coordinatesが
legacy left threadと完全一致した。訂正後R1はcore[49,149)とexact一致する。
R2は無変更でspan101bpを維持した。この局所反実仮想は、genericな補正surfaceの不一致が
今回のliteral failureを説明・修復可能であることを示す。全assembler、最終candidate
metadata、正式回収への復帰はまだ観測していない。

補正はgraph-consensusを使った計算であり、sequencing error/variantの区別を解決しない。
corrected partial pathをraw full-FR証明として使ってはいない。raw readstoreとfragment
certificateを保持し、opt-in primary short evidenceだけに同一count modelを適用する
次の実験では、raw/correctedのsurface、edit数、class転送、既存loss/new/chimeraを併記する。
特定候補の復活unionや支持閾値緩和は、この原因から必要にはならない。

## Artifactと検証

- [原因JSON](../work/sota-20261002/v6-support-pair-diagnosis.json)
  / [4 physical records TSV](../work/sota-20261002/v6-support-pair-diagnosis.pairs.tsv):
  class支持の再集計、coordinates/literal差、hypothesis分類、最終filter、counterfactual。
- [一度のscan execution](../work/sota-20261002/v6-support-trace/runs/20261002T125112Z-c6399c5a23/execution.json):
  frozen source/input/observer/binary SHA、native aarch64-apple-darwin、argv、exit0、全trace SHA。
- [Pair fixture](../work/sota-20261002/v6-support-trace/pair-123427-counterfactual.json):
  raw R1/R2 seq/qual、unique hit coordinates、old/new threadsとdecision。診断専用。
- [同一model counterfactual](../work/sota-20261002/thread-input-surface-probe/targeted-result.json):
  model/graph/helper SHA、argv、R1/R2別raw/corrected result、surfaceの限界。
- [再集計helper](../work/sota-20261002/summarize_v6_support_trace.py):
  `python3 work/sota-20261002/summarize_v6_support_trace.py --execution work/sota-20261002/v6-support-trace/runs/20261002T125112Z-c6399c5a23/execution.json`。
  保存小artifactだけを読む。追加raw scan/graph reloadなし。

observerのGFA bidirected overlap/materializationとoriginal mate2反転のaffected Rust testsは
2件pass。再集計ではtrace SHA、全77 IDs、classと最終metadataの支持一致、唯一の差の位置、
28bp advance、old/new mate2同一、counterfactualの唯一のeditとcoordinatesをassertした。
literal/coordinate/RCの誤分類を防ぐaffected Python testsは3件pass。
GFA loaderのcoverageは保存時の小数3桁、boundary DBG stateは復元していないため、
全assembler再現やcoverage-flow精密再演の証拠には使わない。
並行diagnosticの時間/RSSから資源優越やSOTA達成を主張しない。
