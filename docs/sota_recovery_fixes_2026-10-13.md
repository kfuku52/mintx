# 評価器・SOTA証拠検証と回収機構の修正

対象は `e5c3f15617c0f9accd99244e01720ca94e9b6ffc` を対照とするローカル実装。
[原因調査](sota_root_cause_audit_2026-10-13.md)の後続記録である。
三つのサブエージェントが評価、推論、graph/実験診断を分担し、修正版も独立レビューした。
評価器と証拠検証器の修正を先に閉じ、実assemblyの改善案は固定バイナリで比較した。
評価・証拠検証のバグは修正し、回収機構の変更は既定OFFの実験optionとして実装した。
回収不足の解決とSOTA達成には至っていない。低k補正は真の回収1件に対しscreen純増14件、
最終phaseは回収増なし、補正/gapとの併用は保存参照上限で失敗したため、標準profileへ採用しない。
以下は同じ開発試料上の比較で、独立holdoutや資源優越の証拠ではない。

## 評価と証拠検証の修正

- genome spliced alignmentを `-u f` から `-u b` に修正した。
  assemblyはsequence/逆相補をcanonical化するため、出力方向をforwardと仮定できない。
  3-exonの実minimap2テストはforward/逆相補の両方を検査し、forward限定へのmutationを検出する。
- 最終評価schemaは4。実際のquery/index作成optionと評価用実行ファイルのSHAを署名へ含めた。
  genome indexはqueryと同じ `splice:hq` presetで作る。実minimap2 2.30のlogでは
  旧indexのk15/window10からk15/window5へ変わり、preset override warningが消えた。
  index cacheは参照の完全SHA・実行ファイルのidentity・作成optionに結び付け、
  失敗したbuilderの部分ファイルをpublishしない。旧schema cacheは成功値として再使用しない。
  CLI・TSVの既存fieldは維持した。direct FASTA/indexのforward/RC一致も実minimap2で検査した。
- SOTA検証は候補commandを正規化してconfiguration SHAを再計算する。
  数値の表記、option順、短縮形、配置先の違いを正規化し、engine・frontend・parameter値・
  出力optionの有無・long-read本数を保存する。未知optionや重複を拒否する。
- frozen planだけでなく、品質FAの実producer receiptと全resource反復の実command・binary・
  input・output bytesを照合する。表のcommandを差し替えても実行receiptとの不一致を拒否する。
  `min_count=2/102/202` を混在させた旧passing反例は拒否する。
- Linux benchmark producerも同じ候補configuration hash関数を使用する。
- SOTA品質入力には実 `evaluation_inputs.json` を要求し、署名を再計算する。
  schema 4、両方向、query/index preset一致、必須評価stage、input/tool SHAを検査する。
  同じpaired-read bytesをpath変更やmate交換で別sampleとして数えることも拒否する。
  宣言・receiptの整合検査であり、実行の暗号学的な認証ではない。

5手法の同じFAについて、cDNA/genome alignmentとpaired remappingをすべて実行し直した。
全ケースの参照・入力・評価実行ファイル・option署名は同一で、各FAの前後SHAが一致した。
方向のみのschema 3では標準MinTxのsplice precisionが旧0.7417から0.9754へ変わり、
回収462件は変わらなかった。このgenome値は旧default indexを使った暫定値である。
schema 4では全候補・比較手法のgenome評価を新indexで再実行し、歴史的runtime/RSSと区別する。
22条件中17条件は、fresh genome評価と、入力・FA・tool bytes・argv・関連実装の不変性を
確認した完了済みcDNA/remap stageを再合成した。各fieldの由来をreceiptへ保存し、
一回のfresh全stage実行としては扱わない。残る5条件は全stageを新規実行した。最終R5のraw phaseはR4と全8出力が一致し、
別のcontent-equality receiptでR4品質測定へ結び付けた。新規測定の一行として加えていない。
同じ2 CPU/6 GiBの一括再計算は途中でexit137になったため、その部分結果は破棄し、
各条件を独立processで完了した。137の原因をOOMと断定していない。

## 実装した回収機構

### phaseの由来とClass全体の整合性

元実装は深いwhole-path witness、read開始位置によるprefixの違い、左右のvariant合成と
component admissionで、観測済みの枝の組み合わせを失うことがある。
新しいprimary推論option `--v2-preserve-phase-origins` はmerge前の選択、共有context、
fork後の選択をcanonicalな由来として保持する。

最初の案r1は「一つの局所footprintに一致するClass」の票を足したため、他の場所で
矛盾するClassまで長い候補を支持した。最終schema 4の実RNAでは回収+2と引き換えにscreen+40、
合成誤読例では出力18→42を生じたので採用しなかった。

修正版r2では、追加票をpair/long由来のClassに限定し、実graph adjacency、正のbase advance、
由来位置で整列したClassとの全重複の一致を、逆相補も含めて確認する。
追加する経路は全ambiguous transitionの直接支持を必要とする。条件不成立なら同じseedの
元のnomination slotを保つ。元の候補順序とbest、4 variant、16,384 paths、被覆・危険度の
既存上限を維持し、参照IDや古いassemblyの配列を追加しない。

witnessはArc共有し、Class照合はcanonical pathの疎なmemoを使う。
index/source/context/cache/association/inspectionに明示的な上限があり、越過はエラーにする。
r1/r2のcorrected-gap実行は500M inspection上限で失敗した。nomination限定のr3も
rawで128M retained association、corrected-gapで500M inspection上限に達した。
full candidateごとに同じ局所Class集合を複製するcache構造が原因だった。部分結果を成功扱いしたり、
その上限を引き上げて採用する処置はしていない。
Classの支持はphysical fragment全体の正しさを認証するものではない。

r4は、各Classが重なりうる最大左右contextに照合を投影し、RC・marker offset・
clipped boundaryを含むキーで互換集合を共有する。全候補のoccurrence ORとClass重複除去は保つ。
44,255 complete Classesからの112,867 nominationをcacheだけ変更した対照では、
経路・R/P/L支持・順序・confidence bitが完全SHA一致した。
実Class照合199,512,567→6,995,975、保持ID85,789,362→1,251,147だった。
これは閉じたcomponent監査のcounter比較で、全assemblyの速度・peak RAM優越ではない。
16M path/projection tokens、128M unique retained IDs、500M累積実照合は緩めず、
path/key参照も32Mに制限する。budget failureは永続し、partial cacheを成功扱いしない。

r4のcorrected-gapは16M context上限に達した。R5の試作では、決定的なbalanced token ropeで
重なる配列を共有し、full-path matching summaryは使用中だけ保持する。
同じ/RC occurrenceを統合する一時配列も、重複の数ではなくunique Class数に制限した。
16M physical unitig tokens、32M child/index/memo/live references、128M retained source IDsを
明示的に計数する。単なる配列internだけではunique contextの上限に、rope単独では500Mの
実Class照合上限に達したため、それらの失敗も記録している。

さらにClassの全一致anchorを両方向で保存し、Class ID・向き・clipped source位置・
重複長・正確なoverlap rootをキーに、同じ判定を再利用する。
indexのanchor比較と未キャッシュのfull-overlap比較は500Mへ累積し、resetしない。
参照保存直前にnested cacheの消費量も再検査し、上限+1のpublishを回帰fixtureで拒否する。
raw全44,255 Classes/113,952候補はr4と順序・R/P/L・安全判定・confidence bits・gzip SHAまで一致し、
6,473,979 Class照会と34,597,419 rope root照会は独立した旧scalar判定/実配列oracleと一致した。
新しい実work計数はanchor 9,308,502 + overlap 386,089である。旧counterはindex構築を含まないため、
数値を単純に割って速度比を作らない。corrected-gapでは新たに計数した索引構築が、
各Class×各eligible key×全windows/bothRCの二乗走査で、候補生成前に500Mを越えた。
この失敗には候補/品質値を付けない。キーを長さ別dictionaryにまとめる同値な索引修正では、
rawの全320,475 posting/320,486出現位置とその順序が旧nested scanと一致した。
correctedも全7,306,519 posting/7,307,069位置が一致したが、32M保存上限に達した。
730万件の位置配列は546種類/967 physical recordsであり、Class/keyごとの所属を残して
exact Arc共有するとindex参照は22,018,754→14,712,652へ減った。それでも候補×Classの
bool memoが32Mへ達したため、最後の試作はoriented Class clipのexact rootを再利用し、
candidate overlap rootとのID比較で判定する。Class ID・方向・clip位置/長さは保持する。
500Mはwindow lookupと新しいClass clip構築の累積materialイベント予算であり、
全CPU命令数の上限ではない。cached root比較/clip hitは別の累積counterで全数記録する。
counter overflowとpersistent failureは拒否し、storage budgetは変えない。
最終source-root試作のrawは、113,952候補のgzipまでr4と完全一致した。
6,473,979旧scalar判定、34,799,127実配列root判定、320,475旧index rowsが一致し、
保存参照1,999,828、material work2,216,462（window2,014,754 + clip構築201,708）、
root ID比較6,457,483、clip hit6,255,775を別々に記録した。
最終R5は本体へ反映し、全786 Rustテストとrelease buildを通過した。
一方、complete cached componentを使うstress（rounded GFA、ratio∞、threads1）は
32M参照の上限に達した。通常balanced（ratio1.5、threads8）の実assemblyも同じ上限で失敗した。
いずれも部分候補を回収結果として扱わず、quality rowを作成していない。上限を増やして成功扱いにはしない。

最終stressの独立oracleでも同じ失敗と生成counterを確認した。
保存参照31,999,332、material work83,076,366で、未保存の部分候補494,406件は使用不可。
完了した285,617,991 source照会、292,014,560実配列root照会、
7,306,519 index rows / 7,307,069位置の比較は一致した。
WORK source・helper・binary計9個と入力3個の前後SHAは不変だった。
失敗報告と全完了assertionの保存後、process sampleがDrop cleanupのみと確認できたため
oracleをSIGTERMで終了した（return code143）。oracleの正常終了とは扱わない。

別の投票バグも修正した。以前の同じ/RC footprintで整合するClassの票を、矛盾する末尾の
選択へ流用しない。具体的な末尾occurrenceを検査し、それがwhole gateの必須footprintなら
同じpair/long最低支持を先に要求する。単一successor等の非必須windowにはそのgateを課さない。
これはcache対照とは分離した意図的な投票修正で、元のranked候補prefixを変えない。

nearest merge/forkだけ、または隣接informative edgeだけの条件は、追加screenを残した。
両方の全occurrenceを同時に検査し、Class全重複一致、pair mass>=max(2,既存floor)、
実fragment上限700を要求すると、暫定schema 3の追加23 coreは全て拒否した。
実RNAの正しい少数pair経路5件とrare paired合成例は通過する。
>64 token・欠けたmarker・zero advanceを無言で除外して合格にしない。
既存のcomponent objectiveは変更せず、新nominationが不合格なら元のseed候補を使う。

`AT3G26900.1` のpair2→1はEM以前のthreadingで起きる。raw readのT/graphのC不一致が
44bp prefixから55bp suffixへの選択を変え、2-token Classを1-token Classへ移した。
同じinitial modelで補正すると、同一965bp配列がR2/P2で最終FAへ戻ることを独立確認した。
`AT3G53990.2` の欠落10-token coreはraw/corrected双方で10 footprintが不足し、
206/215/342bpの局所markerでもpaired/long支持が0だった。slot上限を上げる根拠にはしない。

### 低k救済のgraph/read補正差

低k graphのcount passは既に独自のtwo-anchor補正を使っていたが、低k救済のthreaderは
常にraw read viewを使用していた。`--v2-correct-low-k-evidence` は、そのcount passで使った
**同じinitial low-k solid model**を救済の短鎖readへ再利用する。
primary補正、低k gap解決、phase保存と独立したoptionで、long-readとraw PairStoreを変更しない。
低k補正のread/bases/変更件数、model index容量、scopeをreportへ記録する。

serial/parallel worker、両RC設定、gap ON/OFFで、count truthのevidenceと一致することを検査した。
original FASTQとqualityは保存し、long-readを補正件数に含めない。
100万ペアでは低k23のmodelを使い、2M read中166,017 read/212,076 basesを補正した。
追加indexは136,314,880 bytesである。これはindex容量で、peak RSSではない。

### 弱末端の局所支持監査

count2/Q30で残ったnodeをcount3のtip処理が消す機構を追跡した。
研究用の限定保持は、元のcount2 nodeに対しraw carrier、2kのtrusted非分岐context、
mate完全一致、proper FR配置、異なる入力pair・開始bin・末端、競合不在を要求する。
重複末端、Q不足、palindrome/反復、競合、query上限超過では保持しない。
既存nodeだけを保持し、sequence・count閾値・3-fragment patch certificateを変更しない。

100万ペアで1,109領域/5,774 nodeを実際に保持したが、調査cohortの欠損4,197位置中
戻ったのは82位置だけで、connected path90は33→33だった。
r1の完全長回収集合は同一、キメラscreenは+3である。
2件の新screenは保持keyを含まず、元graphでも接続していた経路の候補選択が変わった。
直接node通過のguardだけで間接効果を解決したとは主張しない。

auditは通常CLIで使用できる。applyは通常helpから隠した研究用optionとadditive APIに限定し、
推奨profile/defaultには採用しない。保持nodeを通る候補にはEM・component budget前の
ambiguity guardも適用する。原profileは変更せず、監査のみの実行では全8出力が一致した。

## 固定開発試料の比較

DRR016127の同じ1M pairs、TAIR10 cDNA/genome、release63 GFF3、TPM>=1の19,691転写産物。
bi90はidentity95%以上かつreference/assembly-record双方90%以上を満たす回収。
screenはsplit-genome alignmentの候補数で、生物学的な融合の確定ではない。

| 固定条件 | 発現bi90 | 全参照bi90 | キメラscreen | splice precision | proper pairs |
|---|---:|---:|---:|---:|---:|
| 標準balanced | 462 | 582 | 68 | 0.97570365 | 0.820618 |
| 全tip prune停止 | 437 | 558 | 54 | 0.97632445 | 0.796888 |
| graph補正OFF・raw count3 | 353 | 447 | 22 | 0.97972533 | 0.754302 |
| graph補正OFF・raw count2 | 441 | 556 | 42 | 0.97610960 | 0.809893 |
| phase r1 | 464 | 586 | 108 | 0.97310437 | 0.821729 |
| weak r1 | 462 | 582 | 71 | 0.97567583 | 0.820632 |
| phase + weak r1 | 464 | 586 | 110 | 0.97307670 | 0.821727 |
| phase r2 | 462 | 582 | 81 | 0.97523087 | 0.820990 |
| phase r4 / 最終r5（全8出力同一） | 462 | 582 | 69 | 0.97564801 | 0.820617 |
| 低k証拠補正 r2 | 463 | 583 | 82 | 0.97556873 | 0.820610 |
| 既存primary補正のみ | 459 | 579 | 65 | 0.97567583 | 0.815148 |
| 既存primary gapsのみ | 466 | 586 | 64 | 0.97582944 | 0.858482 |
| 既存primary補正 + primary gaps | 467 | 587 | 55 | 0.97561323 | 0.858540 |
| 既存low-k gapsのみ | 466 | 586 | 73 | 0.97551032 | 0.858324 |
| 既存primary補正 + both gaps | 467 | 587 | 57 | 0.97596990 | 0.858666 |
| 既存primary補正 + both gaps + 低k証拠補正 r2 | 467 | 587 | 71 | 0.97583977 | 0.858655 |
| 既存joint cover | 449 | 568 | 37 | 0.97797735 | 0.813908 |
| 既存joint cover + 低k証拠補正 r2 | 450 | 569 | 44 | 0.97800658 | 0.814306 |
| rnaSPAdes | 610 | 776 | 4 | 0.98369633 | 0.886644 |

既存primary補正+primary gapsの回収差は7件増/2件減。
gap解消単独は7件増/3件減で、primary補正単独は0件増/3件減だった。
gap解消に補正を加えると2件を再回収する一方、1件を失う。
primary gapからboth gapsへの変更は2件増/2件減で総数が同じでも集合は異なる。
新実装の効果を、この既存flagの効果に帰属させない。
正常終了した品質比較は同じ品質署名で実行し、増減を対象集合とcanonical DNA SHAで確認した。
各producer binary/source freeze/input/FA/evaluatorの実行前後SHAを閉じた。

r2 phaseの回収集合は標準と完全に同じだが、最終schema 4のscreenは新13/除去0件。
暫定schema 3の追加23件を診断すると、unsupported transitionが0でも候補全体を認証できなかった。
局所footprintのどれか一つが支持される条件では不十分である。
r4も回収集合は標準と完全に同じで、r2由来の13配列を除去したが、別の1配列を再導入した。
これは402bpのdiscovery候補で、primary k27 graph上には完全に接続する一意な経路がある。
genome上ではchr5/chr1へのsplit alignmentとなる。raw FR確認は128ページ上限で未解決であり、
支持不在や生物学的な融合とは断定しない。proper/both-mapped pairsは対照から各1 pair減った。

低k補正だけの増分は `AT1G70580.3` の1件で、失ったbi90は0件。
最終schema 4のscreenは新15/除去1件で採用しない（schema 3では新17/除去1）。
同転写産物を回収した候補にもnon-dominant transitionが2あるため、ND=0だけで
screenを落とす案は本当の増分も消す。既存both-gapと低k補正を組み合わせた条件は、
matched both-gapに対して1件増/1件減、schema 4 screen純増14であり、これも採用しない。
primary/低kの値を混ぜて改善を主張せず、source・実行receipt・各FAに紐づけている。

低k補正の唯一の回収候補は既存partial配列と1391bpの完全一致suffixを共有し、
変更した境界をまたぐ完全一致Q30 proper FR pairは1組だった。新screenには同じ方法で
11組を確認した例がある。pair数だけの下限は真の回収を落としながら疑わしい候補を通す。
これはactual k23低k graphと元100/102nt readsの局所診断で、編集距離を許すnative certificateや
physical molecule独立性の証明ではない。上限超過のケースは支持0に置き換えていない。

nearest merge/forkの全組合せと、隣接するinformative chosen edgeの共起を
同時に調べるr4 nomination gateのraw実RNA評価は完了した。
700 basesは実profileのfragment上限であり、別用途のpair-bridge上限1,000 basesと混同しない。
候補選択の既存joint-coverと、primary補正のみ/primary-gapのみの対照も別々に測った。
最終r5のphaseとcorrected-gap併用は通常balancedの1M実行でも32M保存上限に達し、
正常終了しなかった。raw phaseは正常終了した。失敗したassemblyに品質値はない。

graph補正OFFの追加対照では、count3のままなら発現回収12件増/121件減、
count2なら3件増/24件減だった。screen数が減っても回収が大きく失われており、改善としない。
標準は初期solid threshold3、その後の補正passではcount3、またはQ30以上/count2を残す。
この全Q30試料ではraw min2とprimaryのcount3/rescue2@Q30はadmissionが等価だが、
min2は低k initial counterとproposal thresholdも変える。完全にisolatedな補正介入ではなく、
最終countを揃えた診断である。trusted tip countは全条件で3のままなので、raw min2でも
count2の弱tipが自動的に保護されるわけではない。補正OFFを一般profileへ勧める根拠はない。

CLIの新optionはすべて既定OFFである。primary nominationは
`--v2-preserve-phase-origins`、低k read overlayは
`--v2-correct-low-k-evidence`、監査は
`--v2-weak-tip-support-audit <audit.tsv>` を使う。
弱tip適用はread storeを必要とする研究用
`--v2-protect-fragment-supported-weak-tips` に限定した。
standalone `mintx-v2` は同名のoptionから `v2-` prefixを除く。
回収数とscreenの両方が改善する証拠がない新optionをbalancedに追加していない。

## 検証と再現資料

最終r5のfmt、全workspace/all-target Rustテスト786件、locked release buildが成功。
評価器とSOTA証拠検証のcompileall、Python 3.11の全1,187テストがskipなしで成功した。
合成6ケース×8条件×r1/r2/r3/r4/r5の240実行を固定seed/同一FASTQで完了した。
14 truth中13 exactの回収は新phase/weak/combinedで維持し、誤読例の18→42増殖はr2で解消した。
既存primary-gapでのみ回収されるtruthを新phase/低k補正の効果として数えていない。
合成例は少数の機構検査で、外部SOTA/一般化のpanelに置き換えない。

baselineとr1/r2/r3の改善OFFは100k・1M双方でFASTA/GFA/confidence/5 tiersの全8 bytesが一致し、
全非時間report fieldが一致した。r4も100k OFFが一致した。最終r5は100k・1M双方で全8出力と非時間reportが一致した。
r4合成48実行の384成果物はr3と完全一致し、最終r5の384成果物もr4と完全一致した。
既存公開Config/InferOptions/RunStats/Transcript shapeは維持した。
資源時間は並行作業中の単発観測なので速度優越を主張しない。

再現entrypointとSHA/command付き原結果はGit管理外の
`work/sota-fixes-20261013/` にある。

- `run_assembly.py` / `check_and_freeze.py`: source/compiler/binary/input/outputの固定と実行receipt。
- `quality-schema4/run_quality.py`: 既存固定Docker image、network none、schema4全品質指標。
- `quality-schema4/quality-summary.json` / `candidate-diagnostic-summary.json`: 回収集合・screen増減・confidence join。
- `quality-schema4/derived-completed-stages.receipt.json`: 17条件のstage再合成の明示的な由来。
- `synthetic/report.md` / `results.json` / `r3/` / `r4/` / `r5/`: exact truth/forbidden組合せ、全runとOFF一致。
- `phase-chimera-diagnosis/diagnostic-findings.md`: 局所Class矛盾とweak間接効果の独立診断。

Git管理対象の[機械可読監査](evidence/sota_recovery_fixes_2026-10-13.json)に、
固定source/binary SHA、品質値・対象集合の増減、成功/失敗receipt、関連artifactのSHAを保存する。

全inputの202M塩基はQ30固定で、元のper-base qualityを評価できていない。
複数種・深度・strand・誤り・元品質を保った独立holdout、同条件の資源反復、実physical moleculeの
独立性と完全長のfragment認証は未達である。標準も新optionも、現時点でSOTAと呼ばない。

## GitHub公開版

公開版は全8 workspace packagesを0.3.0へ更新する。
品質評価の固定R5 binaryは0.2.1のまま保存し、評価後に書き換えていない。
公開版のRust/Python実装は固定R5と同一で、Cargo package versionと対応lock metadataだけを変更した。
0.3.0についてもfmt、全workspace/all-target Rust 786 tests、locked release build、
Python compileall・全bench 1,187 testsが成功した。
品質値を0.3.0 binaryの新規測定としては扱わない。実行記録と固定比較baseは機械可読監査の
`publication` fieldに保存する。
