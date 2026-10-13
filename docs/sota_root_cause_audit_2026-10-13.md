# MinTx SOTA 未達の原因調査 2026年10月13日

後続の[実装・検証記録](sota_recovery_fixes_2026-10-13.md)では、方向依存に加えて
genome indexのpreset不一致とcache識別不足を修正した。本文の保存値・方向のみを
変更した値は調査時点の履歴であり、最新のgenome指標には後続のschema 4再評価を使う。

MinTx v2の主要な問題は、**弱い区間を含む長い配列の表現、graphとread evidenceの整合、分岐をまたぐ候補の保存が、最終的な転写産物回収へ十分につながっていないこと**である。局所の支持を増やしても既存の良い候補が消えるため、候補数・末端延長・探索上限を増やすだけでは改善しない。さらに今回、ゲノム評価が出力配列の正逆方向に依存する不公平を再現した。品質不足と評価器の問題は別々に解消する必要がある。

対象は`e5c3f15`の現行ソース、保存済みDRR016127の100万ペア実験、関連する失敗診断である。3サブエージェントが実装、評価、実験履歴を分担し、親が原集計と現行出力を再確認した。小型legacy実験は現行v2の品質根拠に含めない。コードの変更、外部Slurmジョブ、新しいデータ取得は行っていない。

## 実在する回収差

最新の同一評価署名の7行を読み直し、回収集合の件数とpairedな集合差を検証した。発現集合は同じTPM≥1の19,691転写産物、全参照は48,359転写産物である。bi90はidentity≥95%、alignment block≥100bp、参照と出力の双方でcoverage≥90%を要求する。

| 保存FASTAのprofile | 全参照bi90 | 発現bi90 | キメラscreen件数 | proper pair率 | 本体への採用 |
| --- | ---: | ---: | ---: | ---: | --- |
| production v2 balanced | 582 | 462 | 77 | 0.820618 | 現標準 |
| thread gapを含むuniform OFF | 586 | 466 | 69 | 0.858482 | 開発対照 |
| uniform ON | 587 | 467 | 68 | 0.858470 | 保留 |
| short phase beam ON | 586 | 466 | 68 | 0.858505 | 保留 |
| rnaSPAdes | 776 | 610 | 4 | 0.886644 | 比較対象 |
| Trinity | 755 | 593 | 32 | 0.873243 | 比較対象 |
| RNA-Bloom | 599 | 466 | 2 | 0.841061 | 比較対象 |
| TransLiG | 595 | 464 | 51 | 0.801500 | 比較対象 |

出典は[保存済み全1M品質TSV](../work/qnap-migration-20261003/quality-full1m-proofs/assembly_quality.tsv)、[beam品質TSV](../work/qnap-migration-20261003/beam-quality-proofs/QC-final/full1m/metrics/assembly_quality.tsv)。上記screen件数は従来の方向固定ゲノム評価による値であり、生物学的な誤結合数ではない。方向を修正した評価の結果は後述する。

標準の発現回収462はrnaSPAdes610の75.7%。実験profileの最大467でも143件の純差が残る。uniform ONとrnaSPAdesの集合を対応づけると、共通388、MinTxだけ79、rnaSPAdesだけ222である。**143件という純差と、222件という取りこぼし集合を混同しない。** 古い225件の診断は元productionを対照にした集団で、最新profileに対する222件の診断ではない。

uniformはOFFに対して1 gain / 0 lossだが、productionに対して7 gain / 2 loss。short phase beamはOFFと回収集合が同一で、productionに対して7 gain / 3 lossだった。最適化による実験profileの467を、現標準の結果として扱うことはできない。[採否](sota_progress_2026-10-02.md)、[再集計JSON](evidence/sota_root_cause_audit_2026-10-13.json)

## 欠損した少数のキー列が長い経路を切る

古い参照exact診断は225件の177をgraph absent、41をdisconnected、7をcandidate absent、0をfinal-only lossに分類した。この「96.9%がgraph不足」という割合を、真の配列の回収限界へ読み替えてはいけない。bi90は95% identityを許すが診断は参照への完全一致を要求する。対応区間へ参照を切るだけで12件、対応区間を揃えて比較配列へ替えると31件のraw判定が改善した。試料変異、誤読、比較assemblerの誤り、paralog誤配置は未分離である。[scope診断](sota_sample_path_diagnosis_2026-10-02.md)

今回、実際のrnaSPAdes配列仮説を現在のprimary graphへ照合した保存450行を独立再集計した。

| 同じ225仮説のscope | k-mer集合coverage≥90% | 連続exact graph path≥90% | 集合≥90%でも連続未達 | path≥90%でも保存candidate未達 |
| --- | ---: | ---: | ---: | ---: |
| 比較配列の全長 | 159 | 33 | 126 | 8 |
| 対応alignment区間 | 168 | 36 | 132 | 9 |

全225件ずつで、最長の存在k-mer連続run長と最長exact graph path長が一致し、保存されたdisconnected transition startは0だった。このcohortのexact経路を切る直接境界は、**存在するキー同士のlinkだけの欠落より、欠損したキー列**である。全長のexact連続coverage中央値は70.44%、欠損key run中央値4、欠損window位置中央値102。少数の弱い区間でも全長回収は崩れる。

ただし、この比較配列はtruthではなく、exact primary graphの診断はapproximate経路・別kの経路の不存在を証明しない。graphにkeyがないことだけから、rawにない、補正で消した、qualityで落とした、countで落とした、という最初の原因までは分からない。[graph原450行](../work/sota-20261002/hypothesis-graph-1m.rows.json)、[今回の集計](evidence/sota_root_cause_audit_2026-10-13.json)

補正自体も全体の主因とは確定していない。225仮説のk27位置では補正による支持増70,096、減561。count≥2の90%連続readyは29→30でloss0、count≥3は20→21でloss0だった。一方、消失位置が存在する17仮説もあり、minor variant破壊の可能性を無視できない。[補正診断](sota_correction_diagnosis_2026-10-02.md)

旧225件のSalmon TPM中央値は56.97だった。従って転写産物全体の低発現だけでは説明できない。共有exonの曖昧な定量を含むTPMと、欠損位置での独立fragment支持を分けて調べる必要がある。[元の段階診断](cycle1003_context_resolution_audit.md)

## Graphを作るreadと経路を支えるreadが異なる

現標準ではspectral correctionがONでgraphを作るが、primary evidenceはraw FASTQを再読込する。`--v2-correct-primary-evidence`、`--v2-resolve-thread-gaps`、`--v2-resolve-low-k-thread-gaps`は既定OFFで、balancedも自動的にONにしない。設定は`src/assembler.rs:235-253,4567,4621-4630`、API defaultsは`crates/mintx-v2/src/lib.rs:409-430`。

旧threaderはunique-hitをまとめ、direct successorで接続できるsegmentを使う。共有境界のstorage aliasやtiny unitigを挟むreadの連続証拠を落とす機構が、実readで確認されている。選んだ682本では内部gap7,321を全解決し、anchored basesが25,930→65,923になった。

しかし全200万readではspan増719,367、減31,833。減少した旧配置は全件non-exactで、座標ずれ2,647、graphとの塩基差29,175、N等11だった。旧票をそのまま戻すfallbackは正しい証拠の復元にならない。[全入力surface診断](sota_primary_read_surface_diagnosis_2026-10-02.md)

| 全1Mの開発profile | 発現bi90 | productionからgain / loss | キメラscreen |
| --- | ---: | ---: | ---: |
| raw従来 | 462 | — | 77 |
| raw＋gap | 466 | 7 / 3 | 69 |
| corrected従来 | 459 | 0 / 3 | 69 |
| corrected＋gap | 467 | 7 / 2 | 60 |

これらは別profileの正式評価で、uniform/beamの数値と足し合わせない。**readの配置がよくなることと、既存転写産物を保って新規回収が増えることは同じではない。** 補正後も残るmissing標本598 gapの459はendpointが別component。既存graphの歩き方だけではつながらない。[残余gap](sota_residual_thread_gap_diagnosis_2026-10-02.md)、[正式比較](sota_progress_2026-10-02.md)

## 候補生成と選別が良い経路を保存しない

最初の消失段階を追跡した実例は、推測より強い証拠である。

| 実例 | 確認した消失機構 |
| --- | --- |
| AT3G53990.2 | 旧3 seed classesとpair支持5が残るのに、分岐選択が変わり旧891bp coreがnomination時に消失 |
| AT1G31180.1 / AT5G14200.2 | 多くの旧seedは残るが、同じseedから旧coreを生成しなくなる |
| AT2G37180.1 | 候補は全固定gateを通るが、eligible順位17,505がcomponent枠16,384を超えて非採用 |
| AT3G26900.1 | 同一配列がall-tierに残るが、pair support2→1で出力条件reads≥8 OR pairs≥2を満たさなくなる |

出典：[nominationとbudgetの段階診断](sota_v6_loss_stage_diagnosis_2026-10-02.md)、[support filterの段階診断](sota_v6_quality_loss_diagnosis_2026-10-02.md)。これはevidence増加に対して候補集合が非単調である実証で、全225件の原因内訳を同定したものではない。

現実装はright-first、左右で共有するtoken上限、oriented-unitig再訪拒否、balanced最大4 variantsを使う。whole-path witnessがある場合はshort phaseへfallbackせず、witnessにはprefix64 tokensと最大context depthの選択がある。`crates/mintx-infer/src/lib.rs:1390-1432,1536-1670,1958-2051`。どの規則が個々の最初の分岐を変えたかは未観測で、特定の規則だけを原因と断定できない。

`component_flow`も共同path/abundance solverではない。候補を長さ×coverage×seed支持/riskの静的objectiveで順位付けするselectorである。`crates/mintx-infer/src/lib.rs:1017-1086`。共有exonを一候補で説明済みにするweighted set coverは100kのbi90を全参照23→21、発現21→19へ落とした。fragmentの共有を、競合isoformの消失と区別するモデルが必要である。[設計契約](v2-architecture.md)

単なる上限拡大も検証済みである。256→1024 tokensでは発現462、全参照582、screen77がすべて不変。component枠16k→32kはAT2だけ回復して発現466→467だがscreen69→76。uniform rankingは+1、short-phase beamは+0だった。[上限実験](sota_linux_native_comparison_2026-10-02.md)、[budget実験](sota_admission_budget_quality_2026-10-02.md)

## 末端修復の対象と認証条件が噛み合いにくい

一側active-regionの1M実験ではproper witness2,077 pairs、region2,066、最大support2、certified/applied0。2支持の11領域も10はprefix競合、残1は独立開始位置不足。R2方向不一致を修正した後も、二側修復や実9領域の修復で認証0が続いた。[末端実験](cycle1006_benchmarkable_terminal_refinement.md)、[後続実験](sota_progress_2026-10-02.md)

今回のコード照合で、以下の**条件付きの設計衝突**も確認した。

1. active certificateは同じprefixを支える少なくとも3 pair witnessesを要求する。`mintx-v2/src/lib.rs:1100`、`active_regions.rs:758,792-816`。
2. consensus延長中のcanonical k-merがgraphのどこかに1つでもあれば拒否する。`active_regions.rs:774-775,820-827`。このmembershipには非一意配置も含む。
3. 同じraw prefix-kを3 witnessesが持ち、補正がそのkeyを変更せず、effective count閾値≤3でnodeが残るなら、そのkeyはcount≥3なのでgraphへ入る。従ってnovelty gateを通らない。通常weak-tipはcount<3のnodeが対象である。

これは「延長塩基列がgraph全体で新規」であることと、「この端からの接続・contextが新規」であることを同一視する問題である。補正によるkey変更、高いcount閾値、品質filter等は例外。実RNAの0 patchの直因は観測された支持不足・競合・開始位置であり、noveltyの寄与を全件定量したわけではない。

positive unit testはprefixだけの人工graphを作り、その外のextensionを持つ3 readsを別storeへ入れている。`active_regions.rs:990-1048`。**同じFASTQからgraphとstoreを作ったとき、3支持とglobal noveltyが両立する条件は、そのfixtureでは検証していない。** 次のfixtureは同一入力のcount→correction→graph→active全段階を通すべきである。

## キメラの抑制には完成配列と全候補の競合が必要

従来screen77→gap69という純減だけでは、誤接続の抑制機構を説明できない。完全同一/RC共通47、旧30消失、新22追加だった。新22の4は旧poolの既存配列が支持閾値を跨いだ例である。v6 producerはprimary55、low-k14、最後のoverlap stitch0。[系譜診断](sota_v6_chimera_diagnosis_2026-10-02.md)

疑わしい2接続は単一primary unitig内に既にあり、branch transition監査では見えない。別2接続はprimary core外の末端追加にある。局所のpair支持や`unsupported=0`は、完成候補の全critical transitionの独立FR支持を保証しない。

final fragment監査も、現時点では候補内部contextの局所証明である。別candidateへの同点配置や別locusの競争を全poolで閉じていない。支持を増やすだけ、high tierだけ残す、containedを全部消す、という規則では真のisoformも失う。[fragment検証](final_fragment_validation.md)

## 今回再現した評価器の方向依存

`bench/evaluate_real_rnaseq_assemblies.py:161-162`は、全assemblerへ`minimap2 -x splice:hq -uf`を使う。一方、MinTxは候補配列を`min(seq, reverse_complement(seq))`へ正規化し、転写方向を保持しない。`crates/mintx-infer/src/lib.rs:227-234`。Minimap2の[公式説明](https://github.com/lh3/minimap2#map-long-mrnacdna-reads)では、方向未知のqueryは両方向を試し、`-u f`はforward transcript strandだけを考慮する設定である。

同じgenome上の完全な3-exon転写産物とその逆相補を、既存imageのMinimap2 2.30-r1287で再評価した。annotation、配列、閾値、その他引数は同一。

| query | 方向固定 `-u f` 接合precision / recall | 両方向 `-u b` 接合precision / recall |
| --- | ---: | ---: |
| 正向きの完全配列 | 1.0 / 1.0 | 1.0 / 1.0 |
| 同じ配列の逆相補 | 0.5 / 0.5 | 1.0 / 1.0 |

逆相補だけで真の2接合のうち1つの座標を誤るため、**方向を保持しないassembler間比較でこの評価設定が不公平になることは再現済み**である。[fixture・argv・SHA・PAF](../work/sota-root-cause-audit-20261013/evaluator-strand/toy-summary.json)

既存実RNAの最高matches cDNA alignment方向で層別しても、MinTxの接合precisionは正0.98115 / 逆0.55000、rnaSPAdesは0.98809 / 0.56142。RNA-Bloomは98.79%が逆方向で、旧全体precision0.556は方向効果を強く受けている。これは実RNAの新設定での優劣を確定した値ではなく、旧PAFの層別集計である。

全5手法について同じFASTA、保存genome index、annotation、Salmon quant、Minimap2 image、閾値で両方向評価を実行した。続けて同じ2threadsで旧`-u f`も再生成し、全5 PAFが保存PAFと完全SHA一致した。入力と評価sourceの前後SHAも一致した。従ってthread数・image・入力の違いを原因とする差ではない。

| 手法 | 接合precision 旧→今回 | 発現接合recall 旧→今回 | キメラscreen 旧→今回 |
| --- | ---: | ---: | ---: |
| production MinTx | 0.74170146→0.97540085 | 0.30577551→0.36381069 | 77→76 |
| rnaSPAdes | 0.76785358→0.98372581 | 0.33059694→0.42308480 | 4→4 |
| RNA-Bloom | 0.55624253→0.98489797 | 0.17046422→0.30188639 | 2→2 |
| Trinity | 0.75069729→0.97841412 | 0.29546556→0.38530321 | 32→34 |
| TransLiG | 0.73448882→0.98406976 | 0.18888638→0.25271754 | 51→52 |

**修正した評価ではMinTxの接合precisionは5手法中最下位で、発現接合recallはrnaSPAdesとTrinityに劣る。** RNA-Bloomの旧precisionが著しく低かったのも方向効果を強く受けた結果だった。READMEの旧splice順位は再評価値で更新する必要がある。これはassemblerの改善ではなく、評価の訂正である。

bi90は別の`asm5` cDNA alignment、proper pairは別のread remappingである。**方向評価の問題は462対610の回収差やproper-pair差を取り消さない。** 原品質TSVと今回の全5 FAのSHAもすべて一致した。[全5手法の実行・結果](../work/sota-root-cause-audit-20261013/evaluator-strand/full-five-tool-genome-ub.json)、[旧PAFの完全再現](../work/sota-root-cause-audit-20261013/evaluator-strand/full-five-tool-genome-uf-reproduction.json)、[比較TSV](../work/sota-root-cause-audit-20261013/evaluator-strand/genome-splice-comparison.tsv)

## SOTA証拠checkerにも設定の結合不足がある

`bench/validate_sota_evidence.py:335-360`はresource runのbinary、input、environment、threadsと`--engine v2`を検査するが、宣言された`configuration_sha256`と実commandの一致を検証しない。既存passing fixtureのcandidate反復commandへ、実在する品質変更option`--v2-min-count 2 / 102 / 202`をそれぞれ追加しても、`status=pass`、`sota_established=true`になった。CLIは`src/assembler.rs:83-85`、v2 configへの渡し方は同`:4512`。

従って品質を測った設定Aと、資源を測った異なる設定Bを取り違えた証拠を拒否できない。**現在の実測が設定不一致だったという証拠ではない。** 今回の再現は検証器の拒否能力の不足を示す。formal claimを作る前に、品質と資源の双方を正規化したruntime configと実出力hashへ結合し、output path等の非意味的差だけを除外して比較する必要がある。[再現JSON](../work/sota-root-cause-audit-20261013/evaluator-strand/resource-config-gap.json)、[再現script](../work/sota-root-cause-audit-20261013/evaluator-strand/verify-resource-config-gap.py)

## 停滞の研究設計上の原因

原因の違う境界へ小さな救済を積み重ねると、個別のread配置やk-mer回収は改善しても、主要なbi90差は縮まらない。保存成果物で確かめられたのはこの停滞である。cycle番号の多さだけから研究の有効性を判断しない。

legacyの小型パネル優位は別engine・別データ・別評価であり、現v2の実RNAへ導入するには再検証が必要。古いdecision-fidelity結果にも製品profileとbenchmark aliasの不一致があり、後続の[製品再baseline](decision_fidelity_product_rebaseline.md)で訂正されている。旧MCC/AUPRC値を現行v2の因果証拠には使わない。

現在は単一開発試料DRR016127を多くの仮説生成と選別に利用している。6独立候補試料は全入力QCまで完了したが、exact strand、過去の開発利用除外、panel freeze、assembly/品質比較は未完了である。入力QC成功は品質改善の証拠にならない。[公開状態](sota_publication_status_2026-10-04.md)

さらに今回は開発用FASTQの全200万read・202,000,000塩基を走査し、**品質文字が全塩基で`?`、Phred33 Q30に固定されている**ことを確認した。元記録もSRA-liteと記載している。[NCBIの形式仕様](https://www.ncbi.nlm.nih.gov/sra/docs/sra-data-formats/)ではLiteは塩基品質をread単位の定数へ簡略化する。この入力でquality≥30を要求しても、誤読と真のvariantの塩基ごとの識別力を検証できない。全tool同じ入力なので回収差自体を否定する理由ではないが、quality-aware rescueの能力や一般化を判断するpanelとしては不足がある。元のinstrument qualityの利用による改善量は未測定。[全入力監査](../work/sota-root-cause-audit-20261013/input-quality-audit.json)

内部SOTA契約は、宣言したpanelで品質を保ち、各外部toolに対しwall≤75%、RSS≤60%と品質優越の信頼区間を要求する。通常の非劣性gate通過だけではこの主張は成立しない。旧acceptanceのrecall絶対margin0.01は発現分母19,691で約197件に相当し、148件のbi90差より大きい。[証拠プロトコル](sota_evidence_protocol.md)、[旧gateの診断](sota_update_proposal_2026-10-02.md)

速度・RAMにも実際の改善はある。出力同一のv10交互3組では1M RSS中央値1.998→1.789GB、wall102.02→101.65秒。これはRAM10.5%減であり、速度向上や外部toolへの優位を示さない。7月の外部timeと10月のMinTx timeを割って最新速度比を作らない。[反復資源測定](sota_neutral_resources_2026-10-03.md)

## 外部手法から得られる設計上の示唆

rnaSPAdesはRNA特有のgraph simplificationと、複数isoformへ分岐できるpaired-read path extension、coverageを使う分岐解決を組み合わせる。[rnaSPAdes原論文](https://academic.oup.com/gigascience/article/8/9/giz100/5559527) RNA-Bloomはreadsと再構築fragmentから離れたk-merの組を保存し、長い延長のcontextへ使う。[RNA-Bloom原論文](https://pmc.ncbi.nlm.nih.gov/articles/PMC7462077/) TransLiGはpair-supported pathを保存し、coverageとpair情報をweighted line graphの反復へ組み込む。[TransLiG原論文](https://link.springer.com/article/10.1186/s13059-019-1690-7)

これらとMinTxの個別実証を合わせた設計上の推論は、単一edgeの票数や短い局所fragmentの説明だけでなく、**複数分岐をまたぐcontextと競合isoformを、候補生成から完成配列の検証まで保つ必要がある**ということである。特定アルゴリズムを移植すれば差が埋まるという実験結果ではない。

## 次に行う実験の優先順位

| 優先 | 実験 | 何を区別するか | 採否の観測 |
| --- | --- | --- | --- |
| P0 | 本体のゲノム評価を両方向へ統一し、正逆fixtureと表の訂正を恒久化 | アルゴリズム品質と評価方向の影響 | 今回の5手法再評価・RC不変性を回帰checkへ |
| P0 | 品質・資源proofを実runtime configと出力へ結合 | 設定不一致の誤ったclaim | min-countが異なるfixtureを必ず拒否 |
| P0 | 欠損位置のraw→corrected→quality/count→pre/post-prune→placementを保存 | 不観測、変異、補正、閾値、graph pruning | 各key/contextの最初の消失理由。診断配列はproductionへ渡さない |
| P0 | 元塩基品質を保つ同一配列または独立試料で検証 | Q30定数入力と塩基品質を使う認証の違い | read ID・配列の同一性とquality由来を記録し、qualityの効果だけ分離 |
| P0 | retained seedのfirst forkを全競合componentで追跡 | witness深さ、short phase、variant枠、左右cap、revisit、flow | 最初の分岐変更とstop理由。観測ON/OFFの全8出力一致 |
| P1 | 同一FASTQを使うactiveのpipeline fixtureとcontext novelty診断 | global新規keyと新規接続の相違 | 3独立支持を持つ修復対象が成立する条件 |
| P1 | 完成候補を全candidate poolの同点競合へ照合 | 局所支持、別isoform、別locus、whole-path phase | 回収集合を保ち、実critical transitionの誤結合を減らす |
| P2 | frozen candidateを未使用の複数試料と深度で検証 | 開発試料への適合と一般化 | paired回収gain/loss、品質CI、同環境資源反復 |

最大の投資先は「もっと延ばす」ではなく、**現在のread evidenceで識別可能な長いcontextを保存し、失った段階へ修復を戻すこと**である。global k/count緩和、同じterminal frontierの拡大、variant/flow枠の一律増加、全contained削除は、既存の失敗境界を変える新証拠が得られるまで優先しない。

## 今回の検証と再現範囲

- 原品質TSV7行のstatus・署名・分母、回収集合の件数、全6比較のgain/lossを再集計し、保存proofと一致。
- 原graph JSON450行のcoverage・連続path・欠損runを再集計。v10反復値の中央値も原valuesから再計算。
- 開発入力全200万readの品質・record長を検査し、全202M塩基がQ30。圧縮FASTQのSHA前後一致。
- `cargo fmt --all -- --check`通過。
- `cargo test --locked --workspace --all-targets`通過、704件、fail/ignore0。
- Python3.14.7で`python -m compileall -q bench`と全`unittest discover`通過、1,157件。評価関連の26 focused testsもPython3.9.6で通過。
- `cargo build --locked --release`成功。移動済みtoolchainの`rust-objcopy`にLLVM動的library探索のwarningが出たが、CLI起動と実assemblyは成功。
- 現releaseの標準v2 balancedを同じ100k入力・8threads・設定で再実行し、FASTA、confidence、GFA、5 tierの全8 SHAと非時間reportが保存production対照と一致。資源比較として計時していない。
- 方向評価toyを既存Docker image、network none、read-only、2CPU・1GiBで実行。新download0。
- 保存5手法FAのgenome-only評価を`-u b`で再実行し、`-u f`の再生成が旧5 PAFと完全一致。全10実行rc0、source/input SHA前後一致。2CPU・3GiB、逐次実行で、assembler自体の再benchmarkは行っていない。
- SOTA checkerのpassing fixtureに異なる実runtime閾値を渡す拒否失敗を再現。正式成功claimは作っていない。

主要再集計は`python3.14 work/sota-root-cause-audit-20261013/recompute_audit.py`、生成物は[監査JSON](evidence/sota_root_cause_audit_2026-10-13.json)。新runのargvと結果は[current smoke](../work/sota-root-cause-audit-20261013/current-smoke-command.json)、[Rust log](../work/sota-root-cause-audit-20261013/rust-tests.log)。`work/`はGit管理対象外で、原成果物の公開・別hostへの転送を今回行ったという意味ではない。

全225件のfirst-drop因果、最新222件の対応位置、真のphysical moleculeの独立性、variantと誤読の区別、複数試料での品質・資源優越は未解決である。現行で確認したコード機構と個別実証を、この範囲外へ一般化しない。

後続の評価器・証拠検証器修正と回収機構の実装・採否は、
[実装と検証の記録](sota_recovery_fixes_2026-10-13.md)に記載する。この調査時点の数値と後続実験を区別する。
