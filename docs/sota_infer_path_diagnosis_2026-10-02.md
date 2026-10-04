# Candidate生成・伸長・EMで経路を失う境界

実験証拠の `work/`・machine-absolute pathはGit管理対象外のローカル／QNAP記録を指す。GitHubには元証拠を同梱していない。[保管先と現在の状態](sota_publication_status_2026-10-04.md)を参照。

primary read gap修正後も経路が候補に現れない場合、まず **flow選択前とEM前後の
候補を保存し、最初に失われた段階を分ける**。既存の「candidate」FASTAは
inferのEM・competitive pruneとrescueを通った出力である。現在の33/8、36/9という
診断から、生成時の欠落、flowの棄却、EM後の削除を個別には確定できない。

今回の調査はread-onlyで、production infer/sourceを変更していない。
`work/sota-20261002/infer-path-diagnosis.json` にsource/artifact SHA、境界と計測設計、
`.rows.tsv` に旧225仮説の該当経路の形を保存した。比較仮説は診断専用で、生物学的な
真値ではない。配列・参照ID・指定target経路をproduction候補生成へ渡さない。

## 既存実験から確定できること

- full comparator scopeのk-mer coverage>=90%は159件だが、接続された完全一致run
  >=90%は33件。そのうちpost-infer候補のreciprocal90一致がないものは8件。
- aligned scopeでは完全一致run>=90%が36件、post-infer候補一致なしが9件。
  このreciprocal90は仮説scopeへの診断指標で、正式な参照bi90ではない。
- 256→1024 unitig上限の単独変更では、正式な発現bi90=462、全参照bi90=582、
  chimera候補=77のまま、新規・消失回収とも0だった。

| 1M report値 | 256 control | 1024 |
| --- | ---: | ---: |
| Safe候補 | 229,812 | 229,812 |
| Evidence候補（flow選択前） | 359,434 | 359,441 |
| Coverage-flow生成候補 | 37,905 | 37,912 |
| Flow後候補 | 139,891 | 139,891 |
| Path dedup後候補 | 284,550 | 284,550 |
| EMに適合したclass数 | 122,049 | 122,049 |
| Competitive prune件数 | 8,870 | 8,870 |

増えた7生成候補がそのまま7件棄却されたという個別対応は未測定だが、上限拡大が
flow後の件数にも正式な回収にも改善を与えなかったことは確認できる。
出力sequence数は66,674→66,676となった。件数同一でもpathの内容は変わり得るので、
各段階のfingerprintによる追跡が必要になる。

Aligned scopeで候補なしの9件の保存されたexact walkは
`13, 34, 632, 293, 65, 65, 492, 208, 24` tokensだった。
3件が256を超え、3件に同じoriented unitigの再訪があり、両方に該当するものは1件。
Full scopeの8件でも、それぞれ3件・3件・1件である。いずれも保存walkに0塩基消費の
segmentはなく、全件に1または2塩基だけ進むsegmentがあった。
これは既存runの形の集計で、raw read/evidence classの長さではない。
6件のwalkが64 tokensを超えても、6 readがwitness切り詰めを受けたという意味にはならない。

## Sourceで確認した制約と測定点

対象infer source SHAは
`4078b7326ef7e26aa370e45a08d2c1c1ceab5ff3d1f25cdd3a9ce6248b4e5e56`。
主要な処理は `crates/mintx-infer/src/lib.rs`、primaryの呼び出しは
`crates/mintx-v2/src/lib.rs`、balancedの設定は `src/assembler.rs` にある。

| 境界 | 確認した動作 | 次に保存する情報 |
| --- | --- | --- |
| `extend_path` / variants (1072–1340) | 右伸長の後に左伸長。両方向が同じtotal token capを使う。balancedは最大4 variants。DFSのpending/finished数で分岐枠を消費する | seed由来、左右の伸長量、最初の停止理由、選ばれなかった分岐、variant枠消費 |
| 再訪判定 | single/variant伸長、pair bridge、coverage-flowは追加しようとするoriented tokenが既存path内にあれば拒否 | productive revisitと0-progress revisit、根拠class/fragment支持、seed内の既存repeatとの区別 |
| `WitnessIndex` (1594–1697) | 観測pathの先頭64 tokensを登録。queryは末尾63 tokens。支持floorを満たした最大depthのchoicesだけを残す | actual classの>64/>128分布、token数とbase span、depthで除外された支持済みchoice |
| `supported_*_choices` (1342–1410) | whole-witnessが非空ならlocal fallbackを使わない。local contextは最大4。支持floor=2 | witness/local/coverageの選択理由と各choiceの支持・context・depth |
| Coverage-flow生成 (552–647) | indegree0から開始、再訪拒否。共有unitigのresidualを消費。componentごとに`min(max_paths,256)`回まで | sourceなしのcomponent、256 path-count上限への到達、residual消費、span不足 |
| Flow alternatives (674–812) | conservative single-path baselineを保持し、新しいalternativesだけをgateする。non-dominant<=6、unsupported<=4、coverage>=1、component budget=16,384 | pre/post-flow fingerprint、risk/coverage/span/budget別の棄却理由 |
| Joint path cover (814–899) | baselineが説明したclassを除外し、追加で説明する支持を1回だけ課金 | この実験では`joint_path_cover=false`なので、現在の9件の原因とは扱わない |
| Sequence merge (1887–1906) | 同じsequenceの支持とconfidence等を統合するが、representative storage pathは置き換えない | sequenceに対応する全alias path、保持pathとalias unionのclass適合数 |
| EM / prune (1909–2015) | classのcontiguous pathまたは逆相補が保持path内にあることを要求。50 iterations後、非Highのabundance<1e-10を落とす | pre-EM候補、適合class/支持量、初期・最終abundance、最初の0化、High保護、prune理由 |

`EvidenceClass::total_support` はread + 2×pair + 4×longという重みである。
phase支持2を独立なphysical fragment 2本の証明として扱わない。
graphのk-mer countとobserved-edge pruningは`correction_solid`を使う。一方、primary
threadingは`config.left/right`の生FASTQを読み直す（`crates/mintx-v2/src/lib.rs:911`）。
v6 read-gap実験も同じraw inputをthreadしている。計測scopeは**raw evidence → 同じgraph →
infer**とし、graph側の補正とprimary evidenceのread surfaceを別々に記録する。
raw position診断はprimary入力の支持を調べる材料だが、単独で配置やphasingを証明しない。

### v6のwitness容量と候補増加

固定された100kのv6 off/on reportでは、次の変化がある。正式な1M品質の結果や
静かな条件での資源優越とは別の、内部構造の比較である。

| 100k report値 | Gap off | Gap on |
| --- | ---: | ---: |
| Witness nodes | 41,725 | 159,735 |
| Witness index bytes | 6,832,320 | 26,923,680 |
| Evidence候補（flow選択前） | 57,232 | 74,135 |
| Flow後候補 | 30,815 | 33,829 |
| Path dedup後候補 | 41,781 | 45,551 |
| EMに適合したclass数 | 14,893 | 22,674 |
| Competitive prune件数 | 1,036 | 2,304 |

`witness_index_bytes`はnode Vecのcapacityと各transition Vecのcapacityを足した値で、
process RSSではない。short-phase HashMap、evidence class path、構築中の
`build_transitions` HashMap、queue等の一時領域は含まない。`finish()`で構築用HashMapを
解放した後の値なので、構築時のpeak allocationも表していない。

次のshadowではclass数・path token/base span、classの延長前後、witness prefix数とdepth、
short-phase entry/key token数・capacity、witness node/transition lenとcapacity、構築用
HashMapの最大entry/capacityをoff/onで並べる。展開branch数とvariant枠、flowで保持された
割合も同時に記録する。これによりread-gapが根拠を増やした効果と、storage tokenが細かく
なってindexや探索が増えた効果を分けられる。allocator由来の実byte数を測れないHashMapは
entry/capacityとして報告し、推定値を正確なRSSとして扱わない。

### 長い経路とrepeatの区別

right-firstの共有token capは、右で枠を使い切ると左を伸ばせない。unitig長がk+1なら
1 token追加につき1塩基しか進まないため、token capと有効sequence長は別である。
coverage-flowの256は**component内path生成回数**で、extensionの256 tokensとは別の上限。

同じ向きのunitig再訪を含むexact walkでは、capを増やしても伸長の再訪拒否が残る。
ただしseed自体に含まれるrepeatは削除しない。適切なseedが既にrepeat全体を含む場合を
一律に「生成不能」と判定しない。反対に、再訪禁止を外すだけの修復はcopy数やcycle
終了を決める証拠を与えない。測定後の一般的な修復には、readの実進行、anchor、独立
fragmentのspan支持と有限のgrowth budgetが必要になる。

0-progressのstorage aliasについては、今回の9件の保存walkで直接の頻度証拠はない。
全graph/read surfaceの測定で、`len(next)-k=0`のalias hopと、同じunitigを再び通って
実際に塩基を進めるrepeatを分ける。単にtokenの重複を同じ原因にまとめない。

### FlowとEMの区別

現在のflow selectorは全poolのresidualを引いてbaselineを削る方式ではない。
保護されたsingle-path baselineと新alternativesを分ける。raw coverage-flow生成では
residualを使うが、select段階ではrisk/coverage/spanとbudgetを使っている。
primary read-gap修正はclassとphase支持を変え、これらのgateを通る候補を増やし得る。
その効果はv6の固定入力で測る。

Sequence mergeで同じ塩基列の別storage pathが失われると、その別pathをthreadしたclassが
EMのexact-token containmentに適合しなくなる可能性がある。code上の脆弱な境界だが、
今回の8,870 pruneのうち何件がこの理由かは未測定である。全classが不適合でEM総量が0なら
初期uniform abundanceを保持するため、「適合なしなら必ず0」という一般化もしない。

## 次のshadow計測の契約

Rootのv6 source freeze後に、ignored shadowでのみinstrumentationを加える。
assemblerに渡すのはreadと固定されたgeneric optionsだけとし、仮説配列・IDは渡さない。
候補のcanonical path/sequence fingerprintを出力し、実行後のoffline診断で照合する。

保存段階はsafe/observed seeds、single baseline/expanded、pre/post-flow、path dedup、
sequence merge/min_len、pre-EM、post-EM/pre-prune、post-prune、rescue後、final emit。
停止理由はedgeなし、支持不足、witness depth、dominance、coverage fallback、productive/
0-progress revisit、token cap、variant枠を分ける。全候補の塩基列をRAMに追加保持せず、
集計とfingerprint/必要なpath情報を診断専用fileへ流す。

候補のrank・選択・abundance計算は変更せず、uninstrumented controlとの通常FA/GFA/TSV
hash一致を確認する。計測shadowの時間/RAMを資源優越の根拠には使わない。
今回新しいshadow実装・assembler実行はしていない。正式な回収でprimary gap修正の効果を
確認し、残る最初のdrop stageを得てから、witness・repeat・alias/EMの一般的修復を選ぶ。

その後のv6 frozen full-qualityでは、全参照bi90が582→586、4参照消失となりgateはfalse
だった。旧graph90・候補なしaligned9 scopesでは4 scopesが新たにcomparator診断90を満たし、
正式reference bi90の新回収は1件だった。lossの1件は同じ配列がall-tierにあるが
pair-support出力条件を満たさず、残る3件はexact control配列がall-tierにない。
詳細とcap+gap相互作用の根拠は
[v6 loss診断](sota_v6_quality_loss_diagnosis_2026-10-02.md)に保存した。

根拠fileは `hypothesis-graph-1m.summary.json/.rows.json`、
`baseline-1m-2/report.tsv`、`extension1024-1m-v4/report.tsv` と
`extension1024-1m-linux-quality/comparison.json`、
`thread-gap-{off,on}-100k-v6/report.tsv`。再集計scriptは
`work/sota-20261002/write_infer_path_diagnosis.py` に保存した。
