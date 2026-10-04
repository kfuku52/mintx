# v6 read-gapの回収消失と残る長い経路

実験証拠の `work/`・machine-absolute pathはGit管理対象外のローカル／QNAP記録を指す。GitHubには元証拠を同梱していない。[保管先と現在の状態](sota_publication_status_2026-10-04.md)を参照。

v6 read-gapは正式な発現bi90を462→466、全参照bi90を582→586へ改善したが、
controlで回収した4参照を失った。**1件は候補が残ったまま出力support filterで消失し、
3件は元の回収配列が最終all-tier候補にも残っていない**。後者を現在の出力だけで
generation・flow・EM・末端extensionのいずれかに断定することはできない。

正式なLinux評価signatureは
`64ab9837c8b7db24a3027d5b9632da380b95198b3f29fe06dd77ad8105babe4a`。
発現参照の新規/消失は+7/−3、全参照は+8/−4、chimera候補は77→69、proper pair rateは
0.820618→0.858482で、全維持条件を満たさないためdevelopment gateはfalseである。
この開発入力の改善をSOTA達成や独立holdoutでの性能の証拠とは扱わない。

診断は凍結されたcontrol/candidate出力に対して行った。formal referenceと旧comparator
仮説は診断専用であり、参照ID・target配列・FASTA unionをproduction候補生成へ渡さない。
production sourceは変更していない。

## 4件のlossを分ける

正式なbi90はidentity>=95%、block>=100、queryとreferenceの両coverage>=90%を要求する。
下表のcandidate best hitはidentity>=95%、block>=100を満たし、query coverageも90%以上
だが、reference coverageが不足している。MAPQによる除外ではない。

| 診断参照 | Control参照coverage | Gap参照coverage | 最初に観測できる差 |
| --- | ---: | ---: | --- |
| AT1G31180.1 | 92.44% | 46.61% | 1334bpのcontrol回収配列がgap all-tierにexact/RC不在 |
| AT2G37180.1 | 92.13% | 79.92% | 1131bpのcontrol回収配列がgap all-tierにexact/RC不在 |
| AT3G26900.1 | 91.30% | 84.23% | 同じ965bp配列がall-tierにあるがsupport filterで非出力 |
| AT5G14200.2 | 93.11% | 73.68% | 1334bpのcontrol回収配列がgap all-tierにexact/RC不在 |

AT3G26900.1の回収配列はcontrol `MinTx_v2_tx37382` とgap `MinTx_v2_tx37902` で
canonical sequence SHAが同じである。いずれもdiscovery、2 unitigs、read support=2。
pair supportだけが2→1へ下がった。gap abundance=0.0000087279でall-tierに残っているため、
この配列はcompetitive EM pruneで削除されていない。

固定configの出力条件は`primary_min_confidence=0`、非Highに対して
`read_support>=8 OR pair_support>=2`である。gapのconfidence=0.82032599は通るが、
reads=2/pairs=1ではsupport条件を通らない。このpredicateと実際のassemblyへの不在を
照合した。`pair_support`は候補metadataの集計値で、ここで独立なphysical fragmentsの
本数や失われたfragment IDを証明したわけではない。

後続の[実ペア追跡](sota_v6_support_pair_diagnosis_2026-10-02.md)では、このcaseの2支持が
異なるinput pairに由来すると確認した。片方のraw R1にgraph-consensusとの1塩基差があり、
exact-gapで2-token classが単unitig classへ分割された。座標・RC・長いclassへの移動ではない。
同一initial-solidモデルによる保存pairのcounterfactualでは1塩基だけが変わってthreadを
回復したが、sequencing error/variantの区別と正式assembly回収は未確定である。

残り3件では、controlの回収配列のexact/RC一致と、それをexactに含む長いchildを
gap `tier.all.fa` で探索し、どちらも0だった。元のcontrol候補は31または34 unitigsで、
元の配列そのものは256-token上限に到達していない。長いqueryへの過延長でquery coverage
だけが低下した形でもない。gap側には高identityの短い断片が残る。

後続の保存metadata/source ordering照合で、この3 control候補のproducerは
**primary inference**と特定できた。confidenceの`unitigs`は保存pathの長さである。
accepted low-k rescue、adaptive-high採用、stitch生成はいずれもpathを空にするが、
3候補は31/34 unitigsを保持している。またunsupported transitions=1/2なので、
unsupported=0を必要とするlow-k admissionも通らない。active-region applyはfalse、
adaptive-highは0で、low-k exact duplicateはprimary候補を置き換えない。
raw terminal completionでprimary seedの配列は変わり得るため、最初のdrop stageは
未確定のままである。[producer根拠JSON](../work/sota-20261002/v6-remaining-loss-producer-diagnosis.json)
に3 confidence行、凍結sourceのpath clear/保存箇所、input SHAを残した。

ただし`all-tier`はinferのEM/prune、低k rescue、末端extension、stitchの後に保存される。
exact配列の不在から、最初のdrop stageを逆算できない。また、control配列に近い別候補が
非出力で残っている可能性までexact検索だけで除外していない。各候補のpre/post-flow、
pre/post-EM、extension前後のfingerprintとdrop理由が必要になる。

## 旧graph90・候補なし9件の変化

primary GFAはcontrol、gap、旧225仮説診断でbyte SHAが同じだった:
`9db119fe70c3cb635218920727f5e29afc725311351a687fda777d772663890c`。
旧diagnostic controlのall-tierとfinalもv6 off出力と同じSHAなので、旧control PAFを
再利用した。graph側は`correction_solid`を使い、primary threadingは同じraw FASTQを
読み直す。今回の差は同じprimary graph上でのraw read evidenceとinferの差として扱う。

固定ARM64 imageのminimap2 2.30-r1287で、gap all-tier/finalを旧225 comparator FASTAへ
offline alignmentした。既存診断と同じ`-x asm5 -c --secondary=yes -N 20 -t 2`である。
元のmatched aligned範囲とのoverlap>=90%、query coverage>=90%、identity>=95%、block>=100
を求め、正式なreference bi90と混同しない。

| 旧aligned診断で候補なし | 保存graph walk tokens | Gap finalの最良scope coverage | Comparator診断90 | 正式reference bi90 |
| --- | ---: | ---: | --- | --- |
| AT1G56660.2 | 13 | 75.34% | 未達 | 未達 |
| AT1G70850.3 | 34 | 76.76% | 未達 | 未達 |
| AT2G34420.1 | 632 | 68.68% | 未達 | 未達 |
| AT3G01500.1 | 293 | 86.97% | 未達 | 未達 |
| AT3G14415.1 | 65 | 92.63% | 新一致 | 未達 |
| AT3G14415.2 | 65 | 92.63% | 新一致 | 未達 |
| AT4G05320.3 | 492 | 43.62% | 未達 | 未達 |
| AT4G12800.2 | 208 | 99.69% | 新一致 | 新回収 |
| AT4G27830.2 | 24 | 93.07% | 新一致 | 未達 |

旧alignedの未回収9 scopesのうち、gap all-tier/finalの両方で4 scopesが新一致した。
旧fullの未回収8 scopesでは3 scopesが新一致した。正式reference bi90では0/9→1/9である。
scopeの長さや塩基列が参照と異なるので、3つの数を置き換えない。AT3G14415.1/.2は
同じcomparator sequenceを持つため、scope/参照ラベル数と独立な配列数も別である。

残るaligned5 scopesには新しいall-tier候補もあるが、scope reciprocal90に達していない。
新一致4件ではall-tierとfinalの回収可否が一致しており、final出力filterがこの4件を
消した形ではない。key coverageや保存graph walkの長さはreadがその経路をphaseした
証明にはならない。

## Capとread-gapの相互作用を試す根拠

AT2G34420.1とAT3G01500.1は保存graph walkがそれぞれ632/293 tokensであり、gapによって
新たに伸びたbest emitted候補のmetadataが**unitigs=256**になった。両候補は
unsupported ambiguous transitions=0、abundance>0である。前者はpairs=2、後者の
最良comparator hitはpairs=1019で、現在のsupport filterを通った候補が上限に接している。

gapなしの256→1024単独実験では回収が変わらなかったが、gapでevidence経路が増えた後には
伸長できる範囲が変わる。したがって、同じv6 frozen source/input/optionsで
**gap on / cap256とgap on / cap1024を比較する価値がある**。この2件はその診断材料であり、
実行時のtarget listとして使わない。

最終metadataの256だけではcapが最初の停止理由だったことを証明しない。cap拡大は
再訪拒否、witnessの64-token登録、variant枠、flow risk gateを解除しない。AT4G05320.3は
最良aligned候補が171 unitigsなので、その候補が256上限で止まったとは言えない。
元のloss3件にもcap相互作用が必ず効くという根拠はない。測定では正式なgained/lost、
4 lossの保持、候補段階の変化を並べ、純増だけで採用しない。

AT3G26900.1の出力filter lossは別に扱う。支持閾値の機械的緩和を提案せず、raw fragmentが
同じ塩基列の候補にどのstorage pathで寄与し、read-gapによるclassの変更でその寄与が
どこへ移ったかを調べる。genericなseed/alias-supportの扱いを修正する場合も、formal
reference配列やcontrol FASTA unionを候補生成の入力にしない。

## 保存artifactと再現

- `work/sota-20261002/v6-quality-loss-diagnosis.json`: lossのPAF、metadata、canonical一致、
  predicate、各comparator scopeのpaired結果とsource SHA。
- `.losses.tsv` / `.comparator.tsv`: flatな4 loss / 17 scope行。
- `work/sota-20261002/diagnostic/v6-comparator-20261002T121542Z-56dd5aa000/execution.json`:
  fixed image、minimap2 binary SHA、native platform、argv、入力/PAF SHA、終了状態。
- 再集計:
  `python3 work/sota-20261002/diagnose_v6_quality_losses.py --comparator-execution work/sota-20261002/diagnostic/v6-comparator-20261002T121542Z-56dd5aa000/execution.json`

新assembler実行、raw read scan、production編集はしていない。diagnostic alignmentは
2件ともexit0、再集計ではformal loss集合、signature、出力predicate、旧PAF集計との同一性、
GFAと旧control出力のSHAを検証した。並行中のdiagnostic時間を資源優越の根拠にしない。
