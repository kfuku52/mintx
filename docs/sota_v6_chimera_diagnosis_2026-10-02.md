# v6 の69 chimera screen候補と baseline77件の診断

実験証拠の `work/`・machine-absolute pathはGit管理対象外のローカル／QNAP記録を指す。GitHubには元証拠を同梱していない。[保管先と現在の状態](sota_publication_status_2026-10-04.md)を参照。

保存済みの DRR016127 1M 品質評価では、baseline の77件が v6 thread-gap on の69件へ変化した。
完全同一配列（reverse complement を同一視）の共通集合は47件で、旧集合から30配列が消え、
新集合へ22配列が入った。69という値は genome split-alignment **screen の候補数**であり、
生物学的 fusion truth や verified false join の件数ではない。reference、cDNA target、候補ラベルは
この posthoc 診断だけに使用し、production の候補生成・pruning には使用していない。

対象は `baseline-1m-2` と `thread-gap-on-1m-v6` の固定出力である。後続の
cap1024 + thread-gap run は68件だが、本診断と混ぜない。全候補の raw-fragment audit、
追加 assembler 実行、追加 genome alignment は行っていない。

## 配列集合と分母

| 保存出力 | baseline | v6 thread-gap on |
| --- | ---: | ---: |
| emitted assembly records | 66,674 | 88,685 |
| final candidate pool records | 80,446 | 124,081 |
| emitted screen candidates | 77 | 69 |
| high / discovery screen candidates | 6 / 71 | 6 / 63 |
| primary path metadataあり / pathless | 62 / 15 | 55 / 14 |

confidence TSV は emitted subset ではなく全 candidate pool を覆う。全146 screen rows の
query length と保存 FASTA、confidence length、screen の2本の alignment coordinates /
strand / identity / MAPQ を元の genome PAF と一致確認した。

旧集合の30配列は新 pool にも完全同一 / RC 配列がなく、emission gateだけで消えたものではない。
新22配列のうち18配列は旧 pool に完全同一配列がない。一方、4配列は旧 pool に既に存在し、
以前は未出力だった。完全同一配列の threshold crossing は次の通りである。

| new candidate | old pool candidate | reads old→new | pairs old→new | unsupported old→new |
| --- | --- | ---: | ---: | ---: |
| tx35857 | tx41903 | 2→13 | 0→16 | 2→0 |
| tx36351 | tx41386 | 3→2 | 0→14 | 2→1 |
| tx37097 | tx41872 | 2→1 | 0→7 | 2→1 |
| tx47553 | tx48032 | 1→0 | 1→2 | 1→1 |

全4件は discovery tier、同一長・同一配列である。既存の reads≥8 または pairs≥2 という
emission条件を新 evidence support が満たした。これは新しい fusion sequence の生成と区別する。
枝の支持件数が増えたことと、その特定接続に独立 raw FR fragment が存在することは同じではない。

異なる配列間の locus family は、screenの2つの genome limbs が同じ target / strand
（全体のRCも許容）を持ち、両 limb の target intervals が双方70%以上重なる場合に記録した。
完全同一47関係のほか36関係がある。旧30件のうち10件、新22件のうち10件がいずれかの
変更配列関係を持つ。双方が unmatched の関係だけなら15 edges、旧8 / 新3 nodes である。
多対多の posthoc関係であり、同一 gene、真の系譜、同一 biological fusion を証明しない。
旧30と新22の完全な包含関係は0件だった。

## 作成段階の source trace と未保存情報

| source-traced producer | baseline screen | v6 screen |
| --- | ---: | ---: |
| primary graph inference | 62 | 55 |
| low-k boundary rescue | 5 | 4 |
| low-k deferred rescue | 10 | 10 |
| 最後に append された reciprocal overlap stitch | 0 | 0 |

これは genome loci から推測した producer label ではない。凍結 source と以下の不変条件で
候補 vector の作成系列を分類した。

- `mintx-infer` は空 path を materialization前に除外する。
- low-k merge は既存 primary graph と異なる unitig IDs を誤用しないため path を消す。
- boundary / deferred partition は pairs≥20で分かれ、terminal extension は support fieldsを変えない。
- stitch は canonical dedup の後に accepted candidates を最後へ appendする。
- active apply / adaptive-high / final-fragment audit はこの2 runでoffで、stitch後に順序を変えない。
- FASTA / confidence の候補番号は final vector の1-based ordinalである。

したがって stitch tail は baseline tx80121..80446、新 tx123737..124081 だが、screenには含まれない。
pathless14件は low-k 系列で、その配列はすべて baseline screen に完全同一で存在する。
旧 tx74445 の同一配列は、新 tx54643 では primary path 33-unitigとして生成されていた。
この metadata origin の移動を、新しい sequenceの発生と混同しない。

ただし per-candidate の末端追加量、single-read / paired-terminal のどちらが追加したか、
元の oriented path IDs は confidence TSV に保存されていない。primary / boundary rescue由来は
terminal mutationの可能性が残る。deferred rescue は全 terminal extension後にmergeされるため、
その候補は terminal extensionされない。graph substring / genome locusからの補助推定は、
この source-traced系列と別の欄へ保存した。

## joined span と graph surface

2つの query limbs を開始座標で並べ、先の `qend` と後の `qstart` の間を診断用 joined uncertainty
interval とした。v6 は overlap67 / gap2で、幅の中央値29 bp、最大66 bpである。
この区間は reference alignment による不確実範囲であり、真の breakpoint と断定しない。
その±27 bp context、exact27-mer、exact28-mer の primary GFA内表現を調べた。

| joined contextのgraph観測 | baseline | v6 |
| --- | ---: | ---: |
| context全体を1つの primary unitig が連続内包 | 2 | 2 |
| joined intervalに primary-absent27-merあり | 9 | 7 |
| 27/28-merは存在、単一unitigでの連続内包は未証明 | 66 | 60 |

この auditの入力は **primary GFAの unitig sequences**である。汎用 profiler の
`read_surface=raw_uncorrected` という列名にかかわらず、ここで得た occurrence は graph stringの
表現数であり、raw-read / 独立 physical fragment supportではない。GFAは両runで同一の
SHA-256 `9db119fe70c3cb635218920727f5e29afc725311351a687fda777d772663890c` である。

単一unitigの2件は新 tx4359 / tx4361（旧 tx4544 / tx4545）である。
それぞれ u76907 reverse の exact core が candidate q10..297（287 bp）、
u63631 reverse が q39..322（283 bp）に一意に存在する。
joined uncertainty q131..163 / q102..126 は両 core内にある。
疑わしい接続は thread-gap on以前から同じ primary unitig sequence内に存在する。
従って branch transition検査だけではこの2件を観測できない。repeat / paralog collapseなどを
調べるため raw fragments と alternative lociの競争を確認すべきだが、生物学的原因は未証明である。

primary-absent27-merの7件は low-k5 / primary2である。low-kについて primary graphに文字列が
ないことは別 k graphの由来と整合し、それだけで unsupported biological join とは言えない。
primary2件は high tier、1-unitig pathで、baselineから完全同一に残る。

- tx22895（旧 tx21954）: 一意 core u187912 q37..315。joined uncertainty q288..328が
  original core suffix境界を跨ぐ。core外配列は source上 terminal extensionで追加された領域である。
- tx23290（旧 tx22344）: 凍結 run の terminal追加上限300 bpで不可能な短い core候補を除くと、
  core u53968 reverse q148..403が一意。joined uncertainty q121..122は prefix extension内にある。

300 bpは1 ordinary roundで両側各100 bpと、retained paired extensionの合計100 bpによる
保守的上限であり、referenceやtruthに合わせた閾値ではない。どちらの末端段階が実際の追加を
作ったかは未保存である。既存 terminal consensusは raw序列の部分一致・塩基ごとの支持と
mate k-mer近接を使うが、完成候補の全 critical28-merについて独立 FR/Q 支持を保証しない。
この設計上の隔たりは sourceで確認できる。2配列が biologically false joinであるという意味ではない。

v6 の unsupported0 は35件。そのうち14件は low-k、2件は上記 single-unitig連続内包、
残る19件は primary pathあり・unsupported0でも raw physical fragmentによる接続証明がない。
新22件はすべて primary由来で path長3..256 unitigsである。枝ごとの支持、同じsequence familyの
複数variant、whole-path phasingを調べる対象であり、unsupported0一律passや high一律filterを
行う根拠ではない。過去の汎用filter診断では真の bi90 recovery損失が既に確認されている。

## raw final-fragment評価へ渡すデータ

全69件の [posthoc site入力](../work/sota-20261002/diagnostic/chimera-v6-69/raw_fragment_site_inputs.tsv) に
候補ID、0-based final-vector index、canonical sequence SHA、長さ、joined uncertainty、
primary k=27、flank=54、path長だけのmetadata、producerを保存した。
reference由来siteは診断専用であり、production nomination / pruningへ渡さない。

次の診断では候補全配列と pool ordinalを保持し、raw PairStoreの physical PairId /両mate / Q、
raw orientation（explicit left RC、R2のFR正規化）、同じfragment start/end、start bins、
critical28-merを支える観測塩基を記録する。3独立FR / 2開始bins / 各critical transition 2支持 /
Q30 / full-read edit≤2 の操作的局所契約と、trimmingやsoft clipを含まないというモデル境界を
明示する。short/low-Q/missing-context、placement/trace/global budgets不足は unresolvedである。

[v5 fragment audit](final_fragment_validation.md) は各候補内contextの seed-derived co-optimal
endpoints / indel tracesを列挙する。他のcandidateへの同点配置は検査しない。
全124,081 candidate poolを残した query-driven competitor closureが別途必要であり、
候補subsamplingや途中までのoccurrence列を completeと扱わない。候補間で局所critical説明が
同じ場合と、異なる説明 / background locusへ同点配置できる場合を区別し、未探索competitionを
positive独立fragment票へ入れない。局所node証明と全candidate証明は別のまま保持する。

## 保存成果と再現

[機械可読summary](../work/sota-20261002/diagnostic/chimera-v6-69/diagnosis_summary.json)、
[146候補のTSV](../work/sota-20261002/diagnostic/chimera-v6-69/candidate_diagnosis.tsv)、
[候補/PAF/graph詳細](../work/sota-20261002/diagnostic/chimera-v6-69/annotated_candidates.json)、
[locus family関係](../work/sota-20261002/diagnostic/chimera-v6-69/genome_locus_family_relationships.json)、
[input hashes](../work/sota-20261002/diagnostic/chimera-v6-69/provenance.json)、
[source/graph helper hashes](../work/sota-20261002/diagnostic/chimera-v6-69/stage_graph_provenance.json) を保存した。

`analyse.py` は元のFASTA/TSV/PAFを照合する。`enrich_graph.py prepare`が exact seed patternsを作り、
`rg -F -f graph_seed_patterns.txt`で固定GFAから該当S recordsを取得し、`enrich_graph.py`が
stage / joined-context annotationsを作る。one-unitig候補は全有効27-merを使い、可能なcontained coreを
漏れなく取得する。その他の exact unitig segmentsは局所seed retrievalの結果であり、
全 pathの復元証明ではない。artifact consistency assertionsは146件でpassした。
production source/API変更なし、SOTA未達、resource claimなしである。
