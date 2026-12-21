# 実試料の配列仮説と参照exact診断の差

実験証拠の `work/`・machine-absolute pathはGit管理対象外のローカル／QNAP記録を指す。GitHubには元証拠を同梱していない。[保管先と現在の状態](sota_publication_status_2026-10-04.md)を参照。

2026年10月2日。対象はArabidopsis DRR016127の100万ペアと、既存bi90比較でrnaSPAdesのみが回収した225転写産物。これは開発パネルの原因診断であり、SOTA達成や独立試料での改善を示す結果ではない。

**参照への完全一致を要求したraw監査は、実配列仮説の支持を一部見落としていた。** k27で、対応するアラインメント区間同士を比較すると31件が参照側のraw不合格から比較配列側の合格へ変わった。31件はいずれもidentityが1未満だった。一方、参照自身をその対応区間へ切り詰めるだけでも12件がraw合格へ変わる。配列差と評価範囲の差を分けて扱う必要がある。

## 比較方法と範囲

[比較配列の準備](../bench/prepare_sample_path_audit.py)は、既存PAFのblock長100以上、identity 0.95以上、query/target被覆それぞれ0.90以上を満たすhitを選ぶ。`min(qcov, tcov) * identity`、identity、query ID、座標、strandを使って決定的に選ぶ。選んだrnaSPAdes配列はtruthではなく、raw支持を調べる仮説である。

[scope準備](../bench/prepare_sample_path_scopes.py)で、同じ225転写産物について以下の4種類、計900配列を一つの入力にした。

| scope | 対象 |
|---|---|
| `reference_full` | 元の全参照転写産物 |
| `reference_aligned` | 選択PAFのtarget start/endに対応する参照区間 |
| `comparator_full` | 選んだrnaSPAdes出力配列全体 |
| `comparator_aligned` | 同PAFのquery start/endに対応する比較配列区間 |

reverse strandでもnative query座標で切り出す。canonical k-merとk+1-merのcountはreverse complementに不変である。対応区間にはindelもあり、両配列の長さが等しいとは限らない。「対応区間」も誤アラインメントや不正な比較配列を排除したtruthではない。

比較配列の全長/参照全長の中央値は0.93394だった。137件は選択alignment identityが1、88件は1未満、29件は0.99未満。全長同士だけの分類改善には、参照末端を評価対象から外した効果が混ざる。

保存済みnativeバイナリ `work/sota-20261002/bin/targeted-audit-baseline` で、同じraw FASTQをk27/23、solid count3/2の4条件で順次走査した。各条件の一つのscan内で全scopeのcountを集約した。補正、品質、fragment phasing、graph再構築は使用していない。

入力は `work/real-rnaseq-drr016127-1m-20260720/data/DRR016127.seed20260720.n1m_{1,2}.fq.gz`。native summaryで100万recordずつ、計2億200万basesを確認した。全参照scopeの225行は、4条件それぞれの既存raw監査と**transcript ID以外の全列が完全一致**した。

native binary SHA256は `2cad1ee9cb590ff171f25a707f4d1afa7ffca17cfb04fdc88aa27beafe34463c`、scoped FASTA SHA256は `84fc0c00146fa14101b40bc134c8ed4f003300c3dce6f7dc64ce13ccfbed5b20`。実行コマンドは `work/sota-20261002/diagnostic/scoped-audit-commands.json` に保存した。記録したscan時間は診断の実行記録であり、assemblerの速度改善値ではない。

## 全225件の分類

`raw_read_absent` はcount1でk/k+1の最長連続runが対象配列長の90%未満、`subthreshold` はrawでは90%以上だがsolid thresholdでは未達、`graph_key_ready` はsolid countでも90%以上という意味である。存在しない転写産物、識別可能なphase、実際に接続されたgraphを意味しない。

| k/count | scope | raw未達 | subthreshold | solid key ready | N含有 |
|---|---|---:|---:|---:|---:|
| 27/3 | reference full | 120 | 100 | 5 | 0 |
| 27/3 | reference aligned | 108 | 98 | 19 | 0 |
| 27/3 | comparator full | 77 | 127 | 20 | 1 |
| 27/3 | comparator aligned | 76 | 127 | 21 | 1 |
| 23/3 | reference full | 106 | 114 | 5 | 0 |
| 23/3 | reference aligned | 95 | 108 | 22 | 0 |
| 23/3 | comparator full | 62 | 140 | 22 | 1 |
| 23/3 | comparator aligned | 61 | 139 | 24 | 1 |
| 27/2 | reference full | 120 | 97 | 8 | 0 |
| 27/2 | reference aligned | 108 | 88 | 29 | 0 |
| 27/2 | comparator full | 77 | 118 | 29 | 1 |
| 27/2 | comparator aligned | 76 | 117 | 31 | 1 |
| 23/2 | reference full | 106 | 111 | 8 | 0 |
| 23/2 | reference aligned | 95 | 99 | 31 | 0 |
| 23/2 | comparator full | 62 | 131 | 31 | 1 |
| 23/2 | comparator aligned | 61 | 129 | 34 | 1 |

主グラフ表現不足と分類されていた218件に限ると、comparator fullのsolid key readyはk27/count3で14件、k23/count3で16件、count2で22/24件になる。従来の「218件は全てraw不足またはsubthreshold」という整理を、そのまま実配列の上限として使えない。

ただし、whole-comparatorのsolid改善の大部分は対応区間への切り詰めで説明できる。これはfull-reference exact診断とbi90回収の定義差であり、14件または24件がgraph修復で必ず回収できるという証明ではない。

## paired比較による原因の分離

以下の件数は同じ転写産物の判定を対応づけたもの。count2/3でraw判定は同じである。

| scope変更 | k27 raw不合格→合格 | k23 raw不合格→合格 | 解釈 |
|---|---:|---:|---|
| reference full→reference aligned | 12 | 11 | 参照自身の範囲・denominator変更 |
| reference full→comparator full | 43 | 44 | 範囲と配列仮説の効果が混在 |
| reference aligned→comparator aligned | 31 | 33 | 対応範囲を揃えても残る配列仮説差 |

aligned同士のraw合格→不合格は0件だった。whole reference→whole comparatorでは1件ある。Nを含む比較配列1件はnativeの別分類なので、単にraw未達の分類件数の差だけをgain/lossとみなさない。

k27のaligned同士の31件は、identity 0.99以上1未満が15件、0.99未満が16件。k23の33件はそれぞれ16件と17件で、identity1の例は0件。この対応関係は参照差がexact診断に影響することを支持するが、sampleの真の変異、sequencing error、rnaSPAdesの誤り、paralogの誤配置を区別するものではない。

solid判定についてaligned同士の不合格→合格は、k27/count3が2件、k23/count3が2件、k27/count2が2件、k23/count2が3件だった。k27/count3のwhole reference→whole comparatorのsolid gain15件だけを、配列差の救済余地と解釈するのは不適切である。

comparator fullのlongest raw run fraction中央値は両kとも1.0だったが、longest solid run fraction中央値は次のとおりだった。

| k/count | 最長solid runの中央値 |
|---|---:|
| 27/3 | 0.56474 |
| 23/3 | 0.58528 |
| 27/2 | 0.66852 |
| 23/2 | 0.68500 |

raw exact支持がある多くの比較配列でも、数の少ないキーが連続経路を切っている。どの程度が端の不足、短い内部gap、長い低被覆区間なのかは、位置別profileで次に測る。全体のcount閾値を3から2へ下げるだけでは、whole comparatorのready増加は各kとも9件にとどまった。

## 修復実装へ渡す情報

比較配列や参照のIDをproductionの救済対象リストとして使わない。今回の225件は、productionが入力readだけから発見する候補の失敗原因を検証するために使う。

1. **参照配列への強制復帰を避ける。** raw支持と両側contextが実試料の別配列を支持する場合、その配列から局所候補を生成する。参照exactキーの不足だけを削除原因や不可能性とみなさない。
2. **solid前に失われる支持を残す。** k27/count3のcomparator fullで127件がsubthresholdだった。短い内部区間がcount1–2で分断され、両側に十分な固いcontextがある対象を優先する。端の不足と内部gapを区別する。
3. **raw countを独立fragment数に読み替えない。** canonicalキーの繰返し位置は同じcountを共有する。両mateも独立recordとして足す。局所候補の採用にはphysical pair、開始位置、品質、競合path、mate spanを改めて測る。
4. **単一kの不足を小さいkだけで解決しない。** k27→23でwhole comparatorのraw未達は77→62に減る一方、solid readyは20→22にとどまる。低kで候補をつなげた後、大きいkとfragment contextで競合を検証する。
5. **Nを実塩基として補完しない。** 比較配列のNは別枠で扱い、未知の位置と実際にcount0のACGTキーを区別する。

## 位置別profileの追加

[native targeted audit](https://github.com/kfuku52/mintx/blob/0ede5f66bcaebe9c3637a4caea48d880ed395f5e/crates/mintx-v2/src/bin/mintx-v2-targeted-kmer-audit.rs)に任意の `--positions-out` を追加した。出力は各target塩基座標 `position0` と、その位置から始まるk/k+1 windowのraw occurrence countを持つ。

- `read_surface=raw_uncorrected` と `identifiability=not_measured` を明記する。
- `valid/count0`、`invalid_bases/NA`、配列端を越える `outside_target/NA` を分ける。
- `base_valid=0` で実際のN等の塩基位置も示す。
- `sequence_scope` はattribution TSVの同名列から読み、なければ `provided_target_sequence` と表記する。現在のIO readerはFASTA header descriptionを保持しないため、scopeをheaderの文言から推測しない。
- 既存の入力/出力alias検査とatomic writerを使う。新flag offではscopeの解析も行わず、従来のdetail/summary出力を維持する。

[弱い区間の集計](../bench/summarize_raw_position_gaps.py)は一つのprofileからcount1/2/3を再計算し、weak key-startの連続run、左右boundary、両boundaryの不足、短い内部の観測済みweak run、flankのstrong run長を出す。投影されたbase spanは両側windowと重なり、欠失した塩基の区間や修復可能性そのものではない。

実readのposition-count scanとgap集計はk27/k23、count3で完了した。使用したtested native copyは `work/sota-20261002/bin/targeted-audit-scoped-positions-v1`、SHA256は `e7d6365245ed99648870f6d79f42ebaeba8a57ea38ee29df898696d9c5826f16`。入力は `comparator-hypotheses.fa` と `comparator-profile-attribution.tsv` の225件、実readは上述の同じ100万ペアである。

位置exportありのnative detailは、旧位置exportなしの`comparator_full`行と、両kそれぞれ全225件・transcript列以外の25列が完全一致した。旧scanは4 scopesを含むため、truth records/indexed keysなどsummaryのbyte同一性を異なるtarget集合に要求しない。same-input flag off/onのdetail/summary同一性はnative小型testでも検査する。

### 位置別の不足

以下はcount3未満のk+1 key開始位置を集計したもの。k-merとk+1-merは重なるので、別種の行を足して独立したgap数にはしない。boundaryは左右端または全区間がweakなrun、internalは両端に別のwindow位置があるrunである。count0/1/2はcanonicalキーの全raw record中のoccurrence countであり、physical fragment数ではない。

| k | cohort | 位置 | weak runs | count0の開始位置 | count1の開始位置 | count2の開始位置 |
|---|---|---|---:|---:|---:|---:|
| 27 | 全225件 | internal | 1,096 | 912 | 9,504 | 18,929 |
| 27 | 全225件 | boundary | 438 | 127 | 11,779 | 7,764 |
| 27 | subthreshold 127件 | internal | 584 | 97 | 4,262 | 9,545 |
| 27 | subthreshold 127件 | boundary | 251 | 43 | 6,560 | 4,495 |
| 23 | 全225件 | internal | 986 | 554 | 7,878 | 17,275 |
| 23 | 全225件 | boundary | 436 | 78 | 11,226 | 7,706 |
| 23 | subthreshold 140件 | internal | 587 | 70 | 3,817 | 9,702 |
| 23 | subthreshold 140件 | boundary | 275 | 32 | 7,062 | 5,069 |

N等を含むinvalid windowはcount0に含めず、別列で保存した。全225件の分類はk27がraw未達77 / subthreshold127 / ready20 / N含有1、k23が62 / 140 / 22 / 1で確定した。補正後支持の分類はまだ測っていない。

### 両側に固いpath contextがある短い内部run

ここではweak runの全windowがraw count1または2で、左と右それぞれに**k-nodeとk+1-transitionの両方がcount3以上で連続する54塩基以上のpath**を要求した。k-merだけの連続countをanchor幅に読み替えない。これは集約キーのpath contextであり、一意copy、同じfragmentによる両側支持、正しいphaseを証明しない。

| k | cohort | weak開始位置の上限 | 内部short run数 | うちcount1–2のみ | うち両側path54bp | 該当target数 |
|---|---|---:|---:|---:|---:|---:|
| 27 | 全225件 | 32 | 779 | 764 | 290 | 143 |
| 27 | 全225件 | 64 | 986 | 930 | 337 | 155 |
| 27 | subthreshold 127件 | 32 | 440 | 438 | 167 | 82 |
| 27 | subthreshold 127件 | 64 | 542 | 537 | 196 | 92 |
| 23 | 全225件 | 32 | 714 | 700 | 246 | 131 |
| 23 | 全225件 | 64 | 897 | 854 | 296 | 148 |
| 23 | subthreshold 140件 | 32 | 449 | 448 | 162 | 85 |
| 23 | subthreshold 140件 | 64 | 549 | 544 | 195 | 99 |

k27のsubthreshold cohortで条件を満たす196 runのうち、127 runは全windowがcount2、69 runはcount1を含む。k23の195 runでは118 / 77だった。k27のこの196 runの開始位置数中央値は9、projected base span中央値は36である。k23の195 runは10と33だった。例えばk27の9個の連続k+1開始位置は36塩基に投影されるが、「36塩基が欠けている」とは言えない。単一塩基差でも多数のwindowを同時に変え得る。

rawの固いcontextに挟まれたweak区間が多いことは、局所候補を入力readから発見する施策を支持する。ただし、whole-sequenceをcount2でkey-readyにした31件を改善上限にも、上表の155件を回収予測にもできない。実際のpatch採用にはfragment数、同readの両anchor支持、品質、競合path、補正後の支持を確認する。比較配列やtarget IDのリストをproduction修復へ渡さない。

最小の次段階は、raw occurrenceが2でも同一pairの両mateや同read内の繰返しなのか、2つのinput pairで観測したのかを分ける計測である。native auditにopt-inの `--distinct-pair-counts` を追加した。`--right` と `--positions-out` を必須とし、pairごとに対象hit keyのみsort/dedupしてkey別u64 counterへ加算する。保持するhit bufferは現在のpairだけで、全pair ID集合は保持しない。matched normalized mate IDsと同時EOFを検証し、N windowを別扱いにする。入力pair ordinal単位なので、同名IDの重複やPCR分子の独立性までは証明しない。native unit tests 11件とrelease buildは成功し、k27/count3の100万入力ペアのscanは正常終了した。

flag offの位置形式はschema 1のまま、flag onのみschema 2となり `kmer_distinct_input_pairs` / `transition_distinct_input_pairs` を追加する。従来のoccurrence countも同時に保存し、`read_surface=raw_uncorrected` を維持する。gap集計の `--count-surface distinct_input_pairs` はschema 2のpair countと同じ単位でk/k+1のgap・flankを計算する。既定の `raw_occurrences` は従来の出力列を維持する。optional `--out-pair-support` はraw count2の位置をpair1/2へ分け、内部/端、32/64開始位置の短い観測済み内部run、raw両側flankが54bp以上のrun別に集計する。各runの全weak keyがpair≥2か、flank自体もpair≥3のk/k+1 runかを別列に保存する。いずれも単一pairがpath全体をphaseしている証拠にはならない。

**raw count2の二重観測を1入力pairへ畳んでも、低支持gapの大半は2入力pairに残った。** 以下はk27のk+1開始位置である。cohortは従来のraw occurrence分類で固定し、subthresholdは127件のままとした。canonicalキーが複数の対象位置に現れれば位置ごとに数えるので、unique key数や独立したrun数の表ではない。

| cohort / raw gap選択 | count2開始位置 | pair1 | pair2 | pair1比率 |
|---|---:|---:|---:|---:|
| 全225件・全weak run | 26,693 | 2,269 | 24,424 | 8.50% |
| 全225件・内部 | 18,929 | 989 | 17,940 | 5.22% |
| 全225件・端 | 7,764 | 1,280 | 6,484 | 16.49% |
| subthreshold127・内部 | 9,545 | 576 | 8,969 | 6.03% |
| subthreshold127・端 | 4,495 | 698 | 3,797 | 15.53% |
| 全225件・内部≤64、raw両54bp flank | 3,830 | 183 | 3,647 | 4.78% |
| subthreshold127・内部≤32、raw両54bp flank | 1,357 | 49 | 1,308 | 3.61% |
| subthreshold127・内部≤64、raw両54bp flank | 2,081 | 85 | 1,996 | 4.08% |

rawで選んだ短い内部runについて、全weak transitionを2入力pair以上で観測したかと、両flank自体を3入力pair以上で観測したかを分けると次の通りだった。flankは引き続きk **AND** k+1が連続して54bp以上という条件である。

| cohort | 開始位置数上限 | raw両flankを満たすrun | 全weak transitionがpair≥2 | 両flankがpair≥3 | 両条件を満たすrun / 対象数 |
|---|---:|---:|---:|---:|---:|
| 全225件 | 32 | 290 | 203 | 223 | 158 / 105 |
| 全225件 | 64 | 337 | 207 | 260 | 161 / 106 |
| subthreshold127 | 32 | 167 | 121 | 137 | 100 / 62 |
| subthreshold127 | 64 | 196 | 123 | 161 | 101 / 63 |

全225件のうち、distinct input-pair count3で90%の連続key runを満たす対象は19件だった（従来のoccurrence count3では20件）。分類はraw未達77 / subthreshold128 / ready19 / N含有1となる。pair count2で90%を満たす対象は29件で、occurrence count2の29件と件数は同じだった。これはpaired key支持による診断分類であり、productionのcertificate採用数ではない。

single-pairの二重観測だけでは、多くの内部gapを説明できない。次は同じ100万ペア・同じk条件で、productionが入力readだけから見つけた候補について、read/pairが品質・anchor・配置・fragment endpointsの重複除去・競合path・補正の各段階で除かれた理由を追うべきである。100kで151候補pathのsupportsが0/1という結果と、今回の1M comparator仮説のkey支持は、深度と候補scopeが違うため直接同じ現象とは断定できない。今回のpair countはcopy配置、独立分子、同pairでの区間spanningを示さない。証拠のない閾値緩和には使わず、比較配列やIDはproduction修復へ渡さない。

その後corrected側は、production補正の(a) raw、(b) prepared corrected sequence、(c) aggregate品質/anchorで採用されたnodeを分けて同じ座標へ投影する。`sparse_recount`でinitial solidキーを除外した場合は、そのキーを未観測と呼ばず、overlayの由来を示す。k+1は補正readで実際に観測された遷移と、retained nodeから推定されたgraph adjacencyを区別する。kごとに補正条件を記録し、編集位置、採否理由、input read/pair IDを保存する。補正後graphの存在だけをcorrected read支持と呼ばない。このproduction instrumentationは未実装である。

## 保存した成果物と検証

`work/sota-20261002/diagnostic/` に以下を保存した。

- `scoped-hypotheses.fa`、`scoped-mapping.tsv`、`scoped-attribution.tsv`
- `scoped-k{27,23}-c{3,2}.tsv`、同 `.summary.tsv`、実行log
- 各条件の `.paired.tsv`：225件の4 scopes、classification、count/run metrics、identity group、元のstage failureを結合
- 各条件の `.transitions.tsv`：全225件、graph-blocked218件、identity区分ごとのpaired cross-tab
- `scoped-audit-commands.json`：バイナリ/入力仮説SHA256とnative実行コマンド
- `comparator-k{27,23}-c3.positions.tsv`、同 `.gaps.tsv` / `.gap-targets.tsv`
- `comparator-position-commands.json` / `comparator-gap-commands.json`：位置exportと集計のコマンド
- `comparator-gap-classifications.tsv` / `comparator-gap-location-support.tsv` / `comparator-gap-short-run-support.tsv`：分類、内部/端のcount分布、32/64 window条件の集計
- `comparator-profile-identity-check.tsv`：位置exportあり/なしの非ID detail列の同一性確認
- `comparator-gap-selection-summary.tsv`：all / subthreshold / graph-blocked別のk/k+1集計
- `comparator-short-internal-gap-hypotheses.tsv`：診断限定の局所run。production対象リストとして使用しない
- `comparator-k27-c3-distinct-input-pairs.{tsv,summary.tsv,positions.tsv}`：100万入力pairのraw occurrenceとdistinct input-pair countの同時export
- 同 `.raw.gaps.tsv` / `.raw.gap-targets.tsv` と `.pairs.gaps.tsv` / `.pairs.gap-targets.tsv`：occurrence / distinct input-pairの単位を分けたgap・flank集計
- 同 `.pair-support.tsv` / `.cohort-summary.tsv` / `.hypothesis-paths.tsv`：対象別のcount2分解、cohort別集計、pair-countでの連続key run診断
- 同 `.raw-equivalence.json`：旧detail byte同一、旧summary52項目、位置349,485行×13既存列、既存raw gap/target TSV byte同一を確認
- `comparator-distinct-pair-commands.json` / `summarize_comparator_pair_cohorts.py`：native・集計・比較の再現コマンドとsource

paired tableの作成は[compare_sample_path_scopes.py](../bench/compare_sample_path_scopes.py)。重複、target/scopeの欠落、監査長の不一致を黙ってdropせず失敗させる。

scope準備とpaired集計のPython unit test6件、gap集計のaffected Python test8件は通過した。gap集計の追加4件ではschema 2のdistinct input-pair countでの閾値判定、schema 1のpair集計拒否、occurrenceより大きいpair countの拒否、rawとpairのflankの分離、optional companion出力と既定raw集計のbyte同一性を検証した。既存の位置exportはrootでtest/build済みのimmutable native copyを使用した。各positionのN/invalid状態、配列外のNA、raw read surface、target completenessを集計時に検証した。assembler性能測定と競合したscanの時間を速度主張には使わない。

distinct input-pair exportのnative audit unit tests 11件も通過した。両mateと同read内の繰返し・逆相補の同一キーをpair内で1回だけ数えること、従来のdetail/summary/position列の値、NのNAと未観測の0、ID不一致・同時EOF失敗時の既存出力保護、output aliasとatomic writeを検証した。release copyは `work/sota-20261002/bin/targeted-audit-distinct-pairs-v1`、SHA256 `c39e40d3f996e8e09a2cd65bcd89b3517b81777876b42042af7aa62ed19a6f29`。
