# Primary read と補正後 graph の不一致診断（2026-10-02）

実験証拠の `work/`・machine-absolute pathはGit管理対象外のローカル／QNAP記録を指す。GitHubには元証拠を同梱していない。[保管先と現在の状態](sota_publication_status_2026-10-04.md)を参照。

v6 の gap resolver は exact graph/read 座標を要求するため、旧 threader が
塩基不一致や座標のずれをまたいでいた票を切る。全200万 read の replay で、
span 減少31,833件はすべて旧 anchored span が非 exact だったと確認した。
一方、graph カウントと同じ初回 solid モデルを read に再適用すると、missing
read の固定 sample 1,000件で、元の両 anchor を保ったまま412 gap が回復した。
これが次の独立した opt-in 実験の根拠になる。生物学的な誤り／変異や SOTA
達成をこの診断からは判定しない。

## 実入力と完全 replay

Primary evidence は入力 raw FASTQ を再読込し、primary graph は補正後の read
カウントから作る。補正結果の read が primary threading に渡るわけではない。
`DRR016127.seed20260720.n1m_{1,2}.fq.gz`、v6 on の GFA／report を固定し、
保存 graph の全 `PlacementIndex::build` と v7 の同値な gap resolver を使った。
GFA の全 sequence、安定 unitig ID、k=27 の overlap、全 link は byte-identical
writer round-trip を通した。読取は1回、診断の `pair_id` 列は入力の **0始まり ordinal**。
R1 は raw、R2 も threading 時点では raw の向きで、paired evidence の向き変換は
この後の既存契約で行われる。

以下の全集計値を含む全 `ThreadGapStats` と read の増減数が v6 on report に一致した。
戻ったすべての anchored path について、read 区間との塩基・端点距離を assert
した。これは未配置の read 末端を含む full-read certificate ではない。

| 全母集団 | 件数 |
|---|---:|
| 入力 read | 2,000,000 |
| span 増加 read | 719,367 |
| span 減少 read | 31,833 |
| missing がある read（R1／R2） | 42,228／57,585 |
| missing gap（R1／R2） | 43,203／59,383 |
| resolved gap | 7,047,788 |
| ambiguous gap | 15 |
| budget／coordinate／unphased-zero 拒否 | 各0 |

減少した31,833件の旧 path を全件検査した。選択された全 unique k-mer hit の
`graph-coordinate − read-offset`、同じ unitig 内の移動、unitig 間の移動、
旧 path 上の read 塩基を測った。次表は排他的分類であり、塩基不一致などの
非排他的 flag も TSV に保存した。

| 旧 anchored span が非 exact になった理由 | read |
|---|---:|
| 座標のずれがあり、全 hit が同じ diagonal にない | 2,647 |
| 座標は一致するが read／graph の塩基が異なる | 29,175 |
| 座標は一致するが N などがある | 11 |
| 完全 exact の旧 anchored span | 0 |

座標のずれの2,647件は同じ unitig 内2,417件、unitig 間230件。488件に graph
座標の停滞／後退がある。減少 read は全件 missing gap を持つ。
`raw graph mismatch` は既存 graph consensus との差であり、sequencing error
や真の allele のラベルではない。非 exact の旧票を fallback で戻す根拠にはならない。

## 元の補正モデルによる bounded counterfactual

同じ raw scan で元の初回 count を再構築した。k27、count3、rescue count3、
rescue mean Q30、64 buckets、既存 counter を使い、集約 thread 数だけ2にした。
observations=149,995,987、invalid windows=1,466、solid keys=7,537,102 が、
検証済み correction-v2 と v6 の元集計に一致した。kmer／IO／cdbg source は
v6 保存 source と byte 同一で、kmer／IO は correction-v2 の source SHA とも一致。
入力 SHA と元 count/correction の右 mate RC flag も assert した。

補正は既存 `correct_isolated_substitutions` の gain2／solid-windows2。R2 は
元の count/correction と同じ RC view で補正し、元の向きに戻して thread する。
参照、comparator、target transcript はモデルや reservoir に入れない。
元の内部 membership table は保存されていなかったため、同じ source／入力／
設定から再構築した全 sorted key を60.3 MBのファイルに保存した。
count の一時データ約1.2 GBは `keep_temps=false` で削除済み。

4群から各500件を固定 seed の hash priority で選んだ。最初の500件ではなく、
母集団全件の bottom500 priority。seed、priority、全 inclusion と母集団分母を
保存した。4群の2,000 membership は1,991 distinct read／1,990 distinct pair。
R1 の減少／missing 群に4 read、R2 に5 read の重複があり、異なる mate の
減少群同士に同じ pair ordinal が1つある。PCR independence を表さない。

| sample 群 | 母集団 read | sample read | 元 missing gap | 元の両 anchor を保つ回復 | 補正後 missing gap | anchored bases raw→補正 |
|---|---:|---:|---:|---:|---:|---:|
| R1 span 減少 | 13,351 | 500 | 507 | 421 | 86 | 28,902→46,280 |
| R1 missing | 42,228 | 500 | 512 | 194 | 304 | 30,188→38,854 |
| R2 span 減少 | 18,482 | 500 | 512 | 455 | 57 | 29,066→47,675 |
| R2 missing | 57,585 | 500 | 515 | 218 | 294 | 30,028→39,372 |

missing 群だけを合わせた1,000 sample read では、anchor bases が60,216→78,226、
missing gap が1,027→598。span 増加472件／減少2件。両群の raw／補正後とも
ambiguous、budget、coordinate、zero-progress、unphased-zero は0。
元 raw の左右2つの anchor word が不変の412 gap について、同じ read 座標・
方向・graph 端点を結ぶ unique exact path を直接確認した。

補正は anchor の nomination 自体も変える。missing0になったが元 gap の端点を
固定した回復を確認できない read はR1に15件、R2に6件ある。このため、missing
件数の差429をそのまま同じ gap の回復数とは呼ばない。4群を合わせた distinct
sample には span 減少が3件あり、全例と全 Stats を残した。sample の数値を全
missing102,586件や assembler の候補品質へ外挿していない。

sample の原 missing gap は重複除外で全2,037件（4群 membership の合計2,046件）で、
少なくとも1つの raw k27 key が GFA に存在しなかった。
全 graph の index を使うため、targeted seed 取得の不完全さは
この absent 判定の原因ではない。ただし、生物学的欠損と read 差の区別ではない。
R1／R2 missing sample の元 gap は359／350件が direct successor を持たない端点。
同じ方向の unitig 内または既存 direct successor で、read advance と graph
advance が一致する292 gap は、raw と既存 graph interval に塩基差があり、
そのうち265件は1塩基差だった。補正後も端点固定で missing の残る615 gap の
うち581件は non-direct な graph context で、単純な同 unitig の補正だけではない。
その先の原因を、参照から推定して穴埋めしてはいない。

sample の quality は全201,090塩基で ASCII `?`（Phred33 Q30）。quality に基づく
誤塩基と変異の識別はこの sample にはなく、元の補正 primitive も quality で
代替塩基を選ばない。補正された read は raw の full FR／phase certificate と
同一視できない。

## 失支持 read の追加再現

別の read-only tracing が示した `DRR016127.1403788`（入力1始まり123,427、
0始まり ordinal123,426）も同じ保存モデルで調べた。raw R1 の offset44 は T、
既存 graph core の同じ位置は C、他99塩基は一致していた。

元モデルの当該塩基を覆う solid-window score は A0／C21／G0／T0。gain2／
windows2 の既存補正で **T→Cの1塩基だけ**が変わり、gap-thread の anchored
span は55→100 bp、missing1→0、path は `u133565+` から
`u133563-,u133565+` へ戻った。953bp core の `[49,149)` と完全一致し、R2は
無変更。この結果は原カウントモデルが実際の失支持例を再接続できる根拠だが、
sequencing error／allele の判定、raw full-fragment の証明、最終FA回復の結果は
含まない。追加の raw FASTQ scan は行っていない。

## 次の controlled 実験と証拠

Primary evidence の再読込に、graph count と同じ initial-solid 補正を opt-in で
再適用する候補は、この診断で具体的な回復例と sample の gain／loss が得られた。
既存 public Config／entrypoint を保ち、補正後の partial read の Stats を独立に
記録する。元 raw store と raw final-fragment audit はそのまま参照し、補正 path
を raw FR 証明や独立 fragment の票へ読み替えない。生物学的な採否は別の同深度
全FA評価で、現在の recall維持／新規回復／chimera gate に照らして判定する。

- [全件・sample summary](../work/sota-20261002/thread-input-surface-probe/summary.json)
- [実行・入力・source SHA](../work/sota-20261002/thread-input-surface-probe/execution.json)
- [全31,833減少 read](../work/sota-20261002/thread-input-surface-probe/whole-1m/all-decreased.tsv)
- [固定 reservoir inclusion](../work/sota-20261002/thread-input-surface-probe/whole-1m/sample-inclusion.tsv)
- [原 sequence／quality と補正結果](../work/sota-20261002/thread-input-surface-probe/whole-1m/sample-reads.tsv)
- [原両 anchor 固定の全 gap](../work/sota-20261002/thread-input-surface-probe/whole-1m/sample-original-gaps.tsv)
- [sample 全 Stats](../work/sota-20261002/thread-input-surface-probe/whole-1m/sample-thread-stats.tsv)
- [direct interval の距離・塩基差](../work/sota-20261002/thread-input-surface-probe/whole-1m/sample-missing-gap-context.tsv)
- [追加失支持例の補正](../work/sota-20261002/thread-input-surface-probe/targeted-result.json)
- [5件の truth-known diagnostic fixtures](../work/sota-20261002/thread-input-surface-probe/fixtures.log)

source、入力、binary、設定、各出力の SHA は上記 summary／execution に保存した。
同じ binary と execution の argv を使い、末尾だけ新しい output directory に
変えれば全母集団の再現ができる。保存済み source／補正モデルから sample と
追加例を再現する `post.sh`／`targeted.py`／`analyze.py` も work 内にある。
壁時計・RSS の比較や追加 assembler 実行は、この診断には含まない。
