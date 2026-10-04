# 同じ補正モデル適用後に残る thread gap（2026-10-02）

実験証拠の `work/`・machine-absolute pathはGit管理対象外のローカル／QNAP記録を指す。GitHubには元証拠を同梱していない。[保管先と現在の状態](sota_publication_status_2026-10-04.md)を参照。

保存済みの raw-missing read 標本1,000件について、既存の初回 k27 solid モデルを
一回適用した後の missing 598 gap を調べた。459件は両 endpoint が別の graph
component にあり、既存 graph の歩き方や read の置換補正だけでは接続できない。
同じ component にある139件では、置換、長さの不一致、競合経路を区別できた。
単純な補正反復の追加効果は小さく、標本でも span loss がある。次の独立実験は、
既存 low-k23 rescue evidence に exact gap resolver を適用するのが整合的である。
この診断だけでその実 RNA gain や SOTA 達成は判断しない。

## 固定した入力と範囲

標本は [前回の全200万 read replay](sota_primary_read_surface_diagnosis_2026-10-02.md)
で選んだ R1／R2 missing 群の各500件。元の母集団 read は42,228／57,585件、
固定 seed は `0x9a32026c5e17d4b1`。重複のない1,000 read を使い、今回の FASTQ
再走査は0回。元 raw の missing は1,027 gap、元の両 anchor word を保った一回
補正の exact 回復は412件だった。whole corrected-view の新しい missing 母集団
から選んだ標本ではないため、今回の598件を全1M run の65,385件へ外挿しない。

GFA は primary k27、SHA256
`9db119fe70c3cb635218920727f5e29afc725311351a687fda777d772663890c`。
v6／v8-r2 の GFA が同じ SHA であることを確認した。保存した全7,537,102個の
initial-solid key を復元し、既存 `correct_isolated_substitutions` の gain2／windows2
で標本全件の元 counterfactual と完全一致した。R2 は元 count と同じ RC view
で補正し、threading 前に raw の向きに戻す。各標本の raw／補正後 nomination に
対する全 gap outcome／探索 counter も保存済み表に一致する。

参照、comparator、candidate FASTA、対象 transcript は query 生成に使わない。
production source は変更していない。塩基の違いは graph consensus との違いであり、
sequencing error と allele／生物学的 indel の区別はできない。品質が全て Q30 の
このデータから、置換候補の生物学的正当性を品質で証明することもできない。

## 補正後の端点を固定した分類

全 graph link から無向 component を作り、異なる component を「directed path
が存在しない」必要条件として使った。同じ component を path 存在の証明には
使わない。exact critical k27 word を左右に固定した局所探索を行い、既存の
graph sequence／link だけを使う。shared overlap は **k=27**、len==k unitig は
0塩基 advance。storage alias は collapse しても、非一意の epsilon route／cycle
は unresolved とし、異なる positive-advance graph path は競合として残す。

| 補正後に再 nomination した598 gap | 件数 |
|---|---:|
| 別 component：既存 graph に接続経路がない | 459 |
| 同じ component、critical anchor が read 上で重なる | 111 |
| 一つの最良 graph path、置換だけで一致 | 10 |
| 一つの最良 graph path、indel を含む | 1 |
| 同一 path 上で置換／indel の最適 alignment が競合 | 2 |
| 異なる最良 positive graph path が競合 | 1 |
| 物理長上限内に directed endpoint path がない | 10 |
| endpoint は到達できるが3 edit 以内で一致しない | 3 |
| endpoint reachability の予算未解決 | 1 |

最良 path の比較は最大3 edit、全塩基を変えられない critical anchors を除いた
内部区間の edit distance で行う。候補 route の左右 anchor と方向を assert する。
探索量は query ごとに20,000 work、pop と各 successor inspection の両方を課金。
path cap4,096 unitigs、最良候補 cap32。endpoint 長探索は
`min(read区間長+64,1024)` bp。length clipping／budget は全行に残す。
別 component は全長に対する不可能性だが、同じ component の bounded path 不在は
それより長い path を除外しない。approximate search の budget／path／result cap
到達は全件0、length search は12行で budget 到達があり、別 counter を保持した。

111件の重なる critical anchors は、固定した二つの完全 word が read 区間を
覆うため、自由に置換できる内部塩基がない。この scope の下で「置換候補なし」
と判定できるが、indel の位置や大きな外側文脈まで解決した意味にはならない。

補正前の元 raw anchor を固定する別 view も保持した。元1,027 gap から412件が
exact 回復して残る615件のうち、34件は補正が critical word 自体を変えたため
同じ endpoint の比較不能。残り581件は、別 component452、anchor overlap95、
substitution-only12、indel3、置換／indel競合2、positive path競合1、物理長内不在12、
3 edit以内不一致2、endpoint budget2。598件の再 nomination と同じ集合ではない。

## 外側の unique anchors で見える長さの不一致

同じ strict unique-hit group の左先頭 word／右末尾 word に anchor を広げた
診断も行った。既存 hit の向きと read／graph offset を照合し、同じ group 内の
連続座標は維持した。これは **元 gap の critical anchor 座標を固定した回復ではない**。
長さの違いを説明するための診断であり、新しい read 票は付けない。

| 同じ598 gap、外側 anchors による診断 | 件数 |
|---|---:|
| 別 component | 459 |
| anchor overlap がまだ残る | 46 |
| substitution-only、最良 positive path 一つ | 10 |
| indel-involved、最良 positive path 一つ | 21 |
| 同一 path 上の置換／indel cooptimal | 2 |
| 最良 positive path の競合 | 1 |
| bounded endpoint path 不在 | 47 |
| endpoint到達、3 edit以内不一致 | 10 |
| endpoint budget未解決 | 2 |

indel-involved21件は edit cost1／2／3 が13／6／2件。18件に2通り以上の
cooptimal alignment があり、単に唯一の graph path を見つけても indel 位置は一意
ではない。例えば input ordinal71,976/R1 は同じ unitig 上の1塩基挿入、19,935/R1
は4 unitig path 上の2塩基挿入で説明できる。267,524/R1 は9／19 unitig の異なる
positive path がどちらも1置換で同じ endpoint に達し、unique 扱いできない。
ここで挿入／欠失は「readをgraph spellingへ変える」操作の向きである。

## 既存の isolated correction が止まる機序

補正後 nomination の substitution-only10件は1／2／3置換が8／1／1件。
一置換のうち、5件は同じ primitive の2回目で元の補正後 anchor を保った exact
回復を確認した。初回の評価ではその置換が十分な solid window を戻さず、別の
塩基を同時に補正した後には score が上がる。primitive は一回の元 sequence で
全位置を採点するため、同じ pass 内で後から score を評価し直さない。

2置換の input ordinal696,000/R2 は、positions43,44 の T,T→A,A。
一つずつ変えても target-base score は0、二つを変えると両位置の solid-window
score は27になる。3置換の263,573/R1も joint change 後は各27になる。
これは近接する複数の不一致を isolated substitutions が扱えない根拠である。

365,229/R2 と449,374/R2の一置換候補は、graph interval に一致させても当該位置を
覆う initial-model solid window が0。final graph の候補 spelling は初回モデルに
含まれるとは限らないため、read補正だけを反復しても回復の根拠が増えない。
398,712/R2では graph の最良塩基は元 raw の塩基へ戻る候補であり、初回補正が
採った塩基と異なる。反復補正を単調な改善とみなすこともできない。

同じモデルを1,000件へもう一回だけ適用する work-only counterfactual は、
changed52 read／65塩基、missing598→596、anchored bases78,226→78,542。
span増34 read／減7 read、ambiguous／budget／coordinate／unphased-zeroは0。
元の補正後 gap の fixed-anchor exact回復は5件。7減少の ordinal／mate、変更塩基、
全 sequence／path／counterを保存した。盲目的な iteration の採用根拠は弱い。

## 次の一般的な修正仮説

1. **Low-k23 rescue evidence へ同じ exact resolver を独立適用する。**
   Frozen v8-r2 の producer は initial low-k23 membership に基づく補正後 count から
   graph を作り、weak-tip pruning を行う。primary の observed-edge pruning はこの
   low graph にはない。consumer の `build_low_k_rescue` は同じ k23 index を作るが、
   raw FASTQ を legacy threader で再読込し、gap options は None のまま。
   gap resolver の k／overlap23を使う additive opt-in は producer と整合する。
   primary k27 correction model を low-k read に流用してはいけない。
2. **複数置換の proposer は初回モデルの支持と競合を確認してから比較する。**
   近接2／3置換の限界は実証できたが、置換だけで説明できた候補は標本10 gap。
   iteration は loss もあるため、そのまま既定化せず、bounded proposal の全候補
   competition とモデル支持を検査し、別の全FA品質評価を必要とする。
3. **別 component の接続は graph representation の施策として扱う。**
   459件は既存 primary graph 内の read walk では直せない。count/filter/prune または
   low-k context の診断が対象になる。graph edge を追加する場合は raw support、
   unique flanks、orientation／phase／品質の既存 gate を維持する。reference の経路を
   production へ投入してつなぐ方法は採らない。

Low-k の raw R2 は、そのまま thread した後に `reverse_threaded_read` を一回適用
する FR 契約。count/correction の `revcomp_right=true` を thread 前にも適用すると
二重反転になる。k23 の tiny zero-advance chain と raw-R2 normalization の fixture
で path／offset一致を確認した。実 run は `low_k_gfa=false` で low graph を保存して
いないため、既存 reservoir をその実 low graph へ配置した件数は未測定。

## 再現 artifact

結果は [summary JSON](../work/sota-20261002/thread-input-surface-probe/residual-v2/summary.json)、
[全1,811 gap-view行](../work/sota-20261002/thread-input-surface-probe/residual-v2/residual-gaps.tsv)、
[2回目counterfactual全1,000 read](../work/sota-20261002/thread-input-surface-probe/residual-v2/second-pass.tsv)、
[source／binary／input／compiler SHAと全argv](../work/sota-20261002/thread-input-surface-probe/residual-v2/provenance.json)
に保存した。Frozen source の unchanged prefix を assert し、診断 API は work copy に
append する。production や元 replay artifact を編集しない。

[再現 script](../work/sota-20261002/thread-input-surface-probe/residual_run.py)
は fresh output directory を引数に取り、FASTQ 引数を受け取らない。5 bounded graph
fixtures（置換、cluster、indel/cooptimal、positive bubble、epsilon diamond/cycle、
limit/revisit）と3 correction／k23 orientation fixtures が全て成功した。
ログは [graph fixtures](../work/sota-20261002/thread-input-surface-probe/residual-v2/residual-core-tests.log)
と [correction／orientation fixtures](../work/sota-20261002/thread-input-surface-probe/residual-v2/residual-fixtures.log)。
全FA品質、FR/PCR independence、full-read certificate、resource改善はこの標本診断の
検証対象に含まない。
