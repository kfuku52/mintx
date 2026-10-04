# Raw 支持のある短区間と primary graph の照合 — 2026-10-02

実験証拠の `work/`・machine-absolute pathはGit管理対象外のローカル／QNAP記録を指す。GitHubには元証拠を同梱していない。[保管先と現在の状態](sota_publication_status_2026-10-04.md)を参照。

**指定された 101 run / 63 comparator hypothesis の短区間は、すべて既存 primary graph に exact に表現されていた。** 両 54 bp flank、間の bridge、両 flank を含めた全 span が一意に配置できた。この集団では末端限定の nomination を広げても、失われた接続を回復する根拠にならない。今の 0 certificate の説明とは別の、次の領域選定を検証した結果である。

対象は [sample path 診断](sota_sample_path_diagnosis_2026-10-02.md) の raw occurrence 分類で固定した subthreshold 127 hypotheses から、k27 の連続 k+1 weak start positions が内部かつ 64 以下、両 flank が k と k+1 の両方で 54 bp 以上連続して strong、全 weak transition が distinct input pair ≥2、両 flank が distinct input pair ≥3 の run を選んだ。196 run / 92 hypotheses から 101 run / 63 hypotheses への選択を、元の positions と対象別 pair-support 集計に全件照合した。

Comparator の配列は診断用の仮説であり、truth や production 入力ではない。Input pair ordinal は PCR 独立な分子ではなく、key ごとの支持数は gap を跨ぐ同じ fragment の phasing を示さない。

## 全 cohort の結果

`work/sota-20261002/graph-aware-1m-v2/graph.gfa` の 229,812 unitigs と 27 bp overlap を使った。必要な flank の canonical k27 key 5,429 個だけを索引化し、全グラフの placement index は構築していない。

| 診断 | run / flank 数 |
|---|---:|
| 両 flank が exact graph path として fully unique | 101 / 101 run |
| Flank が absent / nonunique / budget unresolved | 各 0 / 202 flank |
| 左 flank の接続位置が unitig 内部 | 100 / 101 run |
| 左 flank の接続位置が successor を持つ unitig 端 | 1 / 101 run |
| 右 flank の接続位置が unitig 内部 | 101 / 101 run |
| 左右の接続位置が dead-end | 0 / 202 flank |
| 左右の接続位置が同じ oriented unitig | 100 / 101 run |
| 左右が同じ weak component | 101 / 101 run |
| 左 k27 状態から右 k27 状態へ directed reachable | 101 / 101 run |
| 指定 bridge sequence が exact に既存 graph を通る | 101 / 101 run |
| 左 54 bp + bridge + 右 54 bp の全 span が exact に通る | 101 / 101 run |
| 既存 PlacementIndex の両 flank 完全 thread 条件を満たす | 94 / 101 run |
| 固定された両 flank が現 terminal nomination の対象 | 0 / 101 run |

Directed reachability の最短 k-mer step 数は全 101 run で weak start position 数と一致した。全 span が通った path の右端は、先に exhaustively unique と判定した右 flank の右端と一致することも全件確認した。10 run の全 span は unitig 境界を跨いだので、単一 segment 内の部分文字列照合だけによる結果ではない。

PlacementIndex の完全 thread 条件を満たさない 7 run でも、full 54 bp graph path は一意だった。Index は canonical k-mer が複数の unitig に現れるとその key の配置を ambiguous にするため、共有 27 bp 境界の一意 path と、個々の key の一意性は別である。ただしこの 7 run も既存 exact span なので、今回の local repair の候補欠落や certificate 不足を説明する改善件数ではない。

## 座標と一意性の検証

Transition weak run を `[s,e)` の開始位置として扱うと、bridge は hypothesis の `[s,e+27)`、左 54 bp flank は `[s+27-54,s+27)`、右 54 bp flank は `[e,e+54)` である。短い run では両 flank が重なる。Projected weak base span を欠損塩基区間として切り出していない。

Full flank の first k27 を含む全 graph 位置から、54 bp 全体と実際の successor link を exact に照合した。Unitig suffix の k27 状態と successor prefix の同じ状態から出発した重複 path は、最初の unitig が新しい transition を一つも足さない場合だけ同じ配置へ畳んだ。競合する別 path は nonunique とし、budget 到達は unresolved とする。

上限は target key 当たり 4,096 graph positions、flank / bridge walk 当たり 20,000 states、directed reachability 当たり 20,000 states。今回の実測最大値は、それぞれ 3 graph positions、flank walk 6 states、reachability 2 states で、上限には到達していない。

診断 fixture は forward / reverse、k overlap を跨ぐ full flank、共有境界の重複、paralog による非一意性、absent sequence、内部 / dead-end / successor endpoint、directed distance、budget unresolved を検証した。さらに「両 flank は一意、directed reachable だが、内部の塩基差によって指定 bridge sequence は absent」という fixture を加え、単なる topology を exact sequence 存在と混同しないことを確認した。

## 次の領域選定への含意

この 101 run は raw count2 でも現在の primary graph に残っている。Raw subthreshold の分類だけから「count filter で失われた短 gap」と推定することはできない。どの correction / rescue 経路で保持されたかは今回未測定である。

次は、hypothesis 全体の graph path が存在する範囲と、threading・path nomination・競合推定・final output のどこで表現を失うかを照合する必要がある。全 hypothesis の復元をこの短区間の存在だけで証明したとは扱わない。同じ hypothesis の他の領域には graph 欠落があり得る。

新しい bridge repair の対象にする前には、raw 支持と一意な両 flank に加えて **指定の接続が現在 graph にない** ことを分類条件へ入れる。この cohort からは「terminal-only が回復可能な接続を漏らしている」という実証は得られなかった。実装の geometry、品質、3 独立 FR fragment、各 novel transition 2 fragment の条件は変更していない。

## 再現と成果物

```sh
python3 work/sota-20261002/probe_hypothesis_flank_graph.py --fixture-only
python3 work/sota-20261002/probe_hypothesis_flank_graph.py
```

`work/sota-20261002/hypothesis-flank-graph-1m.summary.json` に集計、上限、fixture、入力・source SHA-256 を保存した。`.rows.tsv` は 101 run の配置分類、`.rows.json` は各 flank と全 span の unitig path / offset を含む。Native raw profile の生成 metadata に記録された hypothesis FASTA の SHA-256 と、今回使った FASTA の一致を検証している。Production source、threshold、assembly output は変更していない。
