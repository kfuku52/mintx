# 性能候補の採用・統合検証（2026-10-22）

初回の[10案の独立検証](performance_ten_proposals_2026-10-22.md)から**07・08・10の3件と、追加のグラフ改善1件を本体へ採用し、それぞれ別commitにした**。境界・frozen旧実装・実RNAの出力互換性とdelivery検査を通過した。1Mのwall中央値は112.65→104.85秒、最大RSS中央値は約3.1%減。共有hostでのpilotであり、全体CPUの改善や普遍的なspeedupは認定しない。

## 採用した変更と根拠

| 変更 | 追加検証の根拠 | 制約・交換条件 |
|---|---|---|
| 07：PlacementIndexの窓数を先に計算して予約 | k27の構築中logical allocation peakは33,555,558→25,988,608 B、k63は67,109,990→34,049,126 B。100kのprocess RSS中央値は337,002,496→310,542,336 B。 | 重複collapse後の索引・slots・探索結果を維持。全体CPU/時間はほぼ横ばい。無効kの既存挙動も維持。 |
| 08：mate markerの探索を許容末端sliceに限定 | 100kの末端拡張stageは中央値1,202→961 ms。3組すべて短縮。4,096bpのmiss/suffix-hit probeは約5.7〜6.3倍。 | 即時prefix-hitは数ns増える。全体wall/CPUの小差は改善率と認定しない。sample位置・反復hit・inclusive境界は同一。 |
| 10：予算内の単chunkだけ集約I/Oを省略 | 閉じた観測fileのsizeでinput容量を決め、inputと正確なoutput容量を元のchunk予算内へ収める。実4bucketのmicroと閾値直前・一致・直後を検証。 | full chunk、予算不足、keep_tempsは従来のspill。Vec予算はallocator/cache/他worker込みRSSの上限ではない。 |
| グラフ：既知successorの再検索と一時Vecを削減 | 基準1Mをsampleしsuccessorをhot pathとして確認。100kのunitig stageは634/661/738→518/480/485 ms（中央値26.6%減）。 | 走査順・逆arcのmark順・coverageの加算順を維持。全体CPUの優位はこの単独pilotでは示していない。 |

07の構築probeはk3/27/32/33/63でwarmup後7組。logical allocation高水位は22.6〜49.3%減り、完成索引のbytes・unique keysは一致した。process RSSとlogical allocationは別の指標である。k3のように多くが曖昧keyへcollapseする場合も、元の過大capacityからの縮小を維持する。

08のfrozen full-scan比較は短い配列、反復配列、両末端、境界の内外、`usize::MAX`、min_matches=0を含む。必要なmarker数や品質基準は変更しない。1Mの初回単独検証では全体速度の優位が出ていないことも、元報告に残す。

10の最初の試作は入力Vecと結果Vecが重なり、100k RSSが8.08%増えたためそのままでは採用しなかった。今回の設計では、`input.capacity()*8 + output.capacity()*sizeof(KmerCount) <= max_records*8`を成功経路の条件とする。既定の8MB予算ではall-unique/min_count=1の199,999件と200,000件が収まり、200,001件はspillする。framed readでtruncationを検出し、keep_tempsのaggregate bytesも保つ。

最終10の実4bucket probeではfinishが25.5〜66.8%、process CPUが14.2〜32.7%減った。予算境界付近の不採用caseは、当初の余分な品質集計をgroup幅優先の判定へ直してCPU回帰が再現しなくなったが、RSSの約1.62MB増は残る。fullchunk controlのCPU中央値は4.83%増、組別には4/7で改善し範囲も重なるため、改善・系統的回帰とも確定しない。容量式は要求量・成功経路のVec capacityを検査するもので、allocatorが余分なcapacityを返して棄却するまでの一時確保や全process RSSを制限する主張ではない。

グラフ変更は、未使用arcだけをbase昇順でresolveし、判明済みのnextをwalkへ渡す。walk後に変化するused maskを各baseで再確認する。weak-tipの一意性はiteratorの1件目・2件目で判定し、target欠落でmaskと実successor数が違う場合にも旧挙動を保つ。frozen旧実装との比較はpacked words、endpoint、float bits、GFA、adjacency、pruning結果まで確認した。

## 単独100k測定

同じ行の基準と候補を比較する。各warmup後3組、順序を交互にし、中央値を記載。異なる行は別時刻のため直接比較しない。

| 変更 | wall秒 前→後 | user+sys CPU秒 前→後 | 最大RSS MiB 前→後 |
|---|---:|---:|---:|
| 07 | 12.182→12.222 | 37.79→37.76 | 321.39→296.16 |
| 08 | 12.404→12.532 | 37.88→37.66 | 319.70→316.78 |
| 10（eligibility集計の最終軽量化前） | 13.074→12.667 | 39.85→36.65 | 319.20→328.73 |
| グラフ | 13.257→13.021 | 39.66→40.03 | 326.77→316.06 |

各8実行でFASTA・confidence・全tierのhashと177非時間report項目が一致。10の表は最終の判定軽量化前の参考値であり、その差を最終版の単独改善率と呼ばない。全体RAM削減を10単独へ帰属させない。

## 比較条件・再現性

- 基準はremote更新後の`7ffc716554ee7d10a29309726ee948901f64b70e`、root version 0.3.2。初回報告の`cdae89a`からの更新はCI・version・共通policyで、対象algorithmは同じ。
- Apple M2 Max、12 CPU、64GiB、macOS 27.0.1、Rust 1.99.1/aarch64、locked release、thin LTO、codegen-units=1、panic=abort。今回も古いtargetの実行fileを基準にせず、隔離copyから新規buildした。
- 公開DRR016127の固定100k/1Mペア、gzip、balanced、8threads。1Mは同accessionのscale-upであり、独立した生物学的holdoutではない。入力hash・command・binary hash・各run値は生JSONに記録する。
- E2EのwallはPythonの`time.perf_counter()`でtime wrapperを含む呼出全体を測る。最大RSSとprocess全worker合計のuser+sys CPU秒はmacOS `/usr/bin/time -l`から取得する。stage `_ms`はwallで、CPU秒ではない。
- 10のmicroはfinishをRust内部clockで測り、CPU秒はPython `resource.getrusage(RUSAGE_CHILDREN)`の実行前後差（time wrapperと子probeを含む）、RSSは`time -l`を使う。E2EのCPU記録より細かい精度であり、対象処理の範囲も異なる。
- 自分たちのbuild/測定は共通flockで直列化。外部ユーザーのCPU jobは停止せず、負荷変動が残る。小さな全体差は普遍的なspeedupと扱わない。RSSはallocatorやpage residencyにも依存する。
- sampleを付けた1M実行はprofile専用であり、before/afterの時間比較へ混ぜない。sleep中threadを含むsample件数をCPU百分率へ変換しない。

## 統合後の確認

100kの組み合わせ測定ではCPU秒が41.09→39.47（中央値3.94%減）となり、組別でも8.08%・3.12%・2.58%減った。wall中央値は14.324→15.336秒だが、組別変化は7.74%短縮・7.35%増・0.33%増と混在する。中央値同士の比と組別比の中央値は異なり、この結果から100k全体のwall短縮は主張しない。最大RSS中央値は364,445,696→353,648,640 B（2.96%減）だが1組は増えている。

1Mもwarmup各1回の後に3組測定した。

| 指標 | 基準→統合版の中央値 | 組ごとの変化 |
|---|---:|---|
| wall秒 | 112.646→104.846（6.92%減） | 0.06%・6.92%・5.39%短縮 |
| user+sys CPU秒 | 340.05→335.35（中央値比1.38%減） | 1.27%増・1.55%減・0.62%増 |
| 最大RSS B | 1,798,897,664→1,743,126,528（3.10%減） | 2.06%・10.91%・4.38%減 |

wall・RSSはこの3組で改善側だったが、CPUは2組で増えた。CPU組別比の中央値は0.62%増であり、中央値比の1.38%減を確定効果へ転用しない。別accession・別機械・cold-cacheの一般化も未検証。統合100k/1Mの全16実行で、各入力panel内の出力hash・177非時間項目が一致した。

追加CLI比較はk3/27/28/29/32/33/63、1/8threads、single/paired、plain/gzip、balanced、強制multi-chunkのkeep_temps、空・短い入力、無効k、壊れたFASTQの14caseで一致した。FASTA・GFA・confidence・tier・非時間report、失敗exit/stderr、保存したobs/aggの名前とbytesを比較した。counterのPID/nonce付き親directoryだけを呼出順へ正規化した。検証scriptのmin-len設定をk以上へ直した履歴とnonce正規化も保存し、製品不具合の修正と混同しない。

通常の`mintx 0.3.3 assemble --engine v2 --v2-balanced`からの100k出力も、新規standalone基準版と全hash・177項目で一致した。

`docs/testing.md`のdelivery entrypointはすべて成功した。

```sh
cargo fmt --all -- --check
cargo test --locked --workspace --all-targets  # 799 passed / 0 failed
cargo build --locked --release
python -m compileall -q bench
python -m unittest discover -s bench -p 'test_*.py'  # 1,191 run, OK (skip 1)
```

Pythonは3.11.17。追加で影響する4crateをrelease/all-targetsで実行し185 tests成功、standalone v2のlocked release buildも成功した。各改善は別commit（07 `ac76499`、08 `16cd146`、graph `b7998c9`、10 `d45ceac`）。4patchをfresh基準treeへ順に適用し、最終production sourceをbyte単位で再構成できることも確認した。

Pythonのskip 1件は実minimap2を使うstrand/junction fixtureだった。既存binaryは実行できないx86_64形式だったため、固定tag v2.28から一時的なarm64/SIMDe版をbuildし、**当該1件を別途実行して成功**した。古いMakefileのx86 compiler optionsは対応するSIMDe guardへ置き換えた。製品dependencyには加えず、build adapter・source/binary hash・互換性問題・不要になる条件を証拠へ記録した。

最終監査では、新しい全6 panel・48実行、535個のFASTA/GFA/confidence等の出力、15,040個の保持spill fileを再hashした。49回のbinary照合も成功し、元からあった無関係な画像・PPTX計13fileのhashを保った。公開先は`origin/main`、比較baseは`7ffc716554ee7d10a29309726ee948901f64b70e`、root versionは0.3.3。

生測定・各runのcommand/入力hash/binary hash、source hash、適用patch、独立レビュー、検査logは[統合検証の証拠](evidence/performance-adoption-2026-10-22/)に保存した。初回資料の欠落rawリンク2件も復元し、manifestを再生成して全digestを確認した。

初回の文献調査・10人の独立評価・棄却理由は[元報告](performance_ten_proposals_2026-10-22.md)に保存する。転写産物の採択・補正モデル・公開format・APIは変更せず、生物学的精度やSOTA比較の更新は主張しない。
