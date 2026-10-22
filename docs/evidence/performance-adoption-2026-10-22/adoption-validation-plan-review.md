# 有望3案の採用検証レビュー

対象baselineは `7ffc716554ee7d10a29309726ee948901f64b70e`。前回cdae89aの数値を新変更の対照には流用せず、同じtoolchain・release profile・入力SHA・設定でfresh buildする。本レビューは設計と既存source/資料のread-only確認で、build・測定・製品source変更・commitは行っていない。

## 共通の測定と判定

- 各案は直前の採用済み状態を対照とし、その案だけの差を検証する。binary SHA、commit/source差分、入力SHA、全引数、worker数を固定して保存。100kはmate1=100bp、mate2=102bp、1Mは拡大確認であって独立生物学的holdoutではない。
- 同一条件のwarmup後、AB/BAを交替して最低3組。wallとprocess CPU秒（user+system）、最大RSS、対象stage、allocationを別列で記録する。CPU秒は全Rust workerを含むprocess合計であり、8threadsで割らない。対象stageの既存`_ms`はInstantによるwall時間で、CPU時間とは呼ばない。必要なら同じ計測probeのprocess CPU差分を両側に加える。
- 外部負荷が残る場合、全工程wallの小差だけで採用を決めない。固定対象probeを5–7組測り、先後反転でも局所の改善が再現するか確認。CPU秒も周波数・cache競合の影響が残り、ノイズが消える指標ではない。
- wall中央値の比、組別短縮率、各範囲を併記する。単体倍率・allocation数・対象stageの改善を、全体速度や全体RSSの同率改善へ置き換えない。複数案の効果は加算しない。
- FASTA/confidence/tier SHAと全非時間report値の一致を確認する。意図したmemory診断値のみ変わる場合は、そのフィールドを事前に列挙する。出力・公開API・一時ファイル契約の相違は速度との交換条件にしない。

## 07: PlacementIndex容量事前確保

**採用条件は構築中allocation削減とAPI互換性。全工程RSS低下を必須の宣伝文句にしない。**

1. 予約最適化はiteratorが窓をemitする正のk（1..=MAX_K）に限定する。k=0/超過は予約0の旧Vec経路を保持する設計が最も狭い。k=0を新規assertや無条件empty indexへ変更することを、最適化に混ぜない。現在のiteratorはk=0の非空入力で算術へ進み、debug/releaseが同じ契約とは限らない。
2. k=0の空graph・空unitigと非空graph、k=1/2/27/32/33/63/64を旧実装と比較する。無効kの非空caseは既存panic/結果も比較対象とし、noopと決めつけない。必要ならdebug/release両方で境界を確認。予約計算のchecked加算・kより短いunitig・曖昧重複を維持する。
3. narrow/wide、窓数がVec容量境界の直前/一致/直後、重複が多い場合をprobeに含める。realloc消失、論理live allocation高水位が対照以下、完成indexのkey/metadata/slotsとbytesが同一であることを確認。allocator内部の一時copyは論理allocationだけでは測れないのでprobe RSSも併記する。

前回22.55–49.26%は構築probeの値であり、完成indexや全assemblyのRAM削減率ではない。補助metadata走査による明確なCPU回帰がなければ「索引構築時の余剰確保削減」として採用を判断できる。

## 08: 合法terminal位置だけのexact検索

**採用条件は検索集合の完全同値と対象計算量の削減。前回100kの8.29%全工程差を再利用しない。**

- L>=k>0で、合法開始位置はprefix `p<=M`、suffix `p>=max(0,L-k-M)`。slice終端はexclusiveなのでprefixは`min(L, M.saturating_add(k))`、suffix開始は`L.saturating_sub(k).saturating_sub(M)`。境界上のmarkerは保持し、その直外だけを除く。
- 両末端、L=k、短/空入力、M=0・L以上・usize::MAX、合法境界±1、同じmarkerの内外両方での反復を旧full-scan oracleと比較する。sample offset最大8個とそのdedupを維持し、同じ配列markerを持つ別sampleを新たにdedupしない。`min_matches=0`でも元処理は少なくとも1 marker hit後にtrueになるため、無条件trueのearly returnを入れない。private関数のk=0挙動も新たに変更しない。
- 長transcriptのmiss/suffix-hitだけでなく、短transcriptとprefix即hitのcontrolも測る。対象probe CPU/対象stageの削減が再現し、追加allocationがなく、実RNAの出力が一致すること。全体CPU/RSSに明確な回帰がなければ「terminal検索の局所最適化」として検討し、全体wallが不確かならその限界を明記する。

## 10: 単chunk aggregate往復省略

**現試作のままdefaultへ入れない。観測Vecと結果Vecの追加live overlapを解消できた設計だけ再評価する。**

- `clear`/`truncate`/`drain`はVec capacityを解放しない。入力Vecのlenだけを減らした説明や、不安定な全体RSS中央値だけではoverlap解消の証拠にならない。結果Vecが成長する間のlive allocation traceで、旧経路に対する追加高水位がなくなったことを示す。観測u64とKmerCountは要素size/alignmentが違うため、単純なraw-parts castでのallocation再利用は同値な安全策ではない。
- 最大chunk、all-uniqueキー、`min_count=1`で全件を出力するcaseを必須にする（default閾値だと全uniqueが棄却され、問題を隠し得る）。重複多・全棄却も加える。1workerと8workerで、旧8MB/worker相当の追加重なりが消えたか確認する。
- n=max_records−1/一致/+1、複数chunk、truncated 1–7byte tail、keep_temps=trueをcontrolにする。EOF確認でtailエラーを隠さず、spill/keep_tempsの既存aggregate bytesと残存契約を維持。count/quality/anchorの飽和加算・rescue閾値・整列順を旧経路と完全比較。非対象k29/32/63も維持する。
- finishのCPU/target-stage改善、論理aggregate read/writeの省略、全工程wall/RSSを別々に記録する。`temporary_bytes`は観測ファイル集計であり、`.agg`往復削減量を表さない。cache上の論理I/O省略を物理disk I/O削減量と呼ばない。

overlapを安全に解消できない場合は10を保留する。単にサイズ閾値で追加RAMを小さく抑えた場合は「解消」とせず、別の明示されたresource tradeoffとして判断する。

## Delivery確認

採用する案ごとに意味の狭いcommitとし、最終状態は[docs/testing.md](/opt/benchmark/user/repos/mintx/docs/testing.md)の5コマンド（fmt、全Rust workspace/all-targets、locked release、Python compileall、全Python unittest）を通す。限定crateテストだけではdelivery完了としない。以前の786件等の件数は実測した現suiteの件数へ更新する。commit/pushと最終資料の更新は親担当。
