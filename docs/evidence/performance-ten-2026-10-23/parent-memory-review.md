# 統合8案の100k RSS増に対する独立source review

2026-10-23。対象は統合01/02/03/04/05/06/07/10。08/09は統合対象外。既存source差分、既存測定JSONと `time -l` ログだけを確認した。追加測定/build/tests/production編集は行わず、進行中の1M結果も待っていない。

**結論: 100kで観測したpeak RSS増は未解決。** measured medianは308,346,880→343,457,792 bytes、+35,110,912 bytes / **+11.39%**。全3 measured pairsでcandidateが高い。sourceからは新しい入力比例の保持buffer/cache、保持capacityの既知の増大、新しい無制限growthは見つからなかったが、これをRSS無退行の証明とはしない。追加した固定stack等だけで35 MBを説明したとは判断できず、原因は不明である。外部負荷、allocator、fragmentation等を原因と認定する証拠はない。

## 既存RSS観測の照合

`combined-ab100k/raw.json` の8 runすべてについて、rss_bytesが各runの `stderr-time.txt` のmaximum resident set sizeと一致することを確認した。現在のcandidate release binary SHA-256もrawの `77b61d349b6d20119215bc95fd3f3160ad3c79f9f5e1ba044439f1a5644477d4` と一致する。以下はwarmupを除外し、MB=1,000,000 bytesで表示する。

| measured pair | baseline RSS MB | combined RSS MB | 増分 MB | 増分率 |
|---|---:|---:|---:|---:|
| 1 | 308.347 | 343.458 | +35.111 | +11.39% |
| 2 | 348.504 | 350.945 | +2.441 | +0.70% |
| 3 | 306.889 | 343.409 | +36.520 | +11.90% |

同じcombined panel内でbaselineのrangeは41.615 MB。過去の同一baseline binary SHA、同じreal100k/k27/8 threads/`--balanced`/追加flagなしの既存測定も確認した。flag、k/threads report、binary hash、timeログのRSSを照合した。

| 既存panelのbaseline | measured RSS MB（3 runs） |
|---|---|
| 02-bridge/ab100k | 350.388, 369.492, 316.522 |
| 03-reader/ab100k | 345.752, 306.086, 366.019 |
| 08-placement/ab100k | 312.918, 347.849, 310.559 |
| combined-ab100k | 308.347, 348.504, 306.889 |

12 measured baseline runsの既存rangeは306.086–369.492 MB（span 63.406 MB）。これは同一binaryのRSSが一定でなかったという観測である。combined candidate値がこの歴史的rangeに入ることを理由に、直近の全3 pair増や+11.39% medianを棄却しない。過去panel間では実行時の外部環境が異なり、pooled rangeは対照実験や原因特定ではない。

combined100kのCPU median6.46%減、出力hash/177非時間report一致はRSS退行の反証ではない。wallもmixed pairのため一般的な改善は未確定であり、CPU・wall・RSSを独立に報告する。

## 各変更のlive allocation / stack / 保持capacity

| 案とsource根拠 | 追加・削減とscope | 確認できない点 |
|---|---|---|
| **01 scoring loop** `crates/mintx-kmer/src/lib.rs:225` | `windows`、`coverage_delta`、`corrections`、返却sequenceのVecは元のまま。既存3要素ranked arrayを全alternativeのaccumulatorとして使い、入力比例bufferを追加しない。増えるのはmask等の局所scalarのlive範囲だけ | 実productionのregister allocation/stack frameは今回測定していない |
| **02 bounded bridge** `crates/mintx-evidence/src/lib.rs:1399` | short hopではHashSet allocationを削除し、元から存在するpathを読む。long hopでは同じHashSetをOptionで保持する。path/solutions、列挙順、再帰depth制限は同じ。追加branch/Option状態は固定局所領域で、新しいvisited Vec等はない | exact frame/paddingは不明。再帰frameごとの小さなcompiler上の変化はあり得るが、新しい再帰や深さ増加はない |
| **03 borrowed line buffer** `crates/mintx-io/src/lib.rs:42,87,109,172` | Readerのfieldsは同じ。元から保持するStringをtruncateして直接appendし、seq/qual行の一時Stringを除く。clear/truncateはcapacityを縮めず、既存line bufferの最大行capacity保持は両版にある。header所有のcloneは残し、record/seq/qualの保持形式・capacity方針は同じ | allocationの削減からprocess resident peakの単調減少は導けない |
| **04 observed cache** `crates/mintx-cdbg/src/lib.rs:109` | 既存previous tupleへlookup resultのOptionを加えるだけ。局所stateとscalarが増えるが、slots/edgesのallocationやstruct fieldsは変更しない | combined100kは全run `observed_edges=false`。追加stateはoptional ingestion時のものなので、このdefault panelで新たな観測edge bufferを保持したとは説明できない。正確な局所layoutは未測定 |
| **05 in-place canonical** `crates/mintx-evidence/src/lib.rs:936,956` | 一時reverse Vecを除く。新classのみshrink_to_fitしてから既存と同じclass_index用cloneとclass pathを格納する。単純in-place案で増え得たspare capacityを放置する版ではない。class数、path内容、indexの保存構造は変更しない | shrinkはreallocを行い得る。実際のrealloc一時領域、allocator bookkeeping、process RSSは計測していない。既存real probeのpath capacity節約はtotal RSSではない |
| **06 singleton contains** `crates/mintx-infer/src/lib.rs:3927` | forward miss後のlen1だけ、reverse Vecを作らずscalar reverseをcontainsへ渡す。len>1のVecとscanは従来どおり。保持cacheや新しいallocationはない | source上の一時allocation除去以外のresident変化は未帰属 |
| **07 narrow terminal keys** `crates/mintx-v2/src/lib.rs:2633,2642,2681` | 1本のVecをNarrow/Wide enumにする。enum discriminator/paddingは固定のindex本体増分。raw `(u128, IndexedEnd)` Vec、ends/ranges/slots、push数は維持。key Vecはk<=32でu64、wideはu128のまま。両Vecを同時保持する構造ではない。indexはterminal stageの局所値 | enum本体増分のexact bytesとproduction frameは今回測定しない。heap payload削減はallocator内RSSの保証ではない。key buffer以外の大きなretained allocation増はsourceにない |
| **10 fixed quality queue** `crates/mintx-kmer/src/lib.rs:375,423` | 結果Vecの長さ/保持は同じ。k1..63でheap queueの代わりにpositions512 + qualities64 + head/tail16 = **592 bytesの固定局所ring**。read長でgrowせず、関数外へescape/保持しない。k0/>63は従来queue経路。ingest本体への試作共用は統合されていない | 既存10 microのarm64 frameは176→752 bytes（+576）。これはproduction全callerのexact frameやRSS測定ではない。固定stack増をゼロと扱わない |

10の呼出は `crates/mintx-v2/src/correction.rs:52` のprepare、およびkmerの `ingest_excluding` 経由。correctionは既存のworker_count=threads−2（同file:125）で、8 threadsなら同時6 workersのring payloadは3,552 bytes。各呼出で追加frameを永久保存する構造はなく、再帰もない。frame +576という既存microの値を6倍してもkilobyte単位の差であり、これだけを35 MB peak増の説明に使わない。逆に、productionのstack resident pagesがこの単純和どおりだとも断定しない。

既存bounded queuesの上限も変更されていない。同correction.rsではbatch512、各worker入力channel容量2、出力channel容量worker_count×2。統合差分はthread数、queue上限、batch sizeを増やしていない。既存の並列buffer/中間dataの実際の同時live量が両runで同一だったことまでは証明していない。

追加したtest modulesとoracleはcfg(test)のため、release assemblyの保持dataには含まれない。今回除外した08 placementのstack/heap実装と09 exact-set sentinelも統合差分に含まれない。

## 残る不確実性

- `time -l` はprocess全体のhigh-water RSSであり、どのstage/時刻のpeakか、live heap・freed/reserved heap・thread stack・その他resident pagesの内訳を与えない。rawの177非時間field一致も、それらの時系列やcapacity peakの一致までは示さない。
- source上でinput比例の追加retained bufferが見つからないことと、RSSが増えないことは別である。今回の監査だけから候補のRSS増をmeasurement noise、外部負荷、allocator retention、fragmentation、OS挙動のいずれかへ帰属することはできない。
- 現在の証拠は100kでのCPU改善とRSS増のtradeoffを示す。1M結果が未完了の段階でglobal RAM利益・無退行を確定しない。追加測定や採否は親担当が判断する。本監査では新しい計測を要求・実施せず、原因不明という境界を残す。

## source snapshot

本監査で読んだsourceのSHA-256。compiled binaryとsourceの対応を新たにrebuildで再証明したものではなく、読取対象の識別用である。

| Source | SHA-256 |
|---|---|
| mintx-kmer/src/lib.rs | `ea509858533b71414427bd222173a7dfd13c695f7031d02b8251a140612740f8` |
| mintx-evidence/src/lib.rs | `133fa1713951059c92dc923ab98b0a312815e6e147424fa08f41087a2927d025` |
| mintx-cdbg/src/lib.rs | `ddc71a316aabfb658976443d7f4599079d333b0a39347530c785ced1a8f5dfda` |
| mintx-io/src/lib.rs | `e56ca39cfc5531eadfa429c6ceac28f98ae42763f979b114e96d4b339add8a0d` |
| mintx-infer/src/lib.rs | `48aa284f939c4982b3e07fde46ba433a1f30d61a8868db8bb63dc4909f5deb86` |
| mintx-v2/src/lib.rs | `4a91ce5ce415b9a006828b887bd42fd49203b26d5ddc213404971b136f463124` |
| mintx-v2/src/correction.rs | `66167bf3c43154f1d2374f6380d60da0e161eb0c42a84bbeb91f9bda1e84cbf7` |
