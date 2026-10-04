# Internal-gap threading の resource 点検

実験証拠の `work/`・machine-absolute pathはGit管理対象外のローカル／QNAP記録を指す。GitHubには元証拠を同梱していない。[保管先と現在の状態](sota_publication_status_2026-10-04.md)を参照。

Frozen v6 の biological on/off 比較と、on-mode の同一出力を保つ計算の最適化を分ける。
new API が長い exact read paths を返すと、evidence classes、phase windows、whole-path witness
が増える。heap allocation を減らすだけでは、この evidence 増加そのものを消さない。

## 固定 production のコスト

[thread_gaps.rs](../crates/mintx-evidence/src/thread_gaps.rs) は報告用 legacy span を旧 method で
計算し、その後新 method の unique hits を収集する。canonical stream と placement lookup が
二度走る。また、成功した gap ごとに伸びた `current.path` を `best` へ clone する。

solver は edge inspection を共有 per-read state cap に課金する。visited zero-storage alias の
再流入も課金し、全 terminal pairs を比較する処理はない。arena/frontier は state cap 内に保つ。
link では前後の k bases を二つの Vec に decode し、read walk でも必要 interval を Vec に
decode する。単一 positive successor の場合も epsilon 用 Vec/HashSets を作る。

byte comparison の作業量は state cap=M、read advance cap=B、k によって bounded である。
unitig 全長を decode していないため、長い terminal unitig の長さだけで walk memory が増えない。
現行の growing-best clone には成功 gap 数×path units のコピーが加わる。
これらは全 RNA input の time/RSS 改善を既に測定したという意味ではない。

`reverse_complement_bits` は現 frozen source で bitwise **O(1)** になっている。
odd k の palindrome 検査を省く候補は redundant constant work の削減である。
ACGT の odd-k reverse-complement palindrome は中間塩基が自己相補になれないため存在しない。
even-k の guard は維持する。

## 同じ output を保つ ignored shadow 検証

同じ 682 raw records、全 GFA adjacency、globally complete 897-key placement metadata を使用した。
input loading と output materialization/assertion を除き、new API 呼び出し直前/直後の Rust global
allocator events を数えた。current frozen kmer/cdbg source を直接 compile し、各候補へ同じ
rlibs を link した。compiler は rustc 1.99.0、aarch64、opt-level=3、debug-assertions=off。
各 variant を二度実行し、per-record allocation counters と全 output はそれぞれ完全一致した。

| variant | alloc calls | realloc calls | cumulative requested bytes |
|---|---:|---:|---:|
| frozen on-mode baseline | 315,204 | 29,980 | 27,232,435 |
| one stream + completed-segment selection | 306,519 | 29,756 | 24,737,091 |
| さらに sole positive-successor fast path | 283,197 | 29,756 | 23,368,867 |
| さらに odd-k palindrome short circuit | 283,197 | 29,756 | 23,368,867 |

最終候補は alloc calls が 10.15%、累積 requested bytes が 14.19% 小さい。
これは live/peak bytes や RSS、wall time の改善率ではない。
placement callback はこの cohort で 101,816→50,908 へ減る。
targeted table は production full placement table より小さいため、cache/timing を外挿しない。

全 682 records の path、read/unitig offset、全 ThreadGapStats が baseline と byte 同一であり、
各候補の 23 fixtures も通った。競合 positive routes、zero-storage unresolved、mismatch/N、
同一-unitig return、coordinate、walk/path budget、even-k palindrome の契約を維持する。
sole-successor fast path は next unitig が len>k の場合に限り、同じ overlap/budget checks と
trace flag を使う。zero-advance successor や複数 successor は既存 epsilon solver へ渡す。

[allocation summary と checksums](../work/sota-20261002/thread-prototype/allocation-summary.json)、
[ignored candidate patch](../work/sota-20261002/thread-prototype/optimization-candidate.patch)、
[baseline command](../work/sota-20261002/thread-prototype/run_current_source_baseline.sh)、
[variant command](../work/sota-20261002/thread-prototype/run_shadow_probe.sh) を保存した。
この shadow 検証の完了後、最終候補を v7 batch の production module へ適用した。
23 targeted tests が通り、formatted production API の全 682 output/profile は shadow と同一だった。
[v7 application summary](../work/sota-20261002/thread-prototype/summary-v7.json) に source SHA と検証を残した。
その後の固定v7の1M off/onは、各v6対照に対して全8出力と全非時間reportが一致した
（witness容量報告だけは新表現を反映する）。Linux ARMでも同じ8出力・非時間reportを
各Mac対照と照合した。reported witness容量はoffで60,474,624→30,911,248 bytes、
onで494,380,512→242,860,592 bytesに減った。これは約50.9%のindex容量減少であり、
process peak RSSの減少率ではない。並行機序runの時間から比較速度を主張しない。

## Low-k末端処理の対象選択

v9ではlow-k rescueのordinary terminal extensionに、最終mergeへ到達し得る対象だけを
渡す。候補vector、順序、元index、partition、競合による推定は保持する。
この延長が変更するのはsequenceとconfidenceのみで、tier、read/pair支持、unsupported
transitionsは不変である。従来のmergeが不変fieldで必ず拒否する候補と、全roundで
confidenceを増やしてもthresholdへ届かない候補はendpoint索引・更新の対象から外す。

confidence上限は従来と同じ0.02の反復加算で求め、乗算による丸め差を避ける。
非有限値・既存range外値は保守的に残す。adaptive high-kは別のmerge規則を持つため
全対象を維持する。全対象を省略する場合も最初のinput scanとI/O errorを保持する。

productionの11 fixturesは採用候補の全field、merge順序・重複counter、threshold到達、
shared endpoints、境界partition、後段paired-extensionのparent保存、high-k適用除外を
比較した。fixture内のindex容量減少は実RNAのRSS改善を示さない。固定v9の実入力で
全8出力・非時間reportの同一性と、反復A/Bのwall/RSSを別に検証した。

DRR016127 seed20260720の1M paired reads、Mac ARM、8 threads、全精度option offで、
各1warmupを除いた3測定をAB/BA/AB順で実行した。他のbuild/audit/assembly/evaluationを
全測定中停止した。8runすべてで全8出力・非時間reportは一致した。
wall中央値102.48→101.12秒（−1.33%）、RSS中央値2,017,689,600→2,006,056,960 bytes
（−0.58%）だが、範囲が重なり3組目は双方悪化するため、この入力で改善は確立していない。
外部assemblerや別inputとの資源優越も主張しない。
[比較報告](../work/sota-20261002/low-terminal-mask-ab-v9/result_report.md)と
[全run journal](../work/sota-20261002/low-terminal-mask-ab-v9/execution.json)を保存した。

## Witness index の増加は別に扱う

固定v9の全8出力・非時間reportを保つ28段階のMac memory observerで、raw legacy 1Mの
process peakは2,000,650,240 bytes、corrected primary evidence＋exact gapsは
5,562,417,152 bytesだった。後者のprimary候補生成終了時はcurrent RSS 3.943GB、
採用終了時は5.042GB（high-water 5.435GB）、abundance終了時は5.459GBだった。
候補を全体へ広げたpoolと、同時に再生成する保守的baselineの表現・寿命を調べる必要がある。
これは異なる精度設定の機序観測で、並行runの比較性能改善を示さない。
[固定source、ABI検証、各段階の容量・RSS](../work/sota-20261002/stage-rss-probe-v9/result_report.md)
を保存した。whole-path witnessを全nomination後、short phase supportをmaterialization後に
解放する変更と、low-k推論をprimary count/DBG解放後へ移す変更をwork内で検証している。

[PhaseIndex/WitnessIndex](../crates/mintx-infer/src/lib.rs) は evidence class と reverse path を
処理する。5 units を超える path は whole-path witnesses の対象になり、最大 64 units の prefix
trie を構築する。全 O(L²) substrings を展開する方式ではない。
new read paths が長くなると、この対象と distinct prefix nodes が増える。
各 witness node の transition Vec は header と spare capacity を持ち、reported memory は
node Vec capacity と transition Vec capacities を数える。build HashMap と allocator overhead
を含む peak RSS の値ではない。

実 100k の v6 on/off screen で witness nodes は 41,725→159,735、reported bytes は
6.83→26.92 MB、final sequences は 9407→10,735 へ変化した。これは biological mode 間の
差であり、上記 equivalent-output allocation 比較と混ぜない。
span が減った read も 2322 件あり、9 hypotheses の raw cohort loss0 を全 input へ外挿しない。

今後の候補は、終了後の transition capacity 縮小または compact adjacency、既存 support と
failure-link semantics を保つ builder layout、rank query の必要な末尾 63 tokens だけを渡す
呼出しである。終了後の shrink だけでは build 時の peak RSS が下がるとは限らない。
いずれも biological witness を落とさず、candidate/output の同一性を確認する必要がある。

## Final-fragment audit の比較対象と resource scope

[final fragment audit](final_fragment_validation.md) の v5 co-optimal enumeration は、
各 site の候補内 context と seed-derived bounded mapping model に限定される。
全 candidate vector を渡しても、同じ raw pair を他の候補へ競争的に再配置しない。
`compatible` はその局所モデルの証拠であり、全 candidate pool 上の unique assignment や
全 candidate の正しさの証明ではない。別候補内の同点・より低 edit 配置は未検査である。

全 pool を保持する posthoc raw-fragment 診断は、この未検査の competitor scope を別に
測る必要がある。query pair を固定し、full-read edit bound に対して必ず残る disjoint
exact seeds の dictionary を作り、全候補 FASTA を一度 stream する設計を検討中である。
候補の subsampling、occurrence prefix の打切り、未探索の同点配置は complete と扱わない。
closure、alignment cells、trace/joint alternatives と decoded bytes の cap 超過は unresolved
または明示的な run failure として残す。この診断は production pruning と resource claim
を行わず、69件の genome screen 座標は観測対象を選ぶ posthoc 診断に限る。

この query-driven 設計の [6-site bounded pilot](../work/sota-20261002/candidate-competition-pilot/result_report.md)
は全124,081候補を保持して完了した。最初の selected flank-syncmer queryで取得した23 pairsに
条件づけた全pool closureであり、raw1Mから全supporting pairsを取得した証明ではない。
18 pairsの fixed full-read / strict FR model内alternativesはcomplete、5は配置上限でunresolved、
1 siteはlocal query上限でunresolvedだった。局所支持0・global positive票0のままで、
cross-candidate critical-trace同値、trimmingの境界、未取得pairsは未検査として保存した。
decoded payload23,066,260 bytes、competition index payload866,048 bytes、local/competition DPは
100,260/152,131 cellsだった。これらはbounded work countsであり、RSSや比較性能の主張ではない。
