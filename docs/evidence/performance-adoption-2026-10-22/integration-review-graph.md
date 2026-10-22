# Committed graph refinement: final independent static review

2026-10-22。`7ffc716`対`b7998c9d28ca874132eb7d1593b93d76e80a712a`のproduction差分と新規475行の`lookup_refinement_tests.rs`をread-only監査。**actionable correctness findingなし。** 製品・試作ソース変更、commit、heavy jobsは行っていない。

- **Outer traversal / reverse marks:** state順・base 0..4順は元と同じ。outgoing maskは不変graphからの値なのでloop開始時のsnapshotでよい。usedは各baseで読み直しており、直前walkによるreverse arcのmarkを取り逃がさない。usedを先に見る変更は純粋なlookupの省略だけで、処理するarcは同じ。
- **Passed successor:** productionのfirst_nextは直前の同一graph.successor結果。linear stepのnext_stateも元のiteratorが返して捨てていた値。walk中はgraph不変で、used確認をmark前に維持するため、cached nextを使っても訪問node列・終点・cycle停止条件は変わらない。すでにusedのfirst arcの場合も、元と同じ未延長Walkを返す。
- **Inconsistent masks / missing targets:** outer loopはmask bitがあってもsuccessor=Noneならskip。linear walkもsuccessors iteratorのmissing-target filteringを維持。weak-tipはmaskのcount_onesに置換せず実際にresolveされた最初の2件を調べ、0/1/2件以上の判定を元Vecと同じにする。2件目の確認はtrusted/merge到達の採択より前なので、branchを誤って受理しない。
- **Floating point and ordering:** add_walk、reverse canonicalization、sequence dedup、coverage/qualityの整数foldとf32変換を変更していない。同じnode列が同じ順序で作られるため、集約順・unitig ID・float bitsを維持する。

## Frozen testsの妥当性

frozen_compact_unitigs/frozen_walk_unitig/frozen_attached_weak_tip/frozen_prune_weak_tips/frozen_unitig_graphは、元のsuccessor再計算・Vec uniqueness条件・2走査の順序を保持している。共有するadd_walk/mark_arc_and_reverse等は当該commitで変更されていない。

比較はpacked words/base_len、全unitig metadataとfloatのto_bits、両向き配列、successor/predecessor列、GFA bytes、prune stats・nodes・lookup slotsまで含む。private walkはalready-used first arcとpremarked reverse patternsも照合する。k=3/5/27/32/33/63、thread1/4、observed edge pruning、random branch、empty/isolated/self-loop/cycle/palindrome、length/trust/protected-key境界を含む。特に「mask上のdegree=2だがresolveされるsuccessor=1」のfixtureとdangling masksのfixtureが、誤ったout_degree-only最適化を検出する構成になっている。

テスト実行結果と100kの段階時間は親・実装担当のevidenceによる。今回再測定していない。unitig段階短縮と全体CPUの不確定性を区別する親の評価に整合する。

## Reviewed commit fingerprints

- `crates/mintx-cdbg/src/lib.rs`: `b8679b4879be3b49b195b48e8eed93c557f2976a8b32ec08d2a01a01cdd7b3c9`
- `crates/mintx-cdbg/src/lookup_refinement_tests.rs`: `15c36479f62a3ee3718b5c1643567f279a37abdba28e5ded2d3bc4779f8c1892`
