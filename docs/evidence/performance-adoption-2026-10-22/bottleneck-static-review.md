# CPU/RAMボトルネックの静的レビュー

2026-10-22。原repoはread-onlyで調査し、ソース変更・commit・CPU-heavy測定は行っていない。親が別途取得する実CPU profileで優先順位を確定するための候補であり、以下の静的な重複処理の存在から全工程の速度改善を確定してはいけない。

## 1. compactionの同じsuccessor/node lookupを再計算している

対象は`crates/mintx-cdbg/src/lib.rs`の`compact_unitigs`（1075付近）、`walk_unitig`（1128付近）、`BidirectedGraph::successors/successor/node_index`（245–299付近）。

静的に確認できる重複:

1. `compact_unitigs`の2つの外側ループは`for (base, _) in graph.successors(state)`で得たnext stateを捨てる。`walk_unitig`は冒頭で同じ`graph.successor(state,base)`を呼び直す。
2. linear walkでは末尾の`graph.successors(state).next()`が`(next_base,next_state)`を計算するが、next stateを捨て、次周回冒頭で同じsuccessorを再計算する。graphはwalk中に変化しない。
3. `compact_unitigs`第2走査は多くのarcが既にusedであるにもかかわらず、`successors`がnode lookupを行った後に`used[state]`で捨てる。第1走査にも同じ順序がある。

`successor`はoriented bits、canonical key、hash-table probingを行う。特にnode配列が大きい場合、無駄なlookupはRAMへのランダム参照を伴う。ただし、その比率と全工程への寄与はprofileで確認が必要。

### exact outputを維持する最小修正

private `walk_unitig`に外側で計算済みのfirst next stateを渡し、各周回でも`successors(...).next()`のnext stateを次周回へcarryする。外側ループはbaseの昇順0..4を保ったまま、maskと現在の`used[state]`を先に判定し、未使用のarcだけ`successor`をresolveする。見つからないsuccessorは従来と同じくskipする。

```text
for base in 0..4:
    if base not in out_mask OR current used[state] includes base:
        continue
    next = successor(state, base) or continue
    walk(state, base, known_next=next)
```

**used maskは各baseで再確認する必要がある。** 一度計算したunused maskだけに依存して元の動的チェックを消すと、先行walkがreverse arcをmarkした場合に古いmaskを使ってしまう。graphのout_maskは不変だがusedはwalkで変わる。

この修正はstate/base訪問順、reverse arcのmark順、walkのnode列・seq、canonical orientationの選択、unitig ID、coverage/qualityの和の順序を変える必要がない。浮動小数点の集約順も変更しない。大規模なsuccessor cache配列は追加不要で、追加RAMはscalarなnext stateだけ。

profile対象は`compact_unitigs`, `walk_unitig`, `BidirectedGraph::successor`, `node_index`。stage値の`graph_unitig_ms`だけを見ないこと。balancedでは`build_accumulated_low_k_proposals`内でもlow-kの`prune_weak_tips`と`UnitigGraph::build`が実行されるため、`graph_accumulated_proposal_ms`にも同じ関数群の費用が入る。

## 2. weak-tip walkの各stepでsuccessor Vecを一時確保している

対象は同ファイル`attached_weak_tip`（452–483付近）。各stepで`self.successors(state).collect::<Vec<_>>()`を作るが、後続コードは「successorがちょうど1個か」とその1個のstateだけを使う。0個または2個以上なら即rejectする。

### exact outputを維持する最小修正

iteratorを保持して最初の2件だけを調べる。

```text
successors = self.successors(state)
first = successors.next() or reject
if successors.next().is_some():
    reject
next = first.state
```

0個・1個・2個以上という判定、各stepで選ぶnext、trusted count/mergeへの到達条件、canonical-node cycle検出、max_tip_kmers上限、protected-key処理とcandidate_tips統計を保つ。追加配列や依存は不要。2個以上のbranchでは不要な3・4件目のlookupも避けられる。

HashSetのcycle検出はこの最小修正では維持する。balancedの上限16だけを見て全設定を`path.contains`へ変えると、ユーザーが大きな上限を指定した場合に二乗時間へ変わるので、今回の低リスクな修正と混ぜない。

profile対象は`attached_weak_tip`のself/call-treeとallocatorのstack。`prune_weak_tips`全体には、削除後の`rebuild_lookup_index`と`build_edges`も含まれる。`graph_weak_tip_ms`が大きくても、上の短命Vecが主因とは限らない。allocatorの寄与が小さければ、この案の全工程効果も小さい。

## 検証と採否

まず実profileで上記call treeの寄与を確認する。特に案1はRAM cache missを伴う重複lookupの除去なので、候補の中で優先して測る理由がある。現段階の速度・RSS削減率は未測定。

修正する場合は既存のlinear compaction、branch/cycle/isolated graph、bidirected links、weak-tip pruningとprotected-keyテストを含む`cargo test --locked -p mintx-cdbg --all-targets`を実行する。元アルゴリズムとの比較ではFASTAだけでなく、unitig列・endpoint state・coverage/quality・successor/predecessor列とweak-tip statsを比較する。最後にbalanced 100k/1Mの同一設定でFASTA/confidence/tier SHAと非timing reportを確認し、交互反復でwall/RSSを測定してから採否を決める。public APIやfile formatを変える必要はない。

監査snapshot: HEAD `7ffc716554ee7d10a29309726ee948901f64b70e`。cdbg source SHA-256 `ae7f79f214245b9e25da3a6ce0166f8a6d6a4a3a51d0a6bb868a96b46adba451`。このsnapshot以降の本体修正は未レビュー。
