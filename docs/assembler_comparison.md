# Mintx v3と他のRNA-seqアセンブラの違い

**closed syncmerはv2でリード検索用の索引に、v3で組み立てグラフの頂点に採用した。**
旧版v2では[リード索引](https://github.com/kfuku52/mintx/blob/ecc4232ed84b7114eeeb492aab9426f96594162f/docs/cycle1005_queryable_local_refinement.md)を使って、
選んだk-merからリードペアのIDを引いていた。v3ではリード上で連続して選ばれたk-mer同士を辺で結ぶ。

## グラフと経路の選び方

ペアエンドのショートリードを参照なしで組み立てる場合を比較する。

| 手法 | グラフの作り方 | 分岐での経路選択 |
|---|---|---|
| [Mintx v3](v3.md#how-paths-are-selected) | closed syncmerを頂点とし、リード上で観測した遷移を記録 | 同じ断片が通った区間の組を数え、長い区間から両方向へ延長 |
| [Mintx v2 balanced（旧版）](https://github.com/kfuku52/mintx/blob/ecc4232ed84b7114eeeb492aab9426f96594162f/docs/v2-architecture.md) | 全k-merを外部集計し、品質と頻度を考慮してde Bruijnグラフを構築・圧縮 | リードとペアをグラフに通して候補を絞り、小さいkでも再探索 |
| [rnaSPAdes](https://pmc.ncbi.nlm.nih.gov/articles/PMC6736328/) | 複数のkを使い、RNA向けにグラフを簡略化 | 改良版exSPAnderでペアの支持を評価し、複数の延長先を許す |
| [Trinity](https://pmc.ncbi.nlm.nih.gov/articles/PMC3571712/) | Inchwormでコンティグを作り、Chrysalisで関連するものをまとめて群ごとにグラフを構築 | Butterflyでリードとペアが支持する経路を復元 |
| [TransLiG](https://pmc.ncbi.nlm.nih.gov/articles/PMC6480747/) | スプライシンググラフの辺を次のグラフの頂点にする操作を反復 | 深度とペア情報から、各分岐の入口と出口の組を最適化 |
| [RNA-Bloom](https://pmc.ncbi.nlm.nih.gov/articles/PMC7462077/) | Bloomフィルタにk-merを格納し、ペアから断片を復元 | 離れた位置のk-merの組を手がかりに断片を延長 |

## closed syncmerの由来

[Edgar（2021）](https://peerj.com/articles/10805/)が定義した選択規則の一つ。
[v3では](../crates/mintx-v3/src/graph/prepare.rs) `s = k − 8` とし、例えばkが25なら、
内部の9個の17-merにスコアを付ける。先頭か末尾が最小なら、その25-merを選ぶ。
[Mintxの実装](../crates/mintx-kmer/src/syncmer.rs)では、逆相補鎖でも対応する位置が選ばれるように、端が同点で最小の場合も採用する。

- **Mintx内の経緯**　v2の索引に導入（`5cc9c76d`）後、位置と向きを渡せるようにし（`9e96c83f`）、v3のグラフ構築に再利用した（`68f621f4`）。
- **先行例**　[Verkkoで使われるMBG](https://pmc.ncbi.nlm.nih.gov/articles/PMC10427740/)も、長い高精度リードからclosed syncmerで疎なグラフを作る。MintxがMBGを直接参考にしたという記録は確認できない。
- **記録に残る着想元**　[TransLiGを参考にしたのは分岐の処理](v3_paired_flanks_2026-12-20.md#接続を許す条件)。v3では通常の延長が止まったときに、入口と出口の組を複数の断片が一貫して支持するかを局所的に調べる。

## Mintx v3の新規性の候補

**ショートリードRNA-seqのde novoアセンブリで、closed syncmerによる疎なグラフと、断片の支持に基づく経路の復元・選別を組み合わせた点**が新規性の候補となる。

1. グラフを圧縮しても、同じ断片が分岐の前後で通った区間の組を残す。共有エクソンを通る複数の経路を、この組み合わせから復元する。
2. [短い経路の末端を越える断片](v3_weak_tails_2026-12-20.md)を調べ、途中で切れた可能性の高い出力を抑える。その経路が使った枝も再探索し、別の転写産物の延長に使えるようにする。

ゲノム向けにはMBGや[Oatk](https://pmc.ncbi.nlm.nih.gov/articles/PMC12329965/)に先例がある。
転写産物向けの[Isomoira](https://github.com/mahmudsami/isomoira/blob/9446c4810391b68cc64d13d8f215e419b4c20661/README.md)はロングリードのクラスタリングに[open syncmer](https://github.com/mahmudsami/isomoira/blob/9446c4810391b68cc64d13d8f215e419b4c20661/src/seeds/syncmer.rs#L14-L16)を使う。
調査した論文と公開実装では上記の組み合わせを使う他の手法を確認できなかったが、世界初とは断定しない。
各処理がどれだけ効くかは、[多生物種の比較計画](v3_multispecies_plan.md)で個別に検証する。
