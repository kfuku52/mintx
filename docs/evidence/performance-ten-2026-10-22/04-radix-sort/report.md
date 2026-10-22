# 案04: packed u64観測のradix sort

**判定: 棄却。この8-bit LSD radix試作は採用しない。** 一様乱数では速くなるが、実RNAのk-mer観測では整列そのものが2倍以上遅くなる。実データ全工程の小幅な中央値差から、改善があったとは判断しない。

## 仮説と試作

`crates/mintx-kmer/src/lib.rs` の `finish_compact_narrow_bucket` は、k<=28の観測を `u64` に詰めて `sort_unstable` で整列する。比較を使わないradix sortなら、この区間を短縮できるという仮説を試した。専用コピーでこの呼出しだけを8-bit単位・8passのLSD radixへ置換した。count/quality/anchorの集約、閾値、spill、keep-temps、k>=29の処理は変更していない。

元の比較ソートはその場で処理する。試作は観測数と同じ長さの補助`u64`配列を持つため、1M観測のchunkなら1workerあたり8MB、8workers同時なら最大64MBを追加する。補助配列もchunk内の観測数で制限するが、同じメモリ上限の実装ではない。

Axtmannらの[整列アルゴリズム研究](https://arxiv.org/abs/2009.13569)は、入力分布とメモリ配置を含む広い比較が必要なことを示している。本試作は同論文のin-place実装そのものではない。[Rustの標準ソート](https://doc.rust-lang.org/std/primitive.slice.html#method.sort_unstable)が既整列入力に適応することも比較時に考慮した。その他の文献と適用範囲は[sources.md](sources.md)を参照。

## 整列単体の結果

Rust 1.99.1 / aarch64-apple-darwin、`rustc -O`。各入力ごとにwarmup1組を捨て、実行順を反転しながら5組を計測した。表は中央値。各実行で、標準ソートによる独立oracleと**全要素が一致**することをassertしている。

| 入力 | 観測数 | 標準ソート ms | radix ms | 評価 |
|---|---:|---:|---:|---|
| 一様・packed k27相当 | 262,144 | 2.809 | 2.291 | 18.4%短縮 |
| 一様・packed k27相当 | 1,000,000 | 12.505 | 9.985 | 20.1%短縮 |
| 重複多・packed k27相当 | 262,144 | 2.818 | 5.638 | 約2.00倍の時間 |
| 重複多・packed k27相当 | 1,000,000 | 11.828 | 22.413 | 約1.89倍の時間 |
| 既整列 | 1,000,000 | 0.323 | 10.290 | 約31.9倍の時間 |
| 逆順 | 1,000,000 | 0.466 | 10.044 | 約21.5倍の時間 |

実RNAは、固定DRR016127 100kペアpanelのread-1全100,000件から、変更していないcounterでk27・64bucketの観測を作成した。結果を見て選ばず、bucket 0/1/7/31を測った。

| 実bucket | 観測数 | 標準ソート ms | radix ms | 時間比 |
|---|---:|---:|---:|---:|
| 0 | 118,771 | 1.057 | 2.335 | 2.21倍 |
| 1 | 119,227 | 1.053 | 2.308 | 2.19倍 |
| 7 | 114,576 | 1.019 | 2.198 | 2.16倍 |
| 31 | 116,160 | 1.029 | 2.210 | 2.15倍 |

4bucketともbaseline/candidateの全測定範囲が分離した。補助配列に対応して、単体RSSは約0.9–1.0MB増加した。生測定は`micro-raw.json`と`real-micro-raw.json`、集計はそれぞれ`*-summary.json`に保持した。実bucketの入力SHA256も保存している。

## 実RNA100kペア・全工程

同一revision `cdae89a3aa56bc2cda92ac84e33de74808d9d3a1`、fresh release build、standalone `mintx-v2 --balanced --threads 8`。warmup1組と、順番を反転する3測定組。wallは外側の経過時間、RSSはmacOS `/usr/bin/time -l`、値は中央値。親が通常CLI balancedとのFASTA/confidence/tier一致を別途確認している。

| 指標 | baseline | radix候補 | 観測差 |
|---|---:|---:|---:|
| wall秒 | 13.796 | 13.398 | 2.88%減 |
| wall最小–最大秒 | 13.674–14.407 | 13.142–14.645 | 範囲が重なる |
| peak RSS bytes | 335,036,416 | 344,342,528 | 2.78%増 |
| initial finish ms | 478 | 487 | 1.9%増 |
| low correction finish ms | 270 | 260 | 3.7%減 |
| primary correction finish ms | 277 | 295 | 6.5%増 |

3組のwall短縮率は **−1.65%、+3.89%、+2.88%**。変更対象のfinish区間には一貫した改善がなく、変更していないingestやgraphにも変動がある。外部CPUジョブが稼働しており、我々の測定・buildを共通lockで直列化しても、その負荷は除外できない。したがって、wall中央値の2.88%差をradixの速度改善とは認定しない。RSSも組ごとのbaseline変動があるが、構造的には補助メモリが増える変更である。

全8runで主FASTA・confidence TSV・全tier FASTAのSHA256は完全一致し、時間以外のreport値も全て一致した。`ab100k/raw.json`に入力・実行binary・出力のSHA、コマンド、stage値を保存している。

## 検証と適用判断

- `cargo test --locked -p mintx-kmer`: **18件通過**。追加のdifferential testは空列から16,385要素まで8サイズ×5分布で、full-width u64・重複・既整列・逆順・全値同一を標準ソートと比較した。
- `cargo fmt --all -- --check`: 通過。
- 全工程の出力と非時間report値: 完全一致。
- 1M全工程、Linux/x86、別生物panel: 未実施。実bucketで明確に退行したため、本試作のpromotionに向けた追加測定は行わない。

棄却するのは今回の単純なout-of-place LSD置換であり、in-place、適応型、SIMDなど全てのradix方式の可能性を否定する結果ではない。ただし別方式を提案する場合も、実bucket・重複分布・追加メモリを含めて改めて比較する必要がある。

[試作patch](candidate.patch)、[機械可読結果](result.json)、[再現手順](reproduce.md)、整列/観測収集のソースを同じディレクトリに保存した。製品ソースは変更していない。
