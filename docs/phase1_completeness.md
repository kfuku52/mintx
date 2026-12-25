# 500 万ペアでの転写産物復元と保存マーカーの検出

[Phase 1](phase1.md) の公開 RNA-seq を各種 500 万ペアずつ使った。**全出力**の表では Mintx 0.3.11（v3）、TransLiG 1.3、rnaSPAdes 4.3.0、RNA-Bloom 2.0.1 を比較する。**代表・最長配列**の表では、同じアセンブリから配列を選んだ後の結果を比較する。選び方は手法ごとに異なる。F1 は参照転写産物の復元、C は保存マーカーの検出を評価する。

<!-- results -->
**2026-12-25 20:34:17 JST**　全出力 24 件、Mintx 代表 6 件、最長配列の集合 12 件を採点した。両集計とも 4 法の全出力が揃った 6 種を使う。

## 6 種の集計

一致・出力・削減数・部分は合計。削減率は親の全出力の合計に対する削減数の割合。その他の割合、秒、RSS は各種を等しく重み付けした算術平均。

### 全出力

|手法|F1 90 %|F1 95 %|一致|出力|部分|キメラ候補 %|適正対 %|秒|群 RSS GiB|C %|S %|D %|F %|M %|
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|Mintx|11.11|5.89|18905|229780|77282|0.43|90.54|30.52|0.91|68.80|40.40|28.40|15.07|16.13|
|TransLiG|10.87|5.78|12825|121887|36107|8.38|88.12|2584.10|9.84|67.73|48.40|19.33|14.13|18.13|
|rnaSPAdes|9.55|4.89|15434|216648|67175|0.63|90.69|763.33|2.93|66.93|59.33|7.60|16.27|16.80|
|RNA-Bloom|9.07|5.00|15890|233260|99503|0.91|91.68|701.08|3.39|64.53|40.27|24.27|15.33|20.13|

### 代表・最長配列

|手法|F1 90 %|F1 95 %|一致|出力|削減数|削減率 %|部分|キメラ候補 %|C %|S %|D %|F %|M %|
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|Mintx 代表|12.22|6.38|16481|164947|64833|28.22|61822|0.36|68.40|65.20|3.20|15.07|16.53|
|TransLiG グラフ最長|10.59|5.63|11466|108409|13478|11.06|34327|8.40|66.40|52.93|13.47|14.93|18.67|
|rnaSPAdes 最長|9.32|4.75|14605|210066|6582|3.04|66322|0.48|65.20|62.67|2.53|17.33|17.47|

選択後は 3 法とも一致数と C が低下した。全出力に対する平均 F1 90 の変化は Mintx 代表で +1.10 ポイント、TransLiG グラフ最長で -0.28 ポイント、rnaSPAdes 最長で -0.23 ポイント。Mintx では一致数が 2,424 件減ったが、F1 の分母に入る出力数も 64,833 件減った。

## 種別の結果

C〜M はマーカー数（全 125 個に対する %）。† は参照配列との比較が探索的な種。削減数・削減率は同じ種・同じ手法の全出力を基準とする。

### 全出力

|種|Run|手法|F1 90 %|F1 95 %|一致|出力|部分|キメラ候補 %|適正対 %|秒|群 RSS GiB|C|S|D|F|M|
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|イネ（*Oryza sativa*）|SRR12023559|Mintx|23.68|14.43|9151|52435|17134|0.26|96.36|15.40|0.83|113 (90.4)|56 (44.8)|57 (45.6)|7 (5.6)|5 (4.0)|
|イネ（*Oryza sativa*）|SRR12023559|TransLiG|22.60|13.46|6192|29936|9195|9.70|92.47|3156.39|9.66|111 (88.8)|63 (50.4)|48 (38.4)|7 (5.6)|7 (5.6)|
|イネ（*Oryza sativa*）|SRR12023559|rnaSPAdes|20.52|12.29|7274|46038|16090|0.90|96.31|650.80|2.56|111 (88.8)|81 (64.8)|30 (24.0)|7 (5.6)|7 (5.6)|
|イネ（*Oryza sativa*）|SRR12023559|RNA-Bloom|17.42|10.38|7120|56892|26728|1.27|95.99|549.45|3.48|111 (88.8)|57 (45.6)|54 (43.2)|7 (5.6)|7 (5.6)|
|*Chlamydomonas reinhardtii*|SRR8306012†|Mintx|7.41|5.04|1615|35143|19819|0.89|88.89|53.32|1.42|39 (31.2)|36 (28.8)|3 (2.4)|32 (25.6)|54 (43.2)|
|*Chlamydomonas reinhardtii*|SRR8306012†|TransLiG|10.37|6.92|1221|15120|8510|7.18|87.99|2693.26|10.30|35 (28.0)|32 (25.6)|3 (2.4)|27 (21.6)|63 (50.4)|
|*Chlamydomonas reinhardtii*|SRR8306012†|rnaSPAdes|6.60|4.45|1344|32289|15692|0.91|91.72|751.45|3.02|37 (29.6)|36 (28.8)|1 (0.8)|35 (28.0)|53 (42.4)|
|*Chlamydomonas reinhardtii*|SRR8306012†|RNA-Bloom|6.90|4.81|1280|28687|17809|1.80|93.28|707.27|3.67|33 (26.4)|29 (23.2)|4 (3.2)|27 (21.6)|65 (52.0)|
|*Salpingoeca rosetta*|SRR9945457†|Mintx|8.45|4.87|1582|27085|11538|0.41|91.97|10.33|0.40|104 (83.2)|72 (57.6)|32 (25.6)|13 (10.4)|8 (6.4)|
|*Salpingoeca rosetta*|SRR9945457†|TransLiG|7.06|4.67|852|13752|3976|20.00|91.69|1850.12|6.31|103 (82.4)|63 (50.4)|40 (32.0)|13 (10.4)|9 (7.2)|
|*Salpingoeca rosetta*|SRR9945457†|rnaSPAdes|7.34|4.59|1461|29419|10392|0.59|94.28|532.78|2.32|101 (80.8)|86 (68.8)|15 (12.0)|16 (12.8)|8 (6.4)|
|*Salpingoeca rosetta*|SRR9945457†|RNA-Bloom|8.25|5.08|1628|29102|12019|1.06|94.18|441.04|3.25|102 (81.6)|50 (40.0)|52 (41.6)|14 (11.2)|9 (7.2)|
|*Tetrahymena thermophila*|SRR26924267|Mintx|9.52|2.83|2758|43464|9938|0.23|96.62|46.45|1.44|102 (81.6)|52 (41.6)|50 (40.0)|9 (7.2)|14 (11.2)|
|*Tetrahymena thermophila*|SRR26924267|TransLiG|13.32|4.18|2522|23399|6235|2.78|95.12|2532.23|11.85|100 (80.0)|79 (63.2)|21 (16.8)|11 (8.8)|14 (11.2)|
|*Tetrahymena thermophila*|SRR26924267|rnaSPAdes|9.07|2.78|2512|40902|11102|0.44|96.38|924.00|3.00|100 (80.0)|93 (74.4)|7 (5.6)|10 (8.0)|15 (12.0)|
|*Tetrahymena thermophila*|SRR26924267|RNA-Bloom|8.65|2.65|2470|42645|14471|0.35|96.15|528.63|3.07|102 (81.6)|67 (53.6)|35 (28.0)|9 (7.2)|14 (11.2)|
|*Dictyostelium discoideum*|SRR31059543|Mintx|12.79|5.69|2069|22569|11234|0.24|77.29|43.90|0.83|75 (60.0)|62 (49.6)|13 (10.4)|30 (24.0)|20 (16.0)|
|*Dictyostelium discoideum*|SRR31059543|TransLiG|6.73|2.90|781|13413|4666|7.39|71.41|3041.60|12.93|77 (61.6)|65 (52.0)|12 (9.6)|29 (23.2)|19 (15.2)|
|*Dictyostelium discoideum*|SRR31059543|rnaSPAdes|9.92|3.31|1485|20133|7292|0.63|72.21|1176.38|4.29|69 (55.2)|69 (55.2)|0 (0.0)|33 (26.4)|23 (18.4)|
|*Dictyostelium discoideum*|SRR31059543|RNA-Bloom|8.57|4.73|1905|34648|20858|0.48|78.77|1418.59|4.03|58 (46.4)|46 (36.8)|12 (9.6)|36 (28.8)|31 (24.8)|
|*Emiliania huxleyi*|SRR10584696†|Mintx|4.83|2.50|1730|49084|7619|0.53|92.09|13.70|0.55|83 (66.4)|25 (20.0)|58 (46.4)|22 (17.6)|20 (16.0)|
|*Emiliania huxleyi*|SRR10584696†|TransLiG|5.15|2.53|1257|26267|3525|3.26|90.06|2231.00|7.98|82 (65.6)|61 (48.8)|21 (16.8)|19 (15.2)|24 (19.2)|
|*Emiliania huxleyi*|SRR10584696†|rnaSPAdes|3.86|1.90|1358|47867|6607|0.33|93.23|544.53|2.39|84 (67.2)|80 (64.0)|4 (3.2)|21 (16.8)|20 (16.0)|
|*Emiliania huxleyi*|SRR10584696†|RNA-Bloom|4.66|2.37|1487|41286|7618|0.50|91.69|561.48|2.84|78 (62.4)|53 (42.4)|25 (20.0)|22 (17.6)|25 (20.0)|

### 代表・最長配列

|種|Run|手法|F1 90 %|F1 95 %|一致|出力|削減数|削減率 %|部分|キメラ候補 %|C|S|D|F|M|
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|イネ（*Oryza sativa*）|SRR12023559|Mintx 代表|25.05|15.11|7593|35772|16663|31.78|12868|0.20|112 (89.6)|93 (74.4)|19 (15.2)|7 (5.6)|6 (4.8)|
|イネ（*Oryza sativa*）|SRR12023559|TransLiG グラフ最長|20.83|12.40|5153|24614|5322|17.78|8300|10.04|109 (87.2)|76 (60.8)|33 (26.4)|8 (6.4)|8 (6.4)|
|イネ（*Oryza sativa*）|SRR12023559|rnaSPAdes 最長|19.56|11.73|6673|43393|2645|5.75|15616|0.67|109 (87.2)|94 (75.2)|15 (12.0)|7 (5.6)|9 (7.2)|
|*Chlamydomonas reinhardtii*|SRR8306012†|Mintx 代表|8.13|5.52|1489|28185|6958|19.80|16110|0.81|38 (30.4)|38 (30.4)|0 (0.0)|32 (25.6)|55 (44.0)|
|*Chlamydomonas reinhardtii*|SRR8306012†|TransLiG グラフ最長|10.26|6.87|1164|14262|858|5.67|8255|7.12|35 (28.0)|32 (25.6)|3 (2.4)|27 (21.6)|63 (50.4)|
|*Chlamydomonas reinhardtii*|SRR8306012†|rnaSPAdes 最長|6.45|4.37|1299|31845|444|1.38|15597|0.65|37 (29.6)|36 (28.8)|1 (0.8)|34 (27.2)|54 (43.2)|
|*Salpingoeca rosetta*|SRR9945457†|Mintx 代表|9.33|5.36|1457|20875|6210|22.93|9618|0.36|104 (83.2)|102 (81.6)|2 (1.6)|13 (10.4)|8 (6.4)|
|*Salpingoeca rosetta*|SRR9945457†|TransLiG グラフ最長|6.97|4.65|800|12579|1173|8.53|3857|19.96|100 (80.0)|67 (53.6)|33 (26.4)|14 (11.2)|11 (8.8)|
|*Salpingoeca rosetta*|SRR9945457†|rnaSPAdes 最長|7.07|4.42|1362|28163|1256|4.27|10243|0.43|96 (76.8)|95 (76.0)|1 (0.8)|20 (16.0)|9 (7.2)|
|*Tetrahymena thermophila*|SRR26924267|Mintx 代表|11.33|3.34|2606|31519|11945|27.48|8225|0.17|101 (80.8)|99 (79.2)|2 (1.6)|10 (8.0)|14 (11.2)|
|*Tetrahymena thermophila*|SRR26924267|TransLiG グラフ最長|13.56|4.34|2421|21242|2157|9.22|6036|2.53|97 (77.6)|84 (67.2)|13 (10.4)|14 (11.2)|14 (11.2)|
|*Tetrahymena thermophila*|SRR26924267|rnaSPAdes 最長|9.09|2.79|2465|39784|1118|2.73|11037|0.31|94 (75.2)|93 (74.4)|1 (0.8)|15 (12.0)|16 (12.8)|
|*Dictyostelium discoideum*|SRR31059543|Mintx 代表|14.37|6.38|1978|17744|4825|21.38|9748|0.24|75 (60.0)|75 (60.0)|0 (0.0)|30 (24.0)|20 (16.0)|
|*Dictyostelium discoideum*|SRR31059543|TransLiG グラフ最長|6.86|2.97|776|12839|574|4.28|4577|7.45|77 (61.6)|66 (52.8)|11 (8.8)|29 (23.2)|19 (15.2)|
|*Dictyostelium discoideum*|SRR31059543|rnaSPAdes 最長|9.96|3.31|1477|19861|272|1.35|7257|0.51|69 (55.2)|69 (55.2)|0 (0.0)|33 (26.4)|23 (18.4)|
|*Emiliania huxleyi*|SRR10584696†|Mintx 代表|5.09|2.54|1358|30852|18232|37.14|5253|0.41|83 (66.4)|82 (65.6)|1 (0.8)|21 (16.8)|21 (16.8)|
|*Emiliania huxleyi*|SRR10584696†|TransLiG グラフ最長|5.08|2.53|1152|22873|3394|12.92|3302|3.26|80 (64.0)|72 (57.6)|8 (6.4)|20 (16.0)|25 (20.0)|
|*Emiliania huxleyi*|SRR10584696†|rnaSPAdes 最長|3.82|1.89|1329|47020|847|1.77|6572|0.30|84 (67.2)|83 (66.4)|1 (0.8)|21 (16.8)|20 (16.0)|
<!-- results -->

## 表の読み方

- [試料一覧](v3_multispecies_plan.md) に各種の参照配列を示す。† の種も含め、両方の集計に同じ 6 種を使った。各手法で「一致」が減っても、出力数が減ると F1 が上がることがある。平均値の差は表示用に丸める前の値から求めた。
- F1 90・F1 95 は発現対象（核由来、Salmon TPM ≥ 1）と出力の両側被覆率をそれぞれ 90% 以上・95% 以上として求めた。どちらも同一率 ≥ 95%、整列長 ≥ 100 bp が条件。F1（%）は 200 × 各条件の一対一対応数 ÷（出力数 ＋ 対象数）。「一致」は 90% 条件の対応数。「部分」は出力側の被覆率が 90% 以上で両側 90% を満たすヒットがない出力数。
- キメラ候補はゲノム分割整列で候補となった出力の割合。適正対は再マッピングで proper pair と判定されたリードの割合（分母 1,000 万）。[全出力 TSV](evidence/phase1_completeness.tsv) に対象数、候補数、適正対のリード数も収録した。
- 秒は元の Linux ジョブ（4 スレッド）のアセンブル経過時間。群 RSS はプロセス群の標本値（`sampled_group_rss_bytes` ÷ 2³⁰）。共有ページの重複計上や短いピークの見落としがありうる。単一プロセスのピーク（`peak_rss_bytes`）も TSV に残した。イネだけ事前のウォームアップがあり、各条件 1 回のため速度差は暫定値。選択・採点時間は含まない。
- [代表・最長配列 TSV](evidence/phase1_longest.tsv) の試行番号は親の試行を示す。選択後の行にジョブ ID や資源量を転記していない。最長配列にはリードを再マップしていないため、適正対も空欄。Mintx 代表の適正対は 6 種とも TSV に残し、選択後の比較表では列を省いた。
- [Mintx 独自の推定](completeness.md) `mintx-completeness-v2-estimate` で系統データを `eukaryota_odb12.2`（2026-05-13）に固定した。この設定は真核生物の比較専用で、細菌・古細菌は対象外。核の遺伝暗号表は *T. thermophila* のみ 6、他は 1。公式 BUSCO のスコアとは直接比較できない。
- C は完全長相当の検出（S ＋ D）。S は 1 転写産物、D は複数の転写産物 ID に完全長相当のヒットがあるマーカー。D にはアイソフォーム、対立遺伝子、冗長な出力も寄与し、ゲノム上の重複は断定できない。F は断片のみ、M は検出なし。発現していない遺伝子も M になりうる。

## 代表と最長配列の選び方

- **Mintx 代表**（`mintx-representative`）は凍結した Mintx のグラフに基づく代表。前回の 5 件をそのまま使い、*E. huxleyi* のみ今回再構築した。
- **rnaSPAdes 最長**（`rnaspades-longest`）は ID 末尾の `_gN_iM` から `gN` だけを取り、同じ番号の中で最長の 1 配列を残す。NODE 番号とアイソフォーム番号はグループ分けに使わない。`_length_` の値と実長の一致も確認した。
- **TransLiG グラフ最長**（`translig-longest`）は `Graph_` 直後から次のアンダースコアまでの整数 N をグラフ番号とする。数字だけの ID は 1 件ずつ独立に残し、同じ番号のグラフとも区別する。グラフは比較のための代理単位であり、1 グラフが 1 遺伝子に対応する保証はない。
- RNA-Bloom の E はカバレッジの階層を示す。配列をまとめるための遺伝子やグラフの識別子としては使えないため、全出力だけを比較した。

最長配列は FASTA ごとに選び、ID の形式、重複、塩基列、親の件数・総塩基数を検証した。改行を除いた実際の塩基数で比較し、同長なら入力で最初の配列を採用した。採用したレコードのヘッダー・塩基列・順序は入力のまま。6 種 × 2 法の 12 集合を、各種の固定 RNA・ゲノム参照に minimap2 2.31-r1302 で改めて整列した。QC で確定した発現対象 ID と凍結版 `phase1_worker.euk_metrics` で復元・部分・キメラ候補を再計算した。保存マーカーは各集合を独立した FASTA として Mintx 0.5.1 の `completeness -i` で採点した。[採点記録](evidence/phase1_longest.json) に親と選択後の件数、同長の組数、数字 ID 数、参照・対象 ID・FASTA・整列・採点結果のハッシュを収録した。

### Mintx 代表の再構築と照合

*E. huxleyi* では代表を選ぶと出力が 49,084 件から 30,852 件に減った。一致数は 1,730 件から 1,358 件に減り、F1 90 は 4.83% から 5.09% に上がった。適正対の割合は全出力で 92.09%、代表で 90.82%。完全長相当の 83 マーカーはすべて残り、うち 57 個が複数ヒットから単一ヒット（D → S）に変わった。このほかに断片のみだった 1 個が検出されなくなった（F → M）。

6 種それぞれで 125 個のマーカーを全出力と代表の間で照合した。D → S はイネ 38、*Chlamydomonas* 3、*Salpingoeca* 30、*Tetrahymena* 47、*Dictyostelium* 13、*Emiliania* 57 の延べ 188 件。完全長相当の検出を失ったのはイネで 1 件（S → M）、*Chlamydomonas* で 1 件（S → F）、*Tetrahymena* で 1 件（D → F）だった。

アーカイブの FASTA だけではグラフ上の所属を復元できない。[再構築スクリプト](../bench/phase1_representatives.py) は凍結済みの `code.tgz` を SHA-256 で照合し、別の一時領域に展開する。検証済みの公開 FASTQ から同梱の抽出器（seed 20261221）で順序を保って抽出し、100 万・500 万ペアの両端を QC 記録と照合した。RNA・ゲノム参照と QC の発現対象 ID もハッシュで固定した。

- `metadata/assembler_commands.json` と報告書に記録された 0.3.11 の条件に `--representatives` と `--representative-map` を追加した。標準のグラフ選択をそのまま使い、マーカーや参照配列での選別・調整はしていない。
- アセンブルは全種で元の暗号表 1。*T. thermophila* では全体を表 6 に切り替えると全出力のハッシュが変わったため、この試行は不採用とした。一時コピーの `crates/mintx-v3/src/lib.rs` で `representatives::select` に渡す `config.genetic_code` だけを `representatives::GeneticCode::Ciliate` に置き換えた。開始規則は ATG のまま、代表選択とマーカー採点にのみ表 6 を使った。
- 元の全出力と SHA-256 が一致したものだけを採用した。代表は ID・ヘッダー・塩基列・順序を保つ重複 ID のない部分集合で、全 ID の対応先が代表であり、代表だけが自分自身に対応することを確認した。
- 全出力と代表を別々に minimap2 2.31-r1302 で整列し、同梱の `phase1_worker.euk_metrics` で再計算した。適正対も各 FASTA に 500 万ペアを再マップして測定した。SAM の QC 合格かつ主整列のレコードが 1,000 万件あることを確認し、ペア・適正対フラグがあり未マップでないリードを数えた。全 6 種で、再構築した全出力の評価値と RNA・ゲノム両方の整列ファイルの SHA-256 がアーカイブと一致した。
- 保存マーカーは各 FASTA に `mintx completeness -i` と `--marker-out` を適用した。[再構築記録](evidence/phase1_representatives.json) に元のハッシュ、代表のハッシュ、判定が変わったマーカー ID を種ごとに示す。

## 締切と検証

[固定計画](evidence/phase1_lock.json) と [引き継ぎ記録](evidence/phase1_single.json) に従い、イネは試行 `.1`、他は単回の `.3` を使う。2026-12-25 20:34:17 JST の `snapshot(limit=42)` で、先頭 42 件（準備・QC 18 件と 6 種 × 4 法の採用試行 24 件）の受領記録とジョブ ID を固定した。最後の 2 件は `SRR10584696-rnabloom`（137199624）と `SRR10584696-mintx-v3`（137202578）。7 種目以降は対象外。

[集計スクリプト](../bench/phase1_longest.py) は [読取・採点処理](../bench/phase1_completeness.py) で SHIROKANE の所有記録・凍結パッケージ・切替契約、終了値 0、ready・accepted・ack の一致、一時 ZIP の消去を検証する。QNAP から読む際はマウント、verified 記録、ZIP、マニフェストの全項目、転送後の各ファイルを照合する。QC の発現対象 ID はハッシュ・件数・順序・一意性を確認する。

- 前回（`552d4e5e`、20:00:01 JST）の TSV 2 ファイルと JSON 3 ファイルを SHA-256 で照合し、全出力 22 行、代表 5 行、最長配列 12 行を変更せず引き継いだ。全出力の受領記録・ジョブ・試行・対象数を照合し、代表と最長配列の検証記録も保持した。
- *E. huxleyi* の RNA-Bloom と Mintx の全出力をアーカイブから取得し、ツール、入力ペア、発現対象、試行、出力 FASTA と報告値を確認した。参照配列と QC の対象 ID は同種の最長配列に用いたものと同一。[全出力の採点記録](evidence/phase1_completeness.json) に今回追加した 2 件を示す。
- 新規の全出力 2 件と Mintx 代表 1 件についてマーカー ID 集合と配列数を検証し、個別判定から S・D・F・M と C を再集計して要約の全件数・割合と照合した。採点のキャッシュは FASTA、実行ファイル、系統データ、暗号表、要約と判定の各ハッシュが一致する場合だけ使う。

## 再現手順

今回の実行環境は Mac（arm64）、Rust 1.100.1、Python 3.14.7。採点にはコミット `f761cb28027534adfac2fb8175cc0f893c3d7f51` の Mintx 0.5.1 を使う。ビルド先や処理系で実行ファイルのハッシュは変わりうる。最長配列 12 件とその時点の全出力の再現手順は `git show 552d4e5e:docs/phase1_completeness.md`、最初の代表 5 件は `git show deef491b:docs/phase1_completeness.md` で参照できる。過去の測定を再現する場合は対応するコミットのスクリプトと証拠ファイルを使う。

次は履歴を含むチェックアウトのルートで実行する。同一のアーカイブを用意済みの場合は、下の `git archive` に代えて `scorer.tar` と `previous.tar`（`552d4e5e`）を `$base` にコピーする。両ホストへのアクセスは読み取り専用で、公開 FASTQ と参照配列は転送速度を制限して取得する。ローカルでのリード抽出・再アセンブル・再マッピングは `SRR10584696` の Mintx に限る。ジョブの投入は行わない。

```sh
set -e
umask 077
py=~/miniforge3-arm64/bin/python3
export PATH="${py%/*}:$PATH"
base=$(mktemp -d)
snapshot="$base/snapshot"
work="$base/work"
mkdir "$snapshot" "$work" "$base/previous"
git archive --format=tar -o "$base/scorer.tar" f761cb28027534adfac2fb8175cc0f893c3d7f51 \
  -- Cargo.toml Cargo.lock src crates tests
git archive --format=tar -o "$base/previous.tar" 552d4e5e -- docs/evidence/phase1_completeness.tsv \
  docs/evidence/phase1_completeness.json docs/evidence/phase1_representatives.json \
  docs/evidence/phase1_longest.tsv docs/evidence/phase1_longest.json
tar -xf "$base/scorer.tar" -C "$snapshot"
tar -xf "$base/previous.tar" -C "$base/previous"
mkdir -p "$snapshot/bench" "$snapshot/docs/evidence"
cp bench/phase1_plan.py bench/phase1_single_hgc.py bench/phase1_store.py "$snapshot/bench/"
cp docs/phase1_completeness.md "$snapshot/docs/"
cp docs/evidence/phase1_lock.json docs/evidence/phase1_single.json "$snapshot/docs/evidence/"
for name in completeness representatives longest; do
  cp "bench/phase1_$name.py" "bench/test_phase1_$name.py" "$snapshot/bench/"
  cp "docs/evidence/phase1_$name.json" "$snapshot/docs/evidence/"
done
cp docs/evidence/phase1_completeness.tsv docs/evidence/phase1_longest.tsv "$snapshot/docs/evidence/"
cd "$snapshot"
"$py" -BS -m unittest discover -s bench -p 'test_phase1_*.py'
export CARGO_TARGET_DIR="$work/target"
cargo build --release --locked --offline --bin mintx -j 2
cargo test --release --locked --offline --workspace --no-fail-fast -j 2 -- --test-threads=2
cargo test --release --locked --offline --test cli_completeness -j 2 -- --test-threads=2
file=eukaryota_odb12.2.2026-05-13.tar.gz
curl -q -fsS "https://busco-data.s3.amazonaws.com/lineages/$file" -o "$work/$file"
test "$(md5 -q "$work/$file")" = 3df24ef73dfb0ce8487a889a163a4cff
printf '%s  %s\n' 6267f7b111fe7826e0d9f2a3dcd2e01d5b3bb0c6e54476e3d1b08dcba96424ce "$work/$file" | shasum -a 256 -c -
"$work/target/release/mintx" db ensure completeness --lineage "$work/$file" --db-dir "$work/db" --no-auto-download-db
mm="$work/minimap2-2.31"
curl -q -fsSL https://codeload.github.com/lh3/minimap2/tar.gz/refs/tags/v2.31 -o "$work/mm.tar.gz"
printf '%s  %s\n' bff334a0e4512644e2f3e29944aeec408f49450f4f74dc39fe89e5273869255b "$work/mm.tar.gz" | shasum -a 256 -c -
tar -xzf "$work/mm.tar.gz" -C "$work"
make -C "$mm" -j2 aarch64=1
"$py" -BS bench/phase1_longest.py "$work" "$mm/minimap2" "$base/previous/docs/evidence"
cmp "$work/phase1_completeness.tsv" docs/evidence/phase1_completeness.tsv
cmp "$work/phase1_longest.tsv" docs/evidence/phase1_longest.tsv
cmp "$work/phase1_completeness.md" docs/phase1_completeness.md
```

結果は `$work` に出力する。表だけを照合する場合は、上の Python テストが両 TSV から本文中の表を再生成し、保存された本文との一致を確認する。
