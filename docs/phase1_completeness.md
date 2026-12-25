# 500 万ペアでの転写産物復元と保存マーカーの検出

[Phase 1](phase1.md) の公開 RNA-seq を各種 500 万ペアずつ使った。Mintx 0.3.11（v3）、TransLiG 1.3、rnaSPAdes 4.3.0、RNA-Bloom 2.0.1 の全出力に、同じ Mintx アセンブリからグラフに基づいて選んだ **Mintx 代表** を併記した。代表は Mintx 全出力との対比較であり、独立した第 5 のアセンブラには数えない。保存マーカーはすべて Mintx 0.5.1 で採点した。F1 は参照転写産物の復元、C は保存マーカーの検出を評価する。

5 種それぞれで 125 個のマーカーを全出力と代表の間で照合した。複数ヒットから単一ヒット（D → S）への変化はイネ 38、*Chlamydomonas* 3、*Salpingoeca* 30、*Tetrahymena* 47、*Dictyostelium* 13 の延べ 131 件。完全長相当の検出を失ったのはイネで 1 件（S → M）、*Chlamydomonas* で 1 件（S → F）、*Tetrahymena* で 1 件（D → F）だった。

<!-- results -->
**2026-12-25 16:38:11 JST**　全出力 18 件と Mintx 代表 5 件を掲載した。集計対象は 4 法が揃った 4 種に限った。

## 4 法が揃った種の集計

一致・出力・部分は 4 種の合計。割合・秒・RSS は種ごとの値の単純平均。4 法の全出力で、完全長相当の検出率 C は 69.60〜71.60%、単一の転写産物だけで完全長相当のヒットがあった割合 S は 40.60〜59.20% だった。

Mintx で代表を選ぶと、出力数は 158,127 から 116,351、一致数は 15,106 から 13,145 に減った。出力数が F1 の分母にも入るため、一致数が減っても平均 F1 90 は 12.26% から 13.46% に上がった。

|手法|F1 90 %|F1 95 %|一致|出力|部分|キメラ候補 %|適正対 %|秒|群 RSS GiB|C %|S %|D %|F %|M %|
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|Mintx|12.26|6.79|15106|158127|58429|0.45|93.46|31.38|1.02|71.60|43.20|28.40|12.20|16.20|
|Mintx 代表|13.46|7.33|13145|116351|46821|0.39|92.49|—|—|71.00|66.40|4.60|12.40|16.60|
|TransLiG|13.34|7.31|10787|82207|27916|9.91|91.82|2558.00|9.53|69.80|47.40|22.40|11.60|18.60|
|rnaSPAdes|10.88|6.03|12591|148648|53276|0.71|94.67|714.76|2.73|69.80|59.20|10.60|13.60|16.60|
|RNA-Bloom|10.30|5.73|12498|157326|71027|1.12|94.90|556.60|3.37|69.60|40.60|29.00|11.40|19.00|

## 公開 RNA-seq ごとの比較

C〜M はマーカー数（全 125 個に対する %）。† は参照配列との比較が探索的な種。

|Run|手法|F1 90 %|F1 95 %|一致|出力|部分|キメラ候補 %|適正対 %|秒|群 RSS GiB|C|S|D|F|M|
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|SRR12023559|Mintx|23.68|14.43|9151|52435|17134|0.26|96.36|15.40|0.83|113 (90.4)|56 (44.8)|57 (45.6)|7 (5.6)|5 (4.0)|
|SRR12023559|Mintx 代表|25.05|15.11|7593|35772|12868|0.20|95.58|—|—|112 (89.6)|93 (74.4)|19 (15.2)|7 (5.6)|6 (4.8)|
|SRR12023559|TransLiG|22.60|13.46|6192|29936|9195|9.70|92.47|3156.39|9.66|111 (88.8)|63 (50.4)|48 (38.4)|7 (5.6)|7 (5.6)|
|SRR12023559|rnaSPAdes|20.52|12.29|7274|46038|16090|0.90|96.31|650.80|2.56|111 (88.8)|81 (64.8)|30 (24.0)|7 (5.6)|7 (5.6)|
|SRR12023559|RNA-Bloom|17.42|10.38|7120|56892|26728|1.27|95.99|549.45|3.48|111 (88.8)|57 (45.6)|54 (43.2)|7 (5.6)|7 (5.6)|
|SRR8306012†|Mintx|7.41|5.04|1615|35143|19819|0.89|88.89|53.32|1.42|39 (31.2)|36 (28.8)|3 (2.4)|32 (25.6)|54 (43.2)|
|SRR8306012†|Mintx 代表|8.13|5.52|1489|28185|16110|0.81|88.08|—|—|38 (30.4)|38 (30.4)|0 (0.0)|32 (25.6)|55 (44.0)|
|SRR8306012†|TransLiG|10.37|6.92|1221|15120|8510|7.18|87.99|2693.26|10.30|35 (28.0)|32 (25.6)|3 (2.4)|27 (21.6)|63 (50.4)|
|SRR8306012†|rnaSPAdes|6.60|4.45|1344|32289|15692|0.91|91.72|751.45|3.02|37 (29.6)|36 (28.8)|1 (0.8)|35 (28.0)|53 (42.4)|
|SRR8306012†|RNA-Bloom|6.90|4.81|1280|28687|17809|1.80|93.28|707.27|3.67|33 (26.4)|29 (23.2)|4 (3.2)|27 (21.6)|65 (52.0)|
|SRR9945457†|Mintx|8.45|4.87|1582|27085|11538|0.41|91.97|10.33|0.40|104 (83.2)|72 (57.6)|32 (25.6)|13 (10.4)|8 (6.4)|
|SRR9945457†|Mintx 代表|9.33|5.36|1457|20875|9618|0.36|90.25|—|—|104 (83.2)|102 (81.6)|2 (1.6)|13 (10.4)|8 (6.4)|
|SRR9945457†|TransLiG|7.06|4.67|852|13752|3976|20.00|91.69|1850.12|6.31|103 (82.4)|63 (50.4)|40 (32.0)|13 (10.4)|9 (7.2)|
|SRR9945457†|rnaSPAdes|7.34|4.59|1461|29419|10392|0.59|94.28|532.78|2.32|101 (80.8)|86 (68.8)|15 (12.0)|16 (12.8)|8 (6.4)|
|SRR9945457†|RNA-Bloom|8.25|5.08|1628|29102|12019|1.06|94.18|441.04|3.25|102 (81.6)|50 (40.0)|52 (41.6)|14 (11.2)|9 (7.2)|
|SRR26924267|Mintx|9.52|2.83|2758|43464|9938|0.23|96.62|46.45|1.44|102 (81.6)|52 (41.6)|50 (40.0)|9 (7.2)|14 (11.2)|
|SRR26924267|Mintx 代表|11.33|3.34|2606|31519|8225|0.17|96.04|—|—|101 (80.8)|99 (79.2)|2 (1.6)|10 (8.0)|14 (11.2)|
|SRR26924267|TransLiG|13.32|4.18|2522|23399|6235|2.78|95.12|2532.23|11.85|100 (80.0)|79 (63.2)|21 (16.8)|11 (8.8)|14 (11.2)|
|SRR26924267|rnaSPAdes|9.07|2.78|2512|40902|11102|0.44|96.38|924.00|3.00|100 (80.0)|93 (74.4)|7 (5.6)|10 (8.0)|15 (12.0)|
|SRR26924267|RNA-Bloom|8.65|2.65|2470|42645|14471|0.35|96.15|528.63|3.07|102 (81.6)|67 (53.6)|35 (28.0)|9 (7.2)|14 (11.2)|
|SRR31059543|Mintx|12.79|5.69|2069|22569|11234|0.24|77.29|43.90|0.83|75 (60.0)|62 (49.6)|13 (10.4)|30 (24.0)|20 (16.0)|
|SRR31059543|Mintx 代表|14.37|6.38|1978|17744|9748|0.24|74.14|—|—|75 (60.0)|75 (60.0)|0 (0.0)|30 (24.0)|20 (16.0)|
|SRR31059543|rnaSPAdes|9.92|3.31|1485|20133|7292|0.63|72.21|1176.38|4.29|69 (55.2)|69 (55.2)|0 (0.0)|33 (26.4)|23 (18.4)|

SRR31059543 は集計から除外。未採点は TransLiG (pending)、RNA-Bloom (not_submitted)。
<!-- results -->

## 表の読み方

- SRR12023559 はイネ、SRR8306012 は *Chlamydomonas reinhardtii*、SRR9945457 は *Salpingoeca rosetta*、SRR26924267 は *Tetrahymena thermophila*、SRR31059543 は *Dictyostelium discoideum*。† の種も 4 法が揃えば集計に含む。[試料一覧](v3_multispecies_plan.md)に各参照配列を示す。
- F1 90・F1 95 は発現対象（核由来、Salmon TPM ≥ 1）と出力の両側被覆率をそれぞれ 90% 以上・95% 以上として求めた。どちらも同一率 ≥ 95%、整列長 ≥ 100 bp が条件。F1（%）は 200 × 各条件の一対一対応数 ÷（出力数 ＋ 対象数）。「一致」は 90% 条件の対応数。「部分」は出力側の被覆率が 90% 以上で両側 90% を満たすヒットがない出力数。
- キメラ候補はゲノム分割整列で候補となった出力の割合。適正対は再マッピングで proper pair と判定されたリードの割合（分母 1,000 万）。[TSV](evidence/phase1_completeness.tsv) に対象数、候補数、適正対のリード数も収録した。
- 秒は元の Linux ジョブ（4 スレッド）でのアセンブル経過時間。代表選択は Mac 上で再構築と同時に行ったため、代表行の秒・RSS は比較対象外とし、表では —、TSV では空欄にした。群 RSS はプロセス群の標本値（`sampled_group_rss_bytes` ÷ 2³⁰）。共有ページの重複計上や短いピークの見落としがありうる。単一プロセスのピーク（`peak_rss_bytes`）も TSV に残した。採点時間は含まない。イネだけ事前のウォームアップがあり、各条件 1 回のため速度差は暫定値。
- [Mintx 独自の推定](completeness.md) `mintx-completeness-v2-estimate` で系統データを `eukaryota_odb12.2`（2026-05-13）に固定した。この設定は真核生物の比較専用で、細菌・古細菌は対象外。核の遺伝暗号表は *T. thermophila* のみ 6、他は 1。公式 BUSCO のスコアとは直接比較できない。
- C は完全長相当の検出（S ＋ D）。S は 1 転写産物、D は複数の転写産物 ID に完全長相当のヒットがあるマーカー。D にはアイソフォーム、対立遺伝子、冗長な出力も寄与し、ゲノム上の重複は断定できない。F は断片のみ、M は検出なし。発現していない遺伝子も M になりうる。

## Mintx 代表の再構築と照合

アーカイブの FASTA だけではグラフ上の所属を復元できない。[再構築スクリプト](../bench/phase1_representatives.py) は凍結済みの `code.tgz` を SHA-256 で照合し、別の一時領域に展開する。検証済みの公開 FASTQ から同梱の抽出器（seed 20261221）で順序を保って抽出し、100 万・500 万ペアの両端を QC 記録と照合した。RNA・ゲノム参照と QC の発現対象 ID もハッシュで固定した。

- `metadata/assembler_commands.json` と報告書に記録された 0.3.11 の条件に `--representatives` と `--representative-map` を追加した。標準のグラフ選択をそのまま使い、マーカーや参照配列での選別・調整はしていない。
- アセンブルは全種で元の暗号表 1。*T. thermophila* では全体を表 6 に切り替えると全出力のハッシュが変わったため、この試行は不採用とした。一時コピーの `crates/mintx-v3/src/lib.rs` で `representatives::select` に渡す `config.genetic_code` だけを `representatives::GeneticCode::Ciliate` に置き換えた。開始規則は ATG のまま、代表選択とマーカー採点にのみ表 6 を使った。
- 元の全出力と SHA-256 が一致したものだけを採用した。代表は ID・ヘッダー・塩基列・順序を保つ重複 ID のない部分集合で、全 ID の対応先が代表であり、代表だけが自分自身に対応することを確認した。
- 全出力と代表を別々に minimap2 2.31-r1302 で整列し、同梱の `phase1_worker.euk_metrics` で再計算した。適正対も各 FASTA に 500 万ペアを再マップして測定した。SAM の QC 合格かつ主整列のレコードが 1,000 万件あることを確認し、ペア・適正対フラグがあり未マップでないリードを数えた。保存マーカーは各 FASTA に `mintx completeness -i` と `--marker-out` を適用した。[再構築記録](evidence/phase1_representatives.json) に元のハッシュ、代表のハッシュ、判定が変わったマーカー ID を種ごとに示す。

## 採用条件と更新

[固定計画](evidence/phase1_lock.json) と [引き継ぎ記録](evidence/phase1_single.json) に従い、イネは試行 `.1`、他は単回の `.3` だけを採用する。失敗・時間切れを別試行で置換せず、未提出（not_submitted）・受領待ち（pending）を含め欠測は補わない。4 法のいずれかが欠けた種は代表を含めて合計・平均から外す。未採点の表示は上記の締切時点に固定した。

[集計スクリプト](../bench/phase1_completeness.py) は現行ソースの audit を使わず、凍結パッケージ、所有記録、切替契約、先頭 35 件の受領記録を照合する。SHIROKANE でジョブ ID、終了値 0、ready・accepted・ack の一致と一時 ZIP の消去を確認。QNAP のマウントと verified 記録を照合し、ZIP 全体、マニフェストの全項目、`report.json`、`assemblies/<tool>.fa` と転送後の FASTA を SHA-256 で検証する。各試行の入力ペア、発現対象、ツール、試行番号を確認し、全出力数とマーカー ID 集合を照合する。個別判定から S・D・F・M と C を再集計し、要約の全件数と割合が一致したものだけを載せる。

Mac（arm64、Rust 1.94.0、Python 3.14.7）で採点した。[BUSCO 公開データ](https://registry.opendata.aws/busco-data/) の [配布一覧](https://busco-data.s3.amazonaws.com/file_versions.tsv) で日付と MD5 を確認した。再実行時は集計スクリプトが SHA-256 も照合する。

新しいチェックアウトのルートから次を実行する。v0.6.0 では `Cargo.toml` と `Cargo.lock` が変わり、ソースのハッシュが一致しないため、[採点記録](evidence/phase1_completeness.json) の v0.5.1 を一時ディレクトリに展開する。当時なかった集計・再構築・テスト用の Python ファイルと本稿を現在のチェックアウトから同じ相対パスにコピーする。公開済みの TSV と JSON は元の 18 件の固定とテストのためにコピーする。

```sh
set -e
umask 077
rev=a2cc1e759998107add282196491f35a70b1771b1
base=$(mktemp -d)
snapshot="$base/snapshot"
work="$base/work"
mkdir "$snapshot" "$work"
git archive --format=tar -o "$base/source.tar" "$rev" -- Cargo.toml Cargo.lock src crates tests \
  bench/phase1_plan.py bench/phase1_single_hgc.py bench/phase1_store.py \
  docs/evidence/phase1_lock.json docs/evidence/phase1_single.json
tar -xf "$base/source.tar" -C "$snapshot"
cp bench/phase1_completeness.py bench/test_phase1_completeness.py "$snapshot/bench/"
cp bench/phase1_representatives.py bench/test_phase1_representatives.py "$snapshot/bench/"
cp docs/phase1_completeness.md "$snapshot/docs/"
cp docs/evidence/phase1_completeness.tsv docs/evidence/phase1_completeness.json "$snapshot/docs/evidence/"
cp docs/evidence/phase1_representatives.json "$snapshot/docs/evidence/"
cd "$snapshot"
python3 -BS -m unittest discover -s bench -p test_phase1_completeness.py
python3 -BS -m unittest discover -s bench -p test_phase1_representatives.py
export CARGO_TARGET_DIR="$work/target"
cargo build --release --locked --offline --bin mintx -j 2
file=eukaryota_odb12.2.2026-05-13.tar.gz
curl -q -fsS "https://busco-data.s3.amazonaws.com/lineages/$file" -o "$work/$file"
test "$(md5 -q "$work/$file")" = 3df24ef73dfb0ce8487a889a163a4cff
"$work/target/release/mintx" db ensure completeness --lineage "$work/$file" --db-dir "$work/db" --no-auto-download-db
mm="$work/minimap2-2.31"
curl -q -fsSL https://codeload.github.com/lh3/minimap2/tar.gz/refs/tags/v2.31 -o "$work/mm.tar.gz"
printf '%s  %s\n' bff334a0e4512644e2f3e29944aeec408f49450f4f74dc39fe89e5273869255b "$work/mm.tar.gz" | shasum -a 256 -c -
tar -xzf "$work/mm.tar.gz" -C "$work"
make -C "$mm" -j2 aarch64=1
python3 -BS bench/phase1_representatives.py "$work" "$mm/minimap2"
```

上の手順は締切時の比較を再現する。既存の 2 ホストは読み取り専用で、計算はローカルで行う。4 法の全出力だけを新しい時点に更新する場合は、同じ `$snapshot` 内で、隣の `$work` を指定して `python3 -BS bench/phase1_completeness.py "$work"` を再実行する。受領記録と ZIP は毎回再検証し、入力・実行ファイル・系統データ・暗号表と両出力のハッシュが一致すれば再採点を省く。個別判定は毎回再集計する。出力先は `$work` で、元のチェックアウトは変更されない。
