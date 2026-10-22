# Proposal 03: exact-counter bucket output buffering

**判定: 現時点では採用しない（2/5）。** writer単体では有効だが、実RNAの組立て全体の高速化を確認できなかった。原リポジトリの製品コードは変更していない。

## 根拠と試作

Rust公式ドキュメントはBufWriterの既定容量が現在8 KiBで、大きなバッチで下位writerへの呼出しを減らすことを説明している。KMC3は外部k-mer計数におけるI/Oとbin処理の改善を報告しており、この区間を調べる根拠になる。ただしMinTxへの速度効果を予測する証拠ではない。MinTxの現counterはcanonical k-merのhashによるbucket分配であり、この案はKMCのsignature/minimizer分配を導入していない。

試作は `ExactBucketCounter::new` 内のbucket writerを8から64 KiBにする4行差分のみ。64 bucketsの場合、**active counter 1個につき理論上3,670,016 bytes（3.5 MiB）の追加buffer**を必要とする。同時にN個動けばN倍になる。出力形式・集計・品質ゲート・並列構成は同一。`candidate.patch` に完全な差分がある。

## 実測

Apple Silicon arm64、Darwin 27.0.0、12 logical CPUs、64 GiB RAM、native rustc 1.99.1、repository release profileを使用。基準revisionは `cdae89a3aa56bc2cda92ac84e33de74808d9d3a1`。他案のbuild/benchmarkとは共通flockで直列化。DRR016127の同一100,000 paired-read pilot、balanced、8 threads、warmup 1組＋交互3測定組で比較した。

| 指標 | 基準 | 64 KiB試作 | 評価 |
|---|---:|---:|---|
| wall中央値 | 14.676296 s | 14.997481 s | 2.19%悪化 |
| wall範囲 | 14.487739–14.970279 s | 14.413881–16.106370 s | 反復差が大きい |
| RSS中央値 | 369,147,904 B | 334,069,760 B | 参考値のみ |
| RSS範囲 | 337,575,936–373,358,592 B | 333,316,096–371,376,128 B | 広く重なる |
| initial ingest中央値 | 674 ms | 507 ms | 局所24.8%短縮 |
| count全体中央値 | 5,173 ms | 5,230 ms | 全体改善なし |

各測定組のwall差（candidate/base−1）は +11.17%, +0.18%, −1.79%。方向が揃わず、全体の高速化は主張できない。RSS中央値の見かけの9.50%減少は、bufferを増やす理論差と逆向きで各回の幅も大きい。parallel correctionの完了順、allocator、peakが生じるタイミング等を分離できていないため、RAM改善とは評価しない。

| 組 | 実装 | wall s | RSS B | initial ingest ms | low correction ingest ms | primary correction ingest ms |
|---:|---|---:|---:|---:|---:|---:|
| 1 | baseline | 14.487739 | 369147904 | 674 | 1609 | 1772 |
| 1 | candidate | 16.106370 | 333316096 | 507 | 1978 | 2513 |
| 2 | baseline | 14.970279 | 373358592 | 660 | 1689 | 1791 |
| 2 | candidate | 14.997481 | 334069760 | 507 | 1746 | 1782 |
| 3 | baseline | 14.676296 | 337575936 | 674 | 1759 | 1726 |
| 3 | candidate | 14.413881 | 371376128 | 547 | 1651 | 2009 |

writer単体microbench（5M観測、64 buckets、warmup＋交互3反復）では、8-byte recordが60.30から25.96 ms（57.0%短縮）、17-byte recordが141.82から46.93 ms（66.9%短縮）。下位Write呼出しは4,921から640、10,428から1,344に減り、両widthとも全capacity・反復で出力SHA-256が同一だった。microbench RSSは約2.52から6.21 MBで理論どおり増えた。256 KiBではさらにwriter区間が短くなったが、約18.8 MB RSSを使うためE2E候補には選んでいない。これはI/O機構の測定であり、sequence encode・quality-window・sort・aggregate・graphを含まない。wide recordのwrite呼出し単位も実counterとは異なる。

## 正しさ・確認範囲

- warmupを含む全8組立てでFASTA、confidence TSV、全tier FASTAのSHA-256が一致。
- reportの`_ms`以外の全項目が全8組立てで一致。
- 影響crateの `cargo test --locked -p mintx-kmer` は17 tests passed、0 failed。
- 新規product testは追加していない。型・形式・集計ロジックを変えない差分であり、既存chunk/quality/幅別テストと実RNA出力照合で検証した。
- 1M、外部assembler、spike-in、cold-cache、別filesystemは未実施。100kでE2E改善を確認できず、追加の重いpromotion測定を行う根拠がない。

## 次に調べる条件

遅いdiskでcounterのwrite待ちが支配的だとprofileで確認された場合に再検討する。採用前には代表的な実運用入力で出力同一性を保持し、E2Eの繰返し改善と追加bufferの許容性を確認する。現データから有効といえるのはwriter区間の局所改善までである。

## 証拠と再現

`ab100k/raw.json`（入力・binary SHA-256、実行コマンド、全出力hash、全report）、`ab100k/summary.json`、`semantic-report-comparison.json`、`micro-raw.json`、`micro-summary.json`、`kmer-tests.log`、`candidate.patch`、`reproduce.md`。共通harnessのコピーも保存した。

## 一次資料

- [Rust BufWriter](https://doc.rust-lang.org/std/io/struct.BufWriter.html)
- [Kokot et al. KMC 3 (2017), doi:10.1093/bioinformatics/btx304](https://academic.oup.com/bioinformatics/article/33/17/2759/3796399)
