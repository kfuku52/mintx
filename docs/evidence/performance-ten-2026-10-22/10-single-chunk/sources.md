# 案10の一次資料

- [KMC 3 author preprint, Methods and Supplementary material](https://arxiv.org/pdf/1701.08022): ディスクへのpartitionとbucket処理を分ける設計、入力I/O・sorting・parallelizationの個別評価が動機。本試作はKMC/RADULSの置換ではなく、既存bounded sort/spill構造の単chunk往復だけを省く。
- [DSK: k-mer counting with very low memory usage](https://academic.oup.com/bioinformatics/article/29/5/652/253092): fixed-memory / fixed-disk streaming countingの設計原則。出版社のfull-text endpointは本環境ではfetch失敗、書誌/abstractと既存設計との対応を参照。
- [Rust BufRead::fill_buf](https://doc.rust-lang.org/std/io/trait.BufRead.html#tymethod.fill_buf): bufferの残りを参照してEOFを区別する。max_records_in_memory件以上の観測をVecへ積まない。
- 実装上の根拠: baseline `finish_compact_narrow_bucket` はbucketが単chunkでもaggregate fileを作り、`merge_chunks`で再読・heap処理後に削除している。既定`keep_temps=false`でこの往復は出力に寄与しない。

論文の速度値はMinTxの改善値へ転用していない。
