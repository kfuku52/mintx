# 案01 参照資料（確認日: 2026-10-22）

- [Rust BufReader公式ドキュメント](https://doc.rust-lang.org/std/io/struct.BufReader.html): 小さいreadをまとめる設計と、既に大きなreadがある場合の効果の限界。仮説の根拠であり、この実装の高速化を保証しない。
- [flate2 1.1.9 bufread::MultiGzDecoder公式API](https://docs.rs/flate2/1.1.9/flate2/bufread/struct.MultiGzDecoder.html): BufRead入力から全gzipメンバーを展開する契約。single-member decoderへ変えて互換性を落とす案を避けた。
- [flate2 read decoder公式ソース](https://docs.rs/flate2/latest/src/flate2/gz/read.rs.html): read版がbufread版を内部readerで包む構成を確認。依存ロックのflate2 1.1.9はローカル配布ソースsrc/bufreader.rsを別途確認し、内部入力bufferが32KiBであることを確認。
- ローカル実装: crates/mintx-io/src/lib.rs のReader::from_path。標準BufReaderの外側bufferは8KiB、read decoder内側は32KiB。候補は両者を64KiBにするだけ。

採用判定は文献の一般論ではなく、同一依存ロック・同一入力・同一出力を用いたAB測定に置く。
