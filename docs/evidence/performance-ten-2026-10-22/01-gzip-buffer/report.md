案01: gzip入力と展開後のbufferを64KiBへ拡大

**判定: 保留。現時点の採用対象にはしない。** 出力互換性は確認できたが、速度差を測定変動から分離できなかった。

現行の`Reader::from_path`は、flate2 1.1.9のread decoder内側に32KiB、展開後の標準BufReaderに8KiBのbufferを持つ。試作は`bufread::MultiGzDecoder`へ移し、圧縮入力・展開後を各64KiBにした。plain入力のbufferも64KiBになる。公開API、gzip全メンバー展開、CRC検証、FASTQ解釈は維持する。差分は`candidate.patch`に保存した。

Rust公式の[BufReader説明](https://doc.rust-lang.org/std/io/struct.BufReader.html)から、小さいread呼出しの集約を仮説とした。ただし既存decoderも入力をbufferしており、buffer追加そのものを高速化の証拠にはできない。[flate2 1.1.9の公式API](https://docs.rs/flate2/1.1.9/flate2/bufread/struct.MultiGzDecoder.html)で全メンバーの展開契約を確認した。内部32KiBは同版のローカル配布ソース`src/bufreader.rs`でも確認した。

| 測定 | baseline中央値 | candidate中央値 | 観測差 |
|---|---:|---:|---:|
| 実RNA 100kペア、全工程、秒 | 14.8800 | 14.4547 | 2.86%減 |
| 同、peak RSS、decimal MB | 364.544 | 333.644 | 中央値の比では8.48%減、効果として採用しない |
| Reader単体、gzip、60万records、秒 | 0.70079 | 0.67947 | 3.04%減 |
| Reader単体、plain、60万records、秒 | 0.39637 | 0.39033 | 1.52%減 |
| Reader単体、gzip、peak RSS、decimal MB | 2.343 | 2.523 | 0.180 MB増 |

全工程はwarmup各1回を除いたAB交互3組。baselineは14.0436–15.1369秒、candidateは13.3106–15.2889秒。組ごとの時間短縮率は5.22%、−2.75%、4.51%で、一組は悪化した。RSSの組ごとの減少は8.48%、1.25%、0.98%で、中央値の比8.48%を一般化しない。変更はbufferを増やすため、構造的にRAMを削減する根拠もない。

Reader単体は実RNAの両mateを3回ずつ走査し、warmup後7組を交互測定した。gzipの組ごとの短縮率は−2.09%から15.73%に広がり、中央値は1.34%。plainは−8.24%から14.03%。小さな中央値差を確立した高速化とは扱わない。

全工程の8回（warmupを含む）でFASTA、confidence、各tier FASTAのSHA-256がすべて一致し、reportの非時間フィールドも全一致した。primary FASTA SHA-256は`c5cafaf43398b78ed5ff4a14950fea1cac3e43ad2f4d35dee159e6375e8d2274`。ReaderのID/配列/品質checksumも一致した。concat gzip、破損CRC、切断gzip、単一gzip、plain FASTAの5fixtureで出力・終了status・エラー文が一致し、`cargo test --locked -p mintx-io`の3件も通過した。

環境はApple arm64/macOS、12 logical CPUs、64GiB RAM、native Rust 1.99.1。依存は本体と同じCargo.lock（flate2 1.1.9/miniz_oxide）、release/thin LTO/codegen-units=1/panic=abort、全工程8threads。調査内のbuild・測定は共通flockで直列化したが、別作業のCPU常用プロセスが存在し、外部負荷は制御していない。元リポジトリの製品ソースは変更していない。

入力は`input.json`の実RNA 100kペア（DRR016127、mate1は100 bases、mate2は102 bases、平均101 bases/read）。1Mペアや他OS、冷cacheは未測定。100kで明確な改善が成立しなかったため1Mへ進めず、採用判断を保留した。次に評価する場合は背景負荷を抑え、bufferを使う処理のCPU時間・read回数を計測した上で、1Mの交互反復で小差を確かめる必要がある。64KiBが全プラットフォームの最適値という根拠はない。

再現用ファイルは`reproduce_setup.py`、`run_reader.py`、`reader_scan.rs`、`run_locked.py`、`ab_benchmark.py`、`candidate.patch`。`reproduce_setup.py`は記載commitから隔離ソースとreader harnessを復元する（native Rust toolchainは別途必要）。全工程のコマンドは次の通り。

```sh
cd /tmp/mintx-perf-20261022/candidate-01
python3 /tmp/mintx-perf-20261022/run_locked.py cargo build --locked --release -p mintx-v2 --bin mintx-v2
python3 /tmp/mintx-perf-20261022/run_locked.py cargo test --locked -p mintx-io
python3 /tmp/mintx-perf-20261022/ab_benchmark.py --baseline /tmp/mintx-perf-20261022/baseline/target/release/mintx-v2 --candidate /tmp/mintx-perf-20261022/candidate-01/target/release/mintx-v2 --out /opt/benchmark/user/repos/mintx/work/performance-ten-20261022/01-gzip-buffer/ab100k
```

`reader-raw.json`、`reader-summary.json`、`reader-paired-summary.json`、`ab100k/raw.json`、`ab100k/summary.json`、`ab100k/paired-summary.json`に生測定・集計を保存した。`baseline-initial-flate2-1.1.10.json`は予備確認であり、上表の比較には含めない。初期minimal toolchainにはrustfmtがなくformat check成功は主張しない。
