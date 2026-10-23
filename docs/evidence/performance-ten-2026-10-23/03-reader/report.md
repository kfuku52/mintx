# 案03: FASTA/FASTQ Readerの行ごとの一時Stringを除去

選抜推奨: 本体へ採用する前のE2E精査へ進める。実100k pairでallocationを60万回削減し、Reader microのCPU時間も短縮した。高い外部負荷のためwall時間の短縮率は性能保証には使わない。100k assembly E2Eは親担当へ引き継ぎ、ここでは未実施。

## 変更

基準は `beee8d98e0fc83807243b20e7345155dbfc2ebc1`。専用コピー `/tmp/mintx-perf-20261023/candidate-03` の `crates/mintx-io/src/lib.rs` のみ変更した。本体のソース、branch、commitは変更していない。

private `Reader::read_line` は従来、毎行 `trim_end_matches(...).to_string()` でStringを作っていた。改行を既存の `self.line` 内でtruncateし、戻り値をEOFの有無だけの `bool` に変更した。sequence/qualityはそのbufferから直接appendし、ヘッダーの所有が必要な箇所だけcloneする。public API、normalize、gzip decoder/buffer設定は同じ。EOFのerror文言とline_noの更新位置も維持した。

## 正式測定

Apple M2 Max、12 logical CPU、64 GiB RAM、macOS 27.0.1 arm64、rustc 1.99.1。root Cargo.lockをmicro projectへseedし、関係する7依存のversion一致をbuild時にassertした。flate2 1.1.9、miniz_oxide 0.8.9、anyhow 1.0.103等。初回の依存最新版によるscreenは `pre-root-lock-screen/` へ分離し、以下の値には使っていない。

入力はDRR016127 pilot100k pairの左右それぞれ100,000 records、計200,000 records / 20,200,000 bases。同じgzip入力とそれを展開したplain入力を使った。各timing runでは同じpairを3回scanし、全ID/seq/qualのFNV checksumを消費する。1組warmup後、7組の比較をAB/BA交互に実施。timing用binaryにはallocation instrumentを含めない。allocationは別のinstrumented binaryで1回分を計数した。

| Reader micro（3 scan/run） | baseline | candidate | 変化 |
|---|---:|---:|---:|
| gzip CPU median | 0.67 s | 0.62 s | 7.46%短縮 |
| plain CPU median | 0.40 s | 0.35 s | 12.50%短縮 |
| gzip instructions median | 6,775,032,393 | 6,034,182,880 | 10.93%削減 |
| plain instructions median | 4,266,511,273 | 3,528,514,023 | 17.30%削減 |
| gzip wall median | 1.3098 s | 1.1994 s | 8.43%短縮、参考値 |
| plain wall median | 0.8745 s | 0.7735 s | 11.55%短縮、参考値 |

gzip CPUの7測定範囲はbaseline 0.66–0.69 s、candidate 0.61–0.64 s。plainは0.38–0.43 sと0.34–0.37 sで、両形式とも範囲が分離した。一方、1分loadavgは282.7–294.3で、wallのpaired短縮率はgzip -29.4〜+56.2%、plain -52.6〜+30.8%に散らばる。従ってwallの代表値だけから改善率を主張しない。CPU時間もこのhostでの結果であり、assembly全体の改善率を意味しない。

1回のpair scanのgzip allocation callsは1,400,014→800,014（42.86%削減）、requested allocation bytesは98,556,408→57,956,408（41.20%削減）。plainも同じ60万calls / 40,600,000 bytesを削減した。これは累積allocation要求量であり、peak RSSの削減量ではない。Readerのpeak RSS中央値はgzip 2,342,912→2,359,296 bytes、plain 2,113,536→2,080,768 bytesで、有意なRAM改善は主張しない。

## 同値性とcheck

- `cargo test --locked --offline -p mintx-io`: 7 tests pass。既存3件にCRLF/multiline/quality空白、pending header/未終端最終行、error行番号、EOF/length errorの回帰tests 4件を追加。
- `cargo fmt --all -- --check`: pass。
- 16固定fixtureと128決定的mutation fixtureでexit status、全record bytes、error stderrがbaselineと完全一致。blank/header、CRLF、multiple trailing CR、multiline FASTQ/FASTA、quality空白、EOF、長さ不一致、UTF-8 error、concatenated gzip、truncation、CRC errorを含む。
- 実入力のplainとgzipは、全ID/seq/qualとqual有無のtagをlength付きbinary dumpにし、全byteを直接比較して完全一致。checksumだけの比較ではない。
- 全測定のscan checksumも一致。
- `cargo build --locked --offline --release -p mintx-v2`: pass（1m 17s）。binaryは `/tmp/mintx-perf-20261023/candidate-03/target/release/mintx-v2`。source/patch/binaryのSHA-256は `candidate.json` に保存。

親側で残る検証: release binaryを使った共通 `ab_benchmark.py` の100k 3組E2E、出力hashと非時間report一致、統合後workspace tests。本案単独でのE2Eは未実施。

## 再現

build、tests、micro測定はすべて共通lockのwrapper経由で実行した。

```sh
cd /tmp/mintx-perf-20261023/candidate-03
python3 /opt/benchmark/user/repos/mintx/work/performance-ten-20261023/run_locked.py cargo test --locked --offline -p mintx-io
python3 /opt/benchmark/user/repos/mintx/work/performance-ten-20261023/run_locked.py cargo fmt --all -- --check
python3 /opt/benchmark/user/repos/mintx/work/performance-ten-20261023/run_locked.py python3 /opt/benchmark/user/repos/mintx/work/performance-ten-20261023/03-reader/run_reader.py
python3 /opt/benchmark/user/repos/mintx/work/performance-ten-20261023/run_locked.py cargo build --locked --offline --release -p mintx-v2
python3 /opt/benchmark/user/repos/mintx/work/performance-ten-20261023/03-reader/analyze_reader.py
```

正式結果は `reader-raw.json`、`reader-summary.json`、`analysis.json`、`reader-run.log`。input hashes、各command、各stdout、`time -l`全文、依存version、toolchainはJSONに保存した。実データの展開/dumpと実行binaryは `/tmp/mintx-perf-20261023/reader03-data/`、micro projectsは `/tmp/mintx-perf-20261023/reader03-{baseline,candidate}/`。`candidate.patch` は本体への適用用差分。
