# 案10: quality windowの固定monotone queue

判定: **`minimum_window_qualities` のk=1..63に限定して採用候補**。`ExactBucketCounter::ingest`への共用は実I/O込み検証で退行が出たため撤回。親タスクによる本体統合・E2E比較はこのレポートの後に行う。

基準は `beee8d9` の固定コピー `/tmp/mintx-perf-20261023/baseline`。最終候補は `/tmp/mintx-perf-20261023/candidate-10`。production差分は `candidate.patch` に凍結済み（SHA256とsource/binary hashは `frozen.json`）。本体のソース、branch、commitには変更していない。

## 変更と契約

`VecDeque<(usize,u8)>` の毎read確保を64slot固定ringに替える。古い位置を挿入前にexpireするため、k<=63なら常に1slot空く。位置array512byte、quality array64byte、head/tail16byteの592byteで、unsafe・依存追加はない。k=0とk>63は旧実装をそのまま通る。長さ不一致エラーの優先順位、seq<k、FASTA quality40、Phred saturating/clamp0..60、同値pop、無効base後にまだk個validでなくてもsuffix minimumを返す既存public挙動を保持する。ingestは最終候補では無変更。

## 測定

macOS arm64 / Rust 1.99.1 / LLVM 23.1.1。`environment.json`、`raw/toolchain.log`参照。全build/測定は共有 `run_locked.py` 経由で排他実行。microは同じ実ソースから抜いた旧/新関数、同じfixture・black_box・呼び出し形状・出力checksumで比較する。通常binaryにはallocator計数を入れず、別binaryのみstd allocator forwardingで計数（instrumentation harnessのunsafeはproductionに含まれない）。

microは64readの決定的fixture、各variant warmup後、順序を入れ替える7組。150bp系は640,000 read/cell、300bpは320,000、10kbは9,600。表は7回中央値で、CPUはchild user+sys、wallはprocess全体（起動を含む）。詳細コマンドは `run_micro.py`、実データは `raw/micro.json`。

| 入力 | 旧CPU秒 | 新CPU秒 | CPU差 | 壁時間差 |
|---|---:|---:|---:|---:|
| random150 | 0.805312 | 0.627365 | -22.1% | -22.1% |
| random300 | 0.873514 | 0.711339 | -18.6% | -18.4% |
| random63 | 0.815403 | 0.650965 | -20.2% | -20.0% |
| plateau | 0.359778 | 0.293301 | -18.5% | -18.4% |
| ascending | 0.457607 | 0.322667 | -29.5% | -29.3% |
| descending | 0.408484 | 0.326506 | -20.1% | -20.1% |
| invalid | 0.686093 | 0.560244 | -18.3% | -18.2% |
| fasta | 0.306258 | 0.244663 | -20.1% | -20.1% |
| long | 0.945204 | 0.792018 | -16.2% | -16.4% |
| k1 | 0.575066 | 0.268989 | -53.2% | -52.6% |

外部契約を維持した対象外kと早期returnもwarmup+交互7組で測定した（`raw/boundaries.json`）。

| 入力 | CPU差 | 壁時間差 |
|---|---:|---:|
| k0 | +0.05% | -0.48% |
| fallback64 | -0.09% | -0.35% |
| fallback127 | +0.99% | +0.75% |
| short | +0.40% | +0.61% |
| empty | +0.07% | +0.32% |

k127のCPU +0.99%等、対象外では小幅な変動がある。k0/64はほぼ同等。short/emptyは32,000,000呼び出しを約0.1秒で処理するfixtureで、差は0.4%以内。対象kのCPU改善をE2E速度向上とは解釈しない。

## メモリとstackの交換

別allocator binaryの64read計数（`raw/allocations.json`）では150bp/k27で128alloc・35,584byte→64alloc・7,936byte。結果vectorは維持し、queue 1alloc/read（432byte/read）を除く。k63ではqueue 1,008byte/readを除く。昇順等で旧VecDequeがk+1を一時収容してgrowする場合の追加allocもなくなる。

arm64最適化microの関数frameは旧176byte→新752byte（+576byte）。ring自身は592byte。`raw/stack-prologues.txt` と `raw/micro.s` で確認。再帰なし、frameはread長に依存しない。`/usr/bin/time -l` の別5組RSS中央値はrandom150 1,998,848→1,982,464byte、10kb 3,358,720→3,358,720byteで、ページ粒度のRSS差を改善主張には使わない（`raw/memory.json`）。

## 退けたingest共用

`rejected-ingest.patch` は同queueをingestにも適用した試作で、最終patchに含めない。`ingest/{baseline,candidate}` のprobeは実crateにlinkし、64bucketに160,000readを実際に書き、drop flushまでをinner_wall、読戻しchecksumと削除までをprocess wall/CPUとして別々に記録した。各fixture warmup+交互7組。bucket bytes/digestは全組同一。

| 入力 | process CPU差 | process壁差 | ingest+flush壁差 |
|---|---:|---:|---:|
| random150 | +1.1% | +1.0% | +1.8% |
| random63 | +0.4% | -1.1% | -4.0% |
| plateau | -1.9% | -0.3% | -0.1% |
| invalid | +14.3% | +22.2% | +29.6% |
| fasta | -1.7% | -2.7% | -5.6% |

invalidでは7組すべてCPU退行。割り当て削減だけでは採用しない。これ以上のingest変更は本案のscopeから外した。raw結果は `raw/ingest.json`。probeのcandidate binaryは撤回前sourceでbuildしたもの。再現時は固定baselineに `rejected-ingest.patch` を適用したコピーへdependency pathを向ける。

## 正しさ・最終チェック

`quality_queue_tests.rs` は旧public関数の凍結oracleと比較する。全k=0..65,127,usize::MAX、len=0..10000境界、FASTA/FASTQ、quality長不一致、0/255・clamp境界、等値・昇順・降順、ACGT/lower/U/N/invalid、random10,000件。micro側も34,480ケース一致。N後のsuffix-minimum挙動を明示assertする。

最終patchで `cargo fmt --all -- --check`、`cargo test --locked -p mintx-kmer`（26 tests）、`cargo test --locked --release -p mintx-kmer`（26 tests）、`cargo build --locked --release -p mintx-v2 --bin mintx-v2` 通過。`final-checks.json` と `raw/final-*.log` を参照。baselineへのpatch適用check・candidateからのreverse適用checkも通過。

初回ingest追加fixtureはconstructorに不許可のk1を使い1件失敗したため、許可k3..63に訂正した。訂正後は27tests debug/releaseが通過し、全kでlegacy window evidence経由のcounterとbucket bytes・observation・invalid counter一致。そのtestはingest試作とともに最終patchから外し、`rejected-ingest-tests.rs` に保存。

本案では全workspace Rust/Python suiteとassembly E2Eは未実行。親タスクが統合検証を行う。release candidate binaryは `/tmp/mintx-perf-20261023/candidate-10/target/release/mintx-v2`。

再実行は `python3 /opt/benchmark/user/repos/mintx/work/performance-ten-20261023/run_locked.py <command>` を使う。`run_checks.py`/`run_final_checks.py` はbuild/testの記録用。`micro.rs` が完全な比較ソース。
