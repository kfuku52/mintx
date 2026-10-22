# 案10 再現手順

元commitは `cdae89a3aa56bc2cda92ac84e33de74808d9d3a1`、Rust 1.99.1 / aarch64-apple-darwin、release thin LTO / codegen-units=1。親が作成した `/tmp/mintx-perf-20261022/{baseline,candidate-10}` を使用した。製品checkoutは編集しない。

fresh copyが必要なら元commitを別ディレクトリへ `git archive` で展開し、candidate側に `candidate.patch` を適用する。既存の変更済みcandidateへ重ねて適用しない。toolchainと共通lockの場所は `run_locked.py` に記録されている。

```bash
python3 /tmp/mintx-perf-20261022/run_locked.py cargo test --locked -p mintx-kmer --manifest-path /tmp/mintx-perf-20261022/candidate-10/Cargo.toml
python3 /tmp/mintx-perf-20261022/run_locked.py cargo build --locked --release -p mintx-v2 --bin mintx-v2 --manifest-path /tmp/mintx-perf-20261022/candidate-10/Cargo.toml
python3 /tmp/mintx-perf-20261022/ab_benchmark.py --baseline /tmp/mintx-perf-20261022/baseline/target/release/mintx-v2 --candidate /tmp/mintx-perf-20261022/candidate-10/target/release/mintx-v2 --out /tmp/mintx-perf-20261022/recheck-10-ab100k
```

E2E入力は以下の固定100kペア。SHA-256は `ab100k/raw.json` にある。全8runのFASTA・confidence・tier SHA-256も同ファイルに記録。通常CLIのbalancedとstandalone balancedの出力同一性は親が別途検証済み。

- `/opt/benchmark/user/repos/mintx/work/real-rnaseq-drr016127-3m-20260720/data/pilot100k/reads_1.fq.gz`
- `/opt/benchmark/user/repos/mintx/work/real-rnaseq-drr016127-3m-20260720/data/pilot100k/reads_2.fq.gz`

microprobeはbaseline/candidateのソースを同じ実行ファイルへincludeしてfinish関数を比較する。fixtureのcopyと結果fingerprint計算は内部finish timerの外。`/usr/bin/time -l`のRSSはprocess全体。warmupを除外し交互5組。

```bash
python3 /opt/benchmark/user/repos/mintx/work/performance-ten-20261022/10-single-chunk/make_probe.py
mkdir -p /tmp/mintx-perf-20261022/candidate-10/crates/mintx-kmer/examples
cp /opt/benchmark/user/repos/mintx/work/performance-ten-20261022/10-single-chunk/perf_single_chunk.rs /tmp/mintx-perf-20261022/candidate-10/crates/mintx-kmer/examples/perf_single_chunk.rs
python3 /opt/benchmark/user/repos/mintx/work/performance-ten-20261022/10-single-chunk/microbench.py
```

`microbench.py`自身が共通flockを確保し、probe build・synthetic fixture生成・測定を直列実行するため、`run_locked.py`で二重に包まない。既存結果を保存したい場合は結果dir一式を複製し、scriptのoutとincludeパスを調整する。

実bucket4本は案04で固定入力のmate1をk27・64 bucketでcountしたものをread-onlyで再利用した。必要なら `python3 /tmp/mintx-perf-20261022/run_locked.py python3 /opt/benchmark/user/repos/mintx/work/performance-ten-20261022/04-radix-sort/collect_real.py` で再生成する。各fixtureのSHA-256は `micro-raw.json`。最終再現scriptはこれらが欠けた場合に失敗し、実bucket評価を黙って省略しない。

変更したproduction/testファイルのformat checkは親が独立に実行しexit 0を確認した。

```bash
/tmp/mintx-perf-20261022/tools/rustup/toolchains/stable-aarch64-apple-darwin/bin/rustfmt --check --edition 2021 /tmp/mintx-perf-20261022/candidate-10/crates/mintx-kmer/src/lib.rs /tmp/mintx-perf-20261022/candidate-10/crates/mintx-kmer/src/single_chunk_tests.rs
```

`fmt-check-parent.log`は成功時の空log。自分の重複したlock待ちfmt jobは、この独立確認後に停止した（`fmt-queued-cancelled.log`）。
