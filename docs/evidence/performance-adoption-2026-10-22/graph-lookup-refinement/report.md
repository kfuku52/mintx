# Graph lookup refinement: isolated candidate

**実装・影響テスト・fresh release buildまで完了。性能の採否は親のAB測定待ち。** 元リポジトリの製品sourceとcommitは変更していない。

baselineは`1db5f1f6c6cdf7402174b74864ecb224133ec9bb`を`git archive`して作成。候補は`/tmp/mintx-adoption-20261022/candidate-graph`。07/08の変更は含めない。tracked sourceの変更は`crates/mintx-cdbg/src/lib.rs`のみで、差分テスト用の`lookup_refinement_tests.rs`を追加した。Cargo.toml/lockや公開APIは変更しない。

実装は3点。

- `compact_unitigs`の2つの外側走査でbase昇順0..4を維持し、outgoing maskと各base時点のlive used maskを先に確認する。walkによるreverse arc mark後に古いunused maskを使わない。未使用arcだけsuccessorをresolveし、missing targetは旧iteratorと同じくskipする。
- private `walk_unitig`へ既知のfirst nextを渡し、linear walkでも`successors(...).next()`のnext stateをcarryする。同じarcのsuccessorを再計算しない。used check、reverse mark、sequence/node append、停止条件、add_walkとcoverage/quality集約順は維持する。
- `attached_weak_tip`のcollect-to-Vecをiteratorのfirst/second判定へ置換。valid successorが0/1/2以上という旧判定を維持し、out_degreeには置換しない。cycle検出のHashSetは維持する。

profileと静的レビューが示した重複lookupと短命Vecが対象である。sampleのflatstack件数はparallel waitingを含むため、CPU時間比率として引用しない。大きなcache配列や依存、追加のheap allocationは導入していない。

## 検証

`cargo test --locked -p mintx-cdbg --all-targets`、同じ`--release`、`cargo fmt --all -- --check`が成功。cdbgは既存14+新規3の**17 passed / 0 failed**。新規テストには7ffc716から固定したcompact/walk/weak-tip/prune/boundary-indexのreferenceを保持した。

- k3/5/27/32/33/63、4つの固定random seed、build threads1/4、observed-edge pruning前後。分岐・高supportの独立periodic cycle・homopolymer selfloop・palindrome・isolated/empty graphを含む。
- packed words/base length、unitig順とendpoint、coverage/qualityのf32 bits、両方向sequence、successor/predecessor列、GFA bytesを完全比較。
- private walkのseq/node列とused maskを、先頭arcが使用済み・reverse arcに事前markがある場合も旧walkと比較。
- weak tipのtrusted count境界、長さ上限の直前/一致/直後と0/usize::MAX、protected key、削除statsと再構築graphを比較。
- inconsistent graphでmask bitのtargetがmissingでも、有効successor1個をout_degree=2と取り違えないfixtureと、dangling maskだけのisolated graphを比較。

`cargo build --locked --release -p mintx-v2 --bin mintx-v2`が成功。binaryは次の通り。

```text
/tmp/mintx-adoption-20261022/candidate-graph/target/release/mintx-v2
sha256: fe2fe8c127e344406691f2a075e335add0c495c65f1bef3dffb79fe709995d9b
```

## 再現と成果物

共通wrapperがnative toolchain環境と共通benchmark.lockを設定する。

```sh
cd /tmp/mintx-adoption-20261022/candidate-graph
python3 /tmp/mintx-perf-20261022/run_locked.py cargo test --locked -p mintx-cdbg --all-targets
python3 /tmp/mintx-perf-20261022/run_locked.py python3 /opt/benchmark/user/repos/mintx/work/performance-adoption-20261022/graph-lookup-refinement/validate.py
```

[完全patch](candidate.patch)、[lib差分](production.diff)、[差分テストsource](lookup_refinement_tests.rs)、[source provenance](source.json)、[変更範囲・SHA](source-diff-summary.json)、[binary SHA](binary.json)、[debug test](test-debug.log)、[release test](test-release.log)、[release build](build-release.log)、[fmt](fmt-check.log)、[検証結果](validation.json)、[patch reverse check](patch-check.log)を保存した。

このagentでは全工程AB、CPU/RSS測定、combined1M、全workspace/root targetのdelivery tests、Python suiteを実行していない。親が独立graph候補のABとroot integration後のcombined1M、docs/testing.mdのdelivery entrypointを担当する。まだ速度・RAMの改善率は主張しない。
