# 案02: 短いbridge探索のvisited確保・Hashを省く

基準は `beee8d98e0fc83807243b20e7345155dbfc2ebc1`。検証コピーは `/tmp/mintx-perf-20261023/candidate-02`。本体worktreeのproduction sourceは編集していない。

`unique_bridge` のvisitedはDFSの `path` と同じ内容なので、`max_hops <= 32` の場合は既存pathのmembershipを調べる。既定値16を含む短い探索のHashSet確保・hash insert/removeを省く。`max_hops > 32` は従来のHashSetを維持し、長い経路の二乗走査を避ける。path数・列挙順序・orientation・内部塩基数・start==targetの特例は変更しない。

## 成果物

- `candidate.patch`: production最小差分と、既存base-limitテストの8/32/33 hop境界確認。
- `verification.patch`: 旧DFSを参照実装として追加する一時的なcrate差分テスト。production patchと分離して保存。
- `bridge_micro.rs` / `bridge_micro_hybrid.rs`: 全path版 / bounded版の旧実装との完全比較とwall microbench。
- `bridge_micro_path_cpu.rs` / `bridge_micro_hybrid_cpu.rs`: 各batchにDarwin process CPU clockを追加した再測定。
- `*-raw.json`, `*-summary.json`, `*-time.txt`: 生測定、中央値・範囲、プロセス全体のwall/CPU/RSS。
- `validation.json`, `tests.log`, `release-build.log`, `fmt-check.log`, `patch-metadata.json`: 検証記録。

## 正しさ

microは実際のDFS関数を抽出し、UnitigGraphの隣接リスト・unitig長と同じインターフェースを持つ小型fixtureへ接続したもの。実UnitigGraphについては別途crate差分テストを実行した。各micro binaryで376,064比較を実施し、旧DFSと候補の `unique_bridge` の返すpath、および `enumerate_bridges` の全列挙ベクトル（順序を含む）が完全一致した。3ノードの全512有向隣接パターンと孤立orientation、さらに固定seedの1,000個の16 orientationグラフを使った。hop上限0/1/2/3/4/8/16/32/64、塩基上限0/1/2/4/8/16/64/usize::MAXを組み合わせ、cycle、両orientation、start==target、到達不能、0/1/複数解を比較した（全組み合わせではなくsourceに記したpanel）。列挙結果0解270,345件、1解80,853件、2解以上24,866件。

初回検証harnessは解数を最大2と仮定したhistogramで失敗した。旧DFSは子の2解から戻った祖先がtargetを追加して2を超える解を一時保存し得るため、集計だけを0/1/>=2へ修正した。列挙挙動はそのまま維持し、修正後は比較が成功した。初回ログも保存した。

`cargo test --locked -p mintx-evidence` は既存25件と一時差分テスト1件の計26件成功。`cargo fmt --all -- --check`、releaseの `mintx-v2` build、基準コピーへの `git apply --check --whitespace=error candidate.patch` も成功。最後に既存テストへ追加した8/32/33境界のfocused testはqueue済みで、親が結果を回収する。26件成功には一時参照テストでの32/33全組合せ比較が含まれるが、恒久テストの最後の拡張はまだ未実行。

## 性能測定

共通 `../environment.json` を参照。Apple M2 Max / macOS 27.0.1 arm64 / rustc 1.99.1、`rustc -O --edition=2021`。各グラフは測定前に構築し、各版のbatch warmup後に7反復し、AB/BA順を交替した。返り値と引数はblack_box。深さ4/8/16/32/64/128/256/512について、直線、後方cycle、target不在、base上限で早期終了を測った。両版が同じbinary・同じグラフ・同じ呼出数を使う。

初回wall測定は外部負荷によるばらつきが大きく、bounded版microプロセスは28.38s wall / 7.62s CPUだった。長い経路で実質同じHashSetコードの中央値にも大きな揺れがあったため、wall中央値だけで改善率を確定しない。再測定はSDK `_time.h` で定義を確認した `clock_gettime_nsec_np(CLOCK_PROCESS_CPUTIME_ID=12)` を使い、CPU時間とwall時間の双方を各batchに記録する。共通lockで自分たちのbuild/測定は直列化したが、他repoのホスト作業は制御していない。

選抜提案は **bounded版のみ有望、追加CPU/E2E確認を親へ引き継ぐ**。全path版は深さ512の直線でwall中央値36,403nsから118,148nsへ退行したため採用しない。bounded版の深さ4/8/16ではwall中央値に大きい短縮が見える（例: 深さ16直線5,196ns→793ns）ものの、外部負荷のばらつきが大きい。短縮率の確定と長経路の小さなoverhead判定にはCPU再測定を使う。E2E改善は未確認。

親からの明示指示により、queue済みのCPU再測定と追加境界testは動かしたまま担当を終了する。これらの結果を回収するまでは、追加境界testの成功やCPU短縮率を確定結果として扱わない。

## 再現

```sh
python3 work/performance-ten-20261023/run_locked.py python3 work/performance-ten-20261023/02-bridge/run_path.py
python3 work/performance-ten-20261023/run_locked.py python3 work/performance-ten-20261023/02-bridge/run_hybrid.py
python3 work/performance-ten-20261023/run_locked.py python3 work/performance-ten-20261023/02-bridge/run_cpu.py
python3 work/performance-ten-20261023/run_locked.py python3 work/performance-ten-20261023/02-bridge/validate_candidate.py
```

上記validationは一時検証テスト入りのcandidate copyを使う。基準コピーへcandidate.patchとverification.patchを順に適用すれば同じテストを再現できる。

## 親への引き継ぎ

正式release binary: `/tmp/mintx-perf-20261023/candidate-02/target/release/mintx-v2`。SHA-256は `patch-metadata.json`。

100k/1M E2Eは親からの分担変更により未実施。親が共通 `ab_benchmark.py` を使い、FASTA/confidence/tierのhash、非時間report、CPU/wall/RSSを比較する。microの改善をE2E全体の改善率として扱わない。本体へのapply/commitも親が担当する。

## 引き継ぐ実行中セッション

親の2026-10-23指示により残したもの。`functions.exec` 内の `tools.write_stdin` でpollできる `exec_command` session_id。

| session_id | 状態（引き継ぎ時） | command |
|---|---|---|
| `62357` | 共通lock待ち | `python3 /opt/benchmark/user/repos/mintx/work/performance-ten-20261023/run_locked.py python3 /opt/benchmark/user/repos/mintx/work/performance-ten-20261023/02-bridge/run_cpu.py` |
| `63264` | 共通lock待ち | `python3 /opt/benchmark/user/repos/mintx/work/performance-ten-20261023/run_locked.py cargo test --locked -p mintx-evidence unique_pair_bridge_obeys_internal_base_limit --manifest-path /tmp/mintx-perf-20261023/candidate-02/Cargo.toml` |

CPU scriptが完了すると `path-cpu-{raw,summary}.json` と `hybrid-cpu-{raw,summary}.json` が生成される。`run_cpu.py` は共通lockの外から追加で実行しないこと（既存sessionが保持するwrapper内で正常に進む）。CPU script自身はlockを取らず、入れ子lockはない。

focused testはstdoutをセッションへ返す。親は回収結果をlogへ保存し、必要な最終format checkとE2Eを実施する。候補のproduction変更は凍結済み。最後の変更はcfg(test)の既存テスト拡張なので、成功済みrelease binaryのproductionコードと同一。
