# パフォーマンス改善10案の検証（2026-10-23）

10人のサブエージェントに1案ずつ割り当て、**8案をmainへ採用、2案を不採用**とした。採用後に全体テスト、旧版との出力比較、100k/1Mペアの反復実行を行った。測定で支持されたのは主にCPU仕事量と局所的な確保削減であり、パイプライン全体の一律な壁時間短縮・RAM削減は主張しない。

基準commit: `beee8d98e0fc83807243b20e7345155dbfc2ebc1`（0.3.3）。実装commit: `54003519628378a2a629f367e2c3776fd7d355b5`。性能検証時点では依存、公開API、ファイル形式、CLI出力、バージョンを維持した。後続の0.3.4への更新とGitHub push用チェックは[公開前検証記録](evidence/publish-0.3.4-2026-10-23.json)を参照。

## 10案と採否

CPU差は各局所ベンチの旧/新中央値による。異なる測定条件の割合を足して全体改善率にしてはいけない。詳細な入力、反復、失敗した試作、rawデータは各案のリンクにある。

| 案 | 対象と最終変更 | 主な検証結果 | 判定 |
|---|---|---|---|
| [01](evidence/performance-ten-2026-10-23/01-correction/report.md) | 置換補正のループ順を替え、窓のmask計算を3候補で共有 | k21/31/33の誤り入力で局所CPU約5.6–10%減、k63は中央値で差なし。membership照会回数は同じ。80,640参照ケースと複数編集が一致 | 採用 |
| [02](evidence/performance-ten-2026-10-23/02-bridge/report.md) | bridge探索のmax_hops≤32でpath自体を訪問集合に使う。長い探索はHashSet維持 | 深さ4/8/16の局所CPU約46–73%減。376,064比較で解の順序を含め一致。32/33境界を恒久テスト | 採用 |
| [03](evidence/performance-ten-2026-10-23/03-reader/report.md) | FASTA/FASTQのseq/qual行でReader内bufferを借用 | gzip局所CPU7.46%、plain12.5%減。200k recordの確保呼出し1,400,014→800,014、要求bytes98,556,408→57,956,408。headerは所有を維持 | 採用 |
| [04](evidence/performance-ten-2026-10-23/04-observed/report.md) | observed-edge ingestの直前lookup結果を再利用 | 長さL≥2の連続窓で照会2(L−1)→L、孤立窓0→0。root lock再測定のdense k31 CPU3.48%、k63 9.30%減。標準balancedでは無効なオプション | 採用 |
| [05](evidence/performance-ten-2026-10-23/05-canonical/report.md) | pathの逆向きVecを作らず、その場で正規化。新規classのみshrink | 反復class処理CPU約24.7%減。実20k readsのclass path保持容量815,760→533,168B。全uniqueの構築+破棄は約5%減、挿入単体では小幅悪化を否定できない | 採用 |
| [06](evidence/performance-ten-2026-10-23/06-contains/report.md) | contains_pathの長さ1だけ逆向きVecを省く | 該当局所CPU約38%減、forward miss時の1確保16B→0。一般長・stack案は反復部分一致で退行し撤回。EMのf64 bitsも比較 | 限定採用 |
| [07](evidence/performance-ten-2026-10-23/07-terminal/report.md) | terminal keyをk≤32でu64、k>32でu128保持 | 200k transcript fixtureのindex heap容量29,360,128→25,165,824B（14.29%減）。k27/32 lookup CPU約19%減。k63実入力では全体改善は未確立 | 採用 |
| [08](evidence/performance-ten-2026-10-23/08-placement/report.md) | placement hitをstream化し最長segmentだけ保持 | 局所heapは減るが、実100kの壁時間が3/3組で3.0–3.7%悪化、CPU中央値も1.04%増。正しさの一致だけでは採用しない | 不採用 |
| [09](evidence/performance-ten-2026-10-23/09-exact-set/report.md) | ExactKmerSetのoccupied bitmapをsentinelへ | heap約1.54%減に対し、miss CPU11.29%、mixed10.42%、build9.09%増 | 不採用 |
| [10](evidence/performance-ten-2026-10-23/10-quality/report.md) | minimum_window_qualitiesのk=1..63を64slot ringへ | 局所CPU16.2–53.2%減、150/300bp約19–22%減。queueの確保を1回/read削減。arm64 micro測定のstack frameは+576B。ingestへの共用はinvalid入力CPU14.3%悪化で撤回 | 限定採用 |

## 実パイプラインの比較

Apple M2 Max、12論理CPU、64GiB、macOS 27.0.1 arm64、Rust 1.99.1。`--locked --release`、thin LTO、codegen-units=1、panic=abort、8threads、同じgzip入力、同じCLI設定を使った。基準はgit archiveから新しくbuildし、最終候補も同profileでbuildした。

各panelはwarmup 1組を除外し、順序をAB/BAで交互にした3組の中央値。自タスクのbuild/測定は共有lockで直列化した。外部ジョブは停止せず、ホスト負荷は管理していない。入力は公開Arabidopsis DRR016127で、1Mは同一accessionのscale-upであり独立した生物学的holdoutではない。入力とbinaryのSHA-256、全コマンド、loadavgは[raw evidence](evidence/performance-ten-2026-10-23/README.md)に記録した。

CPUはprocess user+sys秒の合計で、thread数で割っていない。壁時間はPython側の実経過秒、peak RSSはmacOS `/usr/bin/time -l` のbytes。以下の差は新−旧（負が削減）。RSSはMiB（1,048,576 bytes）。

| 条件 | CPU秒 旧→新 | CPU差 | 壁秒 旧→新 | 壁差 | peak RSS MiB 旧→新 | RSS差 |
|---|---:|---:|---:|---:|---:|---:|
| 統合8案・100kペア | 37.14 → 34.74 | -6.46% | 14.63 → 15.92 | +8.78% | 294.06 → 327.55 | +11.39% |
| 統合8案・1Mペア | 346.94 → 297.24 | -14.33% | 201.83 → 151.12 | -25.12% | 1613.06 → 1648.91 | +2.22% |
| 統合8案・100k・observed edges有効 | 49.27 → 45.27 | -8.12% | 28.67 → 31.11 | +8.52% | 299.94 → 282.31 | -5.88% |
| 02単独・100k | 38.40 → 37.37 | -2.68% | 21.00 → 18.44 | -12.20% | 334.16 → 333.53 | -0.19% |
| 03単独・100k | 39.68 → 40.25 | +1.44% | 38.81 → 36.39 | -6.25% | 329.73 → 293.17 | -11.09% |
| 07単独・100k・k63 | 37.99 → 37.58 | -1.08% | 12.58 → 12.66 | +0.61% | 307.31 → 321.25 | +4.54% |
| 08単独・100k（不採用） | 34.50 → 34.86 | +1.04% | 12.52 → 12.99 | +3.74% | 298.42 → 296.66 | -0.59% |

標準1Mペアの中央値ではCPU時間が-14.33%、壁時間が-25.12%、peak RSSが+2.22%となった。これは同一accession・同一ホスト・今回の3組に限る結果である。

中央値だけでばらつきを隠さないため、統合版の各pairも示す。下表のCPU/壁は「削減率」で正が改善、RSSは新−旧。

| 条件 | 各pair CPU削減 % | 各pair 壁削減 % | 各pair RSS増減 MiB |
|---|---|---|---|
| 標準100k | +8.16, +9.13, +4.05 | +9.31, +1.02, -12.80 | +33.48, +2.33, +34.83 |
| 標準1M | +14.40, +14.33, +12.40 | +25.80, +25.12, -2.42 | +83.67, -86.56, +79.23 |
| observed 100k | +7.00, +10.51, +12.32 | -8.52, +5.61, +47.57 | -20.06, +2.61, +4.34 |

標準100kではpeak RSSが全3組で増え、中央値+11.39%だった。既知の固定stack/stateの増加だけでは約35MBの差を説明できず、原因は未確定。同じbaselineの過去実行にも幅があるが、それを理由にこの増加を棄却していない。[別担当のメモリレビュー](evidence/performance-ten-2026-10-23/parent-memory-review.md)で所有buffer・保持capacity・stackを確認した。CPU削減を目的に採用し、この条件のRSS増をトレードオフとして明記する。全体RAM改善・全条件でのRAM不変は保証しない。

壁時間にはpairごとの変動があり、3反復と管理していない外部負荷から広い速度保証はできない。小さな差の断定、異なるpanel間の中央値の直接比較、局所heap容量と全体peak RSSの混同は避ける。他OS/CPU、異なるthread数、cold-cache、他accession/生物種、長鎖readの実パイプラインは未測定。

## 正しさと完了条件

- `cargo fmt --all -- --check`、`cargo test --locked --workspace --all-targets`：**818 passed**、0 failed/ignored。基準799件から19件追加し、新test moduleの登録・実行も監査。
- releaseの影響crate tests：285件とmintx-io 7件が通過（debugとの重複を別件数として合算しない）。`cargo build --locked --release --workspace --bins` 通過。
- Python 3.11.17で`compileall`と`unittest discover -s bench -p 'test_*.py'`：**1,191件通過、skipなし**。minimap2 v2.28をPATHに入れた。
- 統合3panelと単独4panelの**56実行すべて**でFASTA/tier/confidenceの7出力bytesと177の非時間report項目が旧版に一致。除外は時間項目だけで、設定・結果・メモリ統計項目に特例を設けていない。
- **18通りのCLI**でk=3/27/28/29/32/33/63、1/8threads、single/paired、observed、保持spill、FASTA、CRLF/multiline、空/短入力と異常入力を比較。GFA、obs/aggのbytes、終了code・エラー文も一致（一時ディレクトリのPID/nonceだけ正規化）。
- 通常の`mintx assemble --engine v2 --v2-balanced`も最終standaloneと7出力・177項目一致。公開APIやsaved-data形式変更なし。
- 別担当がsourceの境界条件と測定方法をcross-reviewした。初期04のstandalone依存差はroot Cargo.lockに合わせ再測定、02の親へ引継げない実行sessionは親で再実行、08のtest未登録は登録を訂正して再実行した。失敗・screening evidenceを残し、最終採否には訂正後を使用した。

[最終監査JSON](evidence/performance-ten-2026-10-23/final-qa.json)は記録されたhashを信用するだけでなく、実ファイルを再hashし、CPU/RSSをstderrから読み直し、中央値とpair差を独立再計算した。測定後のsource hashも確認した。

## 再現

依存・toolchain・input hashesは[environment.json](evidence/performance-ten-2026-10-23/environment.json)。完全なコマンドは各`raw.json`の`cmd`を参照する。macOSのtime形式、絶対path、既存work配下の公開入力を利用したharnessであり、別環境ではpathと計時方法の調整が必要。

```sh
cargo test --locked --workspace --all-targets
cargo build --locked --release --workspace --bins
python3 work/performance-ten-20261023/ab_benchmark.py \
  --baseline /tmp/mintx-perf-20261023/baseline/target/release/mintx-v2 \
  --candidate target/release/mintx-v2 \
  --out work/performance-ten-20261023/repeat-1m --pairs 1m --lock-per-pair
```

`work/`のharnessは証拠bundleにも同名で保存した。rawパッチ・凍結oracle・source・lock・測定ログはレビューと再測定のため保持し、reads・生成assembly・実行binary・build treeはcommitしない。
