#!/usr/bin/env python3
"""Render the final report only after all paired panels and the audit pass."""
import json
import subprocess
from pathlib import Path

ROOT = Path('/opt/benchmark/user/repos/mintx')
WORK = ROOT/'work/performance-ten-20261023'
EVIDENCE = ROOT/'docs/evidence/performance-ten-2026-10-23'
load = lambda name: json.loads((WORK/name).read_text())
qa = load('final-qa.json')
assert qa['status'] == 'pass'
commit = subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=ROOT, text=True).strip()
assert commit != qa['baseline_commit'], 'Commit the validated source before rendering the final report'

def panel_row(label, path):
    s = load(path+'/summary.json')
    b, c = s['baseline'], s['candidate']
    def values(key, factor=1):
        return f"{b[key]/factor:.2f} → {c[key]/factor:.2f}"
    return (f"| {label} | {values('cpu_median_s')} | {-s['cpu_reduction_percent']:+.2f}% | "
            f"{values('wall_median_s')} | {-s['wall_reduction_percent']:+.2f}% | "
            f"{values('rss_median_bytes',1048576)} | {-s['rss_reduction_percent']:+.2f}% |")

rows = '\n'.join(panel_row(label, path) for label, path in [
    ('統合8案・100kペア', 'combined-ab100k'),
    ('統合8案・1Mペア', 'combined-ab1m'),
    ('統合8案・100k・observed edges有効', 'combined-observed100k'),
    ('02単独・100k', '02-bridge/ab100k'),
    ('03単独・100k', '03-reader/ab100k'),
    ('07単独・100k・k63', '07-terminal/ab100k-k63'),
    ('08単独・100k（不採用）', '08-placement/ab100k'),
])
s1 = load('combined-ab1m/summary.json')
one_million = (f"標準1Mペアの中央値ではCPU時間が{-s1['cpu_reduction_percent']:+.2f}%、"
               f"壁時間が{-s1['wall_reduction_percent']:+.2f}%、peak RSSが{-s1['rss_reduction_percent']:+.2f}%となった。"
               "これは同一accession・同一ホスト・今回の3組に限る結果である。")
pair_lines = []
for label, path in [('標準100k','combined-ab100k'),('標準1M','combined-ab1m'),('observed 100k','combined-observed100k')]:
    pairs = qa['panels'][path]['measured_pairs']
    def sequence(key, factor=1):
        return ', '.join(f"{p[key]/factor:+.2f}" for p in pairs)
    pair_lines.append(f"| {label} | {sequence('cpu_reduction_percent')} | {sequence('wall_reduction_percent')} | {sequence('rss_change_bytes',1048576)} |")

text = f'''# パフォーマンス改善10案の検証（2026-10-23）

10人のサブエージェントに1案ずつ割り当て、**8案をmainへ採用、2案を不採用**とした。採用後に全体テスト、旧版との出力比較、100k/1Mペアの反復実行を行った。測定で支持されたのは主にCPU仕事量と局所的な確保削減であり、パイプライン全体の一律な壁時間短縮・RAM削減は主張しない。

基準commit: `beee8d98e0fc83807243b20e7345155dbfc2ebc1`（0.3.3）。実装commit: `{commit}`。ローカルcommitのみ。依存、公開API、ファイル形式、CLI出力、バージョンは維持した。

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
{rows}

{one_million}

中央値だけでばらつきを隠さないため、統合版の各pairも示す。下表のCPU/壁は「削減率」で正が改善、RSSは新−旧。

| 条件 | 各pair CPU削減 % | 各pair 壁削減 % | 各pair RSS増減 MiB |
|---|---|---|---|
{chr(10).join(pair_lines)}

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
python3 work/performance-ten-20261023/ab_benchmark.py \\
  --baseline /tmp/mintx-perf-20261023/baseline/target/release/mintx-v2 \\
  --candidate target/release/mintx-v2 \\
  --out work/performance-ten-20261023/repeat-1m --pairs 1m --lock-per-pair
```

`work/`のharnessは証拠bundleにも同名で保存した。rawパッチ・凍結oracle・source・lock・測定ログはレビューと再測定のため保持し、reads・生成assembly・実行binary・build treeはcommitしない。
'''
(ROOT/'docs/performance_ten_proposals_2026-10-23.md').write_text(text)
EVIDENCE.mkdir(parents=True, exist_ok=True)
(EVIDENCE/'README.md').write_text(f'''# Ten-proposal performance validation evidence

Baseline: `beee8d98e0fc83807243b20e7345155dbfc2ebc1`.
Validated implementation: `{commit}`.
See the [Japanese result report](../../performance_ten_proposals_2026-10-23.md).

Ten distinct subagents investigated proposals 01–10 against isolated copies of the same baseline. The parent adopted 01–07 and the limited 10 change. 08 and 09, general reverse-containment variants and shared ingest-ring variants remain rejected experiments. Agent reports describe their historical isolated stage; the parent report and final-qa.json describe the final integration. Do not interpret an isolated report's “not yet applied” as the final decision.

`environment.json` records the platform, root-lock release profile and fixed input SHA-256. `integrated-source-sha256.json` identifies all measured final crate sources and Cargo files. `integrated.patch` is the complete final code/test difference from baseline. `final-qa.json` independently rehashes all 56 pipeline runs (392 emitted files), 18 CLI cases including retained spill bytes, the normal CLI frontend, input files, binaries, and final sources. All 177 non-timing report fields matched without an allowed-difference exception.

The result JSONs preserve absolute original paths. Binaries and build trees were not copied. The harnesses are platform-specific review artifacts: adjust paths and macOS `/usr/bin/time -l` or process-CPU timing when reproducing elsewhere. Read inputs and emitted FASTA/GFA/confidence bodies are omitted; their hashes remain. Extraction/generation sources and frozen oracles remain where used. Public DRR016127 100k and 1M subsets are the same accession, not independent biological validation. Exact regeneration requires those subsets matching the hashes.

Each final E2E panel has one warmup pair plus three measured alternating pairs. `raw.json` retains every sample; `summary.json` excludes warmup. All final E2E comparisons use the same root production lock/profile. Some initial standalone micro screens had a dependency mismatch or asymmetric inlining. `pre-root-lock`, `pre-root-lock-screen`, `initial`, `pre-refinement`, `initial-inline` and `cached-inline` retain these historical screens, not final evidence. Final 03/04 repeats use checked root-lock versions. 07's final wrappers use matched inline policy; its construction-time allocator instrumentation is not pure production timing. 05 reports insertion and class-lifecycle effects separately. Early fixture/harness failures and fixes are retained instead of rewriting the history.

Own builds and timed work were serialized by a shared flock; unrelated host activity was not stopped. CPU is aggregate user+sys, wall is elapsed time, peak RSS is the macOS byte count. Capacity, requested-allocation bytes, stack-frame size and peak RSS are different metrics. Standard 100k RSS increased in all three pairs; its cause is unresolved. See `parent-memory-review.md`. Do not convert local reductions into global speed or RAM guarantees.

`delivery-checks.json`, Rust/Python logs, `rust-registration-audit.json`, `cli-regression/results.json`, `frontend/result.json`, `cross-review-correctness.md`, `cross-review-methodology.md` and parent follow-up reports document verification and review. Final root tests contain 818 passing Rust tests, 292 affected release repeats, and 1,191 Python tests without skips. 08's new tests were initially not registered; corrected isolated logs prove registration before the final rejection. 02's queued child sessions were not transferable; the parent reran them and records that failure in the follow-up.

The source below `01-*`…`10-*` includes frozen baselines and experiments for review; none is linked into the distributed product. Some intentionally rejected variants are included as patches. Raw patch context can contain trailing spaces representing empty context lines; preserve those verbatim rather than silently rewriting evidence. Source and prose passed separate whitespace checks.

`collection.json` records copied file hashes/sizes; it omits generated README and manifest. `manifest-sha256.json` covers every file in this bundle except itself. No source changes were made after final verification.
''')
print('Wrote final report and evidence README for', commit)
