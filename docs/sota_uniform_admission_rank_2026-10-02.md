# 支持配分による候補採択の診断

実験証拠の `work/`・machine-absolute pathはGit管理対象外のローカル／QNAP記録を指す。GitHubには元証拠を同梱していない。[保管先と現在の状態](sota_publication_status_2026-10-04.md)を参照。

短い現 Evidence Class を共有する全候補に、その Class の R/P/L 支持量を等分して採択 objective に反映する案を work 内で検証した。元の候補属性・生成時支持数・hard gate・baseline・component cap 16,384 は変更していない。参照／旧配列／遺伝子 ID は診断ラベルだけであり、順位付けには渡していない。この配分は global EM の posterior や独立した physical FR certificate ではない。

以下は2026-10-02のMac診断・再試行準備の記録である。当時の通常OFF100万ペア組立は固定の空きディスク下限を割って停止し、ON／品質評価は未実行だった。途中出力・未測定欄・固定packetは履歴として保持する。

その後のAudrey1 native比較は完了し、発現bi90はOFF466→ON467、元productionから7 gain / 2 lossだった。損失があるため採用保留、SOTA未達。現在の結果は[進捗](sota_progress_2026-10-02.md)と[2026-10-04の状態](sota_publication_status_2026-10-04.md)を参照。

## 全候補の cached 診断

元の診断 cache は閉じた 3 components の全 competing Classes を保持する scope であり、全 primary graph の Class cache ではない。全 205,007 候補（baseline 60,278、alternatives 144,729、31,630,556 path tokens）を読み、Class 164,536 件を使用した。gates を通る alternatives 88,294 と全 baseline で固定 pool 148,572 を作った。

| 項目 | primary: 全固定 pool の分母 | secondary: minlen ≥100 の分母 |
|---|---:|---:|
| 分母に入る候補 | 148,572 | 140,607 |
| 元採択から new / lost | 2,559 / 2,559 | 2,559 / 2,559 |
| qualified Class coverage | 156,830 →156,830 | 156,830 →156,834 |
| qualified Class new / lost | 2 / 2 | 6 / 2 |
| qualified phase coverage | 98,122 →98,121 | 98,122 →98,123 |
| qualified phase new / lost | 0 / 1 | 2 / 1 |
| AT2 old core の eligible rank | 17,505 →14,291 | 17,505 →14,296 |
| 再計算した全 component の cutoff | 2,357.9013280165136 | 2,358.26186203396 |

secondary は primary からさらに 3 new / 3 lost が変わる。短すぎる baseline 7,965 本への primary 支持配分は、Class 12,640 件に由来する R=14,215.589262758556、P=256.2741665718436、L=0、weighted mass=14,728.137595902244（全 weighted mass の約 2.055%）。secondary で qualified competitor が無い Class は 7,534 件、R=11,890／P=186／L=0 の元支持を未配分に残す。無い支持を追加していない。

baseline は各 Class の seed を含むため、baseline を含めた全 Class coverage の予約はこの scope で vacuous だった。qualified coverage と短い observed merge→fork phase は分けて集計した。長さ ≤5 unitigs の phase は全 2,897／qualified covered 2,866、両案とも new/lost 0。失った phase 1 件は 43-unitig の長い観測であり、短い phase の維持だけでは検出できない。

## 非 target の損失と最初の観測段階

Class 45547（R1/P1/L0）と 141222（R1/P0/L0）は両案で qualified covering candidate を失う。この ID は閉じた cache の origin index であり、全 primary cache の ID と同一とは主張しない。両 Class とも query logging mask の外側にある。

固定 pool の全 covering keys は baseline 48613（96bp、R1/P0）、48614（96bp、R2/P1）、alternative 8936（118bp、R2/P1）、102524（420bp、R53/P1）。baseline は保持されるが minlen 未満。8936 は元から枠外。唯一の元 qualified 採択 102524 は eligible rank 12,253 から primary 21,127／secondary 19,735 に下がり、gate を通ったまま枠外になる。全 saved pool にある failed-gate covers 4 件も別に保存している。Class／phase の全 covering path keys、元属性、rank、gate は下記 JSON にあり、この損失 ID に合わせて順位付けを変更していない。

| 診断用 old core | 最初の観測可能な差 |
|---|---|
| AT2G37180.1 | nomination に exact canonical path／DNA が存在。元 R3/P15 のまま両配分案で admission に入る。以後の EM/prune/terminal/final quality は未測定。 |
| AT1G31180.1 | old canonical core path が全 saved nomination pool に無い。順位変更では生成できない。 |
| AT5G14200.2 | 同上。 |
| AT3G53990.2 | 同上。raw-gap formal bi90 は別の配列で回収されており、old exact core の消失と formal reference loss は同義ではない。 |

Comparator／reference は生物学的真値と仮定しない。exact contiguous path compatibility と RC compatibility は Class 仮説の整合性であり、whole candidate の独立 raw FR 証明ではない。

## 固定実装と証明

元 frozen v9 の実 source inventory 37 files に helper 1 file を加えた private snapshot 38 files。変更した既存ファイルは work snapshot の infer include と V2 primary 呼出しだけで、全元 infer／producer／selector／EM 本体、LOW 呼出し、公開 Config／RunStats／4-arg infer を保存した。複製 infer を env 読み取りと admission call だけ戻すと元原文に完全一致する。

推論テスト 25 件（新 8／元 17）、新 Python completeness/CLI-contract 10 件、再利用 Python 20 件、release build が通過。既存 cached secondary と全 rank／Class／mass rows が byte exact、新 helper の全 144,729 alternative の old/new objective・fraction R/P/L・gate が float bits exact。これは **GFA 復元値同士**の証明であり、native graph f32 bits の再現証明とは別である。

通常 OFF/ON は同一 **Mac ARM native assembler**、最終品質は固定 **Linux ARM64 native evaluator** を用いる。Linux assembler の実装移植、runtime/RSS 優越、同環境の assembler 性能比較を完了したとは主張しない。評価は signature `64ab9837c8b7db24a3027d5b9632da380b95198b3f29fe06dd77ad8105babe4a`、全 bi90 sets/new/lost/chimera/splice/proper を予定し、四外部 FA は既存の同 signature 評価と照合する。

Native monitor は全 primary Class 400,000、候補 1,000,000、saved candidate tokens 96M、Class tokens 32M、gated pool tokens 64M、posting checks 256M、compatibility edges 128M、各 stage file 512MiB を hard bound とする。全 original／secondary ordered indices と selected metadata、native f32 coverage bits を保存し、OFF/ON の pre-admission bytes／gates／元 Float fields の完全一致を要求する。EM の内部 raw f64 bit variance と serialized 8 outputs の厳密一致は区別し、ここで許容誤差を追加していない。

64M は **全 baseline＋hard gate 合格 alternatives の complete compatibility pool** の制限である。minlen 未満の baseline を含む pool の token 総数を [source line 218](../work/sota-20261002/inference-uniform-qualified-assembly/source/crates/mintx-infer/src/uniform_qualified_work.rs:218) で数え、line 226 の ensure を通った後で pool／postings を作る。96M は別の上流保存制限であり、[line 178](../work/sota-20261002/inference-uniform-qualified-assembly/source/crates/mintx-infer/src/uniform_qualified_work.rs:178) の全 baseline＋全 deduplicated alternatives（gate 不合格も含む）の token 総数を line 183 で検査する。64M の比較 pool を 96M に拡張していない。全 primary の両実測 count は、通常 OFF が保存 stage に到達して検証されるまで unknown のままにする。

## OFF の disk guard 停止

開始時 free 24,345,808,896 B、約 40.12 秒後に固定 floor 12GiB（12,884,901,888 B）を割り、所有 process group を停止した。failed directory は logical 8,714 B／stat-allocated 12,288 B、tmp files 0。stdout/time は 0 B、report／before-admission complete marker は無いため、最後の完了 stage・candidate 数・全 primary Class 数は unknown。今回 directory の占有へ filesystem 全体の約 12.46GB 減少を帰属できない。原因は別途 storage inventory で確認する。guard・source・helper は維持し、追加 OFF 再実行は root の判断待ち。

## r2 の output-only 再実行準備

新しい [r2 wrapper](../work/sota-20261002/run_uniform_qualified_assembly_r2.py) は元 launcher をそのまま読み、module の `P` だけを別の実 directory `inference-uniform-qualified-assembly-r2` に束縛する。source／bin／freeze／cached-parity／preparation／plan／checks は元成果物への読取用 symlink。symlink 自体は OS の read-only mount ではないが、全書込先を新 runs 以下に限定して検査し、元 source/helper/binary は変更しない。bytecode の自動保存も無効にする。

command の変更は同じ binary への alias path と 6 出力／work paths、env の変更は `MINTX_WORK_UNIFORM_AUDIT` の新 stage path だけ。ON の既存 opt-in 値は同じ `1`。逆変換すると元 command/env 原文に一致する。shared lock、Docker checks、12GiB floor＋8.5GiB envelope、全 bounds、f32/gates/metadata、OFF 全8/non-time、ON pre-admission strict checks は元関数を呼ぶ。入力全 hash と全 control FA/GFA hash の再確認は元の実 launch preflight に残し、軽量 dry-run で実行済みとは扱わない。

純 Python fixture 6 件が通過し、元 main を模擬停止させた書込は新 temporary root だけだった。decorated `heavy_slot` の wrapper を見ていた最初の fixture 失敗も保存し、`inspect.unwrap` による元関数確認へ修正した。native process／build／新 raw pass／OFF retry／ON／quality は開始していない。準備時 free 11,859,214,336 B は floor 未満であり、capacity release は未受領。

SHA 固定を [retry-freeze.json](../work/sota-20261002/inference-uniform-qualified-assembly-r2/retry-freeze.json)（`b58607e2a6c240acf37eddc982c44932d8f6d39a5e6127f0a3c7c40f9f1ffd1d`）に保存した。wrapper SHA は `40f493a81c64eddd9f72928742a14415a8a7eb1ef300f475f81848379a2a0602`、元 launcher SHA は `2aa998224df04da0ba94b4b70dc416210fde406817e1af202f79c355fd469a91`。元 freeze／全 source38／binary／helper と r1 failed files の byte hash を確認済みである。全 primary actual counts と品質の未測定欄は null のまま保持する。

## 保存根拠

- 全 source/binary/check freeze: [freeze.json](../work/sota-20261002/inference-uniform-qualified-assembly/freeze.json)、SHA `bf5bfc5b2dcc558345d81f2d79a091db36849a90896afdbcd85af7f8165650d2`。
- Mac ARM binary SHA `129319cd58cea817d7b4135813e624b74216c6ce5e37b2822f6ba839cee209c1`。
- 完全 cached parity: [execution.json](../work/sota-20261002/inference-uniform-qualified-assembly/cached-parity/execution.json)。追加 raw scan／nomination／新 FASTA は 0。
- 非 target 全 covering keys／Class／phase／4 cores: [uniform-admission-rank-diagnosis.json](../work/sota-20261002/uniform-admission-rank-diagnosis.json)、SHA `c7eb9aff118064e0329c742ce47a2901d40a449919b566e5ce242937cbf8e218`。
- 失敗 OFF journal: [evidence.json](../work/sota-20261002/inference-uniform-qualified-assembly/runs/off-raw-gap-1m/evidence.json)、[disk attribution](../work/sota-20261002/inference-uniform-qualified-assembly/disk-guard-first-failure-attribution.json)。既存 posthoc first failure も保持。

採用判断は正式 full assembly／quality の実集合で行う。posthoc の AT2 採択だけで採用せず、他の Class／phase の損失を記録したまま進める。
