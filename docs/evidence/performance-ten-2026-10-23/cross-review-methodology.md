# 性能検証方法の独立監査

2026-10-23。基準 `beee8d98e0fc83807243b20e7345155dbfc2ebc1`。本監査は既存成果のread-only確認と再集計であり、build、benchmark、tests、production sourceの編集は行っていない。この文書のみ作成した。

結論: 監査した正式結果について、効果量の算術、warmup除外、baseline/candidateのwork量、出力同値性の記録に、統合を止める不一致は見つからなかった。ただし個別microの効果をassembly全体へ転用する根拠はなく、統合100k/1M、optional observed-edge E2E、delivery checksは本監査時点で未完了である。以下の限定事項を維持する必要がある。

## 検査範囲と実施した照合

01–07/09のreport、正式raw/summary、主要harness、初回失敗・refinement・親follow-upを確認した。08/10は別agentの検証中として今回の評価対象外。共通 `environment.json`、`baseline.json`、`run_locked.py`、`ab_benchmark.py` も読んだ。

正式microについて、生JSONから非warmup中央値を独立に再計算し、同じfixtureの両実装でwork量と出力controlが同じことを確認した。

| 案 | 再集計した正式データ | 確認内容 |
|---|---|---|
| 01 correction | 7 workloads / 112 rows | 同一loops、digest、7 measured pairs、wall/CPU中央値 |
| 02 bridge bounded CPU | 32 workloads / 448 rows | 同一iterations、7 pairs、CPU secondsからns/callと中央値、376,064差分比較の記録 |
| 03 reader | gzip/plain / 32 rows | 7 measured pairs、CPU/wall中央値、全scan checksum、146同値性entry |
| 04 observed | 6 workloads / 96 rows | 同一rounds・mask digest・index bytes、7 measured pairs、CPU/wall中央値 |
| 05 canonical initial | 6 workloads / 72 rows | 同一hash、5 measured pairs、CPU/wall/loop中央値 |
| 05 canonical batched | 2 workloads / 24 rows | 同一iterations/batches/lifecycle/hash、5 measured pairs、CPU/wall/loop/RSS中央値 |
| 06 contains final singleton | 27 workloads / 432 rows | 同一iterations/match数、7 measured pairs、CPU/wall中央値、別allocation資料 |
| 07 terminal final wrapper | 7 workloads / 112 rows | 同一checksum/key数/end数、7 measured pairs、CPU/wall/heap/peak/RSS中央値 |
| 09 exact set rejected | 7 workloads / 112 rows | lookup checksum、7 measured pairs、CPU/wall/RSS中央値。build checksumはallocation accountingとして区別 |

親の `02-bridge/ab100k`、`03-reader/ab100k`、`07-terminal/ab100k-k63` についてはsummaryのbooleanだけに依存せず、24 runsの実ファイルを読み直した。計168個のFASTA/confidence出力hash、各runの177非時間report値、現在のbinary SHA-256、rawのinput SHA-256と共通environmentの対応、threads/k/追加flagを照合し、すべて一致した。CPU/wall/RSSの3 measured pairs中央値も再計算してsummaryと一致した。

これらの実ファイル照合は既存結果を再計算したもので、parserやassemblyを再実行したものではない。input本体の再hashは今回行わず、rawと共通environmentの固定hash一致を確認した。

## 初回と正式結果の区別

- **01:** 初回失敗は繰返しk=5 truthの「2 editsになるはず」というfixture条件。保存されたstderrと修正記録、正式 `validation.json` の80,640比較/8,910 corrections/明示2 editsを確認した。productionの差分をfixture修正で隠したとの証拠はない。普通のreadとempty-solid rejection pathの改善率は区別されている。
- **02:** 初回histogramが解数を最大2と誤仮定した失敗は `initial-histogram-harness-*` に保存され、修正版は0/1/>=2の分類で旧列挙順をそのまま比較する。全path版の長経路退行と、採用候補の `max_hops <= 32` bounded版は混同されていない。depth32 fixtureは実際のhop budgetが35なのでHashSet側を測るcontrolであり、「32 hop以下の高速化」と解釈しない。
- **03:** root lockをseedする前のscreenは `pre-root-lock-screen/` に分離されている。正式結果はflate2 1.1.9等のroot lock版で、reportのCPU7.46%/12.50%、allocation60万回削減は正式版の値と一致する。
- **04:** nested Optionの初回版は `pre-refinement/`、正式版はrun境界だけのvalid-base先読み。reportの正式6 workload値は最終 `raw/raw.json` と一致し、初回の弱い結果を最終版へ転用していない。
- **05:** 36–37 msのunique insertion loopで見えた33% process CPU増は10 ms刻みの量子化として扱われる。後続の約2.4 CPU秒・graph構築破棄を含むbatched結果は有用だが、lifecycleが異なるため「最初のinsertion-only退行を同一条件で反証した」とは扱えない。reportはこの差と小さなinsertion penaltyの可能性を明示している。
- **06:** 一般reverse iterator、endpoint、stack<=8の退行と、最終singleton-onlyの結果が別々に保存されている。最終tableはsingletonの利益とその他のlength/controlの小さな揺れを区別しており、全needle長への改善を主張していない。
- **07:** 初回はbaseline wrapperだけout-of-lineというcompiler context非対称があり、`initial/` に保存された。正式版は両wrapperを `#[inline(never)]` に揃えた再検証で、production patchは変更していない。初回wide63 +16.67%と正式wide63 -10.48%の符号反転自体がmicroの速度解釈を限定する。wide33の+2.05%も確定した優劣としない。
- **09:** bitmap除去の1.538% allocation節約とmiss/mixed CPUの約10–11%退行、追加combined exit refinementでも退行した記録を確認した。不採用判断は結果に整合し、RAM節約をCPU退行の隠蔽に使っていない。

## 親follow-upとqueueの扱い

02の子reportとmetadataは終了時にCPU probeと最終恒久8/32/33 boundary testをqueue中と記す。`parent-ab-review.md` の最初の「再起動せずファイルを回収する」という段落は、その後の `Completed parent CPU follow-up` により更新されている。子終了後にprocessが残らなかったため、親が共通lock内で `run_cpu.py` を再実行したという記録、`parent-cpu-followup.log`、正式CPU raw/summaryがある。この最終CPU結果を子sessionの成功として説明しないこと。parentのcompleted追記が最終状態である。

恒久boundary testの最後の拡張について、完了済みfocused testの独立logは確認できなかった。既存26 tests成功や一時referenceの32/33比較を、その最後のassertion拡張が実行済みだという証拠には使えない。親が予定する統合後workspace/delivery checksのlogでこの境界を閉じる。現reportはpendingと明記しており、現在の成功主張の誤りではない。

03と07の子reportの「E2E未実施」はその担当終了時の状態である。後続の `03-reader/parent-ab-review.md` と `07-terminal/parent-wide-review.md`、完了raw/summaryにより親の実施結果が追加されている。最終成果物では後続記録を反映する。`progress.json` の07 pending等は途中snapshotとして古くなっているので、最終archive/結果報告のstatusの根拠にしない。

## 効果量と比較条件の限定

| 親E2E | CPU中央値の変化 | wall中央値の変化 | 解釈 |
|---|---:|---:|---|
| 02 standard100k | 38.40→37.37 s、2.68%減 | 21.001→18.439 s、12.20%減 | paired wallに-2.28%もある。bounded DFSの局所45.9–72.5%をassemblyへ転用しない |
| 03 standard100k | 39.68→40.25 s、1.44%増 | 38.811→36.386 s、6.25%減 | Reader microのCPU/allocation改善は支持されるが、pipeline CPU/RSS利益は未証明。11.09%のRSS中央値減をReaderの効果としない |
| 07 k63 standard100k | 37.99→37.58 s、1.08%減 | 12.581→12.658 s、0.61%増 | wide経路の速度優劣は未確定。RSS中央値は4.54%増でありwide RAM改善の根拠はない |

02/03の1分loadavgはそれぞれ334.8–395.1、289.1–352.1。07 k63は36.0–43.8と別の外部負荷状態である。各候補と自身の直近baselineは比較できるが、異なる案のabsolute wallや割合を直接ランキングしたり、加算・乗算して統合効果を予測したりしない。process CPUにもclock粒度、cache/thermal/compiler contextの影響があり、少数反復から精密な一般改善率は認定しない。

共通harnessは同じinput/threads/flagsでAB/BA順を交替し、warmup1 pairを除外する。`--lock-per-pair` はcomplete A/B pairの間だけlockを解放し、lock待ちはwall計測外。07 k63ではこのmodeを使い、raw reportでも実際にk=63である。`--allow-report-field` は今回の3 E2Eすべて空。`*_ms`/`*_ns`のみを時間項目として除外し、177項目を比較している。FASTA各tierとconfidenceの7ファイルをhash比較し、失敗processはrawへ成功rowとして追加されない。

共通 `environment.json` のrelease profileはproduction buildsの共通条件であり、すべてのstandalone rustc microが同じLTO/panic/inlining条件だという意味ではない。01は同じcrate/codegen contextへの配慮を記載、02/06/07/09等は各reportとcommandに個別の条件を示す。これらのmicro差を実pipelineの結果であるかのように説明しない。

## verified concernと残る限界

1. **04 microの依存版はproduction root lockと完全一致していない。** standalone `04-observed/micro/Cargo.lock` はanyhow 1.0.104、root lockは1.0.103。旧/新は同一binary内で共通依存を使い、anyhowは計測ingestのerror-free hot pathに直接現れないので、この差だけで旧/新比較が無効になるとは判断しない。ただし「全microがroot lockと完全一致」とは記載できない。04の局所CPUをroot-locked production速度へ厳密に転用する根拠にも使わない。予定されている `--observed-edges` を有効にしたroot-locked統合E2Eで実経路を確認する。通常balancedのE2Eはこのoptional経路を通らない。
2. **memory指標を分離する。** 03/06はtransient allocation数/要求bytes、05のreal probeはclass path capacity、07はvector payloadとrequested-live logical peak、09はindex owned capacityである。07 realloc計数は新旧size差なのでallocator内部の一時二重領域/metadata/fragmentationを含まない。07 struct enum自体の増分もheap表には含まない。いずれもassembly peak RSSの削減率には置換できない。各reportはこの範囲を概ね明示している。
3. **07 build timingにはglobal allocatorの計数処理を含む。** 同じ計数器で比較しており、容量検証には有用。allocation-free lookup timingにその都度の計数呼出はないが、productionと完全に同じbuildコストの測定ではない。reportの微小なbuild CPU差を主効果として扱わない。
4. **micro同値controlは独立oracleと役割が異なる。** digest/match数は全状態の証明ではなく、各案のcrate/reference testsを補うcontrol。今回の監査は既存testログとsource/reportの関係を確認したが、全差分oracleを再実行していない。03の実record full-byte比較の実行記録は確認したが、巨大dumpファイルを今回再比較はしていない。
5. **最終検証は未代替。** 統合した候補の100k/1M、optional observed E2E、出力/非時間report、full delivery checksを実施し、最後に適用したpatchと実測binaryを一致させる必要がある。08/10の結論も本監査の対象外。これらが完了する前のcommit可否やglobal speedupを本監査は認定しない。

本監査は、現在の「個々のmicroの局所利点を分離し、全体の効果は統合実測だけから保守的に報告する」という方針を支持する。
