# Draft adoption report: independent numerical / scope review

2026-10-22。draft `docs/performance_adoption_2026-10-22.md`を各raw JSONから再計算しread-only監査。進行中1Mとpushの明示placeholderは対象外。製品編集・commit・重いjobは実行していない。

## Actionable clarification

**[P3] E2Eとmicroのclock取得方法を分けて記載する。** 初版は全wallを`/usr/bin/time -l`由来としていたが、E2Eの`wall_s`はPython `time.perf_counter()`でwrapper込みの呼出を測る値。CPU/RSSはmacOS time由来。この点は親へ通知し、現在のdraft比較条件で修正済み。

さらに案10 micro/recheckのCPUは`resource.getrusage(RUSAGE_CHILDREN)`前後差分（user+sys）で、time出力の丸めたCPU値ではない。finishはRust内部clock、RSSはtime -l。比較条件にこのmicro特例を添えると、表の精度と再現条件が正確になる。数値自体の修正は不要。

## Numerical / units checks

- 07/08/graph/10 pre-helper/combined100kの各raw 8runから、warmupを除外し3組を再集計。表のwall・CPU中央値・RSS MiBはすべて一致。MiBはbytes/1,048,576、microのMBと8MB chunk budgetはdecimal表記で整合。
- 07 probeは各kでwarmup後7組。k27 33,555,558→25,988,608 B、k63 67,109,990→34,049,126 B、全kの22.6–49.3% logical allocation差は一致。完成indexとprocess RSSを別指標として説明している。
- 08のpaired_terminal_extension_msは1199/1211/1202→942/974/961、中央値1202→961 msで3組とも短縮。4,096bpのmiss/suffix-hit probe 5.7–6.3倍も一致。
- graph_unitig_msは634/661/738→518/480/485、中央値661→485 ms（26.626%）。全体CPU39.66→40.03秒の結果と混同していない。
- 最終10の実bucket finish25.5–66.8%、process CPU14.2–32.7%はfinal micro summaryと一致。near-unfit RSS差約1.62MB、full control CPU中央値+4.83%、4/7組CPU短縮、範囲重複も一致。予算をRSS全体の上限としない限定は正確。
- combined100kのCPU 41.09→39.47秒、組別短縮8.0798/3.1173/2.5772%、wall組別7.7377/−7.3512/−0.3266%、RSS中央値364,445,696→353,648,640 B（2.9626%減）は一致。RSS1組増とwallの不確実性を説明している。
- 上記全panelで7種類のhashと177非時間report項目が全run一致することをraw JSONから再確認。

## Source versions / checks

07の隔離release sourceはcommit版とproduction部分が一致し、差はcfg(test)内のformatのみ。08とgraphのsourceは各commitにbyte一致。最終10のsource/test SHAは`d45ceac`と`final-source-sha256.json`が一致する。

10の単独100kは旧bounded helper版で、表・本文が最終eligibility helper追加前と明示している。最終micro・controlsは別のfinal sourceで、combined100kはmainの最終binaryを使用する。これらを同じ版の測定として扱う誤記は検出しなかった。

CLI resultsは14caseで全identical。k幅、single/paired、plain/gzip、threads1/8、forced multi-chunk keep、empty/short、invalid-kとtruncated FASTQを含み、最後の2件は両版ともexit1。保存したspill bytesとnonce正規化もscriptと整合。logからRust debug799、影響release185、Python1191 run/skip1を確認。重複実行分を独立test数として合算する記述はない。root frontend version0.3.3/hash/177項目比較もresult.jsonに一致。

## Final eligibility helper static check

`count_retained_compact_entries`はsorted key groupの幅をu32::MAXへclampして元のsaturating countと同値にする。min_countを満たすgroupはqual/anchorを省略でき、満たさない場合だけ元と同じrescue述語を評価する。min_count/rescue_count=0、quality0/30/60/61、anchor、empty input、limit0/一致/超過の論理に問題は検出しなかった。出力passは全証拠を集約するまま。新testが旧filterとの保持件数比較とlimit境界を覆う。前回の予算・framing・keep_tempsレビューを変える問題はない。

historical archiveの欠落2ファイル復元を確認。218files、manifest217entries（自己manifest除外）は全SHA一致。pre-integration時点の明示と現報告へのlinkも追加されている。

Draft SHA-256 at this review: `83fe057bf9c0ea6e6c90659203350c16d64ed19654847fafcf59858166ef13b9`。1M/push追記後の値は別途確認が必要。

## Final completed 1M / QA addendum

最終1Mのwarmup各1回＋測定3組をrawから再計算した。wall中央値112.646280750→104.845605333秒（6.924929%減）、CPU340.05→335.35秒（中央値比1.382150%減）、RSS1,798,897,664→1,743,126,528 B（3.100295%減）で、新しい表と一致する。wallは全3組で短縮、RSSも全3組で減少。CPUは組順で1.269065%増・1.552713%減・0.621099%増、組別比中央値0.621099%増。CPU改善を未確認とする説明、共有hostのpilotという限定は正しく、中央値比を普遍的効果へ転用していない。

1M全8runの7hashと177非時間項目は一致。100kと1Mは異なる入力なので、一致のscopeは各panel内である。「全16実行で一致」に「各入力panel内で」を添えるscope明確化だけ親へ通知した。

final-qa.jsonの6panel/48runとoutput entriesを再計数した。535出力=336 panel＋192 CLI＋7 frontend、保持spill15,040、binary照合49=48 panel＋1 frontendで一致。unrelated13file保全はfinal QAと元のhash記録に整合する。今回15,000超のfileを独立に再hashする重複jobは実施しておらず、再hash成功自体は親のaudit記録による。

optional live minimap2 logは1test/OK。pinned v2.28、arm64 binary、SIMDe adapterの理由・hash・不要になる条件をenvironment記録が保持し、本文も「既存suiteのskip1は別途その1件を成功」と正確に区別している。全suiteがskipなしで再実行されたという誤記はない。

以前指摘したE2E wallとmicro CPUのclock取得方法は、最終本文で両方とも修正された。新しい数値上のactionable findingはない。最終1MとQAまで今回のreview scopeに含め、pushの実行成功は依然このreviewの対象外。

Final reviewed draft SHA-256: `8ce67db3ea6af1207f6fa11573a617bce71c0d9feee8ce23251b9f569771f953`。1M candidate binary SHA-256 in every raw run: `de4d3486f02251139976f99d7d37c5eb58acac955fc239f379d5173288cc43bd`。
