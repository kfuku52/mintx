# 最終レポートの独立レビュー

2026-10-23。対象: `render_report.py`、10案の現行report、02/03/07/08のparent追検証、04のroot-lock再測定、`preliminary-qa.json`、完了済み6 panelのraw/summary、Rust/Pythonの最終checkログ、CLI結果、既存のsource/methodology/memory review。build・test・計測・production source編集はしていない。この報告書のみ作成した。

## 結論と指摘

採否8採用/2不採用、完成済みpanelの算術、テスト件数に誤りは見つからなかった。局所のallocation/capacityと全体RSS、CPUとwall、初期screenと正式追検証を区別する説明も証拠と整合する。ただし次の表現限定を推奨する。

1. **案01の効果範囲をk条件まで明示する。** 現在の「通常の誤り入力で局所CPU約5.6–10%減」は正の結果だけを通常入力全般へ広げて読める。同じ正式microのk63/1誤りはCPU 0.42→0.42秒で0%である。「k21/31/33の誤り入力で約5.6–10%減、k63は差なし」等にすれば表の範囲が正確になる。5.6–10%という算術自体は正しい。採否の変更を要求する指摘ではない。
2. **案10のframe値はmicroの値と明記することを推奨（非blocking）。** `+576B`は保存されたarm64最適化micro関数frameの176→752Bで、production caller全てのframeを測定した値ではない。「arm64 microのframe +576B」とすれば、parent-memory-reviewの留保と揃う。

他に修正を要する数値の不一致は確認できなかった。初期10案を各々別spawn agentへ割り当てたことはparentから確認済みであり、現在のlive agent一覧を過去全spawn数の証拠には使っていない。

## 独立集計で確認した完成済み結果

各rawからwarmupを除外し、baseline/candidate各3件のCPU・wall・RSS中央値を再計算した。summaryとpreliminary QAの値に一致した。下表の割合は新−旧、負値が削減。

| 完了panel | CPU差 | wall差 | RSS差 |
|---|---:|---:|---:|
| 02 / 100k | −2.68% | −12.20% | −0.19% |
| 03 / 100k | +1.44% | −6.25% | −11.09% |
| 07 / 100k k63 | −1.08% | +0.61% | +4.54% |
| 08 / 100k（不採用） | +1.04% | +3.74% | −0.59% |
| 統合 / 100k | −6.46% | +8.78% | +11.39% |
| 統合 / observed 100k | −8.12% | +8.52% | −5.88% |

統合100kのRSSは全3 measured pairで増えている。render案の「原因未確定」「固定stack/stateだけで約35MBを説明していない」「RAM改善を主張しない」は適切。03の単独panelでCPUが増えていること、07 wideの速度/RSS効果が不確定であること、08がwall全3組悪化で不採用となったことも、表とparent追記に整合する。別panel間のabsolute値を順位付けしたり局所割合を加算していない。

01/02/03/04/05/06/07/09/10の局所数値は、それぞれ最終・正式reportの条件と一致する。04の3.48%/9.30%は初回screenではなくroot-lock repeat、03の7.46%/12.50%もroot-lock版である。07の約19%は対称wrapperでのnarrow k27/k32、05の約24.7%/5%はlifecycleを含むbatched試験、06の約38%は限定singleton case、10の16.2–53.2%はquality helperだけでありingest撤回版の値ではない。これらを全assemblyの率へ転用していない。

## 正しさ・件数・登録の照合

- Rustログを独立集計: baseline **799**、統合workspace **818**、差 **19**。各targetのfailed/ignoredは0。登録auditとも一致する。
- release affectedログ: **285**。追加mintx-io releaseログ: **7**。計292はdebugと重複する再実行数であり、818へ加えた新規test件数としては記載していない。
- Pythonログ: `Ran 1191 tests` と最終 `OK` を確認。unittest skip件数の付記はない。ログ中のfixtureの「skipping」「skipped summary」はunittest skipではない。
- 18 CLI caseの名前・引数・成否・identical記録を確認し、記載されたk3/27/28/29/32/33/63、1/8threads、single/paired、observed、保持spill、FASTA/multiline、empty/short/errorの範囲に対応する。
- 完成済み6 panelは各8 run、計 **48 run / 336 emitted files**。preliminary QAはこれらの実ファイル再hash・177非時間field一致を記録している。本レビューではraw/summaryの数値を再集計し、全emitted fileの再hash自体は重複実施していない。

## 1Mの扱いと最終公開ゲート

**1Mは未完了なので、このレビューで完了実績には数えていない。** 確認開始時のrawは3 completed rows、最後の確認時は4 rowsで、いずれもsummaryは存在せず、preliminary QAも`status: partial` / `skipped_incomplete_panels: [combined-ab1m]`だった。

render案の「3統合panel」「56実行」「392出力」は、1Mが8 runs完了してfinal QAがpassした後の将来の完成条件である。現時点で証明済みと認定しない。rendererが`final-qa.json`のpassを要求し、1M summaryを読み、実装commitがbaseline以外であることを要求する点は、この段階の扱いとして整合する。

parentが予定する1M全raw・実出力の再hash、CPU/RSSログと中央値/pair差の再計算、source/binary hash照合後に、1Mの実数値と解釈を監査する必要がある。このレビューはその未完了部分を代替しない。最終commit hashの記載も実装commit後に確定する。

## Reviewed snapshot

- `render_report.py`: `48a38ae0075543bb7692a1d02d460ba4d31332a7e23258d0b3b3a5b60459733f`
- `preliminary-qa.json`: `afe1a7e9d15e30ba7cd47ebe726a93d6219310177274b8e8021b368b273b246e`

上記の表現修正や1M完了後の生成本文は、このsnapshot以後の版である。
