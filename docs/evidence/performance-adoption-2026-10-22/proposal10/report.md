# 案10 再検証: 予算内の単chunk直接集約

採用候補として親へ引き渡す。安全なRustだけで、入力Vecと直接出力Vecの要求量を元のobservation chunk予算へ収め、単chunkの`.agg`書込・再読・heap mergeを省く。最終sourceは凍結済み。親の統合100k/1m検証が本体採用判断の最終条件であり、この子agentは本体変更・commit・pushを行っていない。

## 実装とメモリ予算

k<=28、keep_temps=false、単chunk、入力容量がmax_records_in_memory未満の場合に限り候補になる。閉じたowned bucketのmetadataから入力Vec要求を実件数まで縮める。keep_temps=trueは旧経路、full/multi chunkは追加count passを始めず旧spill/mergeへ進む。public file形式とframed readは変更しない。

B = max_records_in_memory × sizeof(u64)、I = input.capacity() × sizeof(u64)、L = floor((B−I)/sizeof(KmerCount))。保持件数がLを超えたら早期終了してspillする。収まる場合だけexact countを要求して出力Vecを作る。出力capacityがLを超えた場合も旧経路へ戻す。現環境ではKmerCount=32bytes、u64=8bytesで、requested bytesと採用時のreported live Vec capacityを検証した。allocatorの実block size・RSSはこの式の上限ではない。allocatorが要求以上のcapacityを返したときは確保後の検査で棄却するため、その一時確保まで厳密にB内とする主張もしない。

新しい最終helperは、eligibility passでまずkey group幅を数える。通常min_countで残るgroupはquality/anchorを計算せず、rescue判定が必要なgroupだけ証拠を集計する。full/min_count1/重複群の利益を除外しない。出力を作る第2passは全証拠とcount/quality_sum/anchor_countのsaturating集約を保つ。group幅からのmin(u32::MAX)は元のsaturating countと同値。

unsafeでの同一allocation転用は採用しなかった。u64とKmerCountではsize/alignmentが8/8と32/16で異なり、単純castや前から書く圧縮は未読領域の破壊またはallocation layout不整合につながる。safeな消費iteratorも元Vecのallocationを解放しない。

## 正当性

- fmt check、mintx-kmer 24tests、locked release mintx-v2 build、baselineへのpatch apply --checkが成功。
- frozen旧spill経路との差分でchunk境界前/一致/後、multi chunk、min/rescue/quality/anchor、keep_tempsの`.agg`名とbytes、truncated tail1..7とerror文字列を確認。public counterもk3/27/28/29/32/33/63・threads1/2で同一。
- 最終helper追加testはmin_count0/1/u32MAX、rescue品質0/30/60/61、anchor、保持件数limitの前/一致/後をfrozen filterと比較。
- 最終14micro全runのentry fingerprint/count/quality/anchor合計が一致。alluniqueの199999件は7,999,960B、200000件は8,000,000Bで採用し、200001件は拒否。empty outputは出力capacity0、full1mはtallyなし。

## 最終sourceのmicro

baselineとcandidateを同じrelease probeへ別moduleとしてinclude。warmup各1回＋交互5組。内部finish時間はfixture copyと出力fingerprint計算を除く。CPUとRSSはprocess全体で、CPUはcopy/checksumも含む。最終限定recheckはwarmup各1回＋交互7組。shared flockで他agentのCPU-heavy jobとは直列化し、外部ユーザーCPU負荷は制御していない。

| workload | finish ms baseline→candidate | process CPU ms baseline→candidate | RSS MB baseline→candidate |
|---|---:|---:|---:|
| unique-fit-before | 18.368→4.978 | 26.381→12.988 | 10.650→10.011 |
| unique-fit-exact | 19.717→3.249 | 25.893→12.696 | 10.666→10.011 |
| unique-unfit-after | 19.757→24.064 | 26.071→25.989 | 10.650→12.255 |
| unique-empty-output | 24.997→4.209 | 30.030→11.798 | 4.047→3.998 |
| mixed-fit | 17.553→7.771 | 23.600→15.674 | 5.784→5.652 |
| real-bucket-00000 | 5.724→4.263 | 12.275→10.529 | 3.310→3.162 |
| real-bucket-00001 | 5.703→3.148 | 12.651→10.685 | 3.326→3.178 |
| real-bucket-00007 | 10.599→3.668 | 16.807→11.311 | 3.277→3.129 |
| real-bucket-00031 | 8.911→2.958 | 14.041→10.547 | 3.293→3.146 |

実bucket4つは固定100k入力の約115k–119k observations。finish25.5–66.8%、process CPU14.2–32.7%の観測減。新経路のcombined requested/live capacityは1.120–1.157MB / 8MB。mixed-fitはCPU33.6%減、allunique fit境界は約51%減だった。単独の全体speedupへ換算しない。

旧helperのnear-unfitは追加のfull-quality tallyによりCPU16.134→16.960ms（+5.12%）を観測したため、cheap tallyへ修正した。最終14ケースのnear-unfit CPUは26.071→25.989msでほぼ同等。最終限定recheckは以下。測定間で基準CPU自体が動くため、2つの時間差を直接引いて最適化効果としない。

| final targeted control | finish ms baseline→candidate | CPU ms baseline→candidate | RSS MB baseline→candidate |
|---|---:|---:|---:|
| unique-unfit-after | 16.496→14.218 | 23.539→21.071 | 10.650→12.272 |
| unique-chunk-exact | 56.522→57.504 | 64.659→67.781 | 36.258→36.241 |
| mixed-keep | 8.945→8.986 | 12.934→12.778 | 5.767→5.784 |

near-unfitは7/7 pairでCPUが低く、旧+5.12%回帰は最終sourceでは再現しなかった。full1m control中央値はCPU+4.83%、finish+1.74%だが、CPU rangeはbaseline60.294–79.869ms/candidate59.443–74.324msと重複し、4/7 pairではcandidateが低い。fullchunkでは新tallyを実行しない。keep controlはCPU1.21%減、finish0.46%増。controlから系統的な改善・回帰を断定できず、追加再測定で都合のよい値を選ばない。

near-unfitのRSS10.65→12.27MBは残る。allocator/RSSの問題が解消したとは主張しない。requested allocationを縮めた後のallocator size classやretentionは候補原因だが、この計測では因果を確定していない。

## 100k全体: 最終helper前の参考値

この100kはbounded v1 sourceの測定であり、最終cheap helperの値ではない。旧source/test/binaryとSHAを`pre-lightweight-helper/`へ保存し、差分は`lightweight-helper-delta.patch`。final source/build/probeのSHAは`final-source-sha256.json`。100kはfixed paired100k、balanced、threads8、warmup+交互3組。

| metric | baseline | bounded v1 candidate | change |
|---|---:|---:|---:|
| wall中央値 | 13.074s | 12.667s | −3.12% |
| CPU中央値 | 39.85s | 36.65s | −8.03% |
| peak RSS中央値 | 334.71MB | 344.70MB | +2.99% |
| initial count finish中央値 | 475ms | 189ms | −60.2% |
| low correction finish中央値 | 260ms | 123ms | −52.7% |
| primary correction finish中央値 | 249ms | 118ms | −52.6% |
| count total中央値 | 4550ms | 4108ms | −9.71% |

3組すべてCPU/wallが低く、RSSが高い。全8runのFASTA/confidence/tierの7ファイルSHA256一致、timing37項目以外のreport177項目も一致。pairごとの時間/RSS/stageは`ab100k/stage-medians.json`、全rawは`ab100k/raw.json`。CPU改善とRSS増加のtradeoffとして扱う。

最終sourceの単独100k/1mはこの子agentでは再測定していない。親の統合最終source検証を採用判断の条件とする。100kでsingle chunkに収まるbucketが1mではspillする可能性があり、全サイズ効果を一般化しない。

## 成果物

- `candidate.patch`、`source/`、`final-source-sha256.json`：最終変更と凍結source。
- `tests-final.log`、`fmt-final.log`、`build-final.log`：最終checks。
- `micro-raw.json`、`micro-summary.json`、`micro-recheck-raw.json`、`micro-recheck-summary.json`：最終micro raw。
- `pre-lightweight-helper/`、`ab100k/`：修正前の監査可能な参考計測。
- `result.json`、`reproduce.md`、`sources.md`、harness群：再現条件と一次資料。
