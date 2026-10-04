# MinTx SOTA実装の進捗 2026-10-02

実験証拠の `work/`・machine-absolute pathはGit管理対象外のローカル／QNAP記録を指す。GitHubには元証拠を同梱していない。[保管先と現在の状態](sota_publication_status_2026-10-04.md)を参照。

SOTAは未達成である。速度とRAMには出力を変えない改善が確認できたが、
回収精度と誤結合について外部ツールを上回る実データの証拠はまだない。
[更新案](sota_update_proposal_2026-10-02.md)に沿って診断、局所修復、
最終配列のfragment監査を実装し、原因別に検証している。

## 最新の実行状態 2026-10-04

6候補試料の全入力QCは、実Slurm終了状態COMPLETED/0:0、gzip CRC/EOF、
mate ID、inner commit SHA、outer postguardまで照合して全件完了した。
[現在の状態と証拠の所在](sota_publication_status_2026-10-04.md)に集計した。
正確なstrand方向、過去の開発利用の完全な除外、独立panel凍結は未確定であり、
6試料のassembly・品質評価を完了したという意味ではない。

出力を保つv10のメモリ削減を本体に取り込んだ。開発用1Mの交互3回比較では
peak RSS中央値が10.5%減り、全8出力と非時間reportが一致した。
本体のRust705件・Python1,157件、fmt、compileall、release buildも通過した。
これは資源改善であり、外部assemblerを超える回収精度の証拠ではない。

品質改善は次の2案を個別に準備した。参照配列や診断対象を候補生成へ渡さず、
既存の支持条件とcomponent上限を維持している。

| 案 | 準備・検証済み | 全1M入力での品質評価 |
|---|---|---|
| 最低長を満たす候補のuniform secondary admission | Linuxで702 tests・fresh release・全1MのOFF一致とON/OFF stage検査を完了 | 品質41519完了。発現bi90はOFF466→ON467、元productionから7 gain / 2 lossのため採用保留 |
| 短いClass phaseを探索の候補選択に残す | Linux build41508完了。元41ソース不変・707 tests・release停止guard7 cases、薄いadapterの15 fixtures通過 | 品質41553完了。発現bi90はOFF466→ON466、キメラ69→68。回収増0、元productionから7 gain / 3 lossのため採用保留 |

詳細は[uniform admission診断](sota_uniform_admission_rank_2026-10-02.md)と
[phase候補選択の実行準備](../work/sota-20261002/inference-beam-phase-assembly-v1/pipeline-readiness-v1.md)
に保存した。cached候補の変化をtranscript回収の改善とは扱わない。
Macでのuniform再試行計画は[固定した出力先](../work/sota-20261002/inference-uniform-qualified-assembly-r2/retry-freeze.json)
に保持した。Audrey1では別のnative profileと出力先を固定し、元の失敗証拠・source・制限を維持する。
グラフincoming maskの計算削減もwork内に準備し、[固定37ソースと境界証明を照合](../work/sota-20261002/graph-incoming-mask-v13/root-review-r2.json)
したが、build・動作検証・測定は未実行。
末端read処理の並列化は1MのRAMが増えたため採用を保留した。

Macでの停止原因は保存容量だった。2026-10-02 20:10 UTCのuniform OFFは
約24.3GBの空きから開始し、約40秒後に固定12GiBの下限を割って停止した。
失敗ディレクトリの実割当は12KiBで、全primary候補数・品質指標は未取得。
このディレクトリがホスト全体の約12.5GBの減少を起こしたとは判断できない。
失敗証拠を保ち、このタスクの重複出力をhardlink化・透過圧縮し、再生成可能な
debug cacheを整理した後も空きが継続的に減った。無関係なデータは削除していない。

uniform実行の再開には、下限12GiBと保守的な一時出力枠8.5GiBを合わせた
約22.0GB以上の安定した空きが必要で、運用余裕を含め30GB以上を推奨する。
2026-10-03、ユーザー指定により保存先をQNAPへ変更し、
[転送・Audrey1実行計画](sota_benchmark-storage_migration_plan_2026-10-03.md)を更新した。
QNAP保存先はユーザー指定の `/mnt/benchmark-storage/user/mintx-archive`。
2026-10-03 09:24 JSTに確定した `archive/mac-20261003/mintx` には、
44,288 regular-file paths、43,309 unique files、18,627,761,242 Bを保存した。
全SHA256・hardlink path groups・symlink文字列・regular-file/directory modesが一致し、
Mac側も全SHAと元metadataの前後一致を確認した。Linuxのsymlink mode0777への
変換を明示し、元の0755 modesはmanifestに保持した。元データの削除は0。
記録は `work/qnap-migration-20261003/migration.json` とQNAPの `provenance/` にある。

計算先Audrey1はLinux x86_64、local `/home1`は調査時約5.63TBの空き。
別の編集用checkoutとRust1.99.0を準備し、production-v10の37ソースSHA不変、
705 workspace tests・fmt・8 local cratesのfresh release compileが通過した。
Python3.12.3でもcompileall 428 filesと1157 testsがskip/failure/error0で通過した。
実affinity/cpuset8 CPUs・ancestor最小memory.max7GiB・swap.max0を確認済み。
共有ancestorの歴史OOMを今回のjobへ誤帰属した最初のPython preflightは、
テスト開始0の失敗証拠として保持し、job固有のeventsを検査する新attemptで通過した。
転送とnative checksは完了し、production-v10の100k assemblyもLinuxで完了した。
Slurm job41378の全8出力SHAと非時間reportが旧production対照と一致した。
18.11秒・child peak RSS293,597,184 Bは機能smokeの記録で、性能比較の結果ではない。
assembly成果物・入力・native binaries・logの136 files、52,866,794 BをQNAPの
新しいassembly-phaseへ保存し、全SHA・mode・hardlink・symlinkとsource前後不変を確認した。
評価環境のSIF・取得package・lock・復旧資材637 files、2,728,148,004 Bも
QNAPへSHA照合して保存した。contained tool smokeのjob41428は、Javaのsymlinkが
image内で通常fileとなり`libjli.so`探索に失敗した。リンクを保つ別imageのjob41455は完了し、
全76,530パスの内容・mode・symlink・hardlinkが実SIF内まで一致した。
job41468ではhost prefixをbindせず、全11tools・21 native ELF payloads・R data・
Python imports・toy alignmentが通過した。修正版SIFと証拠133 files、1,319,665,191 Bを
QNAPの`env/linux-x86_64/image-functional-v2`へ保存し、全readback SHA・mode・
source前後不変・fsyncを確認した。100k品質評価のjob41484はCOMPLETED0:0で、
外側の完了証拠と評価後の入力・source・環境の照合も通過した。
新評価署名は`8d3d34205da01536fa98fd98b8788fc142883fa218ba5c2b9ec5abb932380de3`。
pilot100kのTPM>=1分母12,077に対し発現bi90回収22、全reference bi90回収33、
キメラ候補0、splice precision0.75813008、proper pair rate0.59767000だった。
この100k結果は実行・評価経路の確認であり、1Mでの改善は次のOFF/ON比較で検証する。
品質成果物・PAFs・logs・評価環境の由来196 files、48,293,037 BもQNAPの別quality-phaseへ
保存した。全readback SHA・mode・hardlink・literal symlinkとsource前後不変、fsync・
atomic renameが通過した。再計算できるgenome indexは対応表を付けてlocalに保持した。
uniform38のjob41414は整形checkで失敗し、tests・releaseは未実行。
元source・failed logsを保持し、1fileの整形だけを行う別snapshotのjob41457を投入した。
job41457ではfmtと702 workspace/all-targets testsが通過した。helperのtest module名の
取り違えでrelease前に停止した。旧logを保持した別helperのjob41480はCOMPLETED0:0。
同一source・compiler・環境の成功済みchecksを厳密に再利用し、fresh targetで
8 local cratesのrelease buildと3 ELFの検証を完了した。source・bins・由来と検証証拠の
127 file paths、18,674,862 BをQNAPへ保存し、独立readbackでも全SHA・mode・
inventoryが一致した。このnative releaseを全1MのOFF/ON比較へ使用した。
全1MのOFF41498はCOMPLETED0:0で、旧v9の全8出力と非時間reportが一致した。
保存したstage9 filesのSHA、native graph coverageのf32 bits、順位と記録済みgate・上限を検査した。
全primary Class326,108、候補321,117、saved path tokens32,775,221は固定上限内だった。
ON41503もCOMPLETED0:0で、保存stage9 SHAがactual OFFと一致した。グラフは不変、
最終FAは88,685→88,035 sequencesとなった。配列数の減少だけを品質改善とは扱わない。
品質job41519はCOMPLETED0:0で、外側のcomplete=true、全7行のstatus・評価署名、
1M remap、入力・source・環境・assemblyの前後一致が通過した。
新評価署名は`dc60558703dea136044acd93ed7079fac8336ba4e45e2921de35d8a6cafef5fa`。
旧品質行やPAFは再利用せず、ON・OFFのnative assemblyと、保存済みの従来MinTx・
外部4手法のFAを同じ環境で再評価した。外部assemblerの新しいx86実行ではない。

| 全1MのFA | 全参照bi90 | 発現bi90 | キメラ候補 | proper pair rate |
|---|---:|---:|---:|---:|
| 従来MinTx | 582 | 462 | 77 | 0.820618 |
| uniform OFF | 586 | 466 | 69 | 0.858482 |
| uniform ON | 587 | 467 | 68 | 0.858470 |
| RNA-Bloom | 599 | 466 | 2 | 0.841061 |
| rnaSPAdes | 776 | 610 | 4 | 0.886644 |
| Trinity | 755 | 593 | 32 | 0.873243 |
| TransLiG | 595 | 464 | 51 | 0.801500 |

OFF→ONの増加は`AT2G37180.1`の1件で、失ったbi90は0。
従来MinTxとの発現集合差は7 gain / 2 lossで、失った2件は`AT1G31180.1`と`AT3G26900.1`。
rnaSPAdesとの差は143件ある。uniform単独ではSOTAにも従来版の零損失条件にも届かず、
採用は保留する。保存された回収集合から全6比較の差を独立再計算し、比較JSONと一致した。
証拠は[全1Mの検証記録](../work/qnap-migration-20261003/quality-full1m-proofs/root-final-verification-r1.json)。
キメラ候補はalignmentによるscreenであり、物理的なFR支持の証明ではない。
この全1M比較の出力・PAFs・log・由来159 regular files、1,138,781,463 BをQNAPの
`runs/uniform-qualified-full1m-x86-r3-v2`へ保存した。source前後不変、全SHA・size・mode・
pathset・hardlink groups、fsyncと確定rename後のreadbackが通過した。
初回の保存は新規directoryのmodeが0700でなく0777となり停止した。途中成果物と失敗証拠を
保持した別attemptで、新規directoryだけにchmod0700とfsyncを適用し、21 directoriesを照合した。
再計算可能なindex・pycacheは対応表を保存してlocalに保持した。7 FASTAの参照先も対応表に記録した。
beam41のLinux build41508もCOMPLETED0:0。fmt、affected infer27、workspace707 tests、
8 local cratesのfresh release、別probeのfresh release、7停止guard casesが通過した。
SIGABRTの2 casesもcomplete=false/no-fallbackを停止前に保存した。新source変更・downloadは0。
beamのsource・4 ELF・由来・guard証拠139 file paths、19,520,173 BもQNAPの
`env/linux-x86_64/beam41-v9-x86-r2`と`provenance/native-beam41-v9-x86-r2`へ保存した。
全SHA・mode・hardlink・source前後一致・readback・fsyncが通過した。
薄いLinux adapterの15 fixtures、元helperへのliteral delegate、41ソース両保存先の
SHA・size・mode・pathset、固定argv・boundsを確認したOFF41534はCOMPLETED0:0。
全8出力と非時間reportが旧v9対照と一致した。別releaseのON41538もCOMPLETED0:0で、
GFA・producer counts・全thread-gap fieldsはOFFと一致した。最終FAは88,685→88,766 sequences。
Class326,108件のfooter・gzip CRC・RPL、metadata保持、origin indexとqueryの固定上限を
元の検証関数で照合した。独立readbackと実8CPU・7GiB・swap0、job固有OOM増分0も確認した。
短いClass制約の改善はtranscript回収や長いphase、物理的FR支持の証明ではない。
新しい7行の品質評価41553はCOMPLETED0:0で、発現bi90はOFF466→ON466、全参照bi90は586→586。
両回収集合は完全に一致した。キメラ判定は69→68、proper-pair rateは0.858482→0.858505。
元productionに対して発現7 gain / 3 loss、rnaSPAdesの610件との差は144件で、単独採用・SOTAには至らない。
source8 files・97 bindings・評価argv184要素と70 mountsを独立照合し、評価条件は前回と同一。
変更はassembly gate、出力先と2 tool labelsに限る。入力・quant・参照・環境を保ち、7行と14 PAFを新しく評価した。
評価条件の署名はuniformと一致し、assemblyのSHAは別に固定した。43件の小さい証拠、全品質行、
6対照のgain/loss集合、job固有OOM増分0を独立照合した。
証拠は[品質の独立検証](../work/qnap-migration-20261003/beam-quality-proofs/root-final-verification-r1.json)。
全8出力×2、Class archive、14 PAF、7キメラ表と証拠171 regular files、721,226,120 Bを
QNAPの`runs/beam-phase-full1m-x86-r1`へ保存した。全SHA・mode・H・source前後一致・
rename inode・readback・fsyncが通過し、新25 directoriesは0700、12 receipts込み183 regular files。
7 FASTA aliasesは対応表に記録し、再計算可能なgenome indexはlocalに保持した。
長いClassの索引案は候補量を数える隔離実装へ進めた。2本の局所経路で即棄却する処理を、
完了した候補集合への全raw FRペアの共同照合で検証する[隔離仕様](../work/sota-20261003/primary-bridge-fr-competition-plan-v1/PLAN.md)
のnative job41624はCOMPLETED0:0。親37ソースへの逆変更はbyte一致し、
全39ソース、fmt、新しい21 Rust tests、8 local cratesのfreshなworkspace/alltargets型検査を照合した。
実8CPU・7GiB・swap0・OOM増分0で、支持閾値は維持した。20k statesと8MiBの比較上限は
追加処理のregion共有予算であり、先行legacy処理や全pipeline/RSSの上限ではない。
過去の692単一候補の支持不足は解消していない。
保存GFAに読込APIがないため、既定無効のwork featureでID・配列・全隣接の投影を読む薄い
loader/selectorを別45 sourceに実装した。初回41646はpalindrome fixtureのk=2が既存の
k範囲条件に反して停止した。fixtureの1行だけをk=4へ変えた別revisionの41653はCOMPLETED0:0。
新14件＋互換性2件、fmt、既定構成とwork feature構成のworkspace/alltargets型検査、
実8CPU・7GiB・swap0・OOM増分0、source45/親45の前後一致を確認した。
[nativeの独立closure](../work/qnap-migration-20261003/primary-fr-competition-proofs/r4c/root-native-results-closure-r1.json)
に実16件の名前・全8 argv・compiler固定値を照合した。
別job41681で実9領域を1回再評価し、COMPLETED0:0を保存した。全候補へのraw mate共同照合で
認証候補は0、128214/187855の2領域は有限探索内の支持不足、残7領域は未判定だった。
未判定の内訳は長さ154bpでのlive path打切り5領域、外側mate配置の未証明2領域である。
全transcript不存在や144件の品質差の原因を証明したとは扱わず、この修復案を停止した。
[実9領域の独立closure](../work/qnap-migration-20261003/primary-fr-competition-proofs/r4c/actual9-complete/root-actual9-results-closure-r1.json)
で全7表・候補数・理由・実terminal・source/入力前後一致を照合した。旧692行のaudit、
生FASTQ再走査、修復適用、全体assembly・品質評価は0。Rustの通常読取による入力atimeは観測扱いとし、
SHA・size・mode・inode・mtime・ctimeの保持を確認した。時刻の復元は行わない。
source45、実行バイナリ、nativeの成功/失敗証拠、実9領域とRoot closureの183 files、7,389,194 Bを
QNAPの`provenance/primary-bridge-fr-competition-v1-r4c`に保存した。9 receipts込み192 files、
新37 directoriesは0700、全SHA・mode・hardlink・pathset・readback・fsyncを独立照合した。
長いClassのproducerは両向き6〜64 tokens、Class内の完全一致dedup、P支持別count、
短いClassと共有する9M origins及び256/512MiBの保守見積を実装し、synthetic18件が通過した。
実Class/GFAへのproviderを実装し、nativeのRust7件とPython9件は全PASSした。
job41687はPython3.12のログ表示を旧照合式が拒否し、release build・実計数前にFAILED1:0で停止した。
[停止の独立closure](../work/qnap-migration-20261003/long-class-preflight-proofs/preparation-v2/actual-failed-r1/root-failed-counts-closure-r1.json)
で成功16件、実terminal、親source45・入力のSHAとアクセス時刻を含むmetadata保持を照合した。
旧packetを保持した別continuationはログ照合差分4件を検証し、成功16件を再実行せず
job41688をCOMPLETED0:0で完了した。実326,108 Classes、7,683,446 tokensを数え、
nearest6〜64のlong originsは1,540,346、P支持がある起点は1,256,819だった。
短いClassと合わせた8,135,587 originsは9M枠内。将来Rust配置の保守見積は保持133,388,548 B、
構築216,948,080 Bで256/512MiB枠内だが、実索引の構築・Rust型サイズ・RSSの証明ではない。
[実計数の独立closure](../work/qnap-migration-20261003/long-class-preflight-proofs/preparation-v2b/actual-closure-r1/root-counts-results-closure-r1.json)
でfresh native2・固定compiler・prior16再利用・全source54/親45/入力前後一致・実terminalを照合した。
全long contextsの網羅や物理FR認証は未証明。元f32の全候補poolは未確認で、順位比較・
assembly・品質評価は0。丸めたGFA coverageを順位比較の代用にはしない。
次の索引案は[設計と開始条件](../work/qnap-migration-20261003/long-class-preflight-proofs/native-index-shadow-plan-v1/PLAN.md)
を5ファイルに固定した。u64の最終path scoreとf32の候補選別を分け、保存済みの別poolをnative全poolの
代用にしない。粗いquery上界518,246,400は500M枠を超え、実行可能性は未証明。
索引構築・shadow順位比較の開始は0で、品質採用には全8指標の確認が必要。
これらの機能実行を性能改善の証拠とはしない。
独立評価用候補6試料のcompressed FASTQ 12 objects、19,393,929,113 Bの取得を開始した。
入力取得の範囲に限り、ENA公開MD5・bytes・取得時SHAを照合する。
SRR33339778の両mateとSRR30855151のR1、計6,130,007,599 Bは照合を終えてstagingに保存した。
4番目のSRR30855151 R2はHTTP body readの60秒timeoutで停止し、取得r1はrc1・complete=false。
照合済み3 objectsと306,184,192 Bの途中ファイル、失敗証拠を保持した。原helper・期待checksumを
変えず、別callerの24 fixturesと18 source＋6依存の独立照合を終え、取得r2を1回起動した。
3 objectsの独立コピー・公開MD5・SHA・readbackが完了し、4番目のSRR30855151 R2も新規GETで
公開MD5・SHA・bytes照合を通過し、SRR32139880、SRR7741229、SRR32903297の両mateも完了した。
10/12、計17,013,208,074 Bを照合後、11番目のSRR31588239 R1で公開MD5不一致となり、r2もrc1で停止した。
期待bytesに一致する1,196,849,245 Bのpartialを未確定のまま保全し、12番目は未取得。
全12の確定・completion・manifestはない。失敗partialだけを1回、時刻を保持してchecksum診断した。
実MD5は`fa10911a2675a24be2c8946452c35d59`、公開期待値は`73a88760524d090eaadcf4456e3fed92`。
ENAの現在の公開行は凍結時と完全一致し、mate違い・通信timeout・公開source変更は原因として未証明。
実SHAは`42f9d806ef0f467adb0bbf7c16e9f3a318b45797ec4530d021e2783a45e448f2`。
旧sourceのアクセス時刻も保持し、rawの通信待ち時間だけ300秒へ延長した。metadataは60秒、
自動再試行0。当初r2の旧＋新raw最大25,830,120,904 Bは32GiB枠内だった。
別r3 callerは正常な10 objectsの独立コピーと、残2 objectsの同じ公開URL・期待checksumによる新規GETに限る。
失敗prefixも保持するため、r3専用のworking/raw48GiB、全compressed replicas64GiB、QC・参照込み96GiBと
12GiB空きを予約する。見積はlocal44,040,178,223 B、NASを含むcompressed63,434,107,336 B、
全用途89,212,299,720 B。旧32/64GiBと旧保管48/80GiB契約は変更せず、partialの再利用・checksum緩和は0。
新起動sourceの通常読取でアクセス時刻が変わる阻害条件を別v2で修正した。新sourceの2パスだけを
時刻観測扱いにし、残12 metadata項目・SHA・旧134依存の全metadata検査を維持した。
追加12 affected fixturesと独立レビューが通過し、Rootが1 supervisorから1 childを起動した。
[開始の独立closure](../work/qnap-migration-20261003/holdout-input-proofs/acquisition-r3-preparation-v2/root-actual-child-start-closure-r1.json)
の後、10 copiesと2 fresh GET、全12 files、19,393,929,113 Bの公開MD5・SHA・bytes照合と確定を完了した。
唯一のsupervisor/childはrc0で終了し、全145 sourceguard、旧134依存のアクセス時刻を含む全metadata、
旧raw25 entries・control45 entries・固定116 controlsの保持を独立照合した。
[取得完了の独立closure](../work/qnap-migration-20261003/holdout-input-proofs/acquisition-r3-preparation-v2/actual-complete-r1/root-completion-closure-r1.json)
は生raw/partialの再読取0で、最終20 paths・7 directoriesの0700・12 distinct raw inodesも確認した。
前回MD5が不一致だったR1も新規取得では公開期待値に一致した。前回の不一致原因は未確定で、旧失敗を保持する。
この取得完了段階では実QC・独立panelの凍結は未完了だった。
2026-10-04の確認では全6QCが完了し、独立panelの凍結は引き続き未完了。
取得済みの元3 objectsだけをQNAPへ保存する別callerは、全raw・control入力のアクセス時刻も
保持する修正と11原fixtures＋追加5 affected fixtures、独立source・metadata照合を通過し、
1回の実コピーはrc0で完了した。3 objects、6,130,007,599 BのMD5・SHA・全readback、
元source/control/旧partialの全metadata保持、inputs parent込み新6 directoriesの0700、
全9 regular pathsを独立照合した。保存先は`inputs/holdout-panel-v1-raw3-recovery-v2`。
この3 objects保存段階での旧途中ファイルの読取・削除、他9 objectsのNASコピーは0。
NASを含むcompressed rawの上限31,960,128,503 Bは32GiB、QC・参照・metadata込み
57,738,320,887 Bは64GiB枠内である。新NAS対応表のアクセス時刻だけが読取時に変わった
派生記録の失敗も保全し、旧sourceの時刻保持条件は変更していない。
実保存の[独立closure](../work/qnap-migration-20261003/holdout-input-proofs/raw3-NAS-phase/root-NAS-closure-review-r1.json)を保存した。
残9 objects、13,263,921,514 Bの追加保管案は、既存NAS3を再コピーせず全12対応表へ参照する。
旧失敗prefix・working全12・NAS全12の全replicaは45,224,050,017 Bなので、保管段階だけに
compressed48GiB、QC・参照・metadata込み80GiBの別枠を設定した。元取得の32/64GiB枠や
探索・RSS・12GiB空き条件は維持する。新callerの39 tiny fixturesと原13関数のbyte一致は通過。
独立レビューで検出した失敗時の配下receipts親のcanonical確認不足は、別revisionで修正した。
追加13 affected fixturesが通過し、固定parent fd・相対rename・mode/所有者/type検証を独立レビューした。
この旧r2向け保管契約は入力失敗により実行不可。別r3 adapterの追加32 tiny検証と独立レビュー後、
残9 objects、13,263,921,514 Bを1回コピーし、全MD5・SHA・readbackを確認した。
コピー後のNFS親directoryのatime検査でrc1となった失敗prefixと9 receiptsを保持した。
新しい小さな実験でNFSがO_NOATIMEでも自己作成後のdirectory atimeを更新することを確認し、
[別の確定処理](../work/qnap-migration-20261003/holdout-input-proofs/remaining9-NAS-r3-preparation-v1/actual-finalization-r1/root-completion-closure.json)
で既存NAS3を参照した全12 objects、19,393,929,113 Bの保存対応表を確定した。
追加raw読取・再コピーは0。旧working・失敗raw・NAS3の全13 metadata項目は保持した。
atime観測は自己更新したinputs親と新r3 receipts・確定記録に限り、残12項目・SHA・内容は厳密照合する。
時刻復元は0。この扱いはNFSがO_NOATIMEを保持するか、当該派生記録を読み取らない設計になれば除去できる。
以下はQC開始前の準備履歴である。全6試料のread長・mate ID・gzip CRC検査は
後に完了したが、strandednessとpanel凍結は引き続き未確定。全readを1回で検査するQC helperの21 synthetic fixturesは通過した。
Slurmの資源・source・出力fsyncを確認する外側のlauncherは24 synthetic fixturesと独立readbackを通過。
このlauncherのv1はr1取得完了pathを固定しているため実QCへ進めない。
復旧r2の完了pathへ対応する別revisionは、追加12 binding fixtures、原20 function bodiesと
逆変更後のbyte一致、実17 source/依存＋9固定依存の独立照合を通過した。
この旧r2向け契約も入力失敗により実行不可。新r3向けadapterの差分27 tiny検証は通過したが、
独立レビューで実QC時の通常読取が旧sourceのアクセス時刻保持条件を満たさないことを確認した。
旧packetを保全した別v2は9 affected検証が通過し、bootstrapの13項目比較を直したv2bの追加1検証も通過した。
旧28 controlsの全13 metadata項目・SHA、Python/公開planと全旧CLIを保持し、新outer/bootstrap2パスだけ
atimeを観測扱いとする。原QC parser・sample・CRC・mate検査は変更しない。
実取得完了・NAS保存完了に束縛した契約とRoot投入callerの独立レビュー後、6 jobs、41690〜41695を
8CPU・7GiB・swap0・8時間の条件、serial afterokで投入した。最初の投入はscript名「-」でジョブ作成前に
失敗した記録を保持し、同じwrapper bytes・3引数を「/dev/stdin」から渡す別callerへ限定して修正した。
[開始観測](../work/qnap-migration-20261003/holdout-input-proofs/input-qc-r3-preparation-v2b/root-live-initial-r1.json)
では41690のSlurm RUNNINGと実QC childの開始を確認し、残5 jobsはDependency待機。完了QCは0で、
全panel gzip CRC・mate ID/read長の確定、strandedness、参照/assembly/品質評価・panel凍結は未完了。
6本の[終了状態の記録](../work/qnap-migration-20261003/holdout-input-proofs/terminal-observer-preparation-v1/root-observer-health-r1.json)
も開始した。各256KiB、6本1.5MiB、30秒間隔・最大48時間で状態変更だけを保存し、
終了を確認できない場合はUNKNOWNとする。job変更・取消・会計からの推測は0。Audrey UTC 16:01:49の
確認では先頭の保存状態はRUNNING、残5はPENDINGで、終了receiptとQC完了はまだ0。
上流の補正についても[一次資料の比較](../work/qnap-migration-20261003/primary-mechanism-review-v1/handoff.json)
を終え、同じ原solidモデルで隣接2塩基を共同評価する隔離prototypeを検証した。
既存の1塩基補正が個別採点で止まる例が根拠であり、[RNA-Bloomの短読取り実装](https://raw.githubusercontent.com/BirolLab/RNA-Bloom/v2.0.1/src/rnabloom/util/GraphUtils.java)
からのコード移植は行わない。26 toy機構/予算＋6 loader guardsは通過した。
保存済みmissing-read標本1,000 readsを1回だけ評価し、従来補正500件のbytes/editcountを保持、
新しい2塩基候補2件、棄却498件を観測した。全readの探索は完了し、入力SHA・metadataは保持した。
棄却理由のmissing_anchor419件は、いずれかのweak blockにanchor不足がある分類であり、
全blockにanchorが無いことや唯一の原因を示さない。モデル未収載の真の少数変異を消す反例も
保存している。2件はmodel-membership候補に限り、真の誤り・Rust同値・graph回復・FA品質改善は
未証明であるため、この案の本体統合や全体実験は進めない。
[両実行の独立closure](../work/qnap-migration-20261003/root-candidate-results-review-r1.json)に集計と境界を保存した。
保存外の過去の調整・結果参照の有無はユーザーへ確認中である。
SOTA未達成の判定と、停止した実行を未完了とする扱いは維持する。
本体と2候補の計116ソース、binary、helper、失敗証拠の再照合結果は
[容量停止時の固定記録](../work/sota-20261002/capacity-handoff-20261003-r1.json)に保存した。

## 比較の出発点

開発用DRR016127の固定100万ペアでは、MinTxの発現bi90回収は462、
rnaSPAdesは610である。bi90はqueryとreferenceの双方で90%以上を覆い、
identityが95%以上の一致を指す。既存462件をすべて維持する場合、
rnaSPAdesを超えるには少なくとも149件の新規回収が必要である。
この値は旧ARM64評価環境の結果であり、新しいx86_64比較の実測値・署名は別に取得する。

同じ既存評価のキメラ候補はMinTxが77件、rnaSPAdesが4件だった。
出力数を増やして候補率だけを下げても改善にはしない。最初の開発用採用条件は
新規発現bi90が10件以上、既存462件の維持、キメラ候補77件以下。
これを満たしても、独立した複数試料でのSOTA検証は別途必要である。
既存比較にはTrinity、TransLiG、RNA-Bloomも含まれる。

## 出力を変えない速度とRAMの改善

補正の並列化、逆相補キーの計算、unitig境界索引、不要になったlow-kグラフの
解放を実装した。正確なcount、品質、anchor、配置順序を保つ。

| 同一入力・同一環境の交互3回比較 | 対照の中央値 | 改善版の中央値 | 改善幅 |
|---|---:|---:|---:|
| 1M補正並列化のwall time | 243.91秒 | 172.90秒 | 29.1%短縮 |
| 同比較のpeak RSS | 2.446GB | 2.633GB | 7.6%増加 |
| 1M索引等の追加改善のwall time | 117.21秒 | 101.01秒 | 13.8%短縮 |
| 同比較のpeak RSS | 2.491GB | 2.056GB | 17.5%減少 |

GBはdecimal、RSSの表は各runの最大値の中央値である。二つの比較は異なる
測定期間で、同じ補正並列化版の時間も変動した。243.91秒と101.01秒を
直接比較したり、改善率を掛け合わせたりしない。各比較は保存した固定binary、
同じ入力、8 threads、交互実行の組で判定した。

全runでFASTA、GFA、confidence、5種のtier FASTAの8ファイルがbyte単位で一致し、
時間以外のreport項目も一致した。精度維持を確認した結果であり、回収精度の
改善ではない。後から追加したlow-k placement索引の早期解放は、この固定版の
性能数値には含まれず、追加の測定が必要である。

証拠はrepository内の `work/sota-20261002/` に保存している。

- `correction-ab-1m.json`: 補正のみの交互比較。
- `optimized-off-v1-interleaved-ab-1m.json`: 索引等の交互比較。
- `optimized-off-v1-provenance.json`: binary/source hashと検証log。
- `run_stage_benchmarks.py`: 同じ比較と出力検証の実行helper。

新しい実装と7月の外部assemblerの時間を直接比較しない。同じ環境での
外部ツール再実行が必要である。

追加の固定v10試作では、候補pathの内部保存、phase索引とLOW inferenceの解放順序、
count結合時の容量を改善した。両版warmup後に交互3組を測定し、1Mのpeak RSS中央値は
1.998→1.789GB（−10.5%）、100kは0.355→0.332GB（−6.5%）になった。
wall timeは1Mが102.02→101.65秒、100kが11.76→11.85秒で、速度改善とは判定しない。
全16実行で8出力と時間以外のreportが固定v9と一致した。補正・gap・LOW・
adaptive/sparse・native検証も終わり、3ファイルを本体へ取り込んだ。Rust705件とPython1,157件、
fmt/compileall/release build、本体binaryの100k出力検査が通過した。詳細とbuild再利用の無効化は
[v10資源測定](sota_neutral_resources_2026-10-03.md)に記載した。

末端read処理の並列化はv10を対照に3版を順序交替で比較した。全24実行の出力は一致し、
1Mの中央値は101.89→97.16秒（ペアのみ）、96.40秒（単一readも並列）だった。
ただしpeak RSSは1.679→1.818GB / 1.770GBと増え、100kのRAM減少を1Mへ一般化できない。
両版のproduction採用は保留し、[条件と全結果](sota_terminal_resources_2026-10-03.md)を保存した。

## 欠落領域の診断

rnaSPAdesのみが回収した225件について、全参照、alignment区間、実際の
rnaSPAdes配列、対応する配列区間を分けて調べた。相手の配列は診断仮説であり、
truthにもproductionの入力にもしていない。

試料配列との違いやalignment範囲を考慮すると、完全一致参照キーだけの監査より
raw観測が増える。ただしsolidな長い経路が大幅に増えるわけではない。
詳細は[試料経路の診断](sota_sample_path_diagnosis_2026-10-02.md)に記載した。

最新k27監査では、225件の仮説中、raw count 2のtransition開始位置26,693のうち
24,424は別々の入力ペアで観測され、同じペア内だけで2回数えられた位置は2,269だった。
単一ペアの重複が低count領域の主原因とは言えない。入力ペア数だけでは
PCR独立性、同じペアによる両側の支持、isoformのphaseは証明できない。

そのうち両flankが強くweak transitionも2入力ペア以上に支持される101 run / 63仮説は、
左右54bpと間の配列を含む全spanが、すべて現在のprimary graphに一意に存在した。
死端は0で、terminal nominationの対象も0だった。raw count不足だけから失われた
短い接続とは判定できない。[graph照合の全件結果](sota_flank_graph_diagnosis_2026-10-02.md)
に基づき、仮説全体の経路と候補生成・選択の脱落を調べている。

補正前後の全349,485位置を照合すると、k27支持は70,096位置で増え、561位置で減り、
17仮説の491位置で観測が0になった。count2以上の90%連続runは29→30で消失0、
count3以上は20→21で消失0だった。補正だけを全体の主因とは扱わない。
[補正診断](sota_correction_diagnosis_2026-10-02.md)に未filterの観測である範囲を明記した。

仮説全体をprimary GFAへ照合すると、225件中159件はk-mer coverageが90%以上でも、
実際に接続された完全一致runが90%以上のものは33件だった。そのうち8件は最終候補にも
存在しなかった。キーの存在だけで経路の生成・選択を判定できない。

候補pathの延長上限256 unitigsを1024へ変える単独実験は採用しない。1Mの出力は
66,674→66,676件になったが、同じLinux評価で全参照bi90は582、発現bi90は462、
キメラ候補は77のままで、新規・消失回収とも0だった。spliceとread再配置も同じ
入力・設定で測定した。結果は `extension1024-1m-linux-quality/comparison.json` に保存した。

次に、経路があるのに候補がない9仮説に関係するraw readを調べた。全GFAの配置を
照合すると681本は100/102bpの完全な経路を持つ一方、既存threaderは共有境界のキーを
捨て、小さいunitigを飛び越えられず短く分断していた。主要な対象では約30〜55bpだった。
参照配列を追加する修復では
解決しない証拠の欠落である。独立した試作では全681本で配置範囲が増え、減少0だった。
同じraw cohortに完全配置control 1本を加えた682本の内部7,321 gapを解決し、
anchored basesは25,930→65,923になった。未anchorのread末端は伸ばさない。
source・全graph key走査・座標の検証は `thread-prototype/summary.json` に保存した。

この機能はprimary readの既存unique hits間だけを、実read配列とgraph距離が一致する
bounded exact walkで接続する。競合経路、計算上限、共有kだけの非一意storage経路は
unresolvedとして扱う。APIとCLIはopt-inでv6へ統合した。raw cohortの改善を全試料の
transcript回収や全readのphaseの証明にはしていない。

入力surfaceの確認も訂正した。primary graphのcountとedge pruningには補正を用いるが、
primary evidenceは `config.left/right` からraw readsを再読込している。補正済みreadを
threadしているという以前の解釈は誤りだった。全1M raw再現のpaired判定とclass/link/statsが
baseline reportに一致することを検証した。v6も同じraw surfaceでgap接続だけを変えている。

v6の無効時は100k・1Mとも8出力と時間以外のreportが既存対照に完全一致した。
有効時の全1Mでは2,000,000 readsを処理し、719,367本で配置範囲が増え、
31,833本で減少した。7,150,389内部gapのうち7,047,788を解決し、102,586が
missing、15がambiguousだった。予算超過は0。primary graphのSHAは同じだった。
一部対象682本の減少0を全readへ一般化できないことも、この全件比較で確認した。

同じ固定Linux image・参照・1M readsを使い、全品質項目を有効にした評価結果は以下。

| 指標 | 対照 | v6 gap有効 |
|---|---:|---:|
| 発現bi90回収 | 462 | 466 |
| 全参照bi90回収 | 582 | 586 |
| キメラ候補数 | 77 | 69 |
| splice precision | 0.74170146 | 0.74131818 |
| 発現splice recall | 0.30577551 | 0.30590479 |
| proper-pair再配置率 | 0.820618 | 0.858482 |
| 出力数 | 66,674 | 88,685 |

発現bi90は新規7件・消失3件で、採用条件を満たさない。消失したAT3G26900.1では
同じ965bp配列がcandidate poolに残ったものの、pair支持2→1で出力条件を外れた。
他の消失3配列は同じ配列がpoolにもなく、最初の消失段階はまだ特定できていない。
詳細と正式回収・comparator診断の区別は[loss診断](sota_v6_quality_loss_diagnosis_2026-10-02.md)
に記録した。参照による候補の追加や支持閾値の低下は行わない。

証拠は `thread-gap-on-1m-v6/evidence.json` と
`thread-gap-on-1m-v6-linux-quality/comparison.json` に保存した。
native evaluator signatureは `64ab9837…babe4a` で、Mac assemblerの処理時間を
Linux外部assemblerの資源測定に混ぜていない。並行作業中の実行なので、速度・RSSの
改善値としても扱わない。

gap有効時に残る2仮説の最長候補が256 unitigsに達したため、gap＋延長上限1024の
組合せを同じ固定v6 binaryで実行した。graphとgap集計は同じで、出力は89,574件に
なった。全品質の再評価では発現bi90は466件、全参照bi90は587件、キメラ候補は68件、
proper-pair再配置率は0.85808000だった。発現bi90の新規7・消失3が残り、採用条件に
届かない。結果は `thread-gap-extension1024-1m-v6-linux-quality/comparison.json` に保存した。

gap有効時はwhole-path witnessが402,368→3,195,878 nodesに増え、索引の容量集計も
60,474,624→494,380,512 bytesに増えた。v7ではsingle successorをnode内部に保存し、
failure-link構築時のnodeごとのVec複製も除去した。独立したprefix文字列oracleで
全node ID、向き、support、depth、failureと候補順位の一致を検証した。
read側の一時割当削減と合わせて、全workspace672 tests、fmt、release buildを通過した。
sourceの前後SHA一致を検査し、binary SHA `f08909ff…22a1d28` の固定版で
gap無効・有効の1Mを各々対応するv6と比較した。双方とも8出力がbyte単位で一致し、
時間以外のreportの差は索引容量 `witness_index_bytes` だけだった。
無効時は60,474,624→30,911,248、有効時は494,380,512→242,860,592 bytesになった。
有効時の索引容量は50.9%減少したが、assembler全体のpeak RSSの削減率ではない。
FASTAのSHA一致によりv6の品質評価は保持され、v7で同じ開発用ゲートを通過したとは
判定しない。証拠は `thread-gap-v7-quality-equivalence.json` に保存した。
実read cohortの累積要求bytesや索引容量をpeak RSSと混同しない。
[資源設計](thread_gap_resource_design.md)に範囲と測定方法を記載した。

v7は固定sourceからLinux ARM64でも構築し、672 testsを通過した。1Mのgap無効・有効を
それぞれMac版と比較すると、全8出力と全非時間reportが完全一致した。
image SHA `b36e90cb…a88af99` とnative binary SHA `9a477553…2b0e57`、
source・外部ツールのhash、実際のcgroup制約を `linux-bench-v7/` に保存した。
移植時の同一性の検証であり、反復性能比較ではない。

raw surfaceの全200万readを再照合すると、spanが減った31,833件はすべて、
旧threaderが選んだpathの座標または配列がreadと完全一致していなかった。
座標drift 2,647、driftなしの塩基差29,175、Nを含む11件だった。
そのため旧pathへのfallbackは行わない。missing-readの固定標本1,000本では、
graph作成と同じ補正モデルを適用すると、元の両anchorを固定した1,027 gapのうち
412が回復した。post-correctionのmissing総数1,027→598は、anchorが変わるケースも
含むため、同じgapの429回復とは表現しない。
[全件surface診断](sota_primary_read_surface_diagnosis_2026-10-02.md)に範囲を保存した。

失われたAT3G26900.1のpair支持は、read `DRR016127.1403788` の1塩基が
graphと異なるため短いclassへ移った結果、2→1になった。このreadに同じ補正モデルを
使うとT→Cの1塩基だけが変わり、完全一致spanは55→100bpになった。
塩基差がsequencing errorか試料の変異かは、この観測だけでは断定しない。
[支持pair診断](sota_v6_support_pair_diagnosis_2026-10-02.md)を根拠に、v8では
primary短readのevidence再読込にも同じ最後の補正モデルを使うopt-inを追加した。
raw配列・品質・pair IDは保持し、low-k rescueとlong readsは従来経路のままである。
[primary evidence機能仕様](primary_evidence_refinements.md)にCLI・API・処理scopeを記載した。

v8の `--v2-correct-primary-evidence` は、R2のcount方向で補正して元の向きへ戻し、
既存のpaired threadingへ渡す。run APIと既定動作を維持した。
向きの全組合せ、並列workerと端数batch、raw store保持を含む674 tests、fmt、release
buildを通過し、検証前後のsource SHAも一致した。固定binaryは
`mintx-refinements-v8-r2`、SHA `7670327f…7e99041`。
無効時の1Mはv7無効時の8出力と全非時間reportに一致した。
graph固定の補正のみ・補正＋gapの1M実行は完了し、両方で200万read・202M basesを
処理した。158,171 reads / 190,570 basesという補正数もgraph count passと一致した。
raw gapとcorrected gapはanchorが変わるので、missing総数102,586→65,385を
同じgapの回復数とは呼ばない。

固定Linux imageで二つの新FAを完全評価し、SHAで同一性を確認した既存raw controlsを
再利用して、補正とgapの作用を分けた。全armで同じnative evaluation signatureである。

| 指標 | raw従来 | raw＋gap | 補正従来 | 補正＋gap |
|---|---:|---:|---:|---:|
| 発現bi90 | 462 | 466 | 459 | 467 |
| 全参照bi90 | 582 | 586 | 579 | 587 |
| 対照に対する新規発現bi90 | — | 7 | 0 | 7 |
| 対照に対する消失発現bi90 | — | 3 | 3 | 2 |
| キメラ候補数 | 77 | 69 | 69 | 60 |
| splice precision | 0.74170146 | 0.74131818 | 0.74170647 | 0.74133528 |
| 発現splice recall | 0.30577551 | 0.30590479 | 0.30571087 | 0.30603406 |
| proper-pair再配置率 | 0.820618 | 0.858482 | 0.815148 | 0.858540 |
| 出力数 | 66,674 | 88,685 | 67,036 | 89,558 |

補正＋gapでは、raw＋gapが失ったAT3G26900.1とAT2G37180.1を回復したが、
AT3G53990.2が新たに失われた。既存対照からの発現消失はAT1G31180.1と
AT3G53990.2の2件、非発現消失はAT5G14200.2だった。補正のみは発現3件を失い、
新規回収0だった。両armとも開発用採用条件を満たさないため既定化しない。
補正readの支持をraw fragment certificateへ読み替えない。
`primary-correction-v8-r2-linux-quality/comparison.json` に集合差と全品質、入力・FA・PAFの
SHAを保存した。速度・RSSの改善値はこの並行機序実験から主張しない。

補正後の残gapも、保存標本だけを使って機構を調べた。標本のpost-correction missing
598件中459件は異なるweak componentの両端で、既存graph内にdirected pathは存在しない。
同componentの外側anchorsを使う限定probeでは、置換のみ10、indelを含む21、alignment
競合2、positive graph path競合1だった。外側anchorによる診断は、元の両anchor固定の
救済とは別である。同じ1,000 readに2回目の補正を使うとmissing598→596、span減少は
7 readあり、blind iterationを採用する根拠は弱かった。
[残gap診断](sota_residual_thread_gap_diagnosis_2026-10-02.md)に8 fixturesと全SHAを保存した。
この標本は元rawでmissingだったreadの条件付き群であり、全65385 gapsへ外挿しない。

残るlossの最初の段階を観測するため、4つのcontrol出力をlogging対象として原graph
componentを特定した。全競合を保持すると98,109 unitigsになり、最初の20,000-unitig
観測予算を超え、FASTQを開く前に停止した。実raw scanは0だった。失敗journalを保存し、
complete componentを保持する上限・class・disk計画をpreflightで再設定した。
配列queryは観測componentとlog対象を選ぶだけで、productionの候補生成には渡さない。
graph coverageはGFAの3桁serial値であること、global EMと末端処理は再現しないことも
明示し、後段の未観測値はunknownのままとする。

再設定後は原graphを1回loadし、1M paired inputを1回scanして、4 evidence surfaceの
complete cacheと候補stageを保存した。2M reads、補正158,171 reads / 190,570 basesは
全入力v8 oracleと一致した。対照のAT1G31180.1・AT5G14200.2・AT3G53990.2の正確な
graph coreはgap時の候補生成ですでに失われ、AT2G37180.1はraw gapでは生成後の
component-flow admissionで失われた。cacheだけの追加観測では、AT2は全fixed gatesを
通過するが、complete componentの144,712 alternatives中、sort rank18,205 / eligible
rank17,505で、16,384枠後の未訪問候補になった。原selectorの全順序・全metadataと、
追加rank行を除いた原stage出力20.56MBのbyte SHAが一致し、追加raw scanは0だった。
これはGFAの3桁coverageを使う保存observer内の正確なrankであり、coverage丸め前の
production floating値を復元した意味ではない。

旧coreを生成したseedの多くはgap側でも残る。特にAT3はraw側の全3 seed・pair支持5が
保たれるのに、同じseedからの延長経路が変わった。旧generatorの全支持は実pair logと
一致し、AT1とAT3の旧covered read区間はすべてliteral exactでcoordinate driftもない。
単純な支持欠落や旧nonexact joinの復帰では説明できないため、有限のphase分岐列挙と
候補枠の選択を次の修正対象とする。候補生成の回復だけで最終recall回復とは主張しない。
[4 surfaceのstage診断](sota_v6_loss_stage_diagnosis_2026-10-02.md)にscopeと未観測段階を記載した。

候補枠の単独counterfactualでは、同じ固定v9でraw＋gapのcomponent-flow上限だけを
16,384→32,768へ変更した。正式な同条件評価で発現bi90は466→467、同条件の消失0、
回復はAT2G37180.1の1件だった。一方、キメラ候補は69→76となった。
標準対照からの新規7・消失2が残り、開発用採用条件を満たさないため既定化しない。
[候補上限の正式評価](sota_admission_budget_quality_2026-10-02.md)に全4外部ツールとの
同じ評価器による比較、集合差、source・入力・FA・PAFの固定情報を保存した。

## Low-k evidenceの更新と処理削減

v9では[low-k exact gap refinement](low_k_thread_gap_refinement.md)を独立opt-inで追加した。
balancedのk23 graphに対してraw short readsの内部anchorsを照合し、primaryのk27
補正modelを流用しない。long reads・adaptive high-kは対象外で、既存APIの形と既定offを
保つ。low-kのcounterはprimaryとは別のreport blockへ記録する。

同時に、low-k terminal extensionの対象を、最終merge条件を満たし得る候補へ絞った。
全candidate vectorと競合推定、元index、順序は維持し、immutableな支持・risk条件と
安全な将来confidence上限だけで処理を省く。high-kの別規則には適用しない。
[resource設計](thread_gap_resource_design.md)に同一性の条件と11 fixturesを記録した。
全workspace694 tests、fmt、release buildを通過し、前後のsource SHAは一致した。
固定binaryは `mintx-refinements-v9`、SHA `ffb8f6de…d1b073d`、37 source filesを保存した。
low-k gap無効時の1Mでは、primary標準設定と補正＋primary gap設定の双方について、
全8出力・全非時間reportが各v8-r2対照に一致した。品質を変えるlow-k有効armについても
全native品質評価を完了した。

| Primary設定 | Low-k gap | 発現bi90 | 新規 / 消失（標準対照比） | キメラ候補 | proper-pair率 |
| --- | --- | ---: | ---: | ---: | ---: |
| raw従来 | off | 462 | 0 / 0 | 77 | 0.820618 |
| raw従来 | on | 466 | 5 / 1 | 82 | 0.858324 |
| 補正＋primary gap | off | 467 | 7 / 2 | 60 | 0.858540 |
| 補正＋primary gap | on | 467 | 9 / 4 | 63 | 0.858666 |

low-kを補正＋primary gapへ追加すると2件を回復して2件を失い、発現回収467は増えず、
キメラ候補は60→63だった。raw側も既存1件を失いキメラ候補77→82なので、両armとも
開発用採用条件を満たさず、low-k gapは既定offを維持する。
`low-k-gaps-v9-linux-quality/comparison.json` に集合差・全品質・SHAを保存した。
SOTA・実RNAの速度・RSS改善はこの並行機序実験から主張しない。
terminal選択だけの効果は、low-k gapをoffにした固定v9とpre-mask対照をwarmup各1回、
AB/BA/AB各3測定の独占slotで比較した。全8runで全8出力と全非時間reportが一致した。
wall中央値は102.48→101.12秒、RSSは2,017,689,600→2,006,056,960 bytesだった。
wall範囲は対照100.69–102.78秒・候補100.40–104.67秒で、RSS範囲も重なり、3組目は
候補のwall/RSS双方が悪化した。この入力で速度・RSS改善は確立していない。
[独占slotの比較結果](../work/sota-20261002/low-terminal-mask-ab-v9/result_report.md)に
全値、pair差、stage中央値、scopeとraw journalを保存した。

固定v9のmemory observerは100kと1Mのraw legacy、1Mのcorrected-gapの3設定で
全8出力・非時間reportが一致した。corrected-gap 1Mのprocess peakは約5.56GBで、
primary候補生成と保守的baselineの同時保持、その後のmaterialization/EMが大きな要因だった。
候補を削らず、索引・countの寿命と候補pathの内部表現を変える試案をwork内で検証する。
数値は機序観測であり、反復比較による性能改善ではない。
[段階別RSSと検証証拠](../work/sota-20261002/stage-rss-probe-v9/result_report.md)を保存した。

## 局所グラフ修復の実装と結果

raw read storeを初回読み込みに移し、補正・filter・prune前の配列、品質、mate IDを
保持する。paired入力のIDと同時EOFを検査する。保存形式と既存APIの互換性は維持する。

修復は左右のunique contextからrawペアを募集し、boundedな局所グラフで短い接続を
提案する。3つ以上の独立FR fragments、開始位置の分散、新規transitionの独立支持、
品質、競合、計算予算を検査する。橋をprimary graphへ挿入した後はplacementを
作り直して入力を再threadする。[仕様](local_graph_repair.md)に適用範囲と
未実装のfrontier募集を記載した。

実装中、既存active-region監査とprimary threadingでR2の向き合わせが異なり、
benchmarkの右側RCフラグで二重反転する不一致を修正した。過去の最大support 2を
raw募集の能力限界とは解釈せず、同じFR契約で再監査した。

短いcontextの外へ伸びるmateは、既存グラフ上のbounded exact walkで全塩基を照合する。
fixtureでは従来support 0のケースが3になり、graph insertionと再threadが成功した。
外側のmismatch、PCR重複、探索上限は引き続き拒否する。

しかし実RNAでは100kの151 local paths、1Mの710 local pathsから、certified/applied
ともに0だった。どちらも全8出力は従来版と一致した。1Mでは701行にpathがあり、
617行は両mateの配置が0、79行は1、3行は2、2行は3。geometryを満たした独立fragmentは
最大2だった。候補ペアを得ても完全な配置・geometryを満たせない原因を実配列で追う。
fixtureでの修正成功を実RNAの回収改善として扱わない。

追加の全件照合では、単一pathの692行のうち684行は、必須の両54bp anchorを
含み得るpairが最大2組だった。残る8行もnovel transitionの独立支持が不足した。
競合9行を除き、現在の必須支持条件で採用不能な理由を全候補に示せた。frontier募集を
増やすだけで同じcertificateを達成できるという見込みはない。現graphに欠けた接続か、
既存経路の推定・選択が問題かを先に区別する。

再監査した1Mの一方向active-region modeも2,077 proper mate pairs、2,066 witnessed
regions、certified/applied 0だった。向きの修正だけでは今回の回収は増えていない。

固定binaryは `bin/mintx-refinements-v2`、SHA-256は
`928ddff48ae680921b18d86d026896cc5fdab1b40c627ba1277b4d2d29afbda5`。
source、CLI、log、結果は `refinements-v2-provenance.json`、
`graph-aware-100k-v2/`、`graph-aware-1m-v2/` に保存した。
機序の実行は他の診断と重なるため、wall timeとRSSを性能比較には使用しない。

## 最終候補のfragment監査

末端補完、low-k統合、stitch後の実配列からbranchやgraph core境界などを参照なしで
選び、raw matesを共同配置する監査を実装した。完全なreadを最大2 editsのbounded
alignmentで調べ、同点配置、品質、FR geometry、重複、transition支持を区別する。
既存候補とgraphは変更しない。

判定は選ばれた局所区間に限られ、候補全体の正答率ではない。unique配置も
候補context内の判定であり、全候補間の競合は未実装である。支持不足や局所矛盾だけで
配列を削除しない。[仕様と盲点](final_fragment_validation.md)を記録した。

最初の100k実RNA実行で区間位置のbugを発見した。
共有unitig overlapをk-1と仮定したが、実際のmaterialize_pathはkを除去するため、
長いpathで候補末尾を超えた。multi-edge fixtureを追加して修正した。続いてcontext
索引の重複による64MiB上限超過を確認し、同じ候補の必要contextのunionを一度だけ
索引化した。配置範囲と生物学的支持条件は維持し、索引は41.58MBに収まった。

固定v4で100kの完全監査が成功した。defaultのpair/cell計算予算は不足したため、
明示的にpair associations 5M、DP cells 20Bで実行し、実測は2,629,919と12.28B。
final候補11,102件の46,707サイト中250が局所compatible、46,457がunresolved、
contradictionは0だった。実際に出力された9,407候補では36,076サイト中191がcompatible。
主なunresolvedは二側context不足16,994、同点配置9,531、独立fragment不足7,757だった。
全8出力は従来版と一致した。191サイトは候補全体の正答率を示さず、未証明の候補を
削除する根拠にもならない。計算量を含め、これはopt-inの機序診断である。

v5では、同じminimum scoreの全配置とindel traceをboundedに検査し、critical site外の
曖昧さと局所解釈が衝突する曖昧さを分けた。曖昧pairは正票に加えず、未探索のalternativesは
unresolvedとする。同じ100k・同じ46,707サイト・同じDP cell数でcompatibleは250→4,970、
出力候補のサイトでは191→3,626になり、以前のcompatibleはすべて保持した。
新たな正票を加えたsiteは0で、全8出力は従来版と一致した。

同点配置が唯一の障害だった出力site 3,639のうち3,435は局所解釈の衝突を認めなかった。
残る204は拒否したままである。2段階配置で共同minimumが変わった57出力siteも全件
unresolvedとした。compatible siteを持つ出力候補1,190件の全長が正しいという証拠には
ならず、FASTA変更や全候補間の競合解決は行っていない。[監査の範囲](final_fragment_validation.md)
と `fragment-audit-100k-v5-pairrefs5m-cells20b/` に比較を保存した。

局所修復のtransition品質検査には、平均Qと末尾Qだけで内部のQ0を見逃すbugを確認した。
全k+1塩基の品質を検査する修正と14 fixturesは通り、v6で固定した。
実RNAで0だったpatch数や未測定の回収改善を成功に読み替えない。

候補間競合については、productionとは別に6サイトのbounded pilotを行った。
全124,081候補 / 64,870,273 basesを走査し、事前に取得できた23 raw pairsの配置候補を
照合した。18 pairsは配置探索が完了し、5 pairsは開始位置等の上限でunresolvedだった。
6サイト中1サイトはraw page/query上限で未処理だった。全サイトの正票は0で、
誤接続や支持不存在の証明にはしない。全候補走査の完了は最初のraw募集の完全性を
保証せず、critical traceの候補間同値も未証明である。
`candidate-competition-pilot/result_report.md` にモデル・予算・29 fixtures・全hashを保存した。

## 外部比較の準備

専用Linux ARM64環境でMinTx、rnaSPAdes、RNA-Bloom、Trinity、TransLiG、minimap2、
Bowtie2の起動を確認した。固定MinTx v3の100kと1MはMac版の全8出力と177個の
非時間report項目が一致した。Docker VMのRAMは8.215GBであり、tool設定32GBを
実際の使用可能RAMとは記載しない。今後の公平な比較は共通のCPU・RAM制約で行い、
container内のGNU timeとcgroupで測定する。
[Linux比較adapter](linux_rnaseq_benchmark_adapter.md)は25 testsとnative container fixtureで
制約と計測を確認した。rnaSPAdes 4.3.0を1Mで1回実行し、同じ完全品質評価で
発現bi90 610、全参照776、キメラ候補4、proper pairs 0.886644を再現した。
[native品質比較](sota_linux_native_comparison_2026-10-02.md)はMinTx対照と共通signatureの
結果を保存している。この実行は機序比較用で、並行開発中の資源測定から優越性は判定しない。
全4ツールとの反復測定は最終candidateを固定した後に行う。

比較versionは公開一次資料でも確認した。2026-10-02時点のstable releaseは
[SPAdes 4.3.0](https://github.com/ablab/spades/releases/tag/v4.3.0)、
[RNA-Bloom 2.0.1](https://github.com/BirolLab/RNA-Bloom/releases/tag/v2.0.1)、
[Trinity 2.15.2](https://github.com/trinityrnaseq/trinityrnaseq/releases/tag/Trinity-v2.15.2)である。
SPAdes mainの4.4.0-devをstable版と混同しない。

未使用候補6試料の一次資料と12 FASTQのHEAD・サイズを確認した。旧r2は10/12の照合後に停止し、
失敗を保持した別r3の取得を上記のとおり開始した。
候補は未凍結で、実read長・鎖方向・完全な開発履歴との非重複確認が残る。
[準備資料](sota_holdout_preparation_2026-10-02.md)に矛盾・未確認項目を保存した。

## 検証と残作業

v4統合時にRust workspaceの647 tests、Pythonの1,132 tests、fmt check、Python
compileall、release workspace buildが通った。v5ではRustの657 tests、fmt check、release
workspace buildが通り、check前後のsource hashも一致した。v5 binary SHA-256は
`316d0ca912794cb44c1703e87576d29bbc1d9b858f38423c72f219480f467f40`。
v6でもRustの670 tests、fmt check、release workspace buildが通り、sourceは検証前後で
一致した。binary SHA-256は
`deda2c0cf3326831aa043d7e5157309844cdccca583c9f5326803dfea9b4e23f`。
100kの機能OFFは全8出力と非時間reportが従来と一致した。primary gap機能は
`--v2-resolve-thread-gaps`、read当たりの探索予算は `--v2-thread-gap-max-states` で明示する。
既存run APIと既定動作を維持した。局所修復、fragment監査、primary gap修復はopt-inであり、
固定v6の100k/1Mで実RNAの品質を確認している。

実RNAで採用可能な修復が得られたら、bi90の新規・消失集合、splice、proper pairs、
キメラ候補を同じreference・annotation・評価設定で測定する。その後、未使用の
多種・複数試料、synthetic、spike-in、定量と下流判断、外部4 assemblerの再比較を行う。
[SOTA証拠の判定](sota_evidence_protocol.md)は開発用成功と独立検証を区別し、
未測定や欠けた証拠を成功に変換しない。
