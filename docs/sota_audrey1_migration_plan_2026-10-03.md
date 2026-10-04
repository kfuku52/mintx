# QNAPへの転送とAudrey1での実行計画

実験証拠の `work/`・machine-absolute pathはGit管理対象外のローカル／QNAP記録を指す。GitHubには元証拠を同梱していない。[保管先と現在の状態](sota_publication_status_2026-10-04.md)を参照。

2026-10-03 JST。ユーザー指定により、永続保存先をQNAPへ変更した。
SSH alias `benchmark-storage` の読み取り調査と、3 subagentsの依存・容量調査に基づく。
ユーザーの開始指示を受け、`mintx-archive`への転送を実行した。
2026-10-03 09:24 JST時点で全SHA・link・mode照合と、QNAP内の確定renameが完了。
元データは保持している。Linuxの100k組立smokeは全8出力・非時間reportが一致した。
評価toolのcontained smokeでJavaのlibrary配置の問題を修復し、別imageの全11toolsが通過した。
uniform版のnative releaseとQNAP保存も完了した。100k品質評価はjob41484で完了し、
評価後の入力・source・環境の照合が通過した。全1Mのuniform OFF41498も完了し、
旧v9出力と一致した。ON41503とbeam41のnative build41508・QNAP保存も完了。
1M品質41519ではuniform ONの発現bi90は467、rnaSPAdesは610。従来版から2件を失うため採用保留。
この比較の成果物もQNAPへ保存した。beam OFF41534は旧出力と一致し、ON41538も完了。
beamの新しい品質41553も完了し、発現bi90はOFF466→ON466で回収増0、採用保留。
候補6試料の入力取得は3/12 objectsを照合後、4番目の通信timeoutで停止した。
失敗と入力を保持して取得r2を開始し、3 objectsのコピーと7 objectsの新規取得を照合した。
10/12 objectsの照合後、11番目の公開MD5不一致でr2も停止した。旧入力と失敗を保持し、別r3の取得を開始した。
元3 objectsのQNAP保存も完了した。
修復kernelの21 Rust testsに加え、保存GFAから9領域を再評価するloader/selectorの新14件＋
互換性2件と型検査が通過した。実9領域の再評価41681も完了したが、認証候補0で修復案を停止した。
source・バイナリ・結果183 filesもQNAPへ保存済み。長いClassの計数も、成功16件の記録を引き継いだ
別continuationで完了した。実long originsは1,540,346、短いClassとの合計は8,135,587で9M枠内。
別r3では正常10 objectsのコピーと2 fresh GETにより、全12 files、19,393,929,113 Bの照合・確定を完了した。
唯一のsupervisor/childはrc0で終了し、旧source・raw・失敗の保持も独立照合した。
全12 objectsのQNAP保存と対応表の確定も完了した。投入した6QCは2026-10-04に全件成功を確認した。
実Slurm COMPLETED/0:0、CRC/EOF・mate ID、inner commit SHAとouter postguardが一致した。
[最新のQC集計](sota_publication_status_2026-10-04.md)を参照。strand方向・過去の開発利用の完全な除外・
独立panelの凍結と6試料のassembly/品質評価は未完了。SOTAは未達。

実行記録は `work/qnap-migration-20261003/migration.json`、QNAPでは
`/mnt/benchmark-storage/user/mintx-archive/provenance/mac-transfer-20261003/` に保存する。
確定snapshotは44,288 regular-file paths、43,309 unique files、18,627,761,242 B。
Mac側も全SHAと元inode/mtime/size/modeを照合して転送中の変更がないことを確認した。
除外した27 build cache内の40 executablesは、SHAと旧pathの対応表を付けてsnapshotに保存済み。

## 推奨する配置

大きなデータと実験証拠をQNAPに保存し、計算はAudrey1で行う。
保存先は `/mnt/benchmark-storage/user/mintx-archive`。uid1002、mode0700で作成済み。
親 `/mnt/benchmark-storage/user` はuid1002、書き込み・検索が可能。
Macにはソース編集と小さな進捗記録を残す。
Audrey1の `/opt/benchmark/storage/mintx-archive` はcheckout、cache、一時処理、排他lockに使う。

| 確認した項目 | Audrey1の状態 |
|---|---|
| OS / architecture | Ubuntu 24.04.2 LTS / Linux x86_64 |
| CPU / host RAM | 128 CPUs / 540,823,539,712 B、約541GB |
| QNAP `/mnt/benchmark-storage` | `133.39.22.166:/Public`、NFS4、空き120,316,325,003,264 B、約120.32TB |
| `/home1` | ext4、空き5,627,003,060,224 B、約5.63TB |
| `/home` | ext4、空き12,170,207,825,920 B、約12.17TB |
| `/home2` | ext4、空き約158GB |
| 既存実行環境 | Python 3.12.3、GCC 13.3、rsync 3.2.7、Apptainer 1.3.4、Slurm 24.11.3 |
| 新しいRust環境 | task専用prefixにRust/Cargo 1.99.0 x86_64を導入。Cargo.lockを維持 |
| Docker | daemonへ接続不可。利用可能なApptainerとSlurmを使う方針 |

QNAPのmountは`rw,vers=4.0,hard,local_lock=none`。小fixtureで書き込み・fsync・
hardlink・symlink・同一filesystem内のrenameとrsync往復を確認済み。実snapshotも
43,309 filesと2,578 directoriesをfsyncし、全SHA、hardlink path groups、symlink文字列、
regular-file/directory modesが一致した。Macのsymlink mode0755はLinuxで0777になるため、
この変換のみ明示して検査し、元の46 modesをmanifestに保持している。
quota上限は未確認だが、今回の18.63GB保存は成功した。
`lsblk` は `/home1` のdeviceを非回転、`/home` を回転として報告するが、いずれも
`LOGICAL VOLUME` で、実媒体と速度は未測定。現在の空きはfilesystem全体の値で、
ユーザーquotaは未確認。Slurmのhost総RAMと、各ジョブに割り当てるRAMは区別する。
調査時のremote時計はMac側UTCより約10分遅れていたため、両側時刻を記録し、
処理時間はGNU timeなどの経過時間で測る。

```text
/mnt/benchmark-storage/user/mintx-archive/
  archive/mac-20261003/mintx/  元repo・未コミット変更・旧実験証拠を固定保存
  staging/mac-20261003/mintx/ 転送・照合中の一時保存先
  inputs/                    固定FASTQ・reference・quantの保存
  snapshots/                 各候補の固定source snapshot
  env/linux-x86_64/           固定したnative環境・image・manifest
  runs/                      完了・失敗実験の成果物とlog
  provenance/                path対応表・source/binary/env/input hash

/opt/benchmark/storage/mintx-archive/
  checkout/mintx/             今後編集するworking copy
  cache/                     Cargo・Apptainer・build cache
  scratch/                   SHA検証済みinput stagingと実験中の新出力先
  locks/                     Audrey1の各実験が共有する排他lock
```

archiveのソースを編集用checkoutとhardlink共有しない。各実験のinputはQNAPから
Audrey1のlocal stagingへコピーしてSHAを確認し、結果をQNAPへ保存・照合する。
QNAPへの保存が未完了ならlocalの成功・失敗成果物も保持する。
Macへ戻すのはreport、metrics、log、更新したコードなど必要な小ファイルとする。

## 保存範囲と容量

以下の概算は転送前にinodeとサイズのmetadataで調べた。GBはdecimal。
実際の凍結・転送セットはsaved executableと新しい準備記録を含め18.63GBになった。

| 保存セット | 転送先で必要な論理容量 |
|---|---:|
| repo全体、hardlink保持 | 28.43GB |
| 確認済みbuild targetを除外、hardlink保持 | 18.58GB |
| repo全体、hardlinkを失うコピー | 51.87GB |

directoryなどのmetadataと将来のrunは別途必要。現在のMac側allocatedは約27.38GBだが、
APFS cloneの共有を識別していないため、削除時の回収量とは断定しない。
QNAP内部のfilesystemと圧縮・dedup設定は未確認のため、物理容量は断定しない。
APFS透過圧縮の約2.30GB分は論理内容として転送する。多数の別転送に分けると
セット間のhardlinkを失うので、共通repo rootから一括転送する。

保存対象は `.git`、未コミット・未追跡ソース、docsと既存ユーザーassets、
固定source/binary、manifest、実行・build・失敗log、FA/GFA/report、品質表とPAF、
保存済み診断・cached proof。元の失敗OFFは `complete=false` のまま保存する。
固定sourceはSOTA内だけで約116MB、saved binariesは約203MB。

実RNA FASTQは `work/sota-20261002` の外にある。repo全体の保存セットに含め、
依存表でも明示する。最低限の品質入力6ファイルは保存manifest上164,562,393 B：
固定1M paired FASTQ、TAIR10 cDNA/genome/GFF3、Salmon `quant.sf`。
uniformの実行・旧control閉包だけなら約393MBだが、診断・品質資料を含まないため、
今回はこの最小セットだけへ縮小しない。

省略したのはcache markerを確認した27 `target` / `cached-target`、unique論理容量9,930,392,693 B。
40 executables、計131,645,240 Bは別名のsaved-binariesへSHA/mode一致で保存し、
旧path対応表を付けた。root転送control directoryと合わせ28 exact pathsを除外表にした。
source/registry内の同名directoryは除外していない。
Cargo registryの約10MBは保持する。Mac toolchainは旧証拠として残せるが、
Linuxでの実行用には新しいtoolchainを用意する。minimap2 index約2.73GBは初回に保持する。

## 転送と切り替え

1. 各agentの書き込みを停止し、Git状態と保存対象を凍結する。新しい転送manifestに
   相対path、size、SHA256、hardlink group、symlink文字列、modeを記録する。
   保存済みSHAを利用できるものは再利用し、未検証のものは転送段階で検証する。
2. Audrey1からQNAPのdestinationを新規作成し、quota、書き込み、空き容量、
   hardlinkのpath集合とnlink、symlinkのreadlink、mode、rename、rsync小往復を
   小fixtureで確認する。QNAPには保存用、Audrey1のlocal領域には
   新しい環境・build・input staging・実験用の余裕を予約する。
3. hardlinkとsymlinkを保持して一括コピーする。現在のMac openrsyncとserver rsyncは
   protocol 29で通信できる。転送の例は次のとおり。除外表の作成・確認が先行条件。

   ```sh
   rsync -rlptH --partial --progress \
     --exclude-from=work/qnap-migration-20261003/export-excludes.txt \
     /opt/benchmark/user/repos/mintx/ \
     benchmark-storage:/mnt/benchmark-storage/user/mintx-archive/staging/mac-20261003/mintx/
   ```

4. 書き込み・flush完了を確認して開き直し、全保存対象のSHA/size、hardlinkのpath集合、
   symlink文字列、mode、Gitの変更内容を照合する。両側のinode番号自体は一致条件にしない。
   途中転送は同じstaging先で再開する。検証成功後、同じQNAP filesystem内で
   `staging/mac-20261003`を`archive/mac-20261003`へrenameして固定する。
5. 46本ある旧symlinkと、manifest内の旧絶対pathは歴史証拠として保持する。
   `/opt/benchmark/user/repos/mintx/... → archive保存path → 新runtime path` の対応表を別に作る。
   `--copy-links`や旧JSONのpath一括置換では再開しない。
6. remoteで100kの組立・評価smokeを実行し、成功・失敗の成果物とlogをQNAPへ保存する。
   今回の転送ではMacの元データを保持する。以後の大きな入力・実験証拠はQNAPに保存し、
   buildと実験中の一時処理はAudrey1へ置く。

コピー前と照合完了前には元データを削除しない。Docker.rawはMac VMの保存領域で、
repo移行とは別の管理対象。この移行でDocker全体をコピー・削除する計画には含めない。

## Linuxでの再開順序

1. production v10、元v9対照、uniform source38、phase-beam source41、graph v13 source37を
   新しいx86_64環境で別々にbuildする。Cargo.lockとrelease profileを維持し、
   compiler・環境・実binary SHAを記録する。各candidateは独立したtargetを使い、
   compiler JSONで実際に8 local cratesがfresh compileされたことを確認する。
   affected tests、workspace/Python checks、abort時の失敗保存もLinuxで再確認する。
2. 新runtime-root対応のrunner/verifierを別ファイルで作る。旧Mac helper/freezeは保存する。
   Mac `/usr/bin/time -l` はGNU time `-v`へ変更し、input/cwd/output/lockの対応を明示する。
   排他slotは `/opt/benchmark/storage/mintx-archive/locks/heavy-experiment.lock` に共有し、localとQNAP双方の容量guard、
   prefix失敗保存、全8出力・非時間reportの厳密検査を保つ。
   終了時は成果物・logをQNAPの新しい保存先へコピーし、SHA照合後に保存完了を記録する。
3. 100k smoke後に新Linux v9対照とcandidate OFFを生成する。同環境のOFFは全8出力と
   非時間reportを厳密照合する。旧Mac対照とも照合し、差があれば記録して原因を調べる。
4. uniformとphase-beamは個別にOFF→ON→品質評価。uniformのcomponent cap16,384、
   compatibility pool64M、上流保存96M、phase-beamの9M postingsなど既存boundsを維持する。
   実primary countsとnative f32/pre-admission metadataを取得し、cached値で代用しない。
5. MinTx・rnaSPAdes・RNA-Bloom・Trinity・TransLiGと評価toolsを同じLinux x86_64環境で固定する。
   既存ARM64 imageは実行用に流用せず、native環境を新規に作る。同じreference・quant・
   metric定義で全armを新しい共通評価署名で再評価する。署名にはpathとtool metadataが
   入るため、旧`64ab…`の評価行を新実行へ流用しない。新sidecarにはtool binary SHAも保存する。
6. 開発用採用条件は既存462回収維持、新規10以上、キメラ77以下。
   通過後に独立試料・synthetic/spike-in・下流評価と、外部4toolの正式反復比較へ進む。
   正式SOTA条件は各外部toolに対して時間75%以下・RAM60%以下と品質条件の充足。

開発ジョブはSlurm `debug` partitionの割当内で実行する。正式性能比較は専有枠を予約し、
全toolを順序交替でwarmup＋3回以上測る。8 CPU・7GiB・swap0の共通制限について、
Slurm/Apptainerの実cpuset/cgroup enforcementを確認してから本測定に入る。
現設定は`task/cgroup,task/affinity`。production-v10は同じ37 sourceからLinux x86_64で
705 workspace tests、fmt、8 local cratesのfresh release compileが通過した。
Python 3.12.3でもcompileall 428 files、1157 testsがskip/failure/error0で通過した。
実Slurm smokeとnative checksはaffinity/cpuset8 CPUs、可視ancestor最小memory.max
7,516,192,768 B、swap.max0を確認した。cpu.maxはmaxなのでCPU方式はcpuset/affinity。
過去の共有ancestor OOM値を今回のjobへ帰属しない。job固有のeventsと前後deltaを記録する。
production-v10の100k組立はSlurm job41378で完了し、全8出力SHAと非時間reportが
旧production対照に一致した。18.11秒、child peak RSS293,597,184 Bは機能確認の値で、
他環境との性能改善の主張には使わない。
入力・全出力・source37・native binaries・logの136 files、52,866,794 Bは
`runs/production-v10-100k-x86-assembly-20261003T010441Z-95226bb5/assembly-phase/`
に保存・照合済み。旧絶対pathは保持し、別のrecovery-path-mapで実際の保存先に対応付けた。
この保存記録はassemblyのみの成功を示し、品質評価署名は未取得である。
評価用Linux x86_64環境は固定SIF・取得package・lock・復旧資材をQNAPの
`env/linux-x86_64/bootstrap-v1`へ保存した。637 files、2,728,148,004 Bのreadback SHAと
source前後不変を確認した。この保存は旧SIFの復旧資材であり、後述の別imageで
tool起動確認を完了した。新評価署名は品質評価の完了時に取得する。
実job41428はPython・minimap2・Bowtie2/build・rnaSPAdesの起動確認後、Javaの
`libjli.so` loader errorで失敗した。hostの`bin/java` symlinkがSIF内で通常fileへ
変わったことを確認した。[Apptainer1.3のhost `%files` の仕様](https://apptainer.org/docs/user/1.3/definition_files.html#files)
はsymlinkを辿るため、task専用rootfs内への`cp -a`と全tree照合を行う別imageを準備した。
修正版のjob41455はCOMPLETED0:0。3つのprefixの全76,530パスについて、内容・mode・
2,365 symlink文字列・33 hardlink groupsがhost、rootfs、実SIF内で一致した。
新SIF SHAは`8150a195ea7bdca58030b78c661b1c7d1d4ba41b8d9448ee4a7be7196f0d5e73`。
旧failed image・manifestは保持した。job41468もCOMPLETED0:0で、SIF単独の全11tools・
21 native ELF payloads・R data・Python imports・toy alignmentが通過した。
hostのprefixはbindしていない。修正版SIFとbuild・smokeの証拠133 files、
1,319,665,191 Bを`env/linux-x86_64/image-functional-v2`へ保存し、全readback SHA・
mode・source前後不変・fsyncを確認した。100k品質評価のjob41484はCOMPLETED0:0。
外側の完了証拠と全指標のstatus=okを照合し、新評価署名
`8d3d34205da01536fa98fd98b8788fc142883fa218ba5c2b9ec5abb932380de3`を取得した。
pilot100kのTPM>=1分母12,077に対し発現bi90回収22、全reference bi90回収33、
キメラ候補0、splice precision0.75813008、proper pair rate0.59767000だった。
同じ100k readsのquantを使い、1Mでの改善判定は次のOFF/ON比較で行う。
品質成果物・PAFs・logs・評価環境の由来196 files、48,293,037 Bを
`runs/production-v10-100k-x86-quality-20261003T015738Z-5feafcf8/quality-phase`へ保存し、
全readback SHA・mode・hardlink・literal symlinkとsource前後不変、fsync・atomic renameを
確認した。12 linksのうち11は過去の診断fixture、1は実FAの保存先対応を持つ。
再計算できるgenome index390,598,024 BはSHA・mode・metadataの対応を保存してlocalに保持した。
uniform38のjob41414も固定source内の整形checkで失敗し、tests・releaseへ未到達。
旧38sourceを保持し、1fileの整形だけを加えた別snapshot・contractのjob41457を投入した。
37fileのSHAと変更部分の非空白文字列は元と一致し、旧実験との由来を別proofへ保存した。
job41457ではfmtと702 workspace/all-targets testsが通過したが、helperがtestのmodule名を
取り違えて停止した。実logで`work_uniform_tests`の8件すべてのPASSを確認した。
そのattemptではrelease build・binary/profile生成は未実行だった。
別helperのjob41480はCOMPLETED0:0。成功済みchecksを厳密に再利用し、fresh targetで
8 local cratesのrelease buildと3 ELFの検証を完了した。旧helper・失敗logは保持した。
source・3 bins・由来と検証証拠の127 file paths、18,674,862 B
（unique-inode bytes18,353,716）をQNAPの`env/linux-x86_64/uniform38-v9-x86-r3`と
`provenance/native-uniform38-v9-x86-r3`へ保存し、独立readbackでも全SHA・mode・
inventoryが一致した。このbuildは1MのOFF/ON比較に使う実行環境の準備である。
全1MのOFF41498はCOMPLETED0:0。旧v9の全8出力と非時間reportの一致、
保存stage9 files・native graph coverageのf32 bits・順位・記録済みgate・固定上限の検査が通過した。
ON41503もCOMPLETED0:0。保存stage9 SHAはactual OFFと一致し、グラフは不変だった。
FAは88,685→88,035 sequencesへ変化した。品質41519もCOMPLETED0:0で、外側の完了証拠と
入力・source・環境・assemblyの前後照合が通過した。新評価署名は
`dc60558703dea136044acd93ed7079fac8336ba4e45e2921de35d8a6cafef5fa`。
ON・OFFのnative FAと、保存済み従来MinTx・外部4手法のFAを計7行、同じ環境で再評価した。
OFF→ONは発現bi90 466→467、キメラ候補69→68、回収集合の損失0。
従来MinTxから7 gain / 2 lossで、rnaSPAdes610件を下回るため採用・SOTAの条件は未達。
runner・入力・native profileの束縛は`preparation/uniform-qualified-full1m-x86-r3-r2`に保存した。
全1M比較の出力・PAFs・logs・由来159 regular files、1,138,781,463 Bを
`runs/uniform-qualified-full1m-x86-r3-v2`へ保存し、source前後不変・全SHA・size・mode・
pathset・hardlink groups・fsync・確定rename後のreadbackを確認した。
初回attemptは新規directoryの実mode0777で停止した。失敗と途中成果物は保持している。
小fixtureでmkdir指定0700→実0777→chmod/fsync後0700を確認し、別attemptの新規directoryだけに
明示chmodを適用した。21 directoriesの0700と全payloadの型・modeを照合した。
復旧対応表に再計算可能なindex・pycacheのlocal path、7 FASTAの参照先を記録した。
beam41は歴史的41ソースを一切変えず、専用snapshotと出力先を照合したbuild41508がCOMPLETED0:0。
fmt、affected infer27・workspace707 tests、8 local cratesのfresh release、7 release guard casesが通過した。
main ELF64 x86_64 binaryのSHAは`41ad8594304d77af1629cf55af6ff8a745d8ca5b3365c31ec339e446564ca957`。
source・4 ELF・由来とguard証拠139 file paths、19,520,173 BをQNAPの
`env/linux-x86_64/beam41-v9-x86-r2`と`provenance/native-beam41-v9-x86-r2`へ保存した。
source前後一致・全SHA・mode・hardlink・readback・fsyncが通過した。
beamの薄いLinux adapterを15 fixturesと元source・helper・argv・boundsに照合した。
OFF41534はCOMPLETED0:0で全8出力と非時間reportが旧v9対照と一致した。
別releaseのON41538もCOMPLETED0:0。GFA・producer counts・全thread-gap fieldsはOFFと同一で、
Class全326,108件のfooter・CRC・RPL、metadata・固定boundsの検査が通過した。
最終FAは88,685→88,766 sequences。全8出力の独立readback、8CPU・7GiB・swap0・
job固有OOM増分0も確認した。長いphase・物理的FR支持・全候補の証明とは扱わない。
新しい7行の品質41553はCOMPLETED0:0。source8 files・97 bindings・評価argv184要素・70 mountsを
独立照合し、同じ全1M入力・quant・参照・環境で全行と14 PAFを新しく評価した。
発現bi90はOFF466→ON466、全参照bi90は586→586で両回収集合は完全に一致。
キメラ判定は69→68、proper-pair rateは0.858482→0.858505。元productionから発現7 gain / 3 lossで、
rnaSPAdesとの差は144件。単独採用・SOTAは未達。評価条件の署名はuniformと同一で、
assembly SHAと新出力先は別に固定した。43件の小さい証拠と6対照のgain/lossを独立照合した。
[品質の独立検証](../work/qnap-migration-20261003/beam-quality-proofs/root-final-verification-r1.json)と、
全8出力×2、Class archive、14 PAF、7キメラ表をQNAPの`runs/beam-phase-full1m-x86-r1`へ保存した。
171 regular files、721,226,120 B、12 receipts込み183 regular files。全SHA・mode・H・
source前後一致・同NAS rename inode・readback・fsyncが通過し、新25 directoriesは0700。
7 aliasesは対応表に記録し、再計算可能なgenome indexをlocalに保持した。
6候補試料のcompressed FASTQ 12 objects、19,393,929,113 Bの取得をAudrey1で開始した。
SRR33339778の両mateとSRR30855151のR1、計6,130,007,599 Bは公開MD5・bytes・取得時SHAを照合した。
4番目のSRR30855151 R2はHTTP body readの60秒timeoutで停止し、取得r1はrc1・complete=false。
照合済み3 objectsと306,184,192 Bの途中ファイルをstagingに保持し、失敗証拠も保存した。
別callerの24 fixtures、18 source＋6依存、元3 objectsと途中ファイルのアクセス時刻を含むmetadataを
独立照合し、取得r2を1回起動した。3 objectsの独立コピー・MD5・SHA・readbackは完了。
4番目のSRR30855151 R2とSRR32139880、SRR7741229、SRR32903297の両mateも、
新規GETで公開MD5・bytes・SHA照合を通過した。途中観測では10/12 objects、計17,013,208,074 B。
確定済み10 objectsのstage metadataを照合した。11番目SRR31588239 R1は公開MD5不一致でrc1となり、
期待bytesに一致する1,196,849,245 Bのpartialを未確定で保全した。12番目は未取得。
失敗partialの1回のchecksum診断では実MD5`fa10911a2675a24be2c8946452c35d59`、
期待MD5`73a88760524d090eaadcf4456e3fed92`。現在のENA公開行は凍結行と完全一致した。
source変更・mate違い・timeoutによる失敗は未証明で、期待checksumは維持する。
旧＋新rawの最大25,830,120,904 Bは32GiB枠内、QC・参照・metadata込み51,608,313,288 Bは
64GiB枠内だった。失敗を保存した別r3の案は、正常10 objectsの独立コピーと残2 objectsの新規GETに限る。
raw timeout300秒・metadata60秒・自動再試行0を保持し、partialは再利用も削除もしない。
r3専用にworking/raw48GiB、全compressed replicas64GiB、QC・参照込み96GiBを予約する。
見積はlocal44,040,178,223 B、NAS込みcompressed63,434,107,336 B、全用途89,212,299,720 Bで、
両filesystemの12GiB空きを別に確保する。旧32/64GiB・旧保管48/80GiB契約は変更しない。
新sourceの自己読取によるatime変化の阻害条件を別v2で修正し、追加12 affected fixturesと独立レビューが通過した。
新source2パスだけの時刻観測と、残12項目・SHA・旧134依存の全metadata保持を固定した。
Rootの現在のsource・旧raw25 entries・control45 entries・Python・両filesystem空き照合後、
1 supervisorから1 childを開始し、10 copiesと2 fresh GET、全12 files、19,393,929,113 Bの確定を完了した。
実terminalはrc0。全145 sourceguard、旧134依存のアクセス時刻を含む全metadata、旧raw25 entries・
control45 entries・固定116 controlsの保持、最終20 pathsと新7 directoriesの0700を独立照合した。
[取得完了の独立closure](../work/qnap-migration-20261003/holdout-input-proofs/acquisition-r3-preparation-v2/actual-complete-r1/root-completion-closure-r1.json)
は生raw/partial再読取0。前回MD5不一致だったR1も新規取得では公開期待値に一致したが、前回の原因は未確定。
この段階はinput acquisitionのみで、QC・reference/index/alignment・assemblyは未実行。
取得完了の証拠に対応する別の固定契約を照合してから、全readのQCへ進む。
QC helperの21 synthetic fixturesと外側の24 fixtures・独立readbackは通過した。
外側v1の固定pathは失敗したr1取得に対応するため、別revisionでr2完了pathへ対応した。
追加12 binding fixturesと原20 function bodies/逆変更byte一致、実17 source/依存＋9固定依存の
独立照合を通過したが、この旧r2契約は入力失敗により実行不可。
新r3向けadapterの差分27 tiny検証は通過した。独立レビューで、実QCの通常読取が旧sourceの
アクセス時刻保持条件を満たさないことを確認し、旧packetを保全した別NOATIME v2を準備した。
新9 affected検証と、bootstrapの13項目比較を直したv2bの追加1検証・独立レビューが通過した。
旧28 controlsの全13 metadata項目・SHA、Python/公開planと旧CLIを保持し、新outer/bootstrap2パスだけ
atime観測扱いにする。原CRC・mate・read長・sample検査は変更しない。
実取得/NAS完了を束縛した実契約を保存した後、最初のsbatchはscript名「-」でジョブ作成前に停止した。
同じwrapper bytes・末尾3引数・資源条件を保持し、script名だけ「/dev/stdin」に直した別Root callerを
独立レビューした。失敗記録と既存実契約を保持し、別execution-r2から6 jobsをserial afterokで投入した。
全jobsは8CPU・7GiB・swap0・8時間。
[初期の開始観測](../work/qnap-migration-20261003/holdout-input-proofs/input-qc-r3-preparation-v2b/root-live-initial-r1.json)
はAudrey UTC 2026-10-03 15:40:43。41690の実QC child開始を確認し、成功QCはまだ0。

| 試料 | Job | 初期観測 |
| --- | --- | --- |
| SRR33339778 | 41690 | RUNNING、実QC child開始済み |
| SRR30855151 | 41691 | PENDING、41690成功待ち |
| SRR32139880 | 41692 | PENDING、41691成功待ち |
| SRR7741229 | 41693 | PENDING、41692成功待ち |
| SRR32903297 | 41694 | PENDING、41693成功待ち |
| SRR31588239 | 41695 | PENDING、41694成功待ち |

この初期観測では全panel CRC/mate/read長、strandedness、reference/index/alignment、assembly・品質評価とpanel凍結は未完了だった。
6 jobsには[容量を制限した終了記録](../work/qnap-migration-20261003/holdout-input-proofs/terminal-observer-preparation-v1/root-observer-health-r1.json)
を開始した。各256KiB、合計1.5MiB、30秒間隔、最大48時間で、資源・raw・job変更は行わない。
再開時は`runtime/qc-terminal-observer-v1/job-<ID>/terminal-or-unknown.json`と、各outerの
`runtime/holdout-input-qc-outer-v1/<RUN>/r1/`を確認する。UNKNOWNは成功と扱わず、
実Slurm terminal・launcher exit・outer postguard/completeの一致後にだけQC完了を確定する。
Audrey UTC 16:01:49の初期観測は先頭RUNNING・残5 PENDING、QC完了0だった。
2026-10-04 21:31 JSTの読取確認では41690〜41695の実終了receiptと全QC完了を照合した。
CRC/mate/read長は6件成功、strand方向・独立性・panel凍結と下流評価は未確定。
完了成果物のNAS保存はQC後の別工程であり、この確認だけで追加NAS保存を完了とは扱わない。
元の確定済み3 objectsをQNAPへ保存するcallerは、全source/controlのNOATIME・NOFOLLOW、
metadata前後一致、新directoryの0700とfsyncを検証し、1回の実コピーをrc0で完了した。
`inputs/holdout-panel-v1-raw3-recovery-v2`に3 objects、6,130,007,599 Bを保存し、
全MD5・SHA・readback、元source/controlと旧partialの全metadata保持、inputs parent込み
新6 directoriesの0700、全9 regular paths、回復対応表と実terminalを独立照合した。
NASを含むcompressed raw31,960,128,503 B、QC・参照・metadata込み57,738,320,887 Bの
最大値を固定した。この3 objects保存段階での旧partial読取・削除、他9 objectsのNASコピーは0。
新NAS対応表のatimeが読取時に変化した派生記録の失敗は保全した。
旧sourceの全metadata保持条件は維持し、新対応表のSHA・size・mode・inode・mtime等を別途照合した。
残9 objectsの追加保管案は13,263,921,514 Bで、既存NAS3の参照を含む全12対応表を作る。
旧失敗prefix、working全12、NAS全12を数えたcompressed45,224,050,017 Bに対し、
保管段階専用の48GiB枠、QC・参照・metadata込み71,002,242,401 Bに対し80GiB枠を設定した。
取得の元32/64GiB枠、探索上限と12GiB空きは変更しない。新callerの39 tiny fixturesと
原13関数のbyte一致は通過した。失敗処理のnested receipts親のcanonical確認不足を独立レビューで
見つけたため、別revisionで修正し、追加13 affected fixturesと独立レビューが通過した。
旧r2向け契約は入力失敗により実行不可。別r3 adapterの追加32 tiny検証と独立レビュー後、
残9 objects、13,263,921,514 Bの1回のコピー・MD5・SHA・readbackが完了した。
NFS親directoryのatime検査で停止したrc1・失敗prefix・9 receiptsを保持し、
[別の確定処理](../work/qnap-migration-20261003/holdout-input-proofs/remaining9-NAS-r3-preparation-v1/actual-finalization-r1/root-completion-closure.json)
で既存NAS3と合わせた全12 objects、19,393,929,113 Bの保存対応表を確定した。追加raw読取・コピーは0。
NFSのO_NOATIMEでの自己作成後のatime更新は別実験で確認したが、初回fstat/cache遷移全体の再現ではない。
観測扱いはinputs親と新r3 receipts・確定記録のatimeに限り、残12項目・SHA・内容及び旧working/raw/NAS3の
全13 metadata項目は保持した。時刻復元は0。この扱いはNFSがO_NOATIMEを保持するか、当該記録を読まない設計で除去する。

品質改善の次の実装はAudrey1の`work/primary-bridge-fr-competition-v1`に隔離した。
native41624はCOMPLETED0:0。新21 Rust tests、fmt、workspace/alltargets型検査、8 local cratesの
fresh artifact、実8CPU・7GiB・swap0・OOM増分0、全39 source/親37の前後一致を確認した。
旧単一候補692行の必須支持不足は残り、未判定9競合領域だけのreplayを別実行へ進めた。
全legacy auditを再実行せず、保存GFAのID・配列・全隣接を読む既定無効のwork featureを実装した。
GFA未保存の品質・state metadataを完全復元したとは扱わず、元writer roundtripと使用fieldを検証する。
初回41646はpalindrome fixtureのk=2で停止した。fixtureの1行だけをk=4へ変えた別sourceの
41653はCOMPLETED0:0。新14＋互換性2 Rust tests、fmt、既定/featureのworkspace/alltargets型検査、
実8CPU・7GiB・swap0・OOM増分0、source45/親45の前後一致を照合した。
実16件の名前・8 argvとcompiler固定値も独立に確認した。実9領域のreplay41681はCOMPLETED0:0。
認証候補0、有限探索内の支持不足2領域、長さ上限での未判定5領域、外側mate配置未証明2領域で、
この修復案を停止した。全transcript不存在や品質差144件の原因を示す結果ではない。
全7表・候補数・理由・実terminal・source/入力前後一致を独立照合し、全体assembly・品質実行は0。
Rust通常読取によるatimeは観測扱いとし、その他のmetadata/SHA保持を検証した。時刻の復元は0。
source45、バイナリ、native成功/失敗、実9領域、Root closureの183 files、7,389,194 Bを
`provenance/primary-bridge-fr-competition-v1-r4c`へ保存した。9 receipts込み192 files、
新37 directoriesは0700、全SHA・mode・hardlink・pathset・source前後・readback・fsyncが通過した。
長いClassの候補量を数える隔離実装はsynthetic18件が通過した。両向き6〜64 tokens、Class内dedup、
P支持別countと短いClassと共有する9M origins・256/512MiB枠を維持する。
実入力providerのnative Rust7件とPython9件は全PASS。job41687はPython3.12のログ形式照合で
FAILED1:0となり、release build・実計数前に停止した。成功16件と実terminal、親45・入力の
SHAとアクセス時刻を含む束縛metadata保持を独立照合し、旧prefixを保全した。別continuationの
ログ照合差分4件が通過し、成功16件を再実行せずjob41688をCOMPLETED0:0で完了した。
326,108 Classes、7,683,446 tokens、long origins1,540,346、P支持起点1,256,819を実測し、
短いClassとの合計8,135,587は9M枠内。将来Rust配置の保持133,388,548 B・構築216,948,080 Bの
見積は256/512MiB枠内だが、実索引・型サイズ・RSSは未証明。fresh native2・compiler固定値・
prior16再利用・source54/親45/入力前後一致・実terminalを独立照合した。
nearest6〜64の有限範囲だけの計数で、全long contextsや物理FR認証の完了ではない。
元f32の全候補poolは未確認で、順位比較・assembly・品質評価は0。
丸めたGFA coverageを順位比較の代用にはしない。
次の[索引設計と開始条件](../work/qnap-migration-20261003/long-class-preflight-proofs/native-index-shadow-plan-v1/PLAN.md)
は5ファイルに固定した。u64最終scoreとf32候補選別を区別し、実native全poolの同一性を要求する。
粗いquery上界518,246,400は500M枠を超えるため、実行可能性は未証明。実索引・shadow・品質実行は0。
隣接2塩基補正の隔離案も、32 toys/guardsと保存済み1,000 readsの1回のprobeを完了した。
従来補正500件を保持し、新候補は2件だけだった。真の少数変異を消す反例があるため本体統合は保留。
これらは実装/有限sampleの検証であり、transcript回復・Rust joint同値・SOTAや速度向上の証拠ではない。
2026-10-03の初回調査時、別プロジェクトのGG jobsがSlurmの480GiB全枠を予約したため、
MinTxの7GiB jobsも待機した。その後debug jobsはbackfillで実行できた。
開始予測はジョブのtime limitに依存する推定値。
既存GG jobsへの変更は0。確認案の対象だったjob41405は現在queueに見えず、
その変更案は適用していない。新しい実行状態は上記実行記録へ追記する。
全toolが同じSHA検証済みlocal inputとlocal scratchを使い、QNAPへの成果物転送は
assemblerの計時区間の外で行う。NFSとlocal diskの混在をtool間の速度差に含めない。
Macの時間・RSSや旧ARM64環境の測定を、Audrey1の値と直接比較しない。

現在のSOTA状況と証拠は[進捗記録](sota_progress_2026-10-02.md)と
[証拠の判定条件](sota_evidence_protocol.md)を参照する。

GitのHEAD・branch・status・diff・cached diffも保存した元と一致している。
Mac Git2.54はobject hashを7桁、Linux Git2.43は既定で8桁に表示したため、
`git -c core.abbrev=7 diff --binary`で元のdiff全文一致を確認した。Git configやpayloadの変更はない。
