# Mintx v3の多生物種ベンチマーク計画

**真核生物19種・細菌5種・古細菌3種の計27種54試料で、4手法の復元性能、誤結合、実行コストを比較する。**
主比較は各試料500万ペア。真核生物は転写産物の一対一F1、細菌・古細菌はそれぞれ発現CDSの復元率で評価する。
公開データの候補を選び、[既知の入力でMintxの更新を検証した](v3_preflight_2026-12-21.md)。
27種の候補は既知の18 Runとメタデータを照合した。
[低深度の先行16試料](v3_low_depth_2026-12-22.md)では4手法全64条件と追加比較8条件を採点した。
残る38試料の適格性と参照、主比較の資源枠は未確定。
その後、イネの試料B（DRR400705）の100万・500万ペアを
[発現量を使った選別の評価](abundance_refinement_2026-12-22.md)に使用した。
以後の比較ではこのRunを既評価とする。

## 1. 試料候補

当初の8種をすべて残し、イネとシロイヌナズナに加えて緑藻のクラミドモナス、紅藻、灰色藻を含める。
[真核生物の分類](https://doi.org/10.1111/jeu.12691)を参考に、離れた系統を含む7群に分けた。
ここでの群は集計用で、系統樹上の枝長による距離は推定していない。

各種2研究から1試料ずつ選び、[候補TSV](v3_multispecies_candidates.tsv)にRun、BioSample、研究、FASTQのURL・サイズ・公開MD5を記録した。
「全量」は種内でENAの登録リード数が少ない方（TSVの `full_depth=1`）。参照欄は[NCBI Datasets](https://www.ncbi.nlm.nih.gov/datasets/genome/)のゲノム候補。

### 真核生物

| 集計群 | 生物種 | 試料A | 試料B | 全量 | 参照候補 |
|---|---|---|---|---|---|
| Archaeplastida | シロイヌナズナ | SRR33339778 | SRR30855151 | B | [GCF_000001735.4](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000001735.4/) |
| Archaeplastida | イネ（ジャポニカ） | SRR12023559 | DRR400705 | B | [GCF_034140825.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_034140825.1/) |
| Archaeplastida | 緑藻 *Chlamydomonas reinhardtii* | SRR8306012 | SRR13355914 | A | [GCF_000002595.2](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000002595.2/) |
| Archaeplastida | 紅藻 *Cyanidioschyzon merolae* | SRR5742239 | SRR17295767 | A | [GCF_000091205.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000091205.1/) |
| Archaeplastida | 灰色藻 *Cyanophora paradoxa* | ERR3487429 | SRR11829735 | A | [GCA_004431415.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_004431415.1/) |
| Opisthokonta | キイロショウジョウバエ | DRR351377 | ERR2196293 | B | [GCF_000001215.4](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000001215.4/) |
| Opisthokonta | 線虫 *Caenorhabditis elegans* | SRR1050780 | SRR19423254 | B | [GCF_000002985.6](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000002985.6/) |
| Opisthokonta | ゼブラフィッシュ | SRR2029856 | SRR20651077 | B | [GCF_052040795.2](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_052040795.2/) |
| Opisthokonta | マウス | SRR32903297 | SRR31588239 | A | [GCF_000001635.27](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000001635.27/) |
| Opisthokonta | ヒト | SRR32139880 | SRR7741229 | A | [GCF_000001405.40](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000001405.40/) |
| Opisthokonta | 出芽酵母 | SRR14208249 | SRR7696781 | A | [GCF_000146045.2](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000146045.2/) |
| Opisthokonta | 襟鞭毛虫 *Salpingoeca rosetta* | SRR9945457 | SRR29012926 | A | [GCF_000188695.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000188695.1/) |
| SAR | 珪藻 *Phaeodactylum tricornutum* | SRR3593897 | SRR32001602 | A | [GCF_000150955.2](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000150955.2/) |
| SAR | 繊毛虫 *Tetrahymena thermophila* | SRR26924267 | SRR12091722 | A | [GCF_000189635.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000189635.1/) |
| SAR | リザリア *Bigelowiella natans* | DRR059017 | SRR7309405 | A | [GCA_000320545.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_000320545.1/) |
| Amoebozoa | 細胞性粘菌 *Dictyostelium discoideum* | SRR31059543 | SRR31609129 | A | [GCF_000004695.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000004695.1/) |
| Haptista | ハプト藻 *Emiliania huxleyi* | SRR10584696 | SRR8501276 | A | [GCF_000372725.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000372725.1/) |
| Cryptista | クリプト藻 *Guillardia theta* | SRR6475615 | SRR1294409 | A | [GCF_000315625.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000315625.1/) |
| Discoba | ヘテロロボサ *Naegleria gruberi* | SRR32097004 | SRR33446579 | A | [GCF_000004985.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000004985.1/) |

### 細菌・古細菌

| ドメイン | 生物種 | 試料A | 試料B | 全量 | 参照候補 |
|---|---|---|---|---|---|
| 細菌 | 大腸菌 *Escherichia coli* K-12 MG1655 | SRR32251897 | SRR21629287 | A | [GCF_000005845.2](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000005845.2/) |
| 細菌 | 枯草菌 *Bacillus subtilis* 168 | DRR191208 | SRR15049592 | A | [GCF_000009045.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000009045.1/) |
| 細菌 | シアノバクテリア *Synechocystis* sp. PCC 6803 | SRR14352896 | SRR12344729 | A | [GCF_000009725.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000009725.1/) |
| 細菌 | 放線菌 *Streptomyces coelicolor* A3(2) | SRR24874357 | SRR22328213 | A | [GCF_000203835.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000203835.1/) |
| 細菌 | *Deinococcus radiodurans* R1 | SRR5441788 | SRR2006114 | A | [GCF_020546685.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_020546685.1/) |
| 古細菌 | 好塩性 *Haloferax volcanii* | SRR11747727 | DRR213974 | A | [GCF_000025685.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000025685.1/) |
| 古細菌 | 好熱好酸性 *Sulfolobus acidocaldarius* | DRR1063495 | SRR6372035 | A | [GCF_000012285.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000012285.1/) |
| 古細菌 | メタン生成菌 *Methanococcus maripaludis* S2 | SRR10586505 | SRR4136264 | A | [GCF_000011585.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000011585.1/) |

### 選定時の確認と採点前の条件

- [ENAのファイルレポート](https://ena-docs.readthedocs.io/en/latest/retrieval/programmatic-access/file-reports.html)で
  全件がIlluminaのペアエンドRNA-seqで、BioSample IDと研究IDがそれぞれ54件あることを確認した（2026年12月21日）。
  圧縮FASTQは108ファイル、計106,157,569,951バイト。全URLのHTTP HEADでサイズが一致した。
  [過去の入力QC](https://github.com/kfuku52/mintx/blob/ecc4232ed84b7114eeeb492aab9426f96594162f/docs/evidence/holdout_input_qc_2026-10-04.json)がある6試料は旧記録のMD5とも一致。
  残る48試料のFASTQ本体は未取得。登録リード数から実際のリード長や鎖方向は断定しない。
- 25種ではNCBIでタンパク質コード遺伝子の注釈件数を確認した。*B. natans* の注釈候補は[EnsemblのBigna1](https://jun2026-protists.ensembl.org/Bigelowiella_natans/Info/Annotation/)。
  灰色藻は[ゲノム論文](https://pmc.ncbi.nlm.nih.gov/articles/PMC6704402/)の遺伝子モデルと登録アセンブリの対応が未確認。
  同一リリースのゲノムと注釈を確保できない場合は参照依存の指標を欠測とし、速度や再マッピングなどを探索用に報告する。
- 株・品種と参照の対応を確認する。特に *E. huxleyi* は試料がUNC1419とCCMP 371、参照がCCMP1516で、
  *H. volcanii* も試料がH26、参照がDS2。株差の影響を切り分けられない試料は探索用に分ける。
  共培養由来のリード、rRNA残存率、オルガネラ由来の割合を記録し、真核生物の核転写産物と細胞小器官・ヌクレオモルフ由来の出力を区別する。
- [実データ19条件](v3_preflight_2026-12-21.md)の18 Runと候補54 Runの間で、
  ENAのRun、BioSample、実験、研究、元FASTQの公開MD5はいずれも重複しなかった。
  2つの深度に使ったDRR016127は1 Runとした。最初の計画作成前の `46609bbf` の追跡テキストにも
  候補の識別子とMD5を照合した。該当は上記の入力QC対象6試料に限られた。
  [照合記録](evidence/v3_panel_audit_2026-12-21.json)には両群の情報源と実験XMLのハッシュを収録した。
  別名、再登録、未記録の開発利用はこの照合では分からない。
  シロイヌナズナとハエは[既評価の種](v3_transfer_2026-12-20.md)。種、研究、試料の各レベルで既知・未見・不明を分ける。
  組織、株、ライブラリ調製が異なるため、種ごとの結果には試料差も含まれる。
- 54件のENA実験XML中、29件にライブラリ調製法、21件に実験デザインの記載があった。
  両方が空のERR2196293、ERR3487429、DRR059017、DRR191208は別の原記録で確認する。
  [SRR21629287](https://www.ebi.ac.uk/ena/browser/api/xml/SRX17629906)にはSmall RNA用キットの記載があり、
  全長転写産物の評価に適したライブラリか確認を要する。
  [SRR10586505](https://www.ebi.ac.uk/ena/browser/api/xml/SRX7266835)は標題でRNA-seqと識別できるが、
  同じ調製記録にTerm-seqもあるため、両者を区別する。これらの候補はまだ入れ替えていない。
- 採点前にバルクRNA-seqであることを原記録で確認し、公開MD5、gzip、ペアID、
  500万組以上の有効ペア、長さ分布、鎖方向を検査する。開発と重なる試料や不適格な試料は理由を記録し、
  測定前に同種の別研究から補充する。独立性の確認ができない試料は探索用に分ける。

## 2. SHIROKANEでの実施順

本試験は Mintx v3、rnaSPAdes、TransLiG、RNA-Bloom の4手法で行う。
Mintxは[全27遺伝暗号表](v3.md#genetic-codes)と[2種類の自動判定](v3_auto_2026-12-21.md)に対応した
[単一エンジン版](v3_default_2026-12-21.md#旧エンジン削除後の再検証)を
[高速化](v3_efficiency_2026-12-21.md)し、[断片支持](v3_link_memory_2026-12-21.md)と
[グラフ圧縮](v3_compaction_2026-12-22.md)のメモリ使用量を減らした。
[追加の断片除外を任意にした版](v3_partial_2026-12-22.md) `22ea815` を候補とする。比較ランナーは `b1a36127`、
原核生物の採点は `d4b7886e`、外部3手法は順に
4.3.0、1.3、2.0.1を候補とする。アセンブラには参照情報を渡さない。

[従来の実行条件](v3_shirokane_busco_2026-12-20.md)を基に、`mjobs.q` の4スロットで
[旧版v2を含む6手法の予備試験](v3_default_pilot_2026-12-21.md)を行い、初回は5手法が両試料で完走した。
更新後のLinux版でも[同じ2試料を再測定](v3_link_memory_2026-12-21.md)し、出力FASTAが一致した。
旧版を含む予備試験の結果は履歴として残す。

先行試験の途中で共有ディスクの過負荷によるジョブ停止があり、比較対象からTrinityを外した。
この変更は先行試験の全試料と今後の全深度に適用し、完走した一部の試料だけを集計することも避ける。
先行試験は試料・手法ごとに単一ジョブ、4スロット、各5G、ツール上限16時間、ジョブ上限17時間とした。
次回はノード内の一時領域に入力と実行環境を用意し、ツールの作業中は共有ホームにアクセスしない構成を
少数のジョブで検証する。同時実行数の制限は、試料ごとに独立させず実験全体に適用する。
500万ペアと全量の条件は、低深度での区画数・完走率と資源使用量を確認してから確定する。
単一ジョブの上限を超える場合は失敗を記録し、分割した再試行は別表に載せる。

比較ランナーには `--tools mintx-v3,rnaspades,translig,rnabloom`、`--threads 4 --rnabloom-rcr` と
`--translig-bin` で実行ファイルの場所を指定し、反復ごとに出力先を分ける。
v3の主比較は真核生物で標準設定、細菌・古細菌で `--organism prokaryote`とする。
両群とも `--high-depth auto --fragment-storage auto` を明示する。ノードの一時領域を指定する場合は
`--scratch-dir "$TMPDIR"` を併記する。各試行のレポートから高深度で追加除外した本数、実際の保存方式、書き出しバイト数を記録する。
原核生物での真核生物モデル、高深度判定を `off` または `on` に固定した場合、
保存方式だけを `memory` または `disk` に固定した場合は追加検証に分ける。
資源不足で再実行した場合は、元の失敗を残して別集計する。

| 段階 | 入力 | 目的 | 条件数 |
|---|---|---|---:|
| 予備試験（旧版含む6手法、実施済み） | 既評価のSRR5285482、SRR11541883から各100万ペア | 入出力・採点・必要資源の確認。集計外 | 12 |
| 低深度・先行（実施済み） | 16試料 × 100万ペア | 真核7群と細菌・古細菌で採点と資源の確認 | 64 |
| 低深度・残り | 38試料 × 100万ペア | 少ないリードでの断片化と復元率 | 152 |
| 主比較 | 全54試料 × 500万ペア | 復元、誤結合、BUSCO、時間とメモリ | 216 |
| 全量 | 各種1試料 × 全ペア | 深度を増やしたときの品質と資源の変化 | 108 |

低深度ではイネ、クラミドモナス、襟鞭毛虫、繊毛虫、細胞性粘菌、ハプト藻、クリプト藻、*N. gruberi* と
細菌・古細菌全8種の試料Aを先に処理する。先行分は低深度の集計に一度だけ含める。

### 先行16試料の固定条件（2026年12月22日）

[試料・参照・索引の記録](evidence/v3_low_depth_panel_2026-12-22.json)にENAの試料・実験XML、
NCBIの各配布元とファイルのハッシュ、採点対象の抽出結果を固定した。
全16試料は上記の試料Aで、過去に入力QCを実施した6試料も含まない。
各Runの採否はFASTQの検査で決める。採点値を見て試料や設定を変更しない。

- DRR191208は[原著](https://doi.org/10.1111/mmi.14484)で枯草菌168株のRNA-seqと確認した。
  [GSE141346](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE141346)では
  SRR10586505に対応するGSM4201572がRNA-seqで、Term-seqの試料IDは別にある。
  [GSE287846](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE287846)でも
  SRR32097004のGSM8752555はRNAのDMSO対照である。
- 株名に差があるか同一性を確認できないクラミドモナス、襟鞭毛虫、ハプト藻、放線菌、好塩性古細菌の5試料は
  参照依存の採点結果を探索用に分ける。残る11試料でも、登録名の対応だけでゲノムの同一性は保証できない。
  各試料のライブラリ情報は記録に残した。全試料とも鎖方向をアセンブラに指定しない。
- 全種で同一アセンブリのRefSeq配布ファイルを取得し、公開MD5と照合した。
  真核生物はRNA FASTA全体をSalmonで索引化し（`--keepDuplicates`）、発現量判定の後にGFFの
  `transcript_id` と配列の区分で非核由来を除く。全8種でRNAのIDはすべてGFFに対応した。
  注釈上で非核と区別できない配列は残る。繊毛虫は大核ゲノムを使用する。
- 原核生物はゲノムをminimap2 `-x sr` で索引化し、マッピング済み主整列を使う。
  タンパク質IDを持つ非偽遺伝子のCDSを採点する。環状配列の長さを超える終点は
  末端・先頭の2区間に変換して同一IDを保つ。原点をまたぐ2区間以外の複合CDSは
  採点対象から外し、除外した全IDと座標を上記の記録に残した。
- 真核8試料ではフィルター変更前のMintx（`b70f6c99`）も追加で1回ずつ実行した。
  この出力が現行版の既定に対応し、追加除外を有効にした結果も別に報告する。低深度ではBUSCOは実施しない。

### 全深度に共通する手順

1. 本試験の前に[現行の比較ランナー](../bench/run_real_rnaseq_assemblers.py)の実コマンドと出力対象を再確認する。
   全手法で鎖方向指定なしを基本とし、RNA-Bloomの右リードの向き（`-rcr`）を確認する。
   種別のゲノム・注釈と真核生物のcDNAまたは原核生物のCDSを同一リリースでそろえ、索引、BUSCO系統データ、バイナリ、
   引数、乱数シード、試料、除外規則、時間・メモリ上限をハッシュ付きで固定してから本試験に入る。
2. [ペア単位で無作為抽出](../bench/sample_nested_pairs.py)する（シード `20261221`）。
   公開MD5、gzip末尾、ペアID、配列と品質値の長さ、500万ペア以上であることを確認する。
   先行試験では100万組を出力する。主比較では同じ入力に `--both` を指定し、100万組のSHA-256が先行試験と一致することを確認する。
   各ペアに対して残りのペア数を上限とする乱数を1回だけ引き、各深度の残り枠を下回れば採用する。
   これにより100万組は500万組に含まれる。各深度で入力順を保ち、
   展開済みの同じFASTQを全手法に渡す。共通の前処理以外は各手法の標準処理に任せる。
   リード長の違いを確認できるよう入力塩基数も記録する。
3. 主比較では同じノード種・資源上限で実行順を入れ替え、各条件で予熱1回、計測3回。
   初回計測のFASTAを採点し、ハッシュが変わればその出力も採点して変動を示す。
   他の深度は各1回の参考値。全候補を実行すると主比較864回と他深度324回で計1,188回。予備試験、追加検証、採点は別枠。
   予備試験と低深度の実績から必要なスロット時間と保存容量を見積もり、同時実行数を決める。
4. 壁時計時間、CPU時間、ジョブ全体のピークメモリ、一時ディスク使用量を記録する。
   キュー待ち・展開・採点は分離し、中央値と範囲を示す。プロセス単体の最大RSSとジョブ全体のメモリは分ける。
   時間切れ・メモリ超過・異常終了も全試行を残し、元の条件での完走率を報告する。

## 3. 評価と集計

### 真核生物の転写産物

- **一対一F1**　各深度の入力をSalmonで共通参照に定量し、TPM ≥ 1の核転写産物を評価対象とする。
  全出力をminimap2（`-x asm5 -c --secondary=yes -N 20`）で整列し、同一率 ≥ 95%、
  整列長 ≥ 100塩基、出力と参照の双方を90%以上覆うヒットで[一対一の最大対応](../bench/one_to_one_recovery.py)を求める。
  F1（%）は復元数の200倍を「出力数＋評価対象数」で割る。復元数、適合率、再現率、双方の被覆閾値を95%にした結果も併記する。
  主表では全出力を分母に含める。未注釈の正しい出力も未一致になり得るため、非核由来と判定できた出力を除いた値も示す。
- **接合部と誤結合**　[ゲノム整列](../bench/evaluate_real_rnaseq_assemblies.py)で接合部の適合率・再現率を測る。
  [キメラ候補](v3_shirokane_longest_cds_2026-12-21.md)は全出力と400塩基以上で件数・割合・Mb当たり件数を示し、
  [厳格な閾値](../bench/augment_real_rnaseq_chimera_thresholds.py)でも確認する。
- **代表配列**　別途v3で `--representatives` を指定し、通常出力のハッシュが一致することを確認する。
  [代表FASTAを再採点](v3_representatives_2026-12-21.md#代表セットのbusco)し、選択前後を同一BUSCO IDで対応させ、
  D→S、D→断片・欠損、失った完全群、新規の完全群、遺伝子の保持率を調べる。
  全手法に同じ[参照依存の最長CDS選択](v3_shirokane_longest_cds_2026-12-21.md)を施す比較は、タンパク質モードで別集計する。
  参照の区画ごとに遺伝暗号表を確認し、全手法の代表選択で同じ `--genetic-code` と `--orf-starts` を使う。
  異なる表を使う核と細胞小器官は分けて評価する。
  *T. thermophila* は大核を参照にし、[核の遺伝暗号表6](https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi?chapter=tgencodes#SG6)で
  TAAとTAGがグルタミンを指定するため、[代表選択](v3.md#representative-transcripts)に `--genetic-code 6` を指定する。外部の翻訳処理は別途対応を確認する。

### 細菌・古細菌の発現CDS

[細菌](https://pubmed.ncbi.nlm.nih.gov/25006232/)と[古細菌](https://pubmed.ncbi.nlm.nih.gov/19884261/)では、
複数のCDSを含む転写産物がある。1出力で複数CDSの復元を認める。[採点スクリプト](../bench/prokaryotic_recovery.py)で次の基準を使う。

- **評価対象**　各深度の入力を株に対応した参照ゲノムへ整列し、固有に整列したリードが塩基の80%以上を覆う
  注釈済みCDS（100塩基以上）を数える。rRNAは除く。多重マッピングで評価から外れたCDS数も示す。
- **復元率**　単一の出力の連続したゲノム整列が、対象CDSの90%以上を同一率95%以上で覆えば復元とする。
  CDS内で被覆と同一率を計算し、別々の出力の断片は合算しない。同じCDSの重複復元は1件にまとめ、
  復元数を対象数で割る。分母が0なら欠測。転写単位の全長復元は境界の独立した注釈がある場合のみ別に採点する。
- **誤結合**　同じ鎖で隣接する複数CDSをまたぐだけではキメラに数えない。環状配列の原点をまたぐ整列をつないだ上で、
  それぞれ200塩基以上の重ならない2区間が別の染色体・プラスミド、または互いに逆向きに固有整列する出力を候補とする。
  同一鎖の遠隔結合はこの定義では検出できない。真核生物のキメラ率とは別表にする。
- **採点の検証**　正解付きの単一CDS、複数CDS、重複、分断、環状配列の原点通過、別染色体の結合を含む小規模な模擬例で、
  各CDSの復元数とキメラ候補が事前の期待値と一致することを確認する。

CDSのBEDは参照名、開始、終了、CDS IDの順（0始まり、終了を含まない）。環状配列の原点をまたぐCDSは同じIDで2行に分ける。
リードの固有整列はMAPQ 20以上（255を除く）を代理指標とする。深度は同じ座標順の主整列BAMとその固有整列部分から作り、
全リードと固有リードの列をこの順に置く。アセンブリ整列にも同じMAPQ条件を適用し、二次整列を除く。
塩基ごとの一致と不一致が分かる `--eqx` を必須とする。別々の整列をつなぐのは、同一出力・同一方向で
ゲノムの原点を挟み、出力座標上で隙間も重複もない場合に限る。

```sh
samtools depth primary.bam unique.bam > depth.tsv
minimap2 -x asm5 -c --eqx -t 4 genome.fa transcripts.fa > assembly.paf
python3 bench/prokaryotic_recovery.py --assembly transcripts.fa --bed cds.bed \
  --depth depth.tsv --paf assembly.paf --circular chromosome > cds.json
```

`--circular` は参照中の該当IDごとに指定し、線状配列には付けない。短いCDSでは整列感度にも左右されるため、
CDS長別の結果を点検し、短い配列向けの整列設定でも感度分析する。

### 全手法の比較と集計

- **出力量**　通常出力の本数・総塩基数・N50・長さ分布と、入力リードの再マッピング時の適正ペア率を示す。
  [共通上限での比較](v3_representatives_2026-12-21.md#出力量をそろえた比較)を再現し、
  200塩基以上、同じ本数、同じ総塩基数の各条件で再採点する。復元率の上昇と過剰出力を分けて読む。
  [真核生物の集計スクリプト](../bench/transcript_output.py)には同じ試料で完走した比較手法の
  最小出力本数と最小総塩基数を別々に渡す。長い順で同長は元の順、最初に上限を超える直前で止める。
  非核由来を除く追加集計では、出力の90%以上が非核RNAに整列し、核RNAには同じ基準で
  整列しないものだけを除く。核由来を判定する段階では発現量の閾値を使わない。
  RNA参照の全IDを核と非核に分類できたときに限り、この集計を行う。

  ```sh
  python3 bench/transcript_output.py --assembly transcripts.fa --paf assembly-to-rna.paf \
    --nuclear nuclear.txt --quant quant.sf --records "$min_records" --bases "$min_bases"
  ```

- **完全性と重複**　主比較と全量では[BUSCOのtranscriptomeモード](https://busco.ezlab.org/busco_userguide)を使い、
  ドメインに応じた処理を選ぶ。同一種の全手法で系統・版を固定し、C/S/D/F/Mの実数と割合を示す。
  真核生物では発現参照の完全群のうち復元した割合も報告する。異なる系統の群数は合算しない。
  遺伝暗号や系統に対応しない翻訳依存の評価は欠測とする。
- **比較単位**　主比較でv3と各手法の主指標の差（ポイント）を同一試料内で取り、種内平均を求める。
  真核生物は群内で各種の平均を取り、次に7群を等重みで平均する。19種の等重み平均、元の8種と追加11種の内訳も示す。
  細菌5種、古細菌3種はそれぞれ種を等重みで平均する。3ドメインを横断する総合順位は付けない。
- **頑健性**　種別の差、勝敗・同点に加え、種の等重み平均は1種ずつ、群の等重み平均は1群ずつ外したときの範囲を示す。
  欠測時は対応の取れる試料・種・群の数と除外理由を明記し、
  所定の種が欠けた集計は部分集計とする。1種だけの群からその系統全体への一般化はしない。深度違いと実行反復は独立試料に数えない。

## 4. 新規性の検証と成果物

[設計上の仮説](assembler_comparison.md#mintx-v3の新規性の候補)を検証する追加試験は、主比較と分ける。
既知の入力と正解付き模擬データで、同じk・訂正設定のまま次の変更を一つずつ比較する。

| 切り替える処理 | 確かめること |
|---|---|
| closed syncmerと全k-merを頂点にする構成 | 頂点・辺数、ピークメモリ、時間と一対一復元の変化 |
| 共有区間を挟む入口・出口の対応判定の有無 | 共有エクソンを持つアイソフォームの復元、誤結合の変化 |
| `--keep-short-fragments` の有無 | 部分配列の抑制と再探索を合わせた効果。短い出力、F1、適正ペア率の変化 |

上2行は検証用の実装が必要。v2対v3だけでclosed syncmer単独の効果を推定しない。
正解付きの追加試験では、既知の[模擬データでの弱点](v3_simulations_2026-12-20.md)を踏まえ、
類似遺伝子、共有エクソン、発現量の偏りを含む未使用の鋳型群・シードとSIRV・ERCCを事前に指定する。

成果物は固定した試料・設定一覧、試行別ログとハッシュ、試料別・種別・系統別の比較表、
F1またはCDS復元率と実行時間の関係図、BUSCO遷移表、失敗一覧とする。
[既存のSOTA判定](https://github.com/kfuku52/mintx/blob/ecc4232ed84b7114eeeb492aab9426f96594162f/docs/sota_evidence_protocol.md)は[v2専用](../bench/validate_sota_evidence.py)。
この比較の目的は、v3の利点と損失がどの生物種・条件で再現するかを示すことに置く。

## 次回の真核生物パネル

[パネル表](../bench/eukaryote_panel.tsv)の `core` は旧6種（`legacy`）の *Salpingoeca* と *Emiliania* を
マウスとキイロショウジョウバエに入れ替えた6種で、多細胞生物はイネ、マウス、ハエの3種。
過去の試料構成と集計は変更せず、[選別評価のhold](selection_recovery.md#prospective-eukaryote-panel)のハエは別のRun（SRR27930027）として区別する。
`extended` の500万ペアでは、[Phase 1の真核8種](evidence/phase1_lock.json)の[全出力32件](evidence/phase1_completeness.tsv)と、
別に実施した動物3種の追加試験12件を合わせて11種を比較した。

追加試験（`animals`）ではマウス SRR32903297、ハエ DRR351377、ゼブラフィッシュ SRR2029856 の公開FASTQと参照を検証した。
各Runで検査に合格したペアからシード `20261221` で抽出した[500万組とその部分集合100万組](evidence/animal_extension_status.tsv)を4手法で共用し、
[両深度で各12件の測定](evidence/animal_assemblies.tsv)を完了した。
先行8種の100万ペア試験ではMinTxのビルドが異なるため、100万ペアの集計は `animals` に限る。

両試験とも[Phase 1の設定](phase1.md)で4スロットを使い、各Run・手法・深度につき1回測定した。
イネだけウォームアップ後の試行1を採用し、ほかはウォームアップなしの試行3を採用した。
この測定から高速化や現行版の性能は判断できない。

| 手法（500万ペア、11種） | 出力数 | 一致数 | 適合率 | 再現率 | F1_90 | F1_95 |
|---|---:|---:|---:|---:|---:|---:|
| MinTx 0.3.11 | 474,866 | 45,242 | 9.13% | 22.62% | 12.91% | 7.74% |
| rnaSPAdes 4.3.0 | 463,385 | 36,143 | 8.52% | 18.36% | 11.50% | 6.75% |
| TransLiG 1.3 | 243,960 | 30,896 | 12.36% | 15.73% | 13.74% | 8.23% |
| RNA-Bloom 2.0.1 | 456,944 | 37,243 | 8.20% | 19.58% | 11.46% | 7.07% |

MinTxはTransLiGより一対一の一致が14,346件多く、出力も230,906件多かった。
F1の分母には全出力が入る。平均F1_90が最も高かったのはTransLiGだった。
動物3種に限ると、MinTxとTransLiGの平均F1_90は順に500万ペアで16.96%と17.72%、100万ペアで11.58%と12.22%だった。

件数は合計、割合は各Runを等しく重み付けした平均。
[一対一対応](#真核生物の転写産物)は各深度でSalmon TPM ≥ 1の核転写産物を対象とし、出力・参照の両側被覆率を90%以上、F1_95では95%以上とした。
株差や注釈の不足で正しい転写産物も未一致になり得る。*Chlamydomonas*、*Salpingoeca*、*Emiliania* の参照との比較は引き続き探索的に扱う。
TSVのアセンブル経過秒数と実行時に記録した単一プロセスのピークRSS（MiB）はそれぞれ種間の中央値。

プロジェクト直下で以下を実行すると集計を再現できる。500万ペアでは `core` と `legacy` も指定できる。
`--summary` とペア数を省くとRun一覧を、代わりに `--json` を付けるとENAの情報と参照のGCFを取得できる。

```sh
python3 -B bench/eukaryote_panel.py extended --summary 5000000
python3 -B bench/eukaryote_panel.py animals --summary 5000000
python3 -B bench/eukaryote_panel.py animals --summary 1000000
```
