# 実 sample hypotheses の graph 表現と threading 欠落

実験証拠の `work/`・machine-absolute pathはGit管理対象外のローカル／QNAP記録を指す。GitHubには元証拠を同梱していない。[保管先と現在の状態](sota_publication_status_2026-10-04.md)を参照。

225 actual rnaSPAdes comparator hypotheses を同じ深度の primary graph へ調べた結果、
短い局所 bridge の欠損だけでは候補不足を説明できなかった。
連続 exact graph path が scope の 90% 以上に達する群でも、whole 8 件・aligned 9 件が
保存済み候補との diagnostic reciprocal90 に届かない。
この 9 hypotheses の局所 raw read cohort では、旧 threader の unique-hit grouping と
direct-successor 接続が、graph にある塩基と経路を失うことを実証した。

Comparator は診断の query に限る。truth、PCR-independent fragment、転写産物の全長 phase、
SOTA 達成の証明として扱わず、production へ投入しない。

## 全 225 件の配置

primary k=27、GFA の link overlap=27 を使った。共有 prefix/suffix を持つ storage alias は
別の生物学的配置として数えず、weak-component connected や k-mer membership だけで
連続 path の存在を認定しない。

| 診断 | whole 225 | matched aligned 225 |
|---|---:|---:|
| exact graph k-mer の欠損を含む scope | 224 | 223 |
| query に non-ACGT を含む scope | 1 | 1 |
| scope 全体の exact unique path | 0 | 1 |
| k-mer membership coverage ≥90% | 159 | 168 |
| k+1 transition membership coverage ≥90% | 157 | 167 |
| 連続 exact graph path が scope の ≥90% | 33 | 36 |
| 上記のうち saved candidate / final とも diagnostic reciprocal90 を満たす | 25 | 27 |
| 上記のうち saved candidate / final とも満たさない | 8 | 9 |

aligned 全長 exact path は `AT3G53420.2` であり、candidate と final の双方に対応がある。
各 scope の欠損位置、k/k+1 の被覆、最長連続 path、nonunique placement、FASTA 対応は
[全 450 scope rows](historical_evidence.md#receipt-2a791846b853)、
[path/offset を含む JSON](historical_evidence.md#receipt-84fa1f8ea8c7)、
[方法・checksums・fixture summary](historical_evidence.md#receipt-1b56d8e3d7ca) に保存した。
targeted index は requested keys の全 GFA storage occurrence を数える。
global location cap を超える配置、walk budget 超過は unresolved とし、absent/unique にしない。
今回の 450 scopes では cap 超過はなかった。

candidate FASTA は inference、EM、competitive pruning、rescue 後の保存物である。
pre-nomination / pre-pruning candidate snapshot はないため、実 run の最初の棄却段階を
これらの保存物だけから断定しない。
minimap2 2.30-r1287、固定 Docker image、`asm5 -c --secondary=yes -N 20` の対応を使う。
この表の reciprocal90 は comparator scope への diagnostic coverage であり、正式な reference bi90 とは異なる。

## 単純な unitig 数の上限と revisit の制約

以下は best saved candidate が diagnostic reciprocal90 を満たさない全対象である。
座標は scope 内の 0-based half-open interval。minimum units/revisits は、示した exact path の
任意の連続 exact90 subwindow に必要な値であり、他の approximate path の不在証明ではない。

| Hypothesis / scope | 長さ | 最長 exact path | path unitigs | exact90 の minimum units / revisits | 256 units の最大 bp | best candidate の target / query coverage |
|---|---:|---|---:|---:|---:|---:|
| AT1G56660.2 / whole | 1887 | [60,1885) | 13 | 11 / 1 | 1825 | 0.763 / 0.999 |
| AT1G70850.3 / whole | 1094 | [54,1085) | 34 | 32 / 3 | 1031 | 0.767 / 0.977 |
| AT2G34420.1 / whole | 1059 | [26,1054) | 632 | 597 / 0 | 498 | 0.435 / 0.998 |
| AT3G01500.1 / whole | 1288 | [26,1278) | 293 | 272 / 0 | 1119 | 0.715 / 0.769 |
| AT3G14415.1 / whole | 1507 | [1,1485) | 65 | 63 / 0 | 1484 | 0.904 / 0.900 未満 |
| AT3G14415.2 / whole | 1507 | [1,1485) | 65 | 63 / 0 | 1484 | 0.904 / 0.900 未満 |
| AT4G05320.3 / whole | 1637 | [4,1599) | 494 | 473 / 59 | 863 | 0.294 / 0.947 |
| AT4G12800.2 / whole | 976 | [3,944) | 208 | 205 / 0 | 941 | 0.749 / 1.000 |
| AT4G27830.2 / aligned | 1516 | 1386 bp | 24 | 24 / 0 | 1386 | 0.799 / 0.978 |

[`extend_right_variants`](https://github.com/kfuku52/mintx/blob/a3a73d6c4d5606cd5dcd6ab4a0d8f3bcf4c7b986/crates/mintx-infer/src/lib.rs) と `extend_left_variants` は
path length を unitig 数で切り、`path.contains(next/previous)` で oriented-unitig revisit を
棄却する。632/293/494 units の exact path は塩基長に比べて多数の storage units を含む。
AT1G56660.2 は u23482- に 219 bp 後、AT1G70850.3 は u40129+ に 468 bp 後、
AT4G05320.3 は u127029+ に 228 bp 後に戻る。
これらの graph constraints は実証できるが、repeat count を独立 FR witness で phase した証明ではない。

[全 17 scopes の compact evidence](historical_evidence.md#receipt-5a1c402504b3) と
[個々の route coordinates / raw records](historical_evidence.md#receipt-195e2382c4dd) は、
first revisit、各 origin、最長 span、best candidate、未観測の rejection stage を明示する。
AT3G14415.1/.2 は best candidate query coverage=0.899537 で threshold にわずかに届かない。
この例を「graph path がない」と分類しない。

固定 v4 の unitig cap 256→1024 controlled run では、GFA は同一、1M final FASTA は
66,674→66,676 だった。正式 full-quality の expressed bi90=462、all-reference bi90=582、
chimera candidates=77 はすべて同値、回収 hypothesis の gain/loss は 0、gate は false。
[比較 evidence](historical_evidence.md#receipt-958442b3bb80) がある。
100k では候補競合により final は 9407→9363 へ減った。
cap の増加単独を既定へ昇格せず、branch stopping と witness 欠損を別に調べる。

## Shared-boundary alias による read evidence の実測

この 9 hypotheses の path 上では、ambiguous key starts はすべて shared-boundary storage aliases
だった。ただし unique key がない最長 read span は 27–55 bp である。
100/102 bp read 全体が unique key を一つも持たないという仮説は支持されなかった。
unique hits の間に複数の tiny unitigs が入ると、旧 threader は direct successor だけで
つなぐために、同じ read 内の exact path を分断する。
旧同一-unitig grouping も read/graph offset の差分を検査しない。

CRC-checked raw store の blind 54 bp anchor query から 1709 input pairs を取得し、
436 pages を bounded decode した。hypothesis と一致し、full exact graph placement が unique な
682 distinct PairId+mate records を保存し、674 input pairs に重複を除いた。
このうち旧 threader の span が欠ける 681 records と完全 control 1 record を Rust API で再測定した。
同じ DNA を共有する scope/isoform は重複計上しない。

| 原 read の向きでの Rust 再測定 | 旧 API | 新 internal-gap API |
|---|---:|---:|
| anchored read bases / raw 68,640 bases | 25,930 | 65,923 |
| 全 read が既存 unique hits に挟まれる records | 1 | 170 |
| span 増加 / 減少 | — | 681 / 0 |
| 解決した internal gaps | — | 7,321 / 7,321 |
| ambiguous / budget / coordinate / unphased-zero gaps | — | すべて 0 |

残る 512 partial records は unanchored read ends を延長しない契約による。
897 raw k-mer keys の global count は GFA 全 10,708,571 stored positions を走査して得た。
すべての raw word が table に含まれることを assertion で確認し、全 graph adjacency を保持した。
各返却 path の materialization と原 raw read の対応座標の塩基列が全 682 件で一致した。
最大 walk states は 169/read、返却 path は最大 60 units だった。

[最終 source checksums / summary](historical_evidence.md#receipt-5316c260b344)、
[全 raw audit rows](historical_evidence.md#receipt-0339d84d74d2)、
[hypothesis ごとの集計](evidence/historical-summaries/raw-audit-by-hypothesis.tsv)、
[再現 script](historical_evidence.md#receipt-418ad041150f) を保存した。
production primary threading は input FASTQ を再読込する raw-read surface である。
correction は graph counting に作用し、訂正 read を primary threader へ渡していない。
これは raw cohort の結果であり、primary pass の全 reads や局所 bridge audit rows への
外挿、PCR independence、full transcript phase、正式品質改善の証明には使わない。
SRA-lite quality はこの cohort で一定 Q30 であり、元の instrument quality は未取得である。

## Additive API の契約と残る評価

実装は [thread_gaps.rs](https://github.com/kfuku52/mintx/blob/a3a73d6c4d5606cd5dcd6ab4a0d8f3bcf4c7b986/crates/mintx-evidence/src/thread_gaps.rs) にある。
既存 `PlacementIndex::thread_with_offsets` の body/default は変えず、新 API は opt-in で使う。
unique hits を read/graph offset が同じ +1 の場合だけまとめ、internal gap を既存 graph の
exact sequence、orientation、read advance、endpoint coordinate によって検証する。
異なる positive-base routes は ambiguous、limit 超過は unresolved とする。

len==k の unitig は 0-base advance である。epsilon closure は同じ physical k-state の
storage aliases をまとめ、有限に停止する。別 storage route や戻れる zero cycle が採択 exit に
到達する場合、`unphased_zero_progress_gaps` として枝票を足さない。
dead zero cycle が採択 route に到達しない場合まで一律に棄却しない。

walk states/edge inspections は全 gaps 共通の per-read cap=20,000、read advance cap=1024 bp、
返却 path cap=4096 units。visited alias の再流入も edge inspection に課金する。
単一 gap の trace/frontier は state cap 内に保ち、sequence decode は該当 read interval と link k bases に限る。
単位が unitig hops の旧 FR bridge max_hops=16 は維持し、physical bp の制限と混同しない。
partial evidence は whole-read/candidate/PCR/FR certificate ではない。

[版管理した fixture](https://github.com/kfuku52/mintx/blob/a3a73d6c4d5606cd5dcd6ab4a0d8f3bcf4c7b986/crates/mintx-evidence/src/thread_gaps_tests.rs) は native dense-boundary graph、
forward/reverse、同一-unitig return、mismatch/N/offset drift、positive paralog competition、
zero chain/diamond/cycle、palindromic seed、共有 budget を検証する。
[対象 crate log](historical_evidence.md#receipt-5d922a1d8eaa) は 23/23 pass、
[ignored prototype log](historical_evidence.md#receipt-1c09c08c3094) は 34/34 pass。

全 1M primary raw reads、candidate/final quality、span の増減、witness index の膨張と
resource 使用量は別に評価する。今回の局所 gain を SOTA claim に置き換えない。
