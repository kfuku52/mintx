# 候補採用上限32kの全開発品質評価

実験証拠の `work/`・machine-absolute pathはGit管理対象外のローカル／QNAP記録を指す。GitHubには元証拠を同梱していない。[保管先と現在の状態](sota_publication_status_2026-10-04.md)を参照。

成分ごとの候補採用上限を16,384から32,768へ変えた全アセンブリでは、AT2G37180.1だけが新たに回収され、同じraw-gap 16k対照からの回収消失は0件だった。一方、キメラ候補は69から76へ増えた。標準462件からの発現転写産物消失は2件残り、開発ゲートはfalse。採用やSOTA達成の根拠にはしていない。

## 固定条件

frozen v9 non-packing binary `ffb8f6deb06f381248c6c600325fb75c4d6f8bd3ff5ccd50cb69325afd1b073d` を両armで用いた。原v7 raw-gap argv、1M paired input、right RC、thread8、balanced、primary raw evidence、primary gap ON、low-k gap OFFを保ち、明示した `--v2-component-flow-max-paths` だけを変えた。source snapshot36files、inputs、helper、全argv、FA/GFA/confidence/tierの8出力SHA、全non-time report差分を保存した。

新v9 16k対照の8出力とnon-time reportは原v7 raw-gapと完全一致した。witness容量counterだけをversion差の許容項目として事前宣言したが、実際にはこのcounterにも差がなかった。v7とv6の出力同一性も既存検証を確認した。これにより既存の正式native raw-gap対照を、FA/manifest/PAF/quality/source SHAを再照合して再利用できた。

32kはprimary GFAと全primary gap診断counterが16kと同じ。path candidatesは342,952から359,336、candidate recordsは124,081から133,219、最終出力は88,685から94,351へ増加した。competitive pruneは23,301から30,386へ増加し、末端延長、stitch、low-k boundary採用などの後段counterも変わった。変更した設定は共有する採用予算1項目であり、後段の結果まで不変と仮定していない。

formal reference、旧候補の配列やIDはassemblerに渡していない。旧coreは後処理の診断labelに限定した。診断raw追加scanは0。両fullassemblyの通常入力再読込と、正式評価のremapは別途実行された。

## 正式native品質

評価imageは `sha256:0b52807afdded1833fdc4a4198f2042144f78ad1aef067ec34c6fabc29c400d8`、Linux ARM64、CPU8 / memory7GiB / swap0 / networkなし。全reference、remap、chimera、annotation splice評価を有効にし、全比較rowのevaluation signatureは `64ab9837c8b7db24a3027d5b9632da380b95198b3f29fe06dd77ad8105babe4a` と一致した。

| 出力 | all bi90 | expressed bi90 | chimera候補 | proper-pair rate | splice precision | splice recall |
|---|---:|---:|---:|---:|---:|---:|
| 標準MinTx | 582 | 462 | 77 | 0.820618 | 0.74170146 | 0.21446681 |
| raw-gap 16k | 586 | 466 | 69 | 0.858482 | 0.74131818 | 0.21455736 |
| raw-gap 32k | 587 | 467 | 76 | 0.858572 | 0.74132492 | 0.21456491 |
| RNA-Bloom 保存出力 | 599 | 466 | 2 | 0.841061 | 0.55624253 | 0.11948025 |
| rnaSPAdes 保存出力 | 776 | 610 | 4 | 0.886644 | 0.76785358 | 0.23204099 |
| Trinity 保存出力 | 755 | 593 | 32 | 0.873243 | 0.75069729 | 0.20715493 |
| TransLiG 保存出力 | 595 | 464 | 51 | 0.801500 | 0.73448882 | 0.13238357 |

外部4ツールは既存歴史的FASTAを、同じ新native評価器で再評価した。外部assemblerを今回再実行してはいない。古いevaluation signatureのmetric rowは新比較に流用していない。最新native rnaSPAdes warmupのFASTA `a0684c...` は別contextとして保存し、旧225件の診断cohortに対応したFASTA `ae661b...` を置換していない。両rnaSPAdes出力の全bi90/発現bi90/chimera scalar値は今回の同じ評価器で776/610/4だった。

32k対16kのall/expressedの新規回収はともに `AT2G37180.1` だけで、集合消失は0。標準比はall新規8 / 消失3、expressed新規7 / 消失2で、発現消失は `AT1G31180.1` と `AT3G26900.1`、非発現消失は `AT5G14200.2`。全membership集合とnew/lost labelをJSONに保存し、net count差だけで集合維持とは判断していない。

## 消失点の証拠との接続

先行[固定poolの反実仮想](sota_inference_admission_budget_2026-10-02.md)では、AT2 old1103bp coreのcanonical graph pathとDNAの両方が、元eligible rank17,505で上限16,384の後に未走査となっていた。32kで同じR3/P15、non-dominant4、unsupported1のまま採用された。

今回の最終出力でも、旧controlの1,131bp配列そのものが `MinTx_v2_tx55558` として戻った。R3/P15、ambiguous30、min join support0、non-dominant4、unsupported1、abundance0.0001039884。16kには旧coreを包含するchildもなかった。これは後段EM/末端処理を含めた復帰の証拠であり、FASTAだけで最終graph pathやraw full-FR certificateを認定してはいない。

残るAT1、AT5、AT3G53990.2の旧exact coreは両capで出力に存在しなかった。AT3G53990.2は別配列によってraw-gap正式bi90集合に残っているため、旧exact core消失とreference回収消失を混同しない。

## Artifactと判断

- [正式comparison](../work/sota-20261002/admission-budget-32768-raw-gap-1m-v9-linux-quality/comparison.json)
- [全recovered集合](../work/sota-20261002/admission-budget-32768-raw-gap-1m-v9-linux-quality/recovered-reference-sets.json)
- [最終exact DNA membership診断](../work/sota-20261002/admission-budget-final-core-membership.json)
- 16k control: `work/sota-20261002/admission-budget-16384-raw-gap-1m-v9/evidence.json`
- 32k assembly: `work/sota-20261002/admission-budget-32768-raw-gap-1m-v9/evidence.json`
- fixed fullassembly plan SHA: `f9d81c9be8b5a82eda9fe6530b3fea24c999ca7019b5e52f221d54fab578a906`
- fixed quality preflight plan SHA: `15102f3e23dd277b002c5061c65b008a2941eab3c2c5721b86b7146bf68871fc`
- assembly CLI/scope4 fixturesとquality membership3 fixturesが通過。

同時期の開発jobと重なるmechanism実験であり、時間/RSSは性能優位や中央値の判定に使っていない。1回収のために候補を成分ごと16,384追加し、キメラ候補が7件増えた結果から、上限拡大を本番defaultへ採用する判断はしない。corrected-gapのAT2は既にbaselineで保持されるため、同じ救済理由でcorrected32k fullrunを行う根拠もない。次は全候補へのcompatible支持のuniform配分による順位を監査する。配分は仮説であり、独立fragment支持やglobal EMとして扱わない。
