# 候補採用予算だけを変えた反実仮想

実験証拠の `work/`・machine-absolute pathはGit管理対象外のローカル／QNAP記録を指す。GitHubには元証拠を同梱していない。[保管先と現在の状態](sota_publication_status_2026-10-04.md)を参照。

raw-gap の AT2G37180.1 旧1103bp core は、成分ごとの採用上限を16,384から32,768へ変更すると採用された。候補生成・支持・risk・coverage・span の条件は変えていない。AT1G31180.1、AT5G14200.2、AT3G53990.2の旧 core は生成時点で存在せず、上限変更では戻らなかった。これは候補採用段階の結果であり、全アセンブリの EM、prune、末端延長、正式bi90回収はまだ観測していない。

## 固定条件と検証

対象は共有1M-pair scanで保存した完全な3成分、98,109 unitigsと全競合Classである。新規raw scanは0。formal reference label、旧core配列、transcript IDは後処理の診断照合だけに使用し、候補生成・順位・採用器へ入力していない。

元のfrozen selectorを同じ全候補に2回適用し、2回目だけ `component_flow_max_paths` を変更した。各成分について、元の選択済み候補列が新結果のprefixとして残ることを、path、順序、R/P/L、safe、evidence-supported、confidenceの浮動小数点bitsを含むserialize bytesで照合した。flatな全体prefixは要求していない。成分0の増加で後続成分の位置が動くためである。

両armとも元の全stage countsと、追加ログを除いた元stage JSONL全行のSHAが一致した。完全候補集合のgzip cacheは全baseline・全alternativeとmandatory footerを保存し、件数、path-token数、graph-ID範囲、flags、float、EOF、CRC、byte上限を検証した。上限超過したprefixを成功とは扱わない。

| arm | component0 選択数 | component2012 選択数 | 新規候補 | 完全cache baseline / alternative | path tokens |
|---|---:|---:|---:|---:|---:|
| raw_gap | 16,384 → 32,768 | 13 → 13 | 16,384 | 60,278 / 144,729 | 31,630,556 |
| corrected_gap | 16,384 → 32,768 | 13 → 13 | 16,384 | 62,446 / 152,010 | 32,697,439 |

## 新規候補の性質

| arm | span median / p90 / max bp | inherited weighted support median / p90 / max | risk median / p90 / max | unsupported 0 / 1 / 2 / 3 |
|---|---:|---:|---:|---:|
| raw_gap | 350 / 649 / 3,492 | 5 / 25 / 6,209 | 3 / 5 / 18 | 16,237 / 126 / 20 / 1 |
| corrected_gap | 350 / 649 / 4,259 | 5 / 26 / 6,208 | 3 / 5 / 17 | 16,236 / 126 / 21 / 1 |

weighted supportは生成seed由来の `R+2P+4L`、riskは `4*unsupported+non_dominant`。複数候補が同じ支持を共有し得るため、候補間の支持和を独立fragment数と解釈しない。p90は元ログで規定したnearest-lower quantile。新規候補の最小spanは100bp、最小weighted supportは1、non-dominantは全て上限6以内。chimera、global abundance、独立raw full-FR certificateは未測定。

## 旧coreの位置

| 診断label | raw_gap 32k | corrected_gap 32k |
|---|---|---|
| AT2G37180.1 | 旧1103bp DNAとcanonical pathの両方が新規採用。R3/P15/L0、non-dominant4、unsupported1。元eligible rank17,505 / cap16,384 | 元baselineに存在するため採用予算の外で保存。新規alternativeとして数えない |
| AT1G31180.1 | nominationに存在しない | nominationに存在しない |
| AT5G14200.2 | nominationに存在しない | nominationに存在しない |
| AT3G53990.2 | nominationに存在しない | nominationに存在しない |

旧coreの消失と、別の配列を含む全bi90 reference集合の変化は区別する。特にAT3G53990.2はraw-gapの正式評価では別配列で回収されていた。今回の結果だけでformal recoveryやSOTA達成を主張しない。

## Artifactと次の検証

Machine-readable結果は [v6-admission-budget-counterfactual.json](../work/sota-20261002/v6-admission-budget-counterfactual.json)。SHA256は `97eed086eb84cf3e1fc7b10f6c299aa1c0376e9883e29fd1e0a7732a5068ce97`。

- raw journal: `work/sota-20261002/inference-admission-budget-counterfactual/runs/20261002T171632Z-raw_gap-8be508d42f/execution.json`
- corrected journal: `work/sota-20261002/inference-admission-budget-counterfactual/runs/20261002T172024Z-corrected_gap-0bdba2c375/execution.json`
- fixed binary SHA: `d44915594e347e4bc49fe8d871174bf4e7604f1a9d8e604f1af091ba2f05b3e7`
- fixed source SHA: `1cb8b4f74049cce6c7430de224f63fe36632d46688578d3017e63434ff8e6a7e`
- plan SHA: `040ffd2865ab96a3fc1e8676e19e4285293133c8a14702625e414d9d4214d2ac`
- 8 native fixtures、5 runner fixtures、4 posthoc-summary fixtures、offline locked release buildが通過。

次は元のfrozen v9 non-packing binaryによるraw primary-gap ON / low-k-gap OFFの16k対照等価と32k full assemblyを行い、固定native Linux evaluation signature `64ab9837c8b7db24a3027d5b9632da380b95198b3f29fe06dd77ad8105babe4a` で全reference集合、expressed集合、chimera、splice、proper remapを評価する。concurrent mechanism実験として時間/RSSの優越は主張しない。

その後に同じ完全candidate cacheとClass cacheを用いる全候補uniform-fraction順位監査を進める。現Class coverage / phase reservationはbaselineで既に満たされており、AT2の採用根拠にはしない。全候補を再scoreする前の旧core-only仮計算を新順位と呼ばない。
