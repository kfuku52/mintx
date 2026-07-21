# MinTx scientific decision-fidelity benchmark

実施日: 2026-07-16

## 結論

事前定義した総合採用基準は **FAIL** だった。MinTxは2-thread end-to-endで平均8.03秒と高速で、品質フロンティア上の最速比較ツールTransLiG（19.01秒）に対して2.37倍の速度優位があった。一方、Gene-DE MCCは0.580、isoform-switch AUPRCは0.331で、科学的非劣性marginを大きく外れた。

したがって、現状のMinTxは高速screeningや試行探索には使えるが、Gene-DEまたはisoform-switchが意思決定を左右する一次解析へ単独採用しない。RNA-Bloom、Trinity、TransLiGなどの品質上位ツールで確認する。

## 比較の角度

通常のcontig一致率ではなく、assembly後の科学的判断がどこまで保存されるかを比較した。

- Synthetic panel: 96 genes × 3 isoforms、A/B各3 biological replicates
- Truth decisions: Gene-DE 19 genes、isoform-switch 15 genes
- Stress: clean、3' degraded、low depth、high error、near-paralog ambiguity
- Replication: 未見seed 5個 × 5 scenario = 25 paired cases
- Tools: MinTx、MinTx precise、rnaSPAdes、Trinity、RNA-Bloom、TransLiG。truth-reference oracleはpipeline校正用
- Common downstream: Salmon 2.1.2、DESeq2 1.50.2、2 threads/tool
- Public support: Homo sapiens DRR001624、Arabidopsis thaliana DRR016127、Danio rerio DRR067136。各20,000 read pairs × 5 deterministic paired bootstraps

## Synthetic results

25ケース平均。時間はassembly、Salmon index、6 quantifications、DESeq2を含む。

| Tool | Gene-DE MCC | Switch AUPRC | Gene FPR | Gene recall | Full-tx recall | End-to-end s |
|---|---:|---:|---:|---:|---:|---:|
| Oracle | 0.947 | 0.970 | 0.003 | 0.926 | 1.000 | 6.80 |
| MinTx | 0.580 | 0.331 | 0.004 | 0.480 | 0.208 | 8.03 |
| MinTx precise | 0.518 | 0.279 | 0.006 | 0.413 | 0.112 | 7.99 |
| rnaSPAdes | 0.914 | 0.431 | 0.009 | 0.901 | 0.347 | 16.78 |
| Trinity | 0.928 | 0.929 | 0.005 | 0.907 | 0.600 | 821.86 |
| RNA-Bloom | 0.920 | 0.916 | 0.007 | 0.901 | 0.523 | 21.84 |
| TransLiG | 0.924 | 0.908 | 0.006 | 0.905 | 0.586 | 19.01 |

Clean oracle gateはGene-DE MCC 0.967、switch AUPRC 0.991、FPR 0.013で、事前基準0.95 / 0.90 / 0.05をすべて通過した。

## Acceptance gates

| Gate | MinTx | Threshold | Result |
|---|---:|---:|---|
| Gene-DE noninferiority | 0.580 | >= 0.908 | FAIL |
| Switch noninferiority | 0.331 | >= 0.879 | FAIL |
| Gene-DE FPR guardrail | 0.004 | <= 0.024 | PASS |
| Quality-frontier speedup | 2.368x | >= 2.0x | PASS |

Seedをclusterとして5 scenarioをまとめた5,000回paired bootstrapでは、TransLiG − MinTxのGene-DE MCC差は+0.345（95% CI 0.307–0.378）、switch AUPRC差は+0.577（0.545–0.610）だった。25ケースを独立標本とみなす擬似反復は行っていない。

## What drives the loss

MinTxの問題はfalse positiveではなく、主に回収不足だった。

- Gene-DE recallは0.480。品質上位3ツールは0.901–0.907
- Full-transcript recallは0.208。品質上位3ツールは0.523–0.600
- Salmon mappingは18.45%。rnaSPAdes、Trinity、RNA-Bloom、TransLiGは99.79–99.97%
- 真に割り当てられたtranscriptは平均149.9本。Trinity 222.7、RNA-Bloom 216.4、TransLiG 208.4
- High-errorでMinTxはGene-DE MCC 0.041、switch AUPRC 0.212まで低下

Full-transcript recallとswitch AUPRCのpooled Spearmanは0.820だったが、tool内で中心化したPearsonは0.148だった。散布図の強い全体相関はtool間差を多く含み、full-transcript recall単独の因果効果とは解釈しない。

## Public-data support

3 public runs × 5 bootstrapsの参照定量順位との一致を測った。これは経験的concordanceであり、生物学的truthやcondition-contrast DE検証ではない。

| Tool | Spearman | Top-10% overlap | Reference TPM covered | Empty samples |
|---|---:|---:|---:|---:|
| MinTx | 0.177 | 0.262 | 0.405 | 0 |
| MinTx precise | 0.215 | 0.337 | 0.275 | 0 |
| rnaSPAdes | 0.287 | 0.332 | 0.371 | 0 |
| Trinity | 0.242 | 0.359 | 0.307 | 0 |
| RNA-Bloom | 0.202 | 0.298 | 0.268 | 0 |
| TransLiG | 0.101 | 0.159 | 0.121 | 1 |

MinTxはreference TPM coverageが比較ツール中最高だったが、abundance rankは最高ではなかった。TransLiGはzebrafishで終了コード0のままtranscriptを0本返したため、そのsampleを除外せずrank、coverage、mappingを0として採点した。

## Reproduction

Synthetic aggregation:

```bash
python3 bench/summarize_decision_fidelity.py \
  --runs work/decision-fidelity-v1/runs-w1/decision_fidelity_runs.tsv \
  --runs work/decision-fidelity-v1/runs-w2/decision_fidelity_runs.tsv \
  --runs work/decision-fidelity-v1/runs-w3/decision_fidelity_runs.tsv \
  --outdir work/decision-fidelity-v1/summary \
  --expected-cases 25 \
  --bootstrap-replicates 5000
```

Independent QA:

```bash
python3 bench/validate_decision_fidelity_results.py \
  --synthetic-runs work/decision-fidelity-v1/runs-w1/decision_fidelity_runs.tsv \
  --synthetic-runs work/decision-fidelity-v1/runs-w2/decision_fidelity_runs.tsv \
  --synthetic-runs work/decision-fidelity-v1/runs-w3/decision_fidelity_runs.tsv \
  --public-runs work/public-abundance-stability-v1/public_abundance_stability.tsv \
  --out work/decision-fidelity-v1/summary/qa_checks.tsv \
  --expected-cases 25 \
  --expected-public-samples 3 \
  --expected-public-bootstraps 5
```

Primary outputs:

- `work/decision-fidelity-v1/summary/tool_summary.tsv`
- `work/decision-fidelity-v1/summary/scenario_summary.tsv`
- `work/decision-fidelity-v1/summary/paired_vs_mintx.tsv`
- `work/decision-fidelity-v1/summary/validation_checks.tsv`
- `work/decision-fidelity-v1/summary/qa_checks.tsv`
- `work/public-abundance-stability-v1/public_abundance_summary.tsv`
- `work/decision-fidelity-v1/report/artifact.json`

## Validation and limits

期待行数、重複、tool set、全行完走、指標範囲、混同行列からのMCC/FPR再計算、resource値、public oracle同一性、空assemblyの0点化を独立検査し、16/16 checksがpassした。36件の既存・追加unit testsもpassした。

実行環境はApple M2 Max arm64、12 logical CPUs、64 GiB、macOS 26.5.2。MinTx 0.1.0、rnaSPAdes 4.3.0、Trinity 2.15.2、RNA-Bloom 2.0.1、TransLiG 1.3を使用した。

Synthetic panelは小型で制御されたstress testであり、巨大genome、極端な反復、long reads、single-cell、実在する未知isoformを網羅しない。public評価は各5,000-transcript reference subsetへのtruth-assisted割当であり、全transcriptome評価ではない。絶対時間は同時実行負荷の影響を受けるため、paired比と順位を優先する。
