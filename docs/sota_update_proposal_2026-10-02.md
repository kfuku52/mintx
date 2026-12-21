# MinTx SOTA達成に向けた原因分析と更新案

実験証拠の `work/`・machine-absolute pathはGit管理対象外のローカル／QNAP記録を指す。GitHubには元証拠を同梱していない。[保管先と現在の状態](sota_publication_status_2026-10-04.md)を参照。

実装と実測の更新は[進捗](sota_progress_2026-10-02.md)に記録する。本書は実装前の提案である。

調査日：2026年10月2日（日本時間）。対象ソース：`6abb4c6`。本書は更新案であり、以下のアルゴリズムや評価器の変更は未実装である。既存の実験成果物を再集計し、実装と一次資料を照合した。新しいアセンブリや性能測定は実行していない。

最優先の更新は、**弱い配列領域を失う前に保存し、必要なリードだけを使って局所的に再構築すること**である。現在の実RNAパネルでは、最終選別を広げても主要な回収差を埋められる証拠がない。同時に、補正入力の処理と全体の再走査を減らす必要がある。正しい経路の回収、キメラの抑制、速度の改善はそれぞれ実測で確かめる。

## 現在の差と評価対象

中心に据えたのは `--engine v2 --v2-balanced` の実RNA結果である。従来エンジンの小型シミュレーションで得た優位性は、別のエンジン、入力、評価定義の結果として扱う。CLI既定エンジンの変更は本提案の前提にしない。

Arabidopsis DRR016127の100万ペアについて、既存の同一入力比較は以下のとおり。bi90は、転写産物と出力配列の双方の被覆が90%以上で、アラインメントidentityが95%以上の回収である。時間は2026年7月の測定値であり、今回のソースで全ツールを再測定した値ではない。

| 指標 | MinTx v2 balanced | rnaSPAdes 4.3.0 | 差の意味 |
|---|---:|---:|---|
| 全参照bi90 | 582 | 776 | 194件少ない |
| TPM 1以上のbi90 | 462 | 610 | 148件少ない。相手の75.7% |
| 発現スプライス接合部recall | 0.3058 | 0.3306 | 約2.48ポイント低い |
| スプライスprecision | 0.7417 | 0.7679 | 約2.62ポイント低い |
| proper pair率 | 0.8206 | 0.8866 | 約6.60ポイント低い |
| キメラ候補の件数と率 | 77 / 0.001155 | 4 / 0.000150 | 件数19.3倍、率7.7倍 |
| 出力配列数 | 66,674 | 26,679 | 約2.50倍。配列数だけでは冗長性を判定できない |
| 完全包含による冗長配列率 | 0.06758 | 0 | 同一評価器で包含された配列が多い |
| wall time秒 | 293.83 | 69.03 | 既存測定の比は約4.26倍 |
| peak RSS decimal GB | 2.98 | 3.05 | RAM差は約2.3%にとどまる |

RNA-Bloomの発現bi90は466、キメラ候補は2件、Trinityの発現bi90は593である。したがって、回収ではrnaSPAdes、誤接続の抑制ではRNA-Bloomが強い比較対象になる。出力の最小長や分布が異なるため、配列数とキメラ率は共通の長さ区分でも比較する必要がある。

出典：[現在の実RNA比較](v2-architecture.md#current-measured-status-2026-07-27)、[評価器の回収定義](../bench/evaluate_real_rnaseq_assemblies.py)。数値は対応する `work/` 内の評価TSVとも照合した。

## 回収できない場所

[既存の段階別診断](cycle1003_context_resolution_audit.md)と、`work/phase0-context-audit/real1m/h0/failure-attribution.summary.tsv` の再確認で、次の内訳を確認した。

| rnaSPAdesだけが回収した225転写産物の分類 | 件数 | 割合 |
|---|---:|---:|
| 主グラフの参照k-mer被覆が90%未満 | 177 | 78.7% |
| k-mer被覆は90%以上だが連続した参照遷移が不足 | 41 | 18.2% |
| 参照遷移はあるが推定後の候補にない | 7 | 3.1% |
| 推定後候補にあるが最終出力にない | 0 | 0% |

この診断では218件、96.9%が主グラフの表現不足に分類される。`graph_absent` は転写産物の配列全体が消えた意味ではない。225件の主グラフk-mer被覆中央値は87.1%、最長連続参照経路の被覆中央値は64.7%である。少数の欠損や切断が、一本の長い配列への回収を妨げている可能性がある。

主グラフはprimary kだけを対象とし、候補FASTAは推定後のsidecarである。これは全候補生成過程のoracleではない。kとk+1の完全一致キーを集約して調べるため、リピートの同一コピーを通る経路や生物学的な一意性まで証明しない。[診断実装](../bench/diagnose_v2_failure_attribution.py)の `build_detail_row` と `graph_metrics_for_sequence` からも、この範囲を確認できる。

アラインメント上の不足は207件で末端、15件で末端と内部の混合、3件で過伸長または融合だった。これは最良のMinTx配列と参照の関係であり、欠けた塩基がグラフの末端だけにあるという分類ではない。内部の弱い領域を修復して配列が連結すれば、見かけの末端不足が減る可能性もある。

**低発現だけでは説明できない。** この225件のSalmon TPM中央値は約56.97だった。ただし、共有エクソンやisoform間の曖昧な定量を含むため、局所の十分な被覆を示す値ではない。調べるべき対象は転写産物全体のTPMより、欠損位置周辺の被覆、塩基品質、独立fragment数、競合isoformである。

## 既存の対策が頭打ちになった理由

**全体のkとcountを変えても、主要な欠損は消えなかった。** 218件に対する未補正raw readの既存監査は以下のとおり。

| 条件 | count 1でも90%の連続完全一致経路がない | rawにはあるがsolidとして不足 | solidキーが90%連続 |
|---|---:|---:|---:|
| k 27、count 3以上 | 120 | 98 | 0 |
| k 23、count 3以上 | 106 | 112 | 0 |
| k 27、count 2以上 | 120 | 97 | 1 |
| k 23、count 2以上 | 106 | 111 | 1 |

既存low-kグラフでも、この218件の完全経路は0件だった。この結果は、kを27から23にする、countを3から2にするという全体変更を次の主施策にする根拠が弱いことを示す。出典：[raw read監査とlow-k比較](cycle1004_local_evidence_boundary.md)。

ただし、`raw_read_absent` を「試料に配列がない」「復元不可能」と解釈してはいけない。監査は未補正リードの完全一致参照キーを使い、品質、ペア、変異を考慮しない。一方、bi90は95%以上のidentityを許す。今回、225件のrnaSPAdes回収アラインメントを再集計すると、88件はidentityが1未満、29件は0.99未満だった。これだけでは参照差、sequencing error、アセンブリ誤りを区別できない。**参照配列と実試料の配列差が診断分類に影響する可能性を残す。** 120件全部を救済可能または不可能と断言する証拠はない。

**既存設定の一方向末端補完では、認証に十分な証拠が集まらなかった。** 100万ペア実験ではproper mateのwitnessが2,077ペア、witnessed regionが2,066件あったが、1領域の最大supportは2、certifiedとappliedはともに0だった。2ペアがある11領域のうち10領域は延長prefixが競合し、残り1領域も独立開始位置が不足した。[実験結果](cycle1006_benchmarkable_terminal_refinement.md#fixed-panel-result)。ただし本提案の実装中に、`--revcomp-right` を渡すbenchmarkでactive-regionのR2向き合わせがprimary threadingと異なり、二度反転する不一致を発見した。この観測をraw retrievalの能力限界とは解釈せず、primaryと同じFR契約へ修正して再監査する。支持閾値を下げる前に、この原因を解消する。

**推定器にも改善余地はあるが、この回収差に対する第一原因ではない。** `component_flow` は残余coverageから一本ずつ選ぶwalkで、経路と発現量を同時に解くsolverではない。既存のweighted set coverは100k実RNAで回収を23/21から21/19に落とした。共有エクソンのfragmentを一つの候補が説明しただけで消費済みとすると、低発現の別isoformを失う。グラフ修復後に経路不足が増えるかを再測定してから、本格的なflowへ投資する。[推定実装](https://github.com/kfuku52/mintx/blob/0ede5f66bcaebe9c3637a4caea48d880ed395f5e/crates/mintx-infer/src/lib.rs)、[joint path coverの失敗](v2-architecture.md)。

**候補を増やす対策は、回収とキメラを一緒に増やしやすい。** 3回の通常末端延長は発現bi90を455から457に増やしたが、全参照bi90を575から574に減らし、キメラ候補を77から88に増やした。完全包含された全配列の削除も回収を失った。global high-k 55は発現回収を455から457に増やす一方、既存測定のwall timeを287.74秒から403.65秒に増やした。これらの再試行は、失敗条件を解消する新しい証拠モデルができてから行う。[採否の記録](v2-architecture.md#real-rna-first-implementation-decisions-2026-07-22)。

従来エンジンの18ケースでは高い回収率や小さな末端改善が得られている。ただし、v2の実RNA比較と数値を接続することはできない。[従来エンジンの最新結果](cycle1002_singleton_assigned_terminal_unions.md)は対照として残し、v2への導入は同じ実RNAゲートで改めて検証する。

## 速度差の場所

最新ソースに近い、read storeを無効にした既存100万ペアrunは次の内訳だった。原本は `work/cycle1005-read-store-bench/one-million-off.report.tsv`。

| ステージ | 秒 | pipeline totalに対する割合 |
|---|---:|---:|
| count | 166.348 | 48.3% |
| graph | 100.599 | 29.2% |
| evidence | 13.036 | 3.8% |
| inference | 63.952 | 18.6% |
| total | 344.112 | 100% |

count内の3つのingestは94.1%を占める。これは解凍だけの時間ではなく、補正、キー探索、品質窓の処理、bucketへの書き出しも含む。ソート完了処理だけを高速化しても改善範囲が小さい。[補正処理](https://github.com/kfuku52/mintx/blob/0ede5f66bcaebe9c3637a4caea48d880ed395f5e/crates/mintx-v2/src/lib.rs)はlow-kとprimary-kで別々に入力を読み直し、補正と再countを行っている。

graphの100.599秒にはlow-k候補生成とその推定も含まれ、inferenceの63.952秒には末端補完を含む。細分化タイマーを合計して二重計上しない。出力を同一に保って測定された補正最適化の約7.1% total短縮はすでに導入済みであり、今後の追加改善に重ねて計上しない。このA/BのRSSは約1.7%増の観測で、メモリ改善は確認されていない。[既存のA/B](cycle1004_local_evidence_boundary.md#correction-hot-path-promotion)。

このrunでcountとgraphを仮にゼロにしても、残りは77.165秒ある。現契約の「rnaSPAdesの75%以下」を7月の69.026秒に当てはめると目標は約51.77秒である。異なる日のrunを組み合わせた予算計算なので速度達成の判定には使えないが、**countとgraphだけの改善では足りず、後段の再走査と末端処理も設計対象にする**という優先順位を示す。

## 優先順位付きの更新案

以下の数値や実験範囲は提案であり、改善量の予測ではない。

| 優先度 | 更新 | 対象 | 最初に確認する成果 |
|---|---|---|---|
| P0 | 診断とSOTA判定の定義をそろえる | `bench/` | 参照差、raw不足、補正、filter、prune、推定、出力を分離 |
| P1 | 弱い領域の保存と局所multi-k再構築 | `mintx-kmer`、`mintx-cdbg`、`mintx-store`、`mintx-v2` | 実RNAで新たなbi90回収が生じ、既存回収とキメラ件数を守る |
| P1 | 補正入力の並列化とread page再利用 | `mintx-kmer`、`mintx-store`、`mintx-v2` | 出力が同一のA/Bで、ingestと全体時間が下がる |
| P2 | 配列への再mappingとfragment競合による品質校正 | `mintx-evidence`、`mintx-infer`、`mintx-v2` | キメラと冗長性を下げ、isoform回収と定量を守る |
| P3 | 共有エクソンを含むphase保存flow | `mintx-infer` | 修復後も残る経路不足を、多種のholdoutで改善 |
| P3 | countとcompactionの統合 | `mintx-kmer`、`mintx-cdbg` | 正確性と品質・anchor情報を保持し、RAMとI/Oを下げる |

**P0では、実試料にある経路と採用判定を確かめる。**

225件に対して、参照配列とrnaSPAdesが実際に出した対応配列の両方をraw/corrected readで調べる。相手の配列もtruth扱いせず、ペアgeometry、競合配列、塩基品質で検証する。取りこぼしの位置を、未観測、subthreshold、品質filter、補正による変更、tip/edge prune、推定、最終出力に分け、削除理由を追跡する。既存225件は開発資料であり、一般化の評価には新しい試料を使う。

[現validator](../bench/validate_v2_acceptance.py)の `real_gates` は片方向90%回収を検査するが、主要なbidirectional 90%の列を検査しない。また回収率の絶対許容差0.01は、発現分母19,691件では約197件に相当する。現在の148件のbi90差はこの幅より小さい。キメラも `max(baseline + 0.001, baseline * 1.05)` という絶対幅が、低率のbaselineに対して大きい。これらは現在の全ゲートが通るという意味ではないが、非劣性ゲートだけでSOTAを判定できない理由である。

既存の回帰防止とresource条件は維持し、主要bi90の件数・率、pairedな回収集合差、誤接続の件数・率、試料単位の信頼区間を明示的に追加する。SOTAの主張は、未使用の試料で回収優位が再現され、品質とresourcesの契約を満たした場合だけ認める。baselineは既定の2ツールに加え、TrinityとTransLiGも明示指定する。

**P1の精度実装は、補正・prune前の弱い領域を対象にする。**

初期count/filterとグラフpruneの前後で、弱い区間、方向、左右のanchor、削除理由を保存する。最初から全count 1キーを主グラフに残さず、強いcontextに接する弱い領域のbounded sidecarと、raw readの再照会経路を用意する。read storeの現配置はグラフ構築後のevidence段階なので、最初の読み込みから使えるように配置とpair validationを設計し直す。

左右に一意anchorのある領域から、該当するread pageをmate込みで取得する。両端のpostingを単純に同じpairへANDするだけでは長いgapを取りこぼすため、anchor周辺のunionから始め、mate closureと領域内のoverlapでboundedに追加募集する。無関係なリピートへの拡散を避け、pair、page、塩基数、探索経路数の予算を記録する。

局所readに対して複数kのグラフを構築する。例えば小さいkで被覆不足をつなぎ、大きいkで競合コピーを分ける。候補kはread長、局所depth、分岐に応じて決め、23/27/55の固定全体グラフを増やす方式と区別する。count、品質、独立fragment、両側contextから実配列の確からしさを判定し、根拠のある場合だけ低count区間を復帰させる。低count全体の無条件復帰は行わない。

採用には両端の正確な整合、fragment span、競合候補との差、独立fragmentの支持、局所再mappingでの説明改善を要求する。採用patchは配列だけをFASTAに加えず、グラフの接続とread/phase情報を更新し、影響componentを再推定する。予算超過と識別不能は明示的に未解決として残す。

一方、真の転写末端や片側しか観測できない領域には両側anchorを要求できない。これらは別の末端仮説として、連続したread overlap、mate geometry、終了位置の不確実性を評価する。最終グラフの一方向証明を閾値だけ緩める方式は採用しない。単一の「両側patch」実装だけで225件を救えるという前提にも立たない。

最初の提案ゲートは、100万ペア開発パネルで新規発現bi90を10件以上得て、従来の462件を維持し、キメラ候補の絶対件数を77件から増やさないこと。これは実用性を見極める初期基準であり、SOTA達成基準ではない。達しなければ、候補なし、証拠不足、競合、再推定失敗のどこで止まるかで次の実装を選ぶ。出力配列を増やしてキメラ率だけ下げる改善は認めない。

**P1の速度実装は、補正とraw read再走査をまとめる。**

補正のingestは現在read単位で処理され、`threads` は主にbucketのfinish側などに使われる。boundedなworker queueで補正・品質窓処理を並列化し、安定したpair/read ID、同一補正規則、決定的なcountを維持する。最初はこの変更だけをA/Bする。

続いて、raw readを保存したpageからcorrection、evidence、terminalを再生し、複数回のFASTQ解凍とparseを減らす。kごとに補正結果が違う可能性があるため、共通化するraw pageと、k・補正設定ごとのoverlayを区別する。現在のseed dictionaryとpostingを全部そのまま既定化すると余分なdisk/RAMを使うため、再走査削減だけのmodeと局所照会のmodeを別々に測定する。

局所patchや速度変更は一つずつ測定し、100kでは差分検証、1M以上では同一環境・同一入力・同一thread capの反復A/Bを行う。FASTA、tier、confidence、GFA、非時間report fieldsの一致を確認する。変化を認める精度実装の評価と、同一性が必要な速度実装の評価を混同しない。

**P2では、最終的に出した配列そのものをfragmentで評価する。**

現EMはgraph pathの包含に対して責任を割り当て、主にabundanceがほぼゼロの非High候補を除く。末端延長、stitch、別k候補の最終配列をfreshに評価するEMではない。現confidenceもsupportの対数と分岐数から作るheuristicで、校正された正答確率ではない。[現EMとconfidence](https://github.com/kfuku52/mintx/blob/0ede5f66bcaebe9c3637a4caea48d880ed395f5e/crates/mintx-infer/src/lib.rs)。

曖昧なjoinや修復を含む領域から、最終候補へのerror-tolerant mappingを実装する。readを独立に割り当てず、物理fragmentごとに塩基誤り、orientation、insert分布、複数の配置を扱う。繰り返しk-merが一意でない場合も、少数の配置候補を局所alignmentで検証し、唯一の配置を早期に選ばない。

競合候補間でfragment責任を共有し、read全体の支持がないjoin、abundanceだけで維持される冗長候補、局所coverageの断絶を区別する。新しい種・試料のholdoutでconfidenceと誤り率を校正する。包含された配列の一括削除や、弱いisoformの無条件削除を再導入しない。

2026年の[CATS原著](https://www.nature.com/articles/s41467-026-72171-8)は、coverage、accuracy、local fidelity、integrityによって支持不足、配列誤り、pair不整合、fragmentationを分ける評価を提示している。CATS-rf/rbを外部の補助診断として加える。ただし、CATS-rfは回収されていない転写産物の量を直接測るスコアではないため、bi90とsplice recallを置き換えない。

**P3のflowは、グラフ上の残る問題が実測された場合に進める。**

共有エクソンのcoverageを複数isoformの発現量の和として説明し、fragmentの長いphaseとpair geometryを同じ目的関数に入れる。少数の十分支持されたpathを求めるが、一つのpathが説明したfragment classを消費済みにしない。uneven coverageを許すモデルと、低発現isoformを消しすぎないregularizationを検証する。

小さなacyclic領域から始め、全経路列挙を避ける候補追加法を用いる。循環やコピー数が識別不能な領域はboundedに扱い、未解決を出す。[TransLiG原著](https://link.springer.com/article/10.1186/s13059-019-1690-7)のcoverageとpairを統合したpath phasing、[de novo bridging原著](https://pmc.ncbi.nlm.nih.gov/articles/PMC10692976/)のfragment長で制限した探索が参考になる。最もcoverageの高いbridgeが正しいisoformとは限らないので、支持と競合の検証を省略しない。

**P3の基盤変更は、品質情報を保つcountとcompactionの統合である。**

現実装の正確なcount、品質、anchor、双方向edgeの意味を保ちながら、bucket内でunitigまで構築し、全k-mer recordの書き出し・読戻し・別途compactionを減らす。[GGCAT原著](https://pmc.ncbi.nlm.nih.gov/articles/PMC10538363/)と[公式Rust API](https://github.com/algbio/ggcat)は設計の参考になる。ただし、そのまま置き換えてRNA用の品質・anchor情報が保持されるという証拠はない。局所領域で同じ構造が得られるかを先に検証し、全面交換は後にする。

## SOTAを示すための検証計画

現100万ペアの集合は、MinTx462、rnaSPAdes610、共通385、MinTxのみ77、rnaSPAdesのみ225である。現在の回収をすべて保つなら、相手を超えるには最低149件の新規回収が要る。両者の既存回収集合のunionは687件なので、既知の相手のみ225件から149件を取るとすれば約66.2%を救う必要がある。これは固定パネルの算術であり、687件がリードから回収可能な上限でも、更新の達成予測でもない。

検証は次の順序で行う。

1. **意味の検証。** substitutionの集中、indel、uneven coverage、共有エクソン、paralog、PCR重複、真の末端、片側gap、両側gap、識別不能なphaseを含むtruth既知パネルで、回収と誤接続を別々に評価する。機能offは既存出力と同一にする。
2. **小型実RNAの反復。** 100kは速度、メモリ、故障のscreenに使う。数件の回収差だけでランキングを決めない。
3. **100万ペアの機序確認。** 同一入力でbi90の新規・消失集合、splice、pair、キメラ、冗長性とstage attributionを再評価し、何が修復されたか確認する。
4. **未使用の多種・複数試料。** 植物、ヒト、別の動物と、複数のread長・strand protocol・被覆を含める。同じaccessionの別seedだけを生物学的に独立したholdoutと数えない。full-depth試料も入れ、固定1Mだけに最適化された方式を選ばない。
5. **SIRV/ERCCと下流意思決定。** 既存spike-inの構造・定量に加え、Gene-DE MCC、isoform-switch AUPRC、DTU再現性をv2で測る。従来エンジンの値をv2の証拠として流用しない。
6. **最終比較。** 入力hash、referenceとannotation、binary hash、CLI、CPU/RAM/disk、thread cap、実行順序と温度・負荷、出力hashを固定する。最低3回、差がノイズに近ければ追加反復し、中央値とばらつきを報告する。qualityの不確実性は試料を単位に評価し、contig数や同一試料のseed数で見かけの標本数を増やさない。

現[採用契約](v2-architecture.md#promotion-thresholds)のwall time 75%以下、RAM 60%以下は維持する。7月のrnaSPAdes測定に当てはめると約51.77秒と1.827 decimal GBで、現在の293.83秒と2.98 GBからは大きな変更が必要である。今のRAM優位が小さいため、「低メモリ設計」という狙いだけを達成証拠にしない。

SOTAを、全ツールの全指標で一位という意味にするか、品質を守った速度・RAMの優位という意味にするかは事前に宣言する。本提案は後者を実用目標にしつつ、前者を主張する場合にはRNA-Bloomのキメラ、Trinityの回収なども含めた厳しい比較を要求する。既存の契約を緩めて達成扱いにはしない。

公式release一覧では、調査時点で[SPAdes 4.3.0](https://github.com/ablab/spades/releases)、[RNA-Bloom 2.0.1](https://github.com/BirolLab/RNA-Bloom/releases)、[Trinity 2.15.2](https://github.com/trinityrnaseq/trinityrnaseq/releases)がLatest表示だった。今回の差を「古い比較ツールを使っているから」と説明する根拠はない。RNA-Bloom2の長鎖read研究と、RNA-Bloomのshort-read modeも区別する。

## 次に着手する実装

最初のまとまりは **P0とP1の局所修復の最小実装** にする。deliverableは、prune前の弱い領域と削除理由のsidecar、raw pageからのboundedな募集、両側anchorを持つ局所multi-k patch、componentの再thread・再推定、固定実RNAでの回収差とキメラ差である。片側末端は別仮説として計測する。

速度は補正ingestの並列化を別変更として測定する。精度と速度の大変更を同時投入すると、得られた回収と時間の原因が追えなくなるため、実験単位を分ける。初期局所修復で実RNAの回収が増えない場合は、flowを全面実装する前に、診断で判明した不足段階へ戻る。

実装時の通常check entrypointは、`cargo fmt --all -- --check`、`cargo test --locked --all-targets`、`cargo build --locked --release`、`python3 -m compileall bench`、`python3 -m unittest discover -s bench -p 'test_*.py'`。これに当該変更の差分同一性検証と比較ベンチを加える。今回は設計調査なので、これらのbuild/testと新規ベンチは実行していない。

## 照合した資料と再集計の範囲

主なローカル資料は[v2 architecture](v2-architecture.md)、[原因帰属](cycle1003_context_resolution_audit.md)、[raw readとlow-k](cycle1004_local_evidence_boundary.md)、[queryable read store](cycle1005_queryable_local_refinement.md)、[末端適用の棄却](cycle1006_benchmarkable_terminal_refinement.md)、[従来エンジンのrebaseline](decision_fidelity_product_rebaseline.md)、[既存手法の調査一覧](assembler-method-research.tsv)。実装はcount/correction、graph/prune、read placement、EM、active-region certificate、実RNA評価器、採用validatorを読んだ。

再集計した原本は `work/phase0-context-audit/real1m/h0/failure-attribution.tsv`、同summary、`rnaspades.paf`、4条件の `raw-read-audit*.tsv`、read-store実験report、各assemblerのquality/resource TSVである。`work/` の成果物はGit管理されていないため、新しいcheckoutで再集計するには同じrunの成果物または元の再現手順が必要になる。

identityの追加集計では、225件を対象に、rnaSPAdes PAFのquery/target被覆各0.90以上、identity 0.95以上、block長100以上のhitを選び、各targetで `min(query_coverage, target_coverage) * identity` が最大のhitを用いた。同scoreではidentityが高いhitを採った。identityはPAFのmatching basesをalignment block長で割った値で、変異の原因を決めるものではない。

外部資料のうちrnaSPAdes原著は本文取得が不安定だったため、一次資料の検索取得で確認できたRNA用tip/bulge処理と、ローカルの既存研究資料・実験記録で裏付けられる範囲を使った。[rnaSPAdes原著](https://academic.oup.com/gigascience/article/8/9/giz100/5559527)。新しい手法名や他研究の速度比をMinTxの達成予測へ転用していない。
