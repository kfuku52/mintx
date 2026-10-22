# MinTxの性能改善10案：独立検証（2026-10-22）

本書は`cdae89a`で実施した**統合前の独立検証の記録**である。続く採用・追加検証は[統合報告](performance_adoption_2026-10-22.md)を参照。以下の採否・未適用の記述は初回検証終了時点を表す。

初回検証の結論は、**balancedへの標準採用は0件、用途を限定して残す候補は3件（07・08・10）**。他の7件は見送りとした。速度だけでなく最大RAMと出力互換性も評価し、単体の大きな倍率や負荷変動による全体時間差を採用根拠にしなかった。

対象は、現v2 balancedの出力を保った実行時間・メモリ改善である。転写産物回収率を上げるアルゴリズム変更や、外部assemblerへの優越性は今回の主張に含めない。10人の別サブエージェントに1案ずつ割り当て、各案を同じ基準ソースから分離したコピーで試作した。製品ソースには適用していない。

## 10案の結果

時間は同じ案の前後で比較する。他の行とは測定時刻・背景負荷が違うため比較しない。以下の100k時間はwarmupを除く3回ずつの中央値であり、差をそのまま因果的な改善率と認定していない。

| # | 改善案 | 100k全体・秒（前→後） | 検証結果・採否 |
|---:|---|---:|---|
| [01](evidence/performance-ten-2026-10-22/01-gzip-buffer/report.md) | gzip入力・展開後bufferを64KiBへ | 14.880→14.455 | **見送り**。全体の組別結果は改善と悪化が混在。Reader単体3.04%差も範囲が重なる。 |
| [02](evidence/performance-ten-2026-10-22/02-gzip-backend/report.md) | gzip backendをzlib-rsへ | 14.255→14.978 | **見送り**。Reader単体12.70%短縮だが、全体は3組とも遅い。 |
| [03](evidence/performance-ten-2026-10-22/03-counter-io/report.md) | bucket書き込みbufferを8→64KiBへ | 14.676→14.997 | **見送り**。writer/initial ingestは短縮したが全体利益なし。active counterごとに3.5MiB増。 |
| [04](evidence/performance-ten-2026-10-22/04-radix-sort/report.md) | packed u64観測を8-bit LSD radix sortで整列 | 13.796→13.398 | **棄却**。実RNAの4bucketで2.15〜2.21倍遅い。全体の見かけの短縮は対象区間と整合せず、最大64MBのscratchも増える。radix sort全般の否定ではない。 |
| [05](evidence/performance-ten-2026-10-22/05-u64-rolling/report.md) | k≤32のrolling k-merをu64へ特殊化 | 14.725→15.258 | **見送り**。走査単体は25〜34%短縮したが、全体は3組とも遅い。 |
| [06](evidence/performance-ten-2026-10-22/06-correction-scratch/report.md) | 補正workerのscratchを再利用 | 14.435→14.697 | **見送り**。補正単体の小差は再現性が弱い。100kb read後、1workerに約5.20MBが残り得る。 |
| [07](evidence/performance-ten-2026-10-22/07-placement-preallocate/report.md) | PlacementIndexの窓数を先に計算しexact reserve | 13.336→12.749 | **条件付き候補**。構築probeの論理allocation高水位22.55〜49.26%減。全体速度・RSS改善は未認定。 |
| [08](evidence/performance-ten-2026-10-22/08-terminal-bounds/report.md) | mate markerを許可された末端範囲だけで探索 | 15.094→13.843 | **条件付き候補**。100kの対象stageは全3組短縮、中央値20.47%減。全体8.29%差のすべてをこの変更へ帰属できない。 |
| [09](evidence/performance-ten-2026-10-22/09-em-workspace/report.md) | EMのnext配列をfill＋swapで再利用 | 13.386→13.990 | **見送り**。allocation51→2回でも局所時間差は範囲が重なり、全体は3組とも遅い。iter0は余計な確保が増える。 |
| [10](evidence/performance-ten-2026-10-22/10-single-chunk/report.md) | 単一chunk bucketの.agg書き込み・再読を省略 | 16.021→15.434 | **条件付き候補**。finish区間は短縮するが、全体RSS中央値8.08%増。小bucket限定の速度とRAMの交換条件。 |

各案の[報告・patch・生測定](evidence/performance-ten-2026-10-22/)を保存した。評価用コピーは `/tmp/mintx-perf-20261022/candidate-01`〜`candidate-10`、完全なFASTA等の大きな出力は `work/performance-ten-20261022/` に残している。

## 選抜した案の追加確認

### 07：索引構築時の予約

1.1M前後の窓を扱う構築probeで、k27の論理allocation高水位は33,555,558→25,988,608 B、k63では67,109,990→34,049,126 B。reallocは20→0回で、完成索引のbytes・unique key数は一致する。これは**構築probeの領域**であり、全assemblyの最大RSSとは区別する。

100kの全体中央値比は4.40%短縮に見えるが、同じ組ごとの短縮率中央値は0.31%で、1組は9.32%遅い。親による1M追加pilot（warmup各1回＋測定各1回）でも、RSSは1,794,080,768→1,795,473,408 Bで減らなかった。wallは152.611→115.668秒だが、変更前に実行されるcountも33.508→26.363秒、inferenceも35.590→26.847秒と大きく変動しており、この24.21%差を索引予約の効果とは認定しない。全4runの出力hashと177非時間report項目は一致。

valid production k≥3での局所RAM改善候補として残す。公開buildに対するk=0の契約は既存iteratorでも安全な動作が定義されておらず、空unitigでは本案の容量式も過大になる。統合前には無効kの契約と境界テストを確定する。

### 08：末端探索の範囲限定

元の探索は、全transcriptの各windowとの一致後に位置を判定する。prefixの開始位置≤fragment上限、suffixの開始位置+k+fragment上限≥配列長という同じ条件を、事前のslice境界に移す。sample位置・必要一致数・品質や採択基準は変えない。

100kの対象stageは1,285/1,331/1,208→980/1,022/1,040 msと全組短縮した。全体中央値比8.29%に対して組別短縮率中央値は4.28%。全体で減った時間のすべてを対象stageで説明できないため、8.29%を確定speedupとして使わない。microでの4,096bp/65,536bpの大きな倍率も局所探索の値である。

親による1Mのwarmup各1回＋測定3組では、全体wall中央値は121.428→121.874秒（0.37%増）、組ごとの短縮率は+9.00%、−2.01%、−1.31%。RSS中央値は1,753,546,752→1,788,821,504 Bで、低RAM化の証拠もない。対象stageは13,749/15,410/12,800→13,359/13,086/13,591 ms。中央値では2.84%短縮だが1組は6.18%遅く、100kの20.47%を大入力へ一般化できない。全8runの出力hashと177非時間report項目は一致した。

したがって**小入力・長transcript探索の局所候補として保持し、現balancedの標準採用は見送る**。範囲限定の意味同一性と長配列microの利点は確認できたが、1Mでの全体性能の優位は示せていない。[親の追加測定](evidence/performance-ten-2026-10-22/08-terminal-bounds/parent-followup.json)を参照。

### 10：単chunkの集約I/O省略

100kの3つのfinish stage中央値は533→207、331→132、269→121 ms。実RNAから固定した4bucketのmicroは44.8〜61.8%短縮した。chunkを超える場合は従来spillへ進み、`keep_temps`時は従来の.aggとbytesを維持する。truncation、quality/anchor、rescue閾値、saturating演算は旧経路との差分テストで一致した。

一方、observationsと結果Vecが同時に生存し、既定では最大8,000,000 B/worker、8workersなら64,000,000 B相当のobservation容量が重なり得る。100k全体RSS中央値は339,116,032→366,526,464 B。wallの基準側には22秒のoutlierがあり、count全体中央値はむしろ1.55%増えた。全体の速度改善とは認定せず、I/O優先・RAM増を許容する単chunk workloadの候補に留める。1Mは多数bucketがchunk閾値を超え得るため、この利点を大入力全体へ一般化しない。

## 比較条件と確認

- ソース：`cdae89a3aa56bc2cda92ac84e33de74808d9d3a1`、version 0.3.0。既存の無関係untracked画像/PPTXは保持。
- Apple M2 Max、12 CPU、64GiB、macOS 27.0.1、Rust 1.99.1/aarch64。`--locked --release`、thin LTO、codegen-units=1、panic=abort。
- DRR016127の固定100kペア。mate1は100bp、mate2は102bp（平均101bp）、gzip、balanced、8threads。1Mは同じaccessionの拡大確認であり、生物学的に独立したholdoutではない。入力SHAは[環境記録](evidence/performance-ten-2026-10-22/environment.json)と各raw JSONに保存。
- fresh baselineを新規build。既存の古い`target/release`は対照にしない。通常CLIとstandalone v2 CLIのbalancedでFASTA/confidence/tier全hashが一致することを別途確認。
- 100kは各案warmup各1回＋測定3組、組の順序を交互に変更。wallとmacOS `/usr/bin/time -l` のmaximum RSSを記録。外部ユーザージョブは停止していない。自分たちのbuild/性能測定は共通flockで直列化したが、外部負荷は制御できない。
- `median(candidate)/median(baseline)`と、組ごとの比の中央値は異なる統計量である。両方を[再計算JSON](evidence/performance-ten-2026-10-22/all-proposals.json)に保存。3組のpilotを統計的な普遍的speedupの証明とは扱わない。
- baselineの `cargo test --locked --workspace --all-targets` は**786 passed / 0 failed**、`cargo fmt --all -- --check`も成功。各試作は影響crateのテストを実施し、境界・旧実装との差分を追加。各案の件数は個別report参照（同じ既存テストを重複しているため総和は出さない）。
- 全案の100kでFASTA、confidence、各tierのSHA-256と177非時間report項目が一致。100kは10案合計80実行、1Mは選抜2案合計12実行。親の最終監査で実出力644ファイルを再SHA化し、92回のbinary照合と全10patchの適用チェックも成功した。タイミングを除外して比較した。07/08の1M結果は各節参照。
- 独立の[方法監査](evidence/performance-ten-2026-10-22/cross-review-methodology.md)と[意味同一性のレビュー](evidence/performance-ten-2026-10-22/cross-review-correctness.md)も実施。通常のPython bench suite、他OS、他生物種、cold-cache、複数案の同時適用は未検証。Python製品コードの変更、品質アルゴリズム変更、SOTA claimは行っていない。

## 文献・一次資料をどう使ったか

[KMC3](https://arxiv.org/pdf/1701.08022)と[DSK](https://academic.oup.com/bioinformatics/article/29/5/652/253092)から、gzip/I/O、整列、boundedなdisk countingを検討した。ただし現MinTxの`bucket_index`はhash partitionであり、本調査でKMCのminimizer algorithmを実装したとは言わない。

[ntHash2](https://pubmed.ncbi.nlm.nih.gov/36000872/)のincremental traversal、[SSHash](https://pmc.ncbi.nlm.nih.gov/articles/PMC9235479/)のcompact exact dictionary、[BCALM2](https://pmc.ncbi.nlm.nih.gov/articles/PMC4908363/)のgraph構築を調べ、既にrolling keys・compact index・threaded graphを備える現実装への重複提案を避けた。[整数整列の大規模比較](https://arxiv.org/pdf/2009.13569)に従い、一様分布だけでなく重複・整列済み・実bucketを比較した。本案04は簡単なLSD試作で、論文のIPS4o/RADULSそのものではない。

[Salmon](https://pmc.ncbi.nlm.nih.gov/articles/PMC5600148/)等のequivalence-class inferenceも参照したが、EMのモデル・収束条件を変えて結果を動かすことは避けた。[Rust Vec](https://doc.rust-lang.org/std/vec/struct.Vec.html)、[BufWriter](https://doc.rust-lang.org/std/io/struct.BufWriter.html)、[slice](https://doc.rust-lang.org/std/primitive.slice.html)、[flate2 1.1.9](https://docs.rs/flate2/1.1.9/flate2/)の公式仕様で具体的なallocation、buffer、gzip互換性を確認した。

[反復測定と効果量の不確実性](https://www.cs.kent.ac.uk/pubs/2012/3233/)を踏まえ、単体結果や一回の全体時間を一般的な改善率へ転用していない。RNA-Bloom、rnaSPAdes、Jellyfish等を含む追加の[調査メモ](evidence/performance-ten-2026-10-22/literature-notes.md)と、各案のsourcesも保存した。アクセス制限のある本文については読めた範囲と著者preprintを用い、未取得の本文を読了したとは扱っていない。
