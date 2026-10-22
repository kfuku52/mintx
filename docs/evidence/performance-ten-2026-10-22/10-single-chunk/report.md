# 案10: 単chunk bucketのaggregate-file往復省略

**判定: 条件付き候補。単chunk finishの高速化は確認したが、製品defaultへの採用は保留。** 全工程の速度・RAM改善としては認定しない。評価3/5。

## 変更と根拠

既存compact counter（k<=28）はbucketが1 chunkでも、sort後に全distinct keyを`.agg`へ書き、`merge_chunks`で再読・heap処理し、最後に削除していた。最初のbounded chunkを読んだ後、`BufRead::fill_buf`でEOFを確認でき、`keep_temps=false`の場合だけ、同じ整数集約・count/quality/anchor rescue条件をメモリ内で直接適用する。

`max_records_in_memory`件を超えて観測Vecへ積まない。複数chunk、k29以上、`keep_temps=true`は従来経路を維持する。public API、保存format、完成spectrum、カウンタ類は変えない。保持を要求した`.agg`の名前・内容も比較した。

[KMC 3](https://arxiv.org/pdf/1701.08022)のI/Oとbucket処理の分離、および[DSK](https://academic.oup.com/bioinformatics/article/29/5/652/253092)のbounded-memory原則が動機。本試作はKMCやRADULSそのものの実装ではない。詳細は[sources.md](sources.md)。

## 実RNA 100kペア

同じsource commit、Rust 1.99.1、8 threads、balanced設定。warmup各1回を除外し、順序を交互に3組。別ユーザージョブのCPU負荷は停止していない。FASTA・confidence・tierの全8runのSHA-256と、非時間report177項目は完全一致した。

| 指標 | baseline中央値 | candidate中央値 | 解釈 |
| --- | ---: | ---: | --- |
| 全工程wall | 16.0214 s | 15.4342 s | 観測3.66%減。確定的な全体効果とはしない |
| Peak RSS | 339.116 MB | 366.526 MB | 観測8.08%増。速度/RAM tradeoffを要評価 |
| count_ms全体 | 5,155 ms | 5,235 ms | finish以外の振れにより中央値は1.55%増 |
| initial finish | 533 ms | 207 ms | 61.16%減 |
| low correction finish | 331 ms | 132 ms | 60.12%減 |
| primary correction finish | 269 ms | 121 ms | 55.02%減 |

個別wallは `15.575→14.891`, `16.021→15.434`, `22.024→15.568` 秒。ペアごとの短縮率は4.39%、3.66%、29.31%（中央値4.39%）で、3組目には大きなbaseline outlierがある。graphやinferenceなど非対象区間も動いたため、3.66%を本変更の保証された全体速度向上とは扱わない。RSSのペア変化は+1.87%、−0.72%、+10.68%と不安定だが、後述の構造的な追加重なり自体は存在する。

生データは[ab100k/raw.json](ab100k/raw.json)、[集計](ab100k/summary.json)、[区間値](stage-medians.json)、[意味的report比較](semantic-report-comparison.json)。`temporary_bytes`は元から観測ファイルのサイズを集計しており、aggregate往復の削減を表す指標ではない。論理的な`.agg`の書き/読みを省くことと、物理ディスクI/Oの削減量は区別する。

## finish単体の確認

同じ実行ファイルにfrozen baseline/candidateを含め、fixture copyをtimerの外で行い、warmup後に交互5組。固定4bucketは100k mate1からk27で採取し、約11.5〜11.9万観測を含む。全結果のentries/signature/count/quality/anchor fingerprintが一致。

| ケース | baseline中央値 | candidate中央値 | 観測短縮 |
| --- | ---: | ---: | ---: |
| 実bucket 00000 | 7.177 ms | 2.913 ms | 59.41% |
| 実bucket 00001 | 7.228 ms | 2.762 ms | 61.79% |
| 実bucket 00007 | 7.586 ms | 4.186 ms | 44.82% |
| 実bucket 00031 | 8.145 ms | 4.050 ms | 50.28% |
| 1,000,000観測、上限と一致 | 37.022 ms | 29.793 ms | 19.53% |
| 1,000,001観測、spill | 32.619 ms | 32.005 ms | 1.88%、範囲重複・効果認定せず |
| 1,000,000観測、keep_temps | 33.109 ms | 32.847 ms | 0.79%、範囲重複・効果認定せず |

1024件の閾値の直前・一致・直後も確認。fastpath対象だけが大きく短縮し、spill/keepのcontrolには明確な差がない。keep controlは両方で1 file / 2,097,152 bytesのaggregateを保持した。局所finish改善は実RNAのfinish stageにも一貫して現れた。[全micro結果](micro-summary.json)、[生データとfixture SHA](micro-raw.json)。

## メモリと適用条件

観測件数の上限は維持するが、fastpathでは観測`Vec<u64>`と完成出力`Vec<KmerCount>`が一時的に共存する。元経路は観測Vecを解放してからaggregateを再読していた。追加のlive input capacityは最大 `8 * max_records_in_memory` bytes/worker、既定1M件なら8MB/worker、8 workerなら64MBが上界になる。これは実測RSS差そのものではない。今回のwhole-pipeline RSSをRAM改善とは評価しない。

採用を考える範囲は、単chunkに収まり、temporary aggregateを保持せず、追加の重なりを許容できる入力。大きな入力がspillする場合はこのfastpathの効果がなく、100k結果を1Mや全サイズの改善へ外挿しない。本案の1M全工程測定は実施していない。

default採用の前には、対象サイズとworker数を固定し、速度とpeak RAMの許容基準を同時に満たす再測定が必要。メモリ最優先のdefaultへ無条件に入れる根拠はない。

## 検証と成果物

- 影響crateの20テストが成功（既存17 + 新規3）。frozen旧finish経路と、chunk閾値前後、品質・anchor rescue境界、truncated record、keep_temps aggregate bytesを比較した。
- 親が変更production/testファイルのrustfmt checkを独立に実行し、exit 0を確認。[fmt-check-parent.log](fmt-check-parent.log)。
- fresh release buildと全工程の全出力hash検証が成功。親のbaseline全workspace786テストも成功済み。
- 製品checkoutのソースは未変更。[試作patch](candidate.patch)、[評価JSON](result.json)、[再現手順](reproduce.md)、probe/script/raw JSONを保存した。
