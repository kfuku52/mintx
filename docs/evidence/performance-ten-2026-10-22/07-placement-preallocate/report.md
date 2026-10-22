# 案07: PlacementIndexの正確な容量事前確保

**判定: 条件付き候補。索引構築中のallocation高水位削減は確認できたが、組み立て全体の速度・RSS改善は保留。**

原コードは変更していない。独立コピーに、unitig長から算出した全k-mer出現数をnarrow/wideの収集Vecへ一度だけ事前確保する試作を作った。集計にはchecked_addを用いた。PackedUnitigStoreは非ACGTを格納しないため、長さから算出した窓数が正確である。既存のduplicate collapse、曖昧配置の表現、shrink_to_fit、hash slot構築を維持した。既存のshrink_to_fitを本案の成果には数えていない。

## 構築専用microbench

1000 unitigs ×1126 basesの決定的な疑似乱数配列を生成し、PlacementIndex構築だけを計測した。両ビルドで同じglobal allocator計測器を使用し、構築中のalloc/reallocと論理的live allocation高水位を記録。各幅につきwarmup 1組の後、順序を交替した7組を測った。比較する出力は完成index bytesとunique key数。

| k | 指標 | baseline | candidate |
|---:|---|---:|---:|
| 27 | 出現窓数 | 1,100,000 | 1,100,000 |
| 27 | logical allocation peak | 33,555,558 B | 25,988,608 B（22.55%減） |
| 27 | realloc回数 | 20 | 0 |
| 27 | 完成index bytes | 25,988,608 | 25,988,608 |
| 27 | 構築時間中央値 | 0.034663 s | 0.033827 s（観測2.41%減） |
| 63 | 出現窓数 | 1,064,000 | 1,064,000 |
| 63 | logical allocation peak | 67,109,990 B | 34,049,126 B（49.26%減） |
| 63 | realloc回数 | 20 | 0 |
| 63 | 完成index bytes | 34,048,000 | 34,048,000 |
| 63 | 構築時間中央値 | 0.038174 s | 0.036915 s（観測3.30%減） |

窓数と完成indexはすべて一致した。geometric growthの余剰容量と再確保がなくなるという構造的な効果である。論理allocation高水位はVec等へ要求されたlive layoutサイズで、allocator内部の一時コピーや全工程RSSではない。probeプロセスRSSの中央値はk27で35,110,912→28,803,072 B、k63で38,977,536→36,864,000 Bだった。小幅の構築時間差を確実な速度向上とは主張しない。

## 実RNA100kペアの全工程

DRR016127 pilot100kの同一gzip入力、balanced、8 threads、warmup除外、交互3組。Rust 1.99.1、macOS arm64、同一release設定。共通flockで本調査の重い処理を直列化したが、他ユーザーの計算負荷は制御していない。

| 指標 | baseline中央値 | candidate中央値 | 観測差 |
|---|---:|---:|---:|
| wall | 13.336032 s | 12.748855 s | 4.40%減 |
| maximum RSS | 333,512,704 B | 309,493,760 B | 7.20%減 |

wall短縮率は組別に **−9.32%、+0.31%、+5.91%**。最初の候補runは時間・RSSとも悪化した。したがって中央値の4.40%短縮や7.20% RSS減を、再現性のある全工程改善とは認定しない。

全8実行のFASTA、confidence、各tierのSHA-256は一致し、非時間report177項目もすべて一致した。

## 検証と限界

- mintx-evidence全24テスト成功。旧Vec成長戦略をfrozen referenceとして、k1/5/27/32/33/63/64、空・短いunitig、重複による曖昧配置、narrow/wide tableとslotを比較する差分テストを追加した。
- 変更したlib.rsのrustfmt --check成功。共通baselineのworkspace全体書式チェックは親で通過済み。
- 完成索引のRAMは削減しない。削減対象は構築中のcapacity余剰と再確保であり、元の窓数がcapacity境界に近い場合は利益が小さくなる。
- 正確な窓数を数えるためunitig metadataを一度走査する。要素数はunitig数に比例し、配列本体の二度読みはしない。
- 100万ペア、Linux、他種、複数案の併用はこのagentでは未測定。親agentが有望案を選抜した後の100万ペア確認を担当する。

現段階では「索引構築RAMを減らす小変更」として候補に残し、製品の全工程メモリ改善・速度改善の採用判定には追加測定を要求する。

## 証拠と再現

- [生E2E測定](ab100k/raw.json)、[E2E集計](ab100k/summary.json)、[micro生測定](micro-raw.json)、[micro集計](micro-summary.json)
- [機械可読評価](result.json)、[試作patch](candidate.patch)、[テストlog](tests.log)、[一次資料](sources.md)
- [再現コマンド](reproduce.sh)、[構築probe](index_probe.rs)、[probeビルド](build_probes.py)、[micro実行](micro.py)

実験元commit: `cdae89a3aa56bc2cda92ac84e33de74808d9d3a1`。patchはそのcommitの独立コピーへ適用する。本ホストの検証コピーと入力を前提とした絶対パスを再現scriptに記録している。

## 親レビュー後の残条件: 無効k=0の公開API契約

固定baselineの`for_each_canonical_kmer`は、`seq.len() < k || k > MAX_K`だけを早期return条件としており、k=0で常に何もemitしないという契約にはなっていない。非空配列では`k-1`を含む算術へ進む。したがって本試作のvalid-k同値性をk=0へ一般化しない。

一方、空unitigではk=0でもループがなくemitは0なのに、事前確保式はunitigあたり1窓を見積もる。k=0の予約式が正確でない点は実在する。production CLIのk>=3と今回のk=27実RNA測定には影響しないが、統合前に公開`PlacementIndex::build`の無効k契約を確定し、k=0についてempty/nonempty graphを含む境界テストを追加することを残条件とする。無効kを新たにどう扱うかは既存public API互換方針に沿って決める。

この追記はread-only source確認による。実験ソース、試作patch、測定binaryは変更していない。
