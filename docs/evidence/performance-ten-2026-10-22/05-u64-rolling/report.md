# 案05: k<=32 の canonical rolling k-mer を u64 に特殊化

**判定: 現試作は採用見送り（2/5）。** 単体の走査時間は短縮したが、実RNA balanced assembly全体は改善しなかった。製品リポジトリには適用していない。

## 仮説と実装

`crates/mintx-kmer/src/lib.rs::for_each_canonical_kmer` は既に隣接窓をrolling更新している。k<=32は2bit/baseで64bitに収まるため、ARM64でu128の複数word演算を避ける。新しいu64の分岐だけを追加し、返却する `Canonical.bits: u128`、canonical方向の同値時の扱い、invalid baseでのresetを維持。k33–63の既存経路は変更していない。k32のmaskは `u64::MAX` として64bit幅のshiftを避ける。counter内の別loopには変更を広げなかった。

一次文献・公式資料は [sources.md](sources.md)。ntHash2は隣接窓の更新に関する動機であり、ntHashの実装や論文の速度比をMinTxへ移したものではない。

## 比較条件

- 対照: commit `cdae89a3aa56bc2cda92ac84e33de74808d9d3a1` のfresh standalone v2 release。試作も同じRust 1.99.1、aarch64-apple-darwin、thin LTO、codegen-units=1。
- 実RNA: DRR016127 pilot100k、100,000 paired fragments、mate1は100 bases、mate2は102 bases（平均101）、gzip入力。入力SHA256と実行コマンドは `ab100k/raw.json` に記録。
- `--balanced --threads 8`。各実装1回warmup後、実行順序を入れ替えた3組を測定。`/usr/bin/time -l` のmaximum resident set size、全工程wall時間を記録。
- この調査内の重いbuild/計測はshared flockで直列化。他のユーザージョブは動作しているため、差の一般化はできない。

## 結果

| 指標 | baseline | u64試作 | 評価 |
|---|---:|---:|---|
| 全工程wall中央値 | 14.7254 s | 15.2584 s | 3.62%遅化 |
| 全工程wall範囲 | 14.5993–14.9008 s | 15.0446–16.0950 s | 全3組で試作が遅い |
| peak RSS中央値 | 336,117,760 B | 370,032,640 B | メモリ改善なし。構造的な増加とは認定しない |
| 出力hash | 一致 | 一致 | 全8実行のFASTA/confidence/tierすべて一致 |
| 非時間report | 一致 | 一致 | 177項目すべて一致 |

組別のwall短縮率は −8.01%、−3.62%、−3.05%。RSSはbaselineが332.3–376.2MB、試作が337.8–375.9MBと揺れ、追加の永続メモリを持たない変更であるため、中央値の見かけの10.09%増を構造的なRAM回帰と断定しない。

単体benchmarkは4,096本×101 basesを80回処理し、k23/27/32/63、validおよび約1/47のNを混ぜた分布を用意。各条件warmup+交互7組、全checksumと窓数が一致した。

| k | 分布 | baseline中央値 | 試作中央値 | 短縮率 |
|---:|---|---:|---:|---:|
| 23 | valid | 0.08103 s | 0.05359 s | 33.86% |
| 23 | mixed | 0.07628 s | 0.05225 s | 31.50% |
| 27 | valid | 0.08597 s | 0.05690 s | 33.82% |
| 27 | mixed | 0.07659 s | 0.05717 s | 25.35% |
| 32 | valid | 0.07916 s | 0.05189 s | 34.44% |
| 32 | mixed | 0.07468 s | 0.05072 s | 32.09% |
| 63 | valid | 0.07044 s | 0.07082 s | −0.54% |
| 63 | mixed | 0.06929 s | 0.06959 s | −0.42% |

この単体ループの改善を組立て全体へ換算することはできない。全工程の遅化原因をコード配置やキャッシュ等に帰属させるprofileは取っていない。

## 検証と限界

- `cargo test --locked -p mintx-kmer`: 18 tests成功。追加した独立window oracleは全k1–63でbitsとforward flagを比較し、short/empty/mixedcase/U/invalid/palindromeも含む。
- 最終試作ファイルの `rustfmt --check`: 成功。性能計測後は書式だけを整え、処理内容は変更していない。
- 全工程出力・全非時間reportは一致。品質を改善したという主張はしない。
- 全工程改善がないため、1M scale-upや外部生物学的品質評価には進まなかった。
- 採用を再検討するなら、実際のhot call siteでの寄与とコード生成をprofileし、別の同等なspecializationで全工程の短縮を再現する必要がある。

再現手順は [reproduce.md](reproduce.md)、差分は [candidate.patch](candidate.patch)、機械可読評価は [result.json](result.json)。
