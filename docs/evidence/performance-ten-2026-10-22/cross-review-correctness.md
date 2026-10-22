# 案08・案10の独立correctnessクロスレビュー

2026-10-22。担当: 案02を検証した別エージェント。元実装と試作差分のread-only監査であり、製品・試作ソースは変更していない。この追加レビューではCPU-heavy build、test、測定を実行していない。

**結論: 現時点で出力の意味を変える不具合は検出しなかった。案08は境界式の同値性を確認。案10はsingle-chunk分岐・証拠集計・診断ファイル保持・truncationを維持する。ただし案10にはobservation配列と結果配列の同時生存というメモリ上のトレードオフがある。**

## 案08: terminal mate探索範囲の制限

対象は`mate_maps_near_terminal`の探索対象sliceだけ。元repoの`crates/mintx-v2/src/lib.rs:3067`の関数全体とcandidate-08の同関数、および追加されたfrozen-reference比較テストを読んだ。

`n=transcript.len()`、`M=max_fragment_bases`、有効なwindow開始位置を`0 <= p <= n-k`とする。`n<k`または`mate.len()<k`は従来と同じ早期returnで除外される。

- Prefix: 元の許可条件は`p <= M`。候補sliceの末尾は`min(n, M.saturating_add(k))`なので、含まれるwindow開始位置は正確に`0..=min(n-k,M)`になる。`M+k`がoverflowする場合も、元の許可範囲は全windowとなり、候補も全transcriptを選ぶ。
- Suffix: 元条件`p.saturating_add(k).saturating_add(M) >= n`は、`p+k <= n`のもとで`p >= max(n-k-M,0)`と同値。候補sliceの開始位置`n.saturating_sub(k).saturating_sub(M)`がこの下限に一致する。
- したがってinclusive境界（ちょうどM離れた開始位置）、境界直外、M=0、Mが全長を超える場合、M=usize::MAXを維持する。
- marker選択の最大8サンプル、offset dedup、`min_matches`の数え方と早期returnは変更されていない。`min_matches=0`も「最初の一致でtrue」という元の挙動をそのまま保つ。
- 不正なk=0を新たに有効化する変更ではない。既存呼び出しは検証済みの正のkを使用する。

追加テストは短いtranscript/mate、反復配列、複数k、prefix/suffix、M=usize::MAX、最小一致数0と8超、inclusive境界と直外をfrozen-referenceと比較する構成。テストの実行結果は元担当の証拠を参照する。このレビューでは再実行していない。

## 案10: single compact chunkの直接集計

対象はcandidate-10の`finish_compact_narrow_bucket`（825–866付近）、新規`collect_compact_bucket`（869–899付近）、元の`write_aggregated_compact_chunk`、`merge_chunks`、上位`ExactBucketCounter::finish`。このfastpathは従来の`k<=28` compact branchだけに入る。

| 確認点 | 監査結果 |
|---|---|
| 最初のchunkだけを高速化 | `chunks.is_empty()`が必要。複数chunkは最後の小chunkを含めすべて従来のspill/mergeへ進む。 |
| chunk上限の厳守 | 読み込みループは従来どおり最大`max_records_in_memory`レコード。追加の`fill_buf`は既存BufReader bufferでEOF確認するだけで、別のobservation Vecを増やさない。 |
| 総件数がちょうど上限 | EOFならfastpath、1 byteでも後続があればspill path。上限+1件も従来経路へ進む。 |
| keep_temps | `!options.keep_temps`が必要なので、trueなら分岐自体を使わず従来どおり`.agg`が生成・保持される。 |
| empty bucket | 先に`observations.is_empty()`でbreakするため、従来どおり空出力。 |
| truncated record | chunk内なら同じ`read_compact_observation`が失敗。ちょうどchunk境界の後に1–7 byteのtailがある場合も`fill_buf`は非emptyとなり、次chunk読込で同じtruncation errorになる。部分tailをEOFと誤認しない。 |
| qualityとanchor | 両経路とも同じ`decode_observation_evidence`でanchor bitを独立に取り出し、残り7 bitを60にclampする。 |
| count/quality/anchor saturation | 従来のchunk aggregateと同じ型・同じ`saturating_add`を同じgroupへ適用。single chunkなのでmerge側で別groupの値が加算されることもなく、飽和値を含め同値。 |
| rescue threshold | countの通常閾値、count/mean quality/anchorのAND条件、f64への変換、`count.max(1)`の除算が元のmergeと同じ。 |
| keyと順序 | 同じpacked u64 sort後、`>>8`で同じkeyごとに集計。出力はkey昇順で、上位finishの最終sortとも整合する。 |
| cleanup | fastpathはbucket helperからだけreturnする。上位finishが従来どおり`.obs`とrun directoryを除去する。 |
| accounting | `Spectrum.temporary_bytes`は元からraw `.obs` bytesだけを積算する。fastpathでも同じ値であり、これをpeak temporary-disk量の直接測定と解釈してはいけない。 |

既存writerは上位finishでflush/drop済みであり、内部作業ファイルを並行appendする正規のproducerはない。EOF確認のあと他者がファイルを改変する競合はこの内部ファイルの契約外。

### メモリに関する評価上の注意

候補は`collect_compact_bucket(&observations, options)`の間、最大`max_records_in_memory`要素の`Vec<u64>`を保持しながら出力`Vec<KmerCount>`を構築する。従来のspill経路はobservation Vecをdropした後にaggregateファイルから出力を構築するため、両配列の生存期間が重ならない。

新たに同時生存するobservation容量は各workerあたり`8 * max_records_in_memory` bytes、同時worker数は`min(threads,buckets)`。既定の上限1,000,000・8workerなら合計64,000,000 Bのobservation容量が結果配列と重なり得る。capacity全体がRSSへresidentになるとは限らず、実際のpeak RSS差はallocator、bucketの実サイズ、worker/receiverの進行にも依存する。これは厳密なRSS増加予測ではない。

無制限の増大やchunk上限違反は検出しなかったが、低メモリassemblerとしての採否ではRSS測定が必要。disk I/Oの省略からメモリ改善まで推定しない。出力Vecとchannelの既存容量も別途生存している。

追加`single_chunk_tests.rs`はkeep_temps両値、閾値・quality・anchor、上限前後と複数chunk、全1–7 byte tailをfrozen-spill経路と比較する構成。u32/u64飽和境界の巨大実入力実行はないが、演算の同一性を静的に確認した。テストの実行結果は案10担当の証拠を参照する。

## 監査したsnapshot

- 原repo基準commit: `cdae89a3aa56bc2cda92ac84e33de74808d9d3a1`
- 案08 candidate.patch SHA-256: `7d99154189c1c55a8ee947090a65af3302c657d4cc5b81d2142cfa64b35a6f69`
- 案10 mintx-kmer/src/lib.rs SHA-256: `05fa2a539f38da858d0b8f80620e23089f0024705f422b2a157d96fdac435fe0`
- 案10 single_chunk_tests.rs SHA-256: `79dfea432e6ed40f6647b711df0461744c5a2adb5885c6440372bdfef445ea61`

案10は進行中なので、上記snapshot以降の修正はこの静的レビューの対象外。
