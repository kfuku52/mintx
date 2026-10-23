# Correctness cross review — proposals 01–07

Review date: 2026-10-23. Baseline: `beee8d98e0fc83807243b20e7345155dbfc2ebc1`.

**静的レビューで確認できた correctness blocker はありません。** これは実行済みtest・E2Eの代替ではありません。本レビューでは指示どおりbuild、test、計測、本体編集、commitを一切していません。この報告書のみ作成しました。

## 対象

基準commitからのtracked差分7ファイル、および下記の新規test module 4ファイルを全文確認しました。提案06はsingleton `contains_path` だけが適用された状態です。08/10は未適用、09は不採用として対象外です。既存の関連producer/consumer、graph構築時のk検証、`encode_kmer`/rolling iterator、terminal indexの全参照、evidence merge/class登録、Readerの全読み取り経路も追跡しました。

## 確認した同値性と境界

- **04 / ObservedEdgeIndex lookahead cache:** callbackのoffsetをsとすると、既に有効な長さkのwindowが存在するため、次windowが存在する条件は `sequence[s+k]` の存在と有効塩基であることに一致します。従って最初のwindowのlookupを省けるのは孤立windowだけで、次の隣接pairのsourceに必要な結果は必ず保存されます。キャッシュ対象にはmissも含まれ、nodes/slotsはingest中に変化しません。invalid gapの後はoffset隣接判定がfalseになり、各recordでpreviousは作り直されます。supported kでは s+k≤sequence.len() なので追加の加算も範囲内です。graph constructorのk=3..63検証は変更されていません。k>MAXのiterator早期return、k=0など非検証の手動破損graphに対する既存のiterator挙動を新しく保証する変更ではありません。
- **07 / TerminalEndKeys:** k≤32の挿入値は2bit encodingにより最大u64::MAXなので、`try_from`による新しいpanic経路は正常構築から到達しません。k=32の全Tも収まります。queryは同じhashへのu128 zero extensionを使い、上位bitのあるqueryをcastでaliasさせずmissにします。k≥33はu128を保持します。raw sort、重複range、endの順序、slot構築とprobe順は変わりません。private invalid k=0/1/2ではその範囲のencoding値、k=64/65では既存encode_kmerのu128挙動、長過ぎるkでは全skipを維持します。DefaultをWide emptyにすることで、従来の `TerminalEndIndex::default().get(...)` のempty-slots panicも維持されます。`build_selected`で構築した空indexは従来同様に8 slotsを持つため普通にmissを返します。wrong maskとinvalid sequenceでのassert/unwrap順も変わりません。
- **05 / canonical_path + class shrink:** iterator cmpはVecの同じ要素順序に対する辞書順比較です。reverseが小さい時だけreverse+各orientation反転を行うので、空・singleton・reverse palindrome・ID最大値も元の値と一致します。等しい時は元のpathを維持します。class_index lookup後、新規class登録前だけshrinkするので既存classのindex/順序/supportには影響しません。新規classのpathとcloneしたindex keyが余分な入力capacityを保持しない構成で、in-place化による長期保持の増加を避けています。Vec capacityは性能上の意図した変更です。入力pathの一時的な大capacityは既存classの場合には関数終了時にdropされます。
- **03 / Reader reuse:** private read_lineの変更だけで、公開Reader/Record APIは同じです。read_line成功ごとのline_no増加、EOF時のfalse、CR/LF末尾除去は元のSome/Noneと同値です。truncate位置はtrimしたUTF-8文字列のbyte境界なので安全です。FASTAのpending headerは引き続きowned cloneで、次のreadがheaderを上書きしません。sequenceだけtrimし、qualityの空白は保持します。FASTQ sequence EOF、quality EOF、空sequence、length mismatchの文言・発生順も同じです。I/O/invalid UTF-8 errorはtrim/truncate前に同じ`?`で返ります。最大lineのString capacity保持は旧実装にもあったもので、新たな無制限cacheはありません。
- **02 / bridge DFS:** 各entryでseenはpath内のoriented unitig集合に一致します。短経路ではpath.containsで同じEqを使い、base-limit rejectではpathが未変更、recursion後はpopで同じ状態に戻ります。長経路のHashSet insert/removeは旧実装のままです。target特例、start==target、hop上限0/32/33、二解目での打切り、saturating base数計算、successor列挙順は維持されています。cycle中の逆orientationは同一IDでも別要素として旧実装同様に扱われます。fragment offset計算側は変更されていません。
- **06 / singleton containment:** 空needle/長過ぎるneedleは先に返り、forward探索で見つからなかった長さ1だけをreverse要素のcontainsへ置き換えています。旧reverse Vecの長さ1 window探索と一致し、複数要素・abundanceの演算順は変わりません。
- **01 / correction scoring:** 変更はimmutable membershipに対する3 score和のループ順だけで、各score≤k≤63、alternative順、tie、gain/threshold、同時訂正のpublishを維持しています。window範囲、invalid baseと既存early returnは同じです。

## Test登録とoracleの独立性

| 新規ファイル | 登録元 | 読み取った検査内容 |
|---|---|---|
| `crates/mintx-cdbg/src/observed_lookup_reuse_tests.rs` | `mintx-cdbg/src/lib.rs:1743` のcfg(test) mod | 元のingestそのものをfrozen oracleにし、全supported k・hit/miss・gap・record境界・palindrome・pruningを比較 |
| `crates/mintx-evidence/src/canonical_path_tests.rs` | `mintx-evidence/src/lib.rs:7` のcfg(test) mod | 元のallocating canonicalization、class順/support/merge、spare capacityを比較 |
| `crates/mintx-infer/src/contains_path_tests.rs` | `mintx-infer/src/lib.rs:5539` のcfg(test) mod | 元のVec oracleに対してsingleton/wide/narrow、partial match、f64 abundance bitsを比較 |
| `crates/mintx-v2/src/terminal_end_index_tests.rs` | `mintx-v2/src/lib.rs:6427` のcfg(test) mod | 元のu128 indexに対してkeys/ranges/ends/slots、k31/32/33/63、高bit query、Default/invalid入力を比較 |

Readerとcorrectionの追加testは既存inline cfg(test) module内、bridgeの32/33境界拡張も既存inline test内にあります。`low_terminal_mask_tests`は既存登録のままで、payload計算だけがNarrow/Wideの両variantを扱うよう更新されています。新規oracleが最適化関数自身をexpectedとして呼んでしまう箇所は見つかりませんでした。特に既存CandidatePath比較が新しいcontains_pathへ依存していた箇所もfrozen oracleへ変更されています。

**commit前の引継ぎ事項:** 上記4新規moduleファイルはレビュー時点でuntrackedです。登録行だけをcommitすると欠落するため、4ファイルもcommitに含める必要があります。これは現在の作業ツリーの不具合ではありません。

## 限界

実行結果をこのレビュー自身では再検証していません。07のwide terminal E2E、統合後のworkspace checks、性能/RSS値は親の後続検証範囲です。02の全cycle/全列挙比較の大きなfixtureはwork配下の独立harnessで、恒久crate moduleには登録されていません（恒久testは既存base-limit testのhop境界拡張）。allocator failure・巨大入力・全プラットフォームを実行で網羅したとの主張もしません。

## Reviewed snapshot

Tracked diff SHA-256: `1c391b173adec0f9e1b53973a85be4486ccaa5ff50b943d765138ad5f52c52dc`。以下は本レビュー終了時点のsource/test hashです。後続08/10の適用や修正はこの報告の対象外です。

| File | SHA-256 |
|---|---|
| `crates/mintx-cdbg/src/lib.rs` | `ddc71a316aabfb658976443d7f4599079d333b0a39347530c785ced1a8f5dfda` |
| `crates/mintx-evidence/src/lib.rs` | `133fa1713951059c92dc923ab98b0a312815e6e147424fa08f41087a2927d025` |
| `crates/mintx-infer/src/lib.rs` | `48aa284f939c4982b3e07fde46ba433a1f30d61a8868db8bb63dc4909f5deb86` |
| `crates/mintx-io/src/lib.rs` | `e56ca39cfc5531eadfa429c6ceac28f98ae42763f979b114e96d4b339add8a0d` |
| `crates/mintx-kmer/src/lib.rs` | `405eb302825d23f29c54ce9a70d5f7c170d113fb9252a13403293c4855f23f5d` |
| `crates/mintx-v2/src/lib.rs` | `4a91ce5ce415b9a006828b887bd42fd49203b26d5ddc213404971b136f463124` |
| `crates/mintx-v2/src/low_terminal_mask_tests.rs` | `abfb1e6a6b644ef4b25d66f6a6b6af9c5ba0f0d4029274ed0413c5029d398f21` |
| `crates/mintx-cdbg/src/observed_lookup_reuse_tests.rs` | `3044b2ce50d47fe2ff3980ff3a3d6e1092b7a72f6ad1b979e8048958c1b6e9cb` |
| `crates/mintx-evidence/src/canonical_path_tests.rs` | `806b0afe8192d8d08de18f3b1401902ae1fde5a7e4673e6467b8681bb04ea071` |
| `crates/mintx-infer/src/contains_path_tests.rs` | `fb109bbb67044c083235d33f563f953b663b8ba4275fc5ce8f9bef3fbb1bf91f` |
| `crates/mintx-v2/src/terminal_end_index_tests.rs` | `0f0584be35b68900504f5f6a3d3e8c1d4c3cdf034966cd0a6260a1cf7fb6c979` |


# Addendum — frozen proposals 08 and 10

追加レビューもread-onlyで実施し、**確認できた correctness blocker はありません**。実行test/build/計測はしていません。rootへの適用前のcandidate sourceとfrozen patchを確認しました。

## 対象の固定とoracle確認

08は `08-placement/placement-streaming.patch` と `/tmp/mintx-perf-20261023/candidate-08` のstreaming版だけを対象にしました。`initial-inline` / `cached-inline` は対象外です。sourceとpatchのSHAは `source-manifest.json` に一致しました。08のfrozen oracleが使う `longest_graph_compatible_segment` 本体はbeee8d9とbyte単位で同一でした。

10は `/tmp/mintx-perf-20261023/candidate-10` のquality-only版を対象にしました。baselineとの差分hunkは固定queue追加、minimum_window_qualitiesの分岐追加、test module登録だけで、ingest変更は含まれていません。source/patch/testのSHAは `10-quality/frozen.json` と一致しました。testの `legacy_minimum_window_qualities` のbody、およびproduction fallbackのVecDeque処理末尾はbeee8d9とbyte単位で同一でした。

レビュー中の二回のhash確認で08/10のsource・test・patchは不変でした。後続変更が入った場合は下記hashとの差分が追加レビューの境界になります。

## 08 / placement streaming

- 旧hits vectorで隣接する同じoriented unitigはcoalesceされます。新pendingもlookup miss/ambiguous key/N gapで消さず、次の同じunitig hitのlast offsetsだけを更新します。従ってmissやNを挟んでも同じcoalesceになります。orientation計算とforward/reverse unitig offset式は変更されていません。
- pendingは現在segmentの最後のcoalesced hit、firstはそのsegmentの最初のhitです。別unitigに移る時のsuccessor判定は旧selectorの判定と同じです。compatibility切断時にcurrentがbestより**厳密に長い**場合だけswapするため、長さの同じ後続segmentは先行segmentを置き換えません。旧selectorの初期best一要素と新best空の差も、最初のsegmentが初回切断時または終了時に保存されるため結果を変えません。
- best_lastは切断直前の更新済みpendingをcopyするので、最後のunitigに複数hitがある場合のlast_unitig_offset/last_read_offsetを落としません。firstのcopyはlast fieldsを更新しませんが、出力で読むのはfirst fieldsだけです。単一unitigの場合もfirstから開始位置、pendingから終了位置を読むので旧hitと一致します。後続segmentのduplicate hitが保存済みbest_lastを更新しないことも正しい挙動です。
- 最後のsegmentにも同じstrict比較を適用し、末尾がN/missだけならpendingは最後の成功hitのままです。nohit・空read・k未満readはread_lenのみを持つ従来のdefault結果になります。
- 保持するのはcurrent/bestのVec<OrientedUnitig>と数個のhit copyです。破棄された全segmentのhit vectorを保持せず、Vecはcall終了時にdropされます。swap/clearで別segmentの要素が結果pathへ混ざる経路はありません。pathを選ぶ長さの単位は従来のcoalesced hit数であり、read spanへ変更されていません。

`placement_streaming_tests.rs` はcandidate source先頭のcfg(test) modに登録済みです。frozen_threadは旧hits収集を使い、pathだけでなく全offsetとread_lenも比較します。読み取ったfixtureにはstrict tie、N越しの同unitig hit、nohit、長read、ambiguous key、k32/33/63、reverse orientationが含まれます。これらのtestの実行成功をこのレビュー自身が再確認したわけではありません。

## 10 / fixed monotone quality ring

- 対象は1≤k≤63だけです。各pushでexpireした後の旧positionは `[start,index−1]` にあり、その数は高々k−1です。挿入後も要素数≤k≤63なので64slot ringのhead==tailを満杯と誤認しません。位置は順序を保ち、head/tailの `&63` とbackのwrapping_subは0/63境界でも同じdeque操作になります。
- 旧実装のback-pop→append→front-expireと、新実装のfront-expire→back-pop→appendは、有効positionの部分列について同じ結果です。expired要素はprefixであり、backの単調性判定から除いても有効suffixのpop条件を変えません。back qualityが新quality未満の場合だけ停止するため、同値plateauを捨てる旧 `>=` 条件も一致します。
- invalid baseでhead/tailを同時にclearし、次のpushでactive slotを上書きするためstale qualityは読みません。旧実装はinvalid後にk個のvalid塩基を待たず、global index>=kならsuffixのminを出す挙動です。この挙動を新実装も維持しています（`ANAAA`, k=3の明示fixtureもこの契約を確認しています）。qualityのsaturating Phred変換・60上限、None時40も同じです。
- quality長のerror判定はseq.len()<kのearly returnより前に維持されています。k=0とk>63は変更のないVecDeque fallbackを通ります。k=0の長さn+1のzero結果、短read/巨大kのearly return、wrong quality長の同じerror順・文言を新ringに巻き込んでいません。
- ringは固定サイズの関数内stack状態で、callを越すcacheや再帰保持はありません。返却output Vecは元と同じです。stackとheapの実測値、性能の採否は本レビューでは検証していません。

`quality_queue_tests.rs` はcandidate末尾のcfg(test) modに登録済みです。frozen旧bodyをexpectedとして、wrapを繰り返す長read、上昇/下降/plateau、invalid/lowercase/U、None/Some、k0..65/127/usize::MAX、wrong quality長、random caseを比較するsourceでした。

## 追加範囲の限界とsnapshot

08/10の候補を既存01–07へ適用した統合状態のsource、最終workspace checks、E2E、allocator/stackの実測は対象外です。rootで統合する際には、08のplacement test modと既存05のcanonical test modを両方残し、08/10それぞれの新規test fileもcommitへ含める必要があります。

| Candidate file / patch | Reviewed SHA-256 |
|---|---|
| `/tmp/mintx-perf-20261023/candidate-08/crates/mintx-evidence/src/lib.rs` | `6592141ef31ebb00a146838d8d18c7aa5f0f4b26a78ba538d7a430315d78cb9f` |
| `/tmp/mintx-perf-20261023/candidate-08/crates/mintx-evidence/src/placement_streaming_tests.rs` | `003679b2544446b2227cfbb27cfd5ee3eca818d149af710714405aa8fe4a8d6b` |
| `/opt/benchmark/user/repos/mintx/work/performance-ten-20261023/08-placement/placement-streaming.patch` | `18bafbec304906b90b87a525a9ce7c4eba3ab6e62ab0b84b85c7801ef805c68f` |
| `/tmp/mintx-perf-20261023/candidate-10/crates/mintx-kmer/src/lib.rs` | `f3812c0e956ac02c5d82e4e25b9c10c35991373aaae71dbce25ca73b2d0ee577` |
| `/tmp/mintx-perf-20261023/candidate-10/crates/mintx-kmer/src/quality_queue_tests.rs` | `f13574266fecf46525324e6d10292f6563faab39827fb0d63b92e2c54bb6a478` |
| `/opt/benchmark/user/repos/mintx/work/performance-ten-20261023/10-quality/candidate.patch` | `2ca439cb3489fc121e96ed0e30520b87c599197273b7b1afb8189599309531a9` |
