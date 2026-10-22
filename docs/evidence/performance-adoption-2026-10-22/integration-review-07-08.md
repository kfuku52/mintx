# 07・08 integration correctness / historical evidence review

2026-10-22。基準`7ffc716`に対してread-onlyでレビュー。07は`ac76499`、08はレビュー中にcommitされた`16cd146`。終了時HEADは`16cd14689f419e85d07f1fcb39cc8e81b5d53863`。製品コード不具合のactionable findingはなし。ソース変更・commit・重い検査は実行していない。

## Archive前に直すfinding

1. **[P2] historical QAと現在の採用状態を区別する。** `docs/performance_ten_proposals_2026-10-22.md:3–5`の「標準採用0件」「製品ソース未適用」、evidence `README.md:3,15`のunapplied説明、`environment.json`のno production integration、`final-qa.json:132`の`product_source_unchanged=true`は、今回の07・08統合後のmain状態を表すものではない。これらをhistorical pre-integration snapshotとして明示し、最新integration報告へリンクする。元runのraw値は書き換えない。07節のinvalid-k/empty-unitig修正待ちという記述もhistorical時点の話で、現コードではguardと境界テストが追加済み。
2. **[P2] 保存漏れで2つの証拠リンクが切れている。** `evidence/cross-review-methodology.md`が参照する`cross-review-methodology-data.json`、`06-correction-scratch/report.md`が参照する`micro-raw.jsonl`がarchiveにない。元`work/performance-ten-20261022/`には9.1KB/1.7KBの原本がある。正しい原本を追加するか実在する証拠へリンクし、manifestを再生成する。

両findingは親へ即時通知済み。以下のarchive検査値は修正前snapshotに対するもの。

## Production correctness

- **07:** `k in 1..=63`で、valid basesのみをdecodeするpacked unitigの`len>=k`に対し`len-k+1`をchecked sumする。short/empty unitigのunderflow・架空windowを避け、k=0とk>MAX_Kはcapacity=0として既存iteratorの挙動を変えない。公開署名、挿入・sort・duplicate-collapse・slot構築の順序、offset/strand metadataは同じ。checked overflowは新たな無言のwrapを作らない。新testsはnarrow/wide、ambiguous duplicate、short/empty、0/64/usize::MAXのOk/panic境界を旧unreserved経路と比較している。比較するtables/slotsは実出力を左右するため、単なる内部実装の鏡ではない。
- **08:** n=transcript length、M=fragment boundとすると、prefixのsliceが含む開始位置は`0..=min(n-k,M)`、suffix開始位置は`max(n-k-M,0)..=n-k`。元のinclusive述語に一致し、M+kのsaturating overflow、M=0/usize::MAX、短いmate/transcriptも維持する。sample選択、offset dedup、min_matches（0を含む）の数え方は同じ。新testsは境界ちょうど/直外、反復配列、複数k、短配列、巨大Mをfrozen full-scanと比較し、off-by-oneや非saturating加算への回帰を捕まえられる。private関数のk=0に新しい契約は導入していない。

## Archive integrity / scope

修正前は216 files / 1,867,691 bytes。manifestの215 entriesは全SHA-256一致、missing/mismatch=0。自己manifestのみ非収載で正常。上記2件以外のMarkdown相対リンク欠落は検出していない。raw reads、assembly FASTA、binary、target、pycache、無関係の画像/PPTXは入っていない。26個の.logは当該build/test/fmtの記録で関連範囲。private-key/GitHub-token/AWS-access-key/OpenAI-keyの強パターン検出は0件。元ホストの絶対path・unameはREADMEで再現条件として明示済み。

## Reviewed source SHA-256

- `crates/mintx-evidence/src/lib.rs`: `04adb915e7d1194235ce78c848df4489106968ffe6444559b3d24e5157be4c4e`
- `crates/mintx-v2/src/lib.rs`: `1e55cd50f39d6093d0d3585b3616483437e805c77f93e132cad9daf67e014f30`
