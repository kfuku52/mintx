# 案10 final bounded fastpath: independent integration review

2026-10-22。`7ffc716`の元実装に対し、凍結されたcandidate-10のproduction差分と`single_chunk_tests.rs`をread-only監査。**actionable correctness findingは検出しなかった。** 製品・試作ソースの編集、commit、重いbuild/test/測定は行っていない。

## 意味・境界

- 変更対象はcompact observation（k≤28）のbucket finishだけ。公開API、write format、k29–63の処理、上位finishのstats・sort・cleanupを維持する。
- `keep_temps=true`はmetadata容量計算もfastpathも使わず、元と同じchunk容量・spill/merge・`.agg`の内容と保持へ進む。
- サイズから求めた`floor(file_bytes/8)`はVec予約だけに使う。framed readは依然最大`max_records_in_memory`件を試みるので、0–7 byteだけのfileや、complete recordの後の1–7 byte tailがEOFとして隠れない。
- first chunkでEOFを確認した場合だけdirectを試す。full-cap chunkはretained scanを行わず旧spillへ進む。上限ちょうど、上限+1、多chunkは旧経路。empty bucketは元のempty出力。
- `fill_buf`は非emptyの場合に消費しないので、後続record/partial tailは旧framed readerが読む。open/metadata/read/EOF照合のエラーは`?`で伝播する。内部writerは上位finishでflush/drop済みのregular fileで、finish中の並行appendは正規producerには存在しない。
- `max_records_in_memory=0`、threads=0、buckets=0、無効kは既存public constructorの検査を維持。u64 file size→usize conversionが不可能な場合はconfigured chunk容量以内へ制限する。

## 集計の同一性

sorted packed observationのgroup keyは従来と同じ`bits=raw>>8`。同じdecoderでquality clampと独立anchor bitを取り出し、同じ型・同じ`saturating_add`でcount/quality_sum/anchor_countを集計する。count通常閾値とcount/mean-quality/anchorのrescue条件、f64変換と`count.max(1)`の除算、比較のinclusive境界は元のsingle aggregate＋merge経路と一致する。

first scanと出力scanは同じpure visitor・同じimmutable input/optionsを使う。first scanが成功したとき、2回目にemitする件数は正確にretainedとなるため、予約後のpushによる幾何的成長は不要。予算超過でfirst scanを中断した場合はoutputを使わず、元のspill経路が全groupを処理する。first scanの中断がSpectrumの出力を切り詰めることはない。飽和境界の巨大実入力をこのレビューで実行したわけではないが、元の整数演算と同一であることを確認した。

## メモリ予算

M=max_records_in_memory、I=input Vec capacity、S=size_of(KmerCount)とする。direct成功条件は、checkedな`B=M*8`と`I*8`から`L=floor((B-I*8)/S)`を求め、retained≤Lを確認すること。overflow/underflowやL=0ではdirectを使わない。outputのcapacityもL以下であることを確認し、成功時は`I*8 + output.capacity()*S <= M*8`となる。

予算はinitialized lenではなく実際のVec capacityで計算する。full inputと少ないslackでは余計なfull counting scanを避け、retainedがL+1に達した時点でscanを止める。サイズを基にinput予約を縮小したため、元の案10であった「旧M*8のinputを保持しながらoutputを追加する」形は防がれている。

この上限は**当該input/output Vecのlogical容量・要求量**の境界であり、allocatorの丸め/metadata、BufReader、他worker、channel、完成Spectrum、OS cacheを含む全process RSSの上限ではない。output allocation後のcapacity確認も含め、allocator内部の物理paddingを制御する設計ではない。RSS削減を主張せず、combined E2Eで別途測るという親の方針と整合する。

## Testsの評価

新testsは、旧frozen spillとの出力/`.agg` bytes比較、keep_temps両値、empty・上限前後・多chunk、全1–7 byte truncation tailを含む。quality/anchorの手計算期待値はM=64でdirect pathも通る。予算testはunique outputがちょうどfitする点と1件超過、spare input capacity、empty retained output、full inputの見送りを検査する。public counterはk=3/27/28/29/32/33/63と1/2threadsでkeep=true/falseのentries・観測数・invalid数・temporary_bytesを比較し、他encoded widthへの意図しない影響も見られる構成。

testsの実行結果やCPU/RSSの数値は元担当・親のrun evidenceによる。この追加レビューでは再測定していない。

## Frozen source fingerprints

- `lib.rs`: `19fd701aac13300142f78d8a77d45c63066339fa00a4536de896fb6464f9f5b9`
- `single_chunk_tests.rs`: `0141ae5936c2ae98a824ff9a7bd196c1beb7c99512d547ffb3f13f9fcc5925b8`

これらのsnapshot以降に行われる変更はこのレビューの対象外。
