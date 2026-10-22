# 案09: EM abundance計算の作業配列再利用

判定は **採用見送り（2/5）**。allocation数は減りますが、速度上の利益を確認できませんでした。製品コードには適用していません。

## 試作と検証条件

`fit_abundances` のEMループ内の `next` 配列確保をループ外へ移し、各反復で `fill(0.0)`、更新後に `mem::swap` を使います。equivalence class構築、演算順序、50回という通常の反復数、early-break、競合pruneを変更しません。既存public APIも同じです。変更は専用コピーに限定しました。

基準commitは `cdae89a3aa56bc2cda92ac84e33de74808d9d3a1`。Mac arm64、Rust 1.99.1、同一release profile、balanced・8 threads、DRR016127固定100k paired readsです。warmupを各1回除外し、同一入力で交互順の3組を測定。自分たちのbuildと測定は共有flockで直列化しました。別のユーザーCPUジョブは継続しているため、小幅差を普遍的な効果と解釈しません。

## 実RNA全工程

| 指標 | 基準 | 試作 | 観測差 |
|---|---:|---:|---:|
| wall中央値 | 13.3861 s | 13.9896 s | **4.51%増** |
| wall範囲 | 13.0821–13.9051 s | 13.5519–14.1730 s | 重なりあり |
| RSS中央値 | 333,414,400 B | 334,577,664 B | 0.35%増、利益なし |
| abundance区間中央値 | 106 ms | 110 ms | 改善なし |

3組それぞれのwall変化は **+1.93%, +3.59%, +4.51%**。試作は全組で遅く、全工程の改善を示しませんでした。原因がこの変更だけであるという普遍的な遅化の主張もしません。

全8実行（warmup含む）のFASTA・confidence・tierファイルのSHA-256が一致しました。非時間report **177項目**も一致しています。

## EM kernel単体とallocation

EM arithmeticだけを取り出し、同じclasses・演算順序で比較しました。class構築は計測外です。固定synthetic matrixは1 classあたり1–4候補、support 1–19。100kのreportにあるcandidate数11,102とclass数14,893を参考にしたサイズであり、実際のcompatibility matrixを抽出したものではありません。native `rustc -O`、各kernel5呼び出し、warmup除外・交互7組。計測用global allocatorでallocation数も数えています。

| シナリオ | allocation/call 基準→試作 | 時間中央値 基準→試作（5 calls） | 短縮率 |
|---|---:|---:|---:|
| 11,102候補 / 14,893 classes / 50回 | 51→2 | 17.419→17.233 ms | 1.07% |
| 66,674候補 / 80,000 classes / 50回 | 51→2 | 120.348→119.539 ms | 0.67% |
| classesなし、最初の反復でbreak | 2→2 | 81.250→85.208 µs | −4.87% |
| 反復0回 | 1→2 | 22.625→24.666 µs | −9.02% |

通常サイズ・大サイズとも時間範囲が重なり、allocation削減が明確な速度改善へ結び付いたとは認めません。50反復の配列allocationが51→2になること自体は確認できました。反復0回では試作が不要な `n*8` byte配列を余分に確保します。通常50反復の最大同時配列数は旧・新とも2本です。

## 互換性とチェック

- 旧関数を固定referenceとして残し、empty transcripts、empty evidence（early-break）、混合compatible/incompatible classes、候補数0/1/5、反復0/1/2/50の24ケースでabundanceの `f64::to_bits()` とclass数が一致。
- 上記各ケースでprune threshold 0/1e-10/0.05を比較し、72組のprune件数・残存path・abundance bitsが一致。
- `cargo test --locked -p mintx-infer --all-targets`: **86 passed / 0 failed**。
- `cargo fmt --all -- --check`: 成功。
- 共通実RNA100k出力hash・非時間report値も一致。

100kに採用の根拠がないため、1M追加測定は省略しました。別生物・Linux・1Mへの一般化はしていません。

## 再現と証拠

専用ソースは `/tmp/mintx-perf-20261022/candidate-09`。baselineは同labの `baseline`。両方とも元commitのソースから同じtoolchainで構築しています。新しいclean copyには [candidate.patch](candidate.patch) を適用してください。[reproduce.sh](reproduce.sh) がbuild、影響テスト、単体、全工程の再実行コマンドをまとめています。toolchain・入力の場所は共通環境記録とharnessを参照します。

- [機械可読評価](result.json)、[実RNA raw](ab100k/raw.json)、[実RNA集計](ab100k/summary.json)、[組別比較](pairs.json)
- [単体 raw](micro-raw.json)、[単体集計](micro-summary.json)、[単体ソース](em_micro.rs)
- [非時間report比較](semantic-report-comparison.json)、[テストログ](tests.log)、[一次資料](sources.md)

この試作を採用可能とするには、不要なiter0 allocationを回避した上で、対象区間と全工程の両方で測定変動から分離する改善が必要です。現試作はその条件を満たしていません。
