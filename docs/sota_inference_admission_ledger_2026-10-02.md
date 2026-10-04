# AT2 の候補選外と全適合証拠の監査

実験証拠の `work/`・machine-absolute pathはGit管理対象外のローカル／QNAP記録を指す。GitHubには元証拠を同梱していない。[保管先と現在の状態](sota_publication_status_2026-10-04.md)を参照。

AT2G37180.1 の旧 1,103 bp core は、raw-gap の保存済み完全コンポーネント再現で候補に生成され、支持・リスク・被覆・長さの条件も通過した。選外の直接原因は、適格順位 17,505 がコンポーネント上限 16,384 を超えたことだった。全現クラスの適合証拠を調べると生成元以外にも支持はあるが、すべて他の候補と共有されていた。単純な「未説明クラス／フェーズの予約」には、この core を追加で確保する根拠がない。

## 固定条件と再現の範囲

- 原実行は `work/sota-20261002/v6-loss-stage-trace/runs/20261002T145339Z-f905079b0d/execution.json`。実 FASTQ 走査はこの共有走査一回だけで、以後の追加走査はゼロ。
- 今回の実行は `work/sota-20261002/inference-compatible-admission-audit/runs/20261002T163021Z-raw_gap-564f2efdb9/execution.json`。保存済み raw-gap の Class・pair links・ambiguous links・stats・20 個の正確な options・mask を復元した。
- 3 完全物理コンポーネントを保持する元のスコープに、164,536 現 Class、60,278 baseline paths、固定条件を通過する 88,294 alternatives が含まれる。候補数上限・候補生成・支持メタデータ・順位・選択は変更していない。
- 原 selector の全 ordered path、R/P/L、flags、confidence bits を照合。全 stage counts と追加監査行を除く元 stage rows の SHA は元走査と完全一致した。
- 出力は 114,422,945 bytes で 256 MiB 未満。22,174,312 pool tokens、62,292,834 rarest-posting checks、45,331,637 compatibility edges は明示した上限内。これらは完了性の監査であり、性能比較ではない。

固定 binary SHA256 は `a2764953d0b4031b269953eed3ebf4f11b530b04b1184e4e653a70fa508aaa4e`、新 work-only shadow source SHA256 は `09c7b05e86cda58e5d596ab0183624bf04d60b81be5be222b7eef28e9f4fcfb7`、plan SHA256 は `5c5155d8cab7312d81b6fed965cb576f35b1e94e3fe8d3225eda74b6a930cb2b`。入力 GFA/cache と旧 source の SHA は execution/preparation に記録し、読み込み前に照合した。production source と旧 observer/cache は変更していない。

これは serialized GFA（mean coverage は小数 3 桁）からの完全コンポーネント stage 再現である。正式な全体 EM・競合 prune・末端 extension は再現しておらず、値は null/unknown を維持する。旧 exact core の消失と正式 bi90 の参照集合の消失は別の観測である。

## 全適合証拠と生成元の支持

互換性は frozen `compatible_paths` / `contains_path` と同じ、Class の全 oriented path またはその逆相補が候補に連続して含まれる条件を使った。同じ Class は、同じ候補に繰り返し出現しても一回だけ加算する。

| AT2 exact core の量 | reads | pairs | long | R + 2P + 4L |
|---|---:|---:|---:|---:|
| inherited nomination metadata | 3 | 15 | 0 | 33 |
| 適合する全 80 current Class の共有合計 | 86 | 202 | 0 | 490 |
| 全互換 pool へ均等配分した量 | 3.438698 | 11.290685 | 0 | 26.020069 |

core と証拠を共有する distinct competitor は 70 paths（baseline 27、固定条件を通過した alternative 43）。一つの Class に適合する候補は 8–61、中央値 25 だった。core だけに適合する Class はゼロ。80 Class 全部が長さ条件を通過する baseline、現在の選択 pool の両方で説明される。

均等配分は、Class の各 R/P/L を全互換候補数で割る診断仮説である。全 pool の配分合計は covered Class の R/P/L と浮動小数誤差以内で一致した。shared 合計 490 を候補固有の独立票と呼ぶことも、uniform fraction を本番の global EM と呼ぶこともできない。raw physical full-FR certificate は測定しておらず null。

## フェーズ予約が空振りになる範囲

同じ current Class の中で、incoming merge の観測 predecessor と outgoing fork の観測 successor の両方が存在し、両者を結ぶ連続区間を phase とした。区間内の junctions を省かず、同一 phase の Class 支持を集約して既存の最小重み 2 を適用する。singleton/common exon や片側 discriminator が未観測の Class は phase を作らない。

完全スコープの資格を満たす 99,289 phase groups は、長さ選別前の baseline ですべて説明された。min_len 100 以上の baseline に限ると 1,171 groups が未説明、現 selected length-qualified pool でも 1,167 が未説明だった。この全体例外を AT2 の新枠要求と混同しない。

AT2 旧 core を生成した現残存 seed は 12 Class（R18/P39）。うち 6 Class が 5 distinct qualifying phase groups を持ち、5 groups 全部が長さ条件を満たす baseline と現在の選択 pool で説明されていた。残る 6 Class は両 discriminator を持たない。core と適合する全 Class 由来の distinct qualifying phases 27 も、長さ条件を満たす baseline で全部説明される。

したがって current-Class／phase の単純 coverage を予約理由にして、この旧 full path に枠を要求しない。異なる局所 Class の接続だけから full transcript の長距離位相を証明したことにはならない。

これは、同じ seed の少数 extension beam 内で観測 phase が失われるかという問いとは別である。独立担当の `work/sota-20261002/inference-beam-phase-audit/audit.json` は、AT3 の kept4 が現 Class の P3 phase を説明せず、実 rank5 の旧 core だけが説明する局所差を記録した。global baseline の coverage が存在しても、特定 seed の beam 内の phase 新規性は消えない。この局所観測を AT2 の global admission 予約の根拠には流用しない。

## 上限の境界と次の反実仮想

元 core は sort rank 18,205、eligible rank 17,505、objective `2705.641394204382`。コンポーネントで最後に選ばれた候補の objective は `2852.312818901271` だった。候補の span・bottleneck・risk を固定し、support 項だけを置き換えると、shared all-compatible 合計では `4301.689447502285`、uniform full-pool fraction では `2568.289554866916` になる。

これは core 単体の計算である。他候補の objective も同時に変える complete re-ranking はまだ行っていないため、新順位や新 cutoff は不明。shared 合計による救済や uniform による排除を、この単体値から断定しない。

次の work-only 実験は、元の full pool・全条件・メタデータ・順位規則を保持し、admission 上限だけ 16,384 → 32,768 とする。コンポーネントごとに旧 selected の prefix が全メタデータ／bytes で一致することを確認し、追加 selected の risk/support/span と旧 core の観測位置を記録する。新候補方式、参照入力、FA union、閾値低下、追加 raw 走査は使わない。EM・末端 extension・chimera・正式品質は未測定のままとする。

## 成果物と検証

- `work/sota-20261002/v6-at2-compatible-admission-ledger.json`: exact canonical sequence AND path を照合した core、全 80 compatible Class、共有度、uniform 配分、旧 seed phase、cutoff と provenance。
- `work/sota-20261002/inference-compatible-admission-audit/{plan,preparation,checks,freeze}.json`: bounds、source/binary、完了性と元 selector の一致。
- `work/sota-20261002/compatible_admission_audit_append.rs`: frozen matching を使う work-only 計測。
- native 13 fixtures（ledger 7、元 stage 3、cache/budget 3）、Python runner 4、posthoc ledger 4 が pass。locked/offline release build が成功。

診断用の旧出力 sequence／参照 ID は posthoc の照合・ログのラベルに限る。production の生成・順位・条件には渡していない。graph-consensus と raw の差を verified sequencing error と呼ばず、corrected path を raw full-FR certificate と呼ばない。
