# 案07: TerminalEndIndex の narrow key

採用候補。k <= 32 の terminal key を `Vec<u64>` に格納し、k >= 33 は `Vec<u128>` を維持する。公開 API、保存形式は変更しない。親タスクで最終 E2E 比較後に採否を決定する。

## 実装と意味の保持

- 基準: `beee8d98e0fc83807243b20e7345155dbfc2ebc1`。独立 `/tmp/mintx-perf-20261023/candidate-07` でのみ実装。本体編集、commit はしていない。
- raw 収集・sort は旧 `(u128, IndexedEnd)` をそのまま維持した。tuple の型変更により同値 key 内の unstable sort 順序が変わるリスクを避けた。narrow 化するのは完成後の key vector のみ。
- key enum の分岐を lookup の probe loop 外に置いた。narrow lookup の入力変換には `u64::try_from` を使う。u64 域外の入力を切り詰めて既存 key に alias させない。
- `Default` は旧 wide 空 key を維持し、private helper の k=0/1/2/64/65/200、mask 長不正、非 ACGT、未構築 default lookup の振る舞いを frozen oracle と比較した。
- frozen 基準実装との比較は k=3/27/31/32/33/63、空、全選択/無選択/交互/3分の1の選択、同一 transcript の重複、high bit、u64 域外、u128::MAX を含む。key 値・ranges・ends の順序・slots・mask・lookup 結果を完全比較する。

## 測定方法

`make_micro.py` が baseline と candidate の実際の index 定義と hash を抽出して単一 release Rust probe に入れる。InferenceResult/Transcript は sequence だけの最小 fixture 型であり、実際の全パイプラインの速度を測定したものではない。fixture の構築時間は対象から除外する。

deterministic xorshift（seed 17）で 2k+12 bp の transcript を作る。lookup は各 transcript の prefix、suffix、および prefix XOR 0xDEADBEEF（主に miss）を繰り返し、合計約600万 query/run。high-bit 不正入力の早期 return は CPU benchmark に含めず、正しさの test だけで検証する。unique 20万件を k27/32/33/63、4重 duplicate 20万件、10% selected 20万件、unique 2万件の7ケース。各 mode warmup 1回、交互7組。全 heavy command は `run_locked.py` により他 mintx agent の heavy command と直列化する。外部ユーザー負荷は制御していない。

CPU は process `clock()` の差、wall は `Instant` の差。完成 heap は vector の capacity × element size の合計。構築 peak は global allocator による live requested bytes の論理 peak（fixture 開始時の live bytes を控除）。realloc は新旧の requested size 差で数えるため、allocator 内部の一時二重領域、metadata、fragmentation は含まない。RSS は `/usr/bin/time -l` で fixture を含む process 全体の参考値。key enum による小さな struct 自体の拡大は heap payload 指標の対象外。

`micro-raw.json`、`micro-summary.json` と `environment.json` に全測定と probe/source の SHA256 を保存する。`summarize.py` は iteration ごとの paired 変化と勝敗数も計算する。

## 結果

初回 micro では narrow k27/32 lookup CPU が -25.34%/-10.40%、完成 heap が -14.29% だった一方、wide k33/63 lookup CPU が +9.04%/+16.67% となった。特に k63 は paired 中央値 +16.56%、7組中6組で candidate が遅く、RAM 利益で相殺せず採用を保留した。

symbol 確認で baseline::bench だけが out-of-line、candidate::bench は main に inline されており、比較 wrapper の compiler context が非対称だった。production を変更せず、両 bench wrapper に同じ `#[inline(never)]` を指定して1回だけ再検証する。再検証で wide 退行が残れば本案は見送る。初回 source/raw/summary/environment は `initial/` に保持する。

同一 wrapper 再検証は全7ケース・各mode warmup 1回+交互7組を完了した。以下は各modeの中央値の変化（負値が改善）。

| ケース | build CPU | lookup CPU | lookup wall | 完成 heap | 構築 logical peak |
|---|---:|---:|---:|---:|---:|
| narrow27 | -0.16% | -18.67% | -20.20% | -14.29% | -9.95% |
| narrow32 | -1.82% | -19.05% | -19.35% | -14.29% | -9.95% |
| wide33 | -0.03% | +2.05% | +2.92% | +0.00% | +0.00% |
| wide63 | -0.67% | -10.48% | -11.00% | +0.00% | +0.00% |
| duplicate27 | -0.87% | -17.44% | -17.02% | -7.69% | -3.97% |
| selected27 | -1.58% | -0.03% | -0.08% | -15.38% | -11.18% |
| small27 | +1.89% | -6.87% | -7.00% | -15.38% | -11.18% |

k27 unique 20万件の完成 heap は 29,360,128 → 25,165,824 bytes、構築 logical peak は 42,160,128 → 37,965,824 bytes。k32も同じ。narrow の memory 削減は全ケースで確定し、key buffer 自体は半分になる。heap 全体の削減率は range/end/slot の割合に依存する。RSS は k27 -4.32%、k32 -6.81%、wide k33 +0.04%、wide k63 0.00% だったが、allocator/page/fixture を含む参考値に留める。

k63 の初回 +16.67% は再現せず、対称 wrapper では -10.48%（paired -7.11%、速い5/7組）。k33 は +2.05%（paired +2.05%、速い3/7組、pair変化 -11.43..+11.78%）でありCPU優劣は不確定。wide は key の保存幅を変えていないため、このデータから速度改善を主張しない。初回と再検証の符号反転は compiler context/host 変動の影響を示し、単一 micro の wide 速度だけで採用を確定しない。

narrow lookup は k27/k32、duplicates、small の各ケースで改善傾向が繰り返された。selected27 はほぼ同等。small27 の build CPU は +1.89% だが約8msの測定であり、lookup を含む全パイプラインへの影響はこの micro からは分からない。

production patch は初回から変更していない。RAM の利益がある採用候補として親へ渡すが、最終採用前に full pipeline E2E で narrow と wide の出力一致・CPU 無退行を確認する。wide の CPU 退行が実際の caller でも残るなら採用しない。追加の実装 refinement は行っていない。

## 検証

- `cargo test --locked -p mintx-v2 terminal_end_index_tests --lib`: 2件 pass。
- `cargo test --locked -p mintx-v2 --all-targets`: 121件 pass（lib 105 + main 5 + count-target-pairs 11）。
- `cargo build --locked --release -p mintx-v2 --bins`: pass。
- `cargo fmt --all -- --check`: pass。
- `cargo test --locked --release -p mintx-v2 terminal_end_index_tests --lib`: 2件 pass。
- `git apply --check terminal-keys.patch` against baseline: pass。
- 全 workspace checks と full assembly E2E は親タスクで統合後に実施する。

candidate binary: `/tmp/mintx-perf-20261023/candidate-07/target/release/mintx-v2`。
SHA256: `a7563a7148b7572b8fad4aa285cb714c0383202e3a989fa70dd7d9dbfe8cd241`。

## 再現

```sh
python3 work/performance-ten-20261023/07-terminal/make_micro.py
python3 work/performance-ten-20261023/run_locked.py rustc --edition=2021 -O work/performance-ten-20261023/07-terminal/terminal_micro.rs -o /tmp/mintx-perf-20261023/terminal07-micro
python3 work/performance-ten-20261023/07-terminal/micro.py
python3 work/performance-ten-20261023/07-terminal/summarize.py
```

`terminal-keys.patch` が production と専用 test の差分、`source-manifest.json` が変更ファイルの hash、`checks.json` が check 一覧。
