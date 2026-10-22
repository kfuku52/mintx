# 案02: gzip展開backendのzlib-rs化

判定: **現行v2 balancedへの採用は見送り**。FASTQ reader単体は12.70%短縮したが、実RNA100kペアの全工程では改善を示せなかった。比較した3組すべてで候補の全工程wall timeが長く、中央値は5.07%増加した。これはこの共有ホスト上の観測値であり、他環境での普遍的な悪化を示すものではない。

## 仮説と最小試作

flate2 1.1.9のdefault backendであるminiz_oxide 0.8.9をzlib-rs 0.6.8に切り替え、繰り返し行うgzip入力の費用を減らす。rootとmintx-ioのCargo.tomlの2箇所を`default-features = false, features = ["zlib-rs"]`に変更した。flate2本体は1.1.9のまま維持し、Cargo.lockに新backendだけを追加した。原リポジトリの製品コードは変更していない。試作は`/tmp/mintx-perf-20261022/candidate-02`、適用可能な差分は[candidate.patch](candidate.patch)。

[flate2 1.1.9公式説明](https://docs.rs/flate2/1.1.9/flate2/)はbackend選択とMultiGzDecoderの複数member処理を説明している。[zlib-rs upstream](https://github.com/trifectatechfoundation/zlib-rs)もflate2 feature経由での利用を案内する。これらは候補の根拠であり、このリポジトリでの速度改善の証拠は以下の実測である。

## 実測

| 指標 | baseline | 候補 | 観測差 |
|---|---:|---:|---:|
| Reader、100k mate1を10回読む、wall中央値 | 1.088322 s | 0.950099 s | 12.70%短縮 |
| Readerのwall範囲、各5反復 | 1.073078–1.128864 s | 0.923585–1.043177 s | 範囲は非重複 |
| Reader peak RSS中央値 | 2,359,296 B | 2,408,448 B | +49,152 B |
| balanced全工程、100kペア、wall中央値 | 14.254514 s | 14.977670 s | 5.07%増加 |
| balanced全工程のwall範囲、各3反復 | 14.059152–14.705865 s | 14.609216–16.114033 s | 改善なし |
| balanced全工程peak RSS中央値 | 334,102,528 B | 333,463,552 B | −0.19%、改善主張せず |

Readerはbaseline先行の初期測定を行った後で候補を作成した。その後1回ずつwarmupし、AB/BAを交互に5組測定した。全工程は各1回warmup後、AB/BA交互3組、threads=8。重いbuildと計測は共有flockで直列化した。両全工程binaryは同じworkspace release設定（thin LTO、codegen-units=1、panic=abort）でビルドした。Reader probeは独立crateのdefault release設定で、probe内の両backendの設定は同じだが、製品全工程とは別の測定である。

全工程のinitial ingest中央値は672→656 msと小幅短縮したが、primary correction ingestは1680→2118 msなど他の段階が増加し、全工程の利益は得られなかった。段階間の差の原因は確定していない。[stage-medians.json](stage-medians.json)に全段階を保存した。

## 同等性と検証

- Readerの全12実行でrecords=1,000,000、bases=100,000,000、ID・配列・qualityを含むchecksumが一致。
- 全工程8実行でprimary FASTA、confidence TSV、全tier FASTAのSHA-256がすべて一致。primary FASTA SHA-256は`c5cafaf43398b78ed5ff4a14950fea1cac3e43ad2f4d35dee159e6375e8d2274`。
- timingを除くrun reportの177項目も全実行で一致。
- 単一gzip memberと連結memberの復号結果が一致し、truncationとCRC異常は両backendとも同じエラーで拒否。
- `cargo test --locked -p mintx-io -p mintx-v2 --all-targets`で**121 tests passed / 0 failed**。
- fresh root CLIとstandalone frontendの出力同等性、およびbaseline workspace/all-targets検査は親エージェントが確認。候補root CLIの全target検査とLinux/Windowsでの検査は未実施。

## 再現条件と証拠

基準commitは`cdae89a3aa56bc2cda92ac84e33de74808d9d3a1`。macOS Darwin 27 arm64、12 logical CPUs、64 GiB、rustc 1.99.1 (58cf8f9c3 2026-10-13)。入力はDRR016127の既存pilot100k gzipペア、実行コマンド・入力hash・binary hashは[ab100k/raw.json](ab100k/raw.json)に保存した。Readerのraw値は[micro-ab/raw.json](micro-ab/raw.json)、要約は[evaluation.json](evaluation.json)。[reproduce.sh](reproduce.sh)、[micro.py](micro.py)、[io_probe.rs](io_probe.rs)、共通harnessのコピーを添付した。再現scriptは同じlab checkoutとtoolchain配置を前提とする。

共有ホストでは別のユーザージョブが稼働しており、それらは停止していない。小幅なRSS差や段階ごとの時刻差に因果的な改善を帰属しない。1Mペアは未測定で、100k全工程に利益がないため追加しなかった。新backendの追加とunsafe Rustを含む依存への変更を正当化する全工程の利益がない。Reader主体の別用途・別platformで再検討する余地はあるが、今回のbalanced設定へは採用を勧めない。
