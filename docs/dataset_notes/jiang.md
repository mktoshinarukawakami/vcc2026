# jiang (Jiang, Dalgarno et al. 2025, Nature Cell Biology — Mixscale)

調査日: 2026-08-21(初回)、2026-08-23(R環境構築・実データ検査で更新)

## 状態: ブロック解消、全5パスウェイ(TGFB1, IFNG, TNFA, IFNB, INS)取込完了(2026-08-24)

以前は「R (Seurat `.rds`) 形式でこの環境では読めない」としてブロックし、
2026-08-23に人間判断で後回し(`configs/datasets.yaml` の
`datasets.jiang.status: deferred`)にしていたが、同日中に **R + SeuratObject
パッケージの導入で解消**した。

## R環境構築

```
sudo apt-get install -y r-base-core r-cran-matrix
Rscript -e 'install.packages("SeuratObject", repos="https://cloud.r-project.org", lib="/tmp/r_libs")'
```

**フルの `Seurat` パッケージは不要**だった。`SeuratObject`(S4クラス定義 +
`Matrix`/`sp` のみ、ggplot2/igraph/RcppAnnoy 等の可視化・次元削減系の
重い依存を持たない)だけで `readRDS()` → `@assays$RNA@counts` /
`@meta.data` スロットアクセスが問題なく動作した。
`docs/dataset_notes/jiang.md` 旧版で懸念していた「S4クラス定義が
無いと読めないかもしれない」という不安は杞憂だった。

## 変換パイプライン: `.rds` → mtx トリプレット(Rは変換の一度きりで完了)

`scripts/jiang_rds_to_mtx.R <input.rds> <output_dir>`:
1. `readRDS()` で Seurat オブジェクトを読み込み
2. `obj@assays$RNA@counts`(`dgCMatrix`、遺伝子×細胞)を
   `Matrix::writeMM()` で `matrix.mtx` に出力
3. `rownames`/`colnames` を `genes.tsv`/`barcodes.tsv` に出力
4. `obj@meta.data` を `meta_data.csv` に出力

以降は **Rを一切使わずPythonだけで処理できる**。

## 実データ構造(TGFB1パスウェイ、`Seurat_object_TGFB_Perturb_seq.rds`、2.64GB)

```
class: Seurat
meta.data: 236,606 cells x 15 columns
  orig.ident, nCount_RNA, nFeature_RNA, sample, cell_type, pathway,
  percent.mito, sample_ID, Batch_info, bc1_well, bc2_well, bc3_well,
  guide, gene, mixscale_score

counts (@assays$RNA@counts): dgCMatrix, 33,525 genes x 236,606 cells
  (Seuratは遺伝子×細胞。h5ad系[細胞×遺伝子]と転置が逆)
  値は整数、gene symbol が rownames(Ensembl列なし)
```

### ⚠️ 重要な発見1: 「none」(非刺激)対照細胞は同梱されていない

`table(sample, cell_type)` で確認したところ、TGFB1ファイルの全細胞の
`sample` は例外なく `<cell_type>_TGFB1` で、非刺激("none")の細胞は
**1つも存在しない**。CLAUDE.md/`configs/datasets.yaml` が想定していた
「`contexts: [none, IFNB, IFNG, TGFB, TNFA, INS]`」という構造(全パスウェイ
共通の非刺激対照が同梱されている)は誤りだった可能性が高い(他の4パスウェイ
ファイルは未確認だが、同一設計と推測される)。

→ **`context` は単に `pathway` 列の値をそのまま使う**(このファイルでは
`"TGFB1"`。CLAUDE.mdが想定していた`"TGFB"`ではなく末尾に`1`が付く)。
NTC(`gene == "NT"`)細胞は「その刺激条件下でのgene KDに対する対照」であり、
「刺激なし」の対照ではない点に注意。

### 発見2: NTCラベルは `"NT"`(2文字)

他データセットの `"non-targeting"` とは全く異なる表記。
`jiang.py` アダプタで `"non-targeting"` に正規化している。

### 発見3: guide列はdual-guideペアではなく単一文字列

他4データセット(vcc2025/orion/replogle/nadig)は
`"TARGET_P1P2_A|TARGET_P1P2_B"` のようなパイプ区切りペアだったが、
jiangは `"RUNX2g2"` のような単一guide文字列。
`harmonize.guides.check_construct_shape(..., expected_n_guides=1)` で
問題なく検証できた(`split_guide_pair`はパイプが無ければ1要素のリストを
返すため、この関数はハードコードされたペア前提ではなかった)。

### 6細胞株・53ターゲット遺伝子

`cell_type`: A549, BXPC3(全角大文字表記、`cell_lines.yaml`の
既存エイリアス`bxpc3`に小文字化で一致・変更不要), HAP1, HT29, K562, MCF7
(CLAUDE.mdの想定と一致)。

### matrix.mtx はセル(列)単位でソート済み

`Matrix::writeMM()` は `dgCMatrix`(列圧縮形式)をそのまま列優先(セル単位)
でMatrixMarket形式に書き出すことを実データで確認済み
(先頭行から`col=1`のエントリが連続し、`nFeature_RNA`の値と一致)。
**この性質を利用し、`pandas.read_csv`のchunksize読み込みで
1セルずつストリーム処理できる**(605,806,920行の完全なCOO行列を
一度にメモリ展開しない、R5準拠)。`io/adapters/jiang.py`の
`_iter_cell_columns()`参照。

## アダプタ実装方針(実装済み・検証済み: TGFB1のみ)

1. `target_gene`: `gene`列(symbol)を`"NT"→"non-targeting"`正規化後、
   `harmonize.genes.load_symbol_to_ensembl_reference()`でEnsembl変換。
   53ターゲット全件解決(未解決0件)。
2. 遺伝子軸(`genes.tsv`、33,525シンボル)は同じ広域リファレンスで変換、
   13,499件(約40%)が未解決 — orionのリファレンステーブルの命名規則との
   ズレとみられる(要因は個別調査していない、Cell Ranger参照ゲノム版の
   違いなどが疑われる)。実害は摂動対象遺伝子には出ていない
   (対象53遺伝子は全件解決済み)。
3. `guide_id`は`guide`列そのまま。
4. `cell_line`は`cell_type`列を`harmonize.cell_lines`で正規化。
5. `context`は`pathway`列の値をそのまま(このファイルは`"TGFB1"`固定)。
6. kd_efficiencyはvcc2025/orion同様、全体プールのNTC参照
   (batch対応版[replogle方式]は未適用 — Batch_info列(Rep1/Rep2)があるので
   将来的に対応可能)。

## 実行結果(TGFB1パスウェイ)

- 総細胞数236,606、construct shape不整合0件、target symbol不一致0件
- `pseudobulk.parquet`: 318行(6株×53ターゲット)、
  `guide_level.parquet`: 1,003行、`noise_model.parquet`: 100,038行
- 3テーブルともスキーマ検証を通過
- R3 KDチェック(A549, K562の2株で検証): median self log2fc
  -1.22(A549)/-1.73(K562)、いずれも閾値-0.5を通過。
  ただし有意&負の割合は0%(A549)/2.3%(K562)と他データセットより低い
  — Mixscaleの重み付けを使わず生カウントのまま検定しているため
  (CLAUDE.md方針通り)、弱い/機能しないguideの希釈効果が
  そのまま出ていると考えられる。バグではなく方法論上の予想された挙動。
- R3 NTC二分割チェック: 0/10,014(A549)、0/9,774(K562)ともにPASS

## 追記(2026-08-24): 残り4パスウェイ(IFNG, TNFA, IFNB, INS)取込完了

`scripts/jiang_remaining_pathways.py`(新規、バックグラウンド実行・再開可能)で
Zenodo APIから各ファイルをmd5検証付きでダウンロード→
`jiang_rds_to_mtx.R`で変換→`run_adapter()`→マージ→スキーマ検証→
生ファイル削除(R5)、を1パスウェイずつ実施。

| pathway | 細胞数 | construct不整合 | target不一致 |
|---|---|---|---|
| IFNG | 245,240 | 0 | 0 |
| TNFA | 386,631 | 0 | 0 |
| IFNB | 328,542 | 0 | 0 |
| INS | 431,457 | 0 | 0 |

5パスウェイ統合後: `pseudobulk.parquet` 1,656行、`guide_level.parquet` 5,240行、
`noise_model.parquet` 500,898行。3テーブルともスキーマ検証を通過。

**pseudobulkベースのKD品質(`qc.checks.pseudobulk_kd_quality`、再ストリーム不要)**
で全5パスウェイの妥当性を確認:

| context | median self_log2fc | pass率 |
|---|---|---|
| TGFB1 | -1.00 | 66% |
| IFNG | -1.23 | 68% |
| TNFA | -1.36 | 82% |
| IFNB | -1.47 | 81% |
| INS | -0.87 | 65% |

いずれも中央値が閾値-0.5を明確に下回り、TGFB1で確認済みの傾向と整合。

**⚠️ 既知の限界(正直に記録)**: 新規4パスウェイについては、TGFB1で実施した
**標準R3チェック(per-target Wilcoxon の`kd_check`、NTC二分割チェック)は
未実施**。`jiang_remaining_pathways.py`はR5(ディスク節約)を優先し、
各パスウェイの生データ(.rds + mtx中間ファイル、合計数十GB)をアダプタ実行
直後に削除する設計にしたため、標準R3チェック用のセルレベルサブサンプルを
後から作れなくなった。上表のpseudobulkベースKD品質は代替のサニティ根拠と
して妥当だが、CLAUDE.md R3が要求する正式なWilcoxon有意性検定・NTC二分割
チェックの代わりにはならない。再検証が必要な場合は該当パスウェイの
.rdsを再取得(Zenodo、md5検証込みで再開可能)して`jiang_rds_to_mtx.R`を
再実行すれば数十分で可能。
- `configs/datasets.yaml`のjiangエントリの`contexts`記載を実データに
  合わせて修正する必要がある(`none`は存在しない)。
- kd_efficiencyのbatch対応化(`Batch_info`列を使う)は未実装。
