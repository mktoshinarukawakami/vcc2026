# nadig (Nadig et al. 2025, Nature Genetics — TRADE)

調査日: 2026-08-23

## ソースの確定(`configs/datasets.yaml` は DOI のみで URL 未確定だった)

論文 DOI (`10.1038/s41588-025-02169-3`) → PubMed ID 40259084 → GEO を検索し
**`GSE264667`** を特定(NCBI GEO esearch、`Nadig Jurkat HepG2 perturb-seq`
で一意にヒット)。`Series_overall_design` の記述
(“two large-scale pooled CRISPR screens ... in Jurkat and HepG2 cells”)が
`configs/datasets.yaml` の `cell_lines: [Jurkat, HepG2]` と一致。

Series 全体の supplementary file:
- `GSE264667_jurkat_raw_singlecell_01.h5ad`(9,366,490,264 bytes)
- `GSE264667_hepg2_raw_singlecell_01.h5ad`(5,614,460,941 bytes)
- `GSE264667_RAW.tar`(サンプルごとの生ファイル一式、未取得)

**→ `configs/datasets.yaml` の `sources` を GEO accession `GSE264667` に
更新すべき(現状は論文DOIのみでURLが空)。**

## 調査手法: リモート backed 読み込み(ダウンロード無し)

両ファイルとも 5.6〜9.4GB あり、「最小サブセット」の趣旨からフル取得は
避けた。`scripts/inspect_dataset.py` を `fsspec` の HTTP ファイルシステム経由
の remote 読み込みに対応させ(このタスクで実装)、**ファイルを一切ローカルに
保存せず** `.obs`/`.var`/`.X` の形状・列・カテゴリだけを HTTP Range リクエストで
取得した。R5 の「backed mode / chunk 読み」の精神をさらに徹底した形。

```
uv run python scripts/inspect_dataset.py \
  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE264nnn/GSE264667/suppl/GSE264667_jurkat_raw_singlecell_01.h5ad" \
  --skip-umi-stats
```

## 実出力(jurkat; hepg2 は列名・エンコーディングとも同一、遺伝子/細胞数のみ異なる)

```
--- .X ---
encoding: dense, shape=(262956, 8882), dtype=float32, 整数値(raw counts)

--- .obs ---
UMI_count: float32 — median = 10,160(jurkat, 全262,956細胞)
                      median = 15,641(hepg2, 全145,473細胞)
cell_barcode: 細胞数と同数 unique
gem_group: int, 55 unique(jurkat)/ — 10x GEM group(バッチ)
gene: 2,394 unique(jurkat) — target gene symbol。NTC = 'non-targeting'
gene_id: 2,392 unique — ここも symbol 相当の値(Ensembl ではない、
         紛らわしい列名。var 側の gene_id とは別物)
gene_transcript: guide 系統文字列。NTC は
                 '{n}_non-targeting_non-targeting_non-targeting'
mitopercent, z_gemgroup_UMI: QC指標
sgID_AB: dual guide ペア文字列(guide_id 候補列)
transcript: guide の P1/P2 バリアント種別

--- .var ---
gene_id: Ensembl ID(バージョンなし、例 'ENSG00000237491')
gene_name: symbol(要デコード。カテゴリカル)
chr/start/end/strand/length: ゲノム座標
mean/std/cv/fano/in_matrix: 著者計算済みQC統計、全遺伝子 in_matrix=True
class: 'gene_version{N}' という謎の値 — 意味不明、要問い合わせ or 無視
```

Replogle (2022) と全く同じ列構成・命名規則(`datasets.yaml` の notes 記載
「Replogle と同一ライブラリ設計」が obs/var レベルでも確認できた)。
→ **replogle 用のアダプタロジックをほぼそのまま再利用できる。**

## 実測統計

| cell_line | n_cells | median UMI/cell | 20k到達可否 |
|---|---|---|---|
| Jurkat | 262,956 | 10,160 | ❌ 不可 |
| HepG2 | 145,473 | 15,641 | ⚠️ 不可だが近い(要間引き設計の上限値として妥当) |

→ CLAUDE.md 深度テーブルの nadig 行「要確認」を上記の実測値で埋められる。

## アダプタ実装方針

1. **replogle アダプタと共通コードで実装可能**(obs列名が完全一致:
   `gene`, `gene_id`, `gene_transcript`, `sgID_AB`, `gem_group`, `UMI_count`)。
   `harmonize` 層の共通関数を切り出すことを検討。
2. `gene`(symbol)を target_gene の情報源にするが、内部表現は Ensembl 必須
   のため `var` 側の `gene_name → gene_id` 逆引きテーブルを作って変換する
   (obs 側に直接 Ensembl の target 列がない点に注意)。
3. `sgID_AB` を guide_id として使用。
4. NTC ラベルは `'non-targeting'`(小文字、変換不要)。
5. `gem_group` をバッチ軸として noise_model / kd_efficiency 計算に使う。
6. cell_line はファイル(jurkat/hepg2)から固定値として与える(obs 列には
   cell_line 情報がない — 1ファイル1株のため)。
7. `var/class` 列(`gene_version{N}`)の意味が不明。無視して問題ないと
   思われるが、Phase 3 実装前に一度 GEO の付随ドキュメント
   (`GSE264667_RAW.tar` 内のサンプル別メタデータ)を確認する余地あり。
