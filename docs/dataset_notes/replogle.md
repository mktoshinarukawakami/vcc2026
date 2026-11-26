# replogle (Replogle et al. 2022, Cell)

調査日: 2026-08-23

## 取得したファイル

`data/raw/replogle/k562_essential_control_de.h5ad`(4,948,575,138 bytes)
取得元: CZI Virtual Cell Models ポータルが公開している再処理済みミラー
(`https://cz-benchmarks-data.s3.amazonaws.com/datasets/v1/perturb/single_cell/replogle_k562_essential_perturbpredict_de_results_control_cells.h5ad`,
`configs/datasets.yaml` の `sources[1]` (czi) に対応)。
ページ内テキストに "The original data file (`K562_essential_raw_singlecell_01.h5ad`)
was downloaded in H5ad format from" figshare
(`https://plus.figshare.com/articles/dataset/.../20029387`) との記載あり
→ `datasets.yaml` の figshare ソース記載と整合。

⚠️ figshare (`plus.figshare.com`) への直接 `curl` アクセスは AWS WAF の
チャレンジページ (`202`, `x-amzn-waf-action: challenge`) にブロックされる。
CZI ミラー経由でのアクセスは成功したので、**Phase 2 のダウンロードは
CZI ソースを優先すること**(datasets.yaml の記載順を figshare→czi から
czi→figshare に入れ替えることを推奨)。

**ファイル名は "control_cells" だが、実際には非対照(摂動)細胞も含む
K562 essential パネル全体(2,058ターゲット分)+ 各ターゲットに紐づく
マッチ対照細胞IDリスト + 著者計算済みDE結果、を1ファイルに同梱したもの。**

## `scripts/inspect_dataset.py` 実出力(抜粋)

```
--- .X ---
encoding: dense, shape=(310385, 8563), dtype=float32, 整数値

--- .obs ---
UMI_count: float32, 実測中央値 13,396(下記参照)
cell_barcode: 310,385 unique
condition: 2,058 unique — Ensembl ID('ENSG...')。NTC 値は 'non-targeting'
condition_name: 2,058 unique — gene symbol。NTC 値は 'non-targeting'
core_adjusted_UMI_count, core_scale_factor: バッチ補正後UMI(著者計算値)
gem_group: 48 unique — 10x GEM group(バッチ相当)
gene_transcript: guide 系統文字列(例 '5449_NAF1_P1P2_ENSG00000145414')
                 NTC は '{id}_non-targeting_non-targeting_non-targeting'
mitopercent, z_gemgroup_UMI: QC指標
sgID_AB: dual guide ペア文字列(例 'NAF1_+_164087918.23-P1P2|NAF1_-_...')
         → guide_id 候補列

--- .var ---
gene: gene symbol、gene_id: Ensembl ID(バージョンなし)、8,563遺伝子
chr/start/end/strand/length: ゲノム座標(参照版は要確認、GRCh38系と推定)
mean/std/cv/fano/in_matrix: 著者側で計算済みQC統計(全遺伝子 in_matrix=True)

--- .uns ---
control_cells_ids: グループ、2,058メンバー(ターゲットごとに、その検定で
                    使われた対照細胞IDリストを保持)
de_results_t_test, de_results_wilcoxon: **著者計算済みDE結果テーブル**
    (encoding-type='dataframe', 20,793,007 行 =
     約2,058ターゲット × ~10,000遺伝子オーダー)
    列: gene_id, condition/condition_name, score, logfoldchange, pval, pval_adj
```

**これは Phase 4/5 で極めて有用**: 自前(cell_eval2)で再計算した DE と、
著者オリジナルの Wilcoxon 結果を直接突き合わせる交差検証データとして使える
(完全一致は期待できない — 手続きの細部が CLAUDE.md のレシピと同一とは限らない
ため、「オーダーが合うか」の確認用)。

## 実測統計

- median UMI/cell(`obs.UMI_count` 直接読み): **13,396**
  (`X` 列和からの概算も 13,235 で近似一致。datasets.yaml 記載の 11,500 より
  やや高いが、これは essential パネル + CZI 再処理版であり、元の GWPS 全体
  とは母集団が異なる可能性がある。**→ 20k UMI 到達は依然として不可(R 深度
  テーブルの `can_reach_20k_umi: false` は維持で妥当)**
- median 検出遺伝子数/cell: 3,626(20,000細胞サンプリング)
- NTC ラベル表記は `'non-targeting'`(小文字、CLAUDE.md契約と一致・変換不要)

## アダプタ実装方針

1. `condition_name`(gene symbol)を `target_gene` の情報源とする。
   `condition`(Ensembl ID)と重複しているので、内部表現には `condition`
   (Ensembl)をそのまま使うのが CLAUDE.md の「内部表現は Ensembl」方針と
   一致し変換コストが最小。
2. `sgID_AB` を `guide_level.parquet` の `guide_id` に使う。
3. `gem_group` をバッチ軸として `kd_efficiency` の NTC 基準グループ化に使う
   (nadig と共通ライブラリ設計のため、同じロジックを再利用可能)。
4. **重要: このファイルは `k562_essential` サブセットのみ。
   `k562_genomewide`(9,866ターゲット)と `rpe1_essential`(2,393ターゲット)
   は別ファイルとして別途取得が必要**(`configs/datasets.yaml` の
   `subsets` に記載の通り。今回は最小サブセットとして essential のみ調査)。
5. `.uns/de_results_wilcoxon` を Phase 5 の交差検証用リファレンスとして
   `reports/` に保存しておく価値がある(自前DE再計算との突き合わせ)。
6. cell_line は固定値 `"K562"` としてよい(全行が K562 essential 由来と
   確認済み。ファイル名/ソースから自明、obs列としては存在しない)。
