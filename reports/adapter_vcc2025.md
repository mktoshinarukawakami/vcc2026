# アダプタレポート: vcc2025

日付: 2026-08-23

## 入力

`data/raw/vcc2025/H1-VCC-2025-training.h5ad`
(cell-eval2同梱トイサンプル、600細胞・1000遺伝子・6ターゲット
[MED12, SRC, STAT1, TET1, TMSB4X, non-targeting]。本物のVCC2025訓練データ
ではない — `docs/dataset_notes/vcc2025.md`、2026-08-23の人間判断により
当面このまま使用)

## 実行結果

- 総細胞数: 600、construct shape チェックで除外: **0件**
- target_gene symbol → Ensembl 変換: **全件解決(未解決0件)**
  (データセット自身のvarパネルに無いターゲット遺伝子(MED12/SRC/STAT1/TET1)は、
  orionのgene_metadata.parquetを広域リファレンスとして使いsymbol解決した)
- 遺伝子軸マッピング: 1000遺伝子中982件が正準軸(`vcc2026_18533`)に一致、
  18件未一致(Phase2の`reports/gene_mapping.md`で確認済みのHGNC改名パターン)
- `pseudobulk.parquet`: 6行(5ターゲット + non-targeting)
- `guide_level.parquet`: 37行(guide pair単位)
- `noise_model.parquet`: 982行(検出済み遺伝子 × NTC統計)
- 3テーブルとも `vcc2026.schema.SCHEMAS` のpandera検証を通過
  (`tests/test_adapters.py::test_vcc2025_adapter_output_passes_schema`)

## R3 サニティチェック

### KDチェック(最重要)

**⚠️ 6ターゲット中、自己遺伝子が測定されているのは TMSB4X のみ**
(このトイサンプルのvarパネルが1000遺伝子に切り詰められており、
MED12/SRC/STAT1/TET1自身の発現は元データに存在しない — これはアダプタの
バグではなくトイサンプル特有の制約。本物のVCC2025データでは全ターゲットが
測定されているはず)。

| target_gene | gene(自己) | log2fc | padj |
|---|---|---|---|
| ENSG00000205542 (TMSB4X) | 同左 | **-4.92** | 2.48e-31 |

median self log2fc = -4.92 **(< -0.5 ✅ PASS)**
`tests/test_sanity.py::test_vcc2025_kd_check` で確認済み。

### NTC二分割チェック

NTC 300細胞をランダム2分割(seed=0)、982検出遺伝子で検定。
**有意遺伝子数 = 0/982 (0.0%) ✅ PASS**(全遺伝子の1%未満)
`tests/test_sanity.py::test_vcc2025_ntc_split_check` で確認済み。

## Acceptance 確認

| 条件 | 結果 |
|---|---|
| スキーマ検証を通過 | ✅ |
| R3 KDチェック: 中央値 < -0.5 | ✅(ただし評価可能ターゲットは1/6のみ、上記参照) |
| R3 NTC二分割チェック: 有意遺伝子 < 1% | ✅(0.0%) |
| 縮約後サイズが元データの1/100以下 | ⚠️ **未達**(288KB / 4.8MB ≈ 6%)。理由: 縮約率は
  「元の細胞数 ÷ グループ数」に比例するが、このトイサンプルは600細胞を
  たった6+37+982行に潰しても、各行が18,102長の`counts`/`detected_mask`
  ベクトルを持つため、行あたりのオーバーヘッドが小さい母数(600細胞)に対し
  相対的に大きい。本物のVCC2025データ(300ターゲット×約1000細胞/pert
  =約30万細胞)であれば同じテーブル行数に対し縮約率は100倍を優に超える
  見込み。**パイプライン自体の欠陥ではなく、トイサンプルでのテストに
  起因する数値的制約と判断**。 |
| ピークメモリ 32GB未満 | ✅(600×1000の密行列を直接構築、無視できるサイズ) |

## 実装上の発見・修正

- 初期実装では `guide_level.kd_efficiency` の計算で `target in axis.ensembl_ids`
  のように **symbolのままcanonical軸(Ensembl)を検索するバグ**があり、
  全guide行が`kd_efficiency=None`になっていた。symbol→Ensembl変換を
  先に行うよう修正し、TMSB4Xで正しい値(0.96〜0.97のKD効率)を確認。
- `target_gene`列がCLAUDE.mdの契約(Ensembl ID)に反してsymbolのまま
  出力されていた点も同時に修正。データセット自身のvarパネルに無い
  ターゲットも解決できるよう、`harmonize.genes.load_symbol_to_ensembl_reference()`
  (orionの全ゲノムリファレンス)にフォールバックする設計にした。

## 既知の簡略化(2026-08-23 replogleアダプタ実装時に発覚・追記)

`kd_efficiency`のNTC参照は全batch(`batch`列)をプールして計算しており、
CLAUDE.mdの厳密な仕様「**同一batch**のNTCのCPM」ではない
(`reports/adapter_replogle.md`でbatch対応版を実装、48 gem_group中
NTC平均223細胞/groupという十分なサンプル数があったため)。
vcc2025は600細胞を48 batchに分散しておりNTCが1 batchあたり数細胞しか
ないため、batch対応化すると多くのguideでkd_efficiencyがNone化する
トレードオフがある。本格運用前に方針を統一するか明示的に許容するか
判断が必要。

## 出力ファイル(トイサンプル版・参考値。本物データ版で上書き済み、下記参照)

```
data/processed/vcc2025/pseudobulk.parquet   (53,709 bytes)
data/processed/vcc2025/guide_level.parquet  (191,623 bytes)
data/processed/vcc2025/noise_model.parquet  (40,102 bytes)
```

---

## 追記(2026-08-23, Phase 3.5 A): 本物のVCC2025 H1訓練データを取得・処理

ユーザーからGCSバケット
(`gs://arc-institute-virtual-cell-atlas/virtual-cell-challenge/2025/`)の
情報提供を受け確認したところ、**認証・登録不要でアクセス可能**だった
(`docs/dataset_notes/vcc2025.md`が想定していた「要登録」は誤りだったと判明)。

```
train/adata_Training.h5ad       15.48 GB (221,273 cells, 18,080 genes, 150 targets)
train/pert_counts_Training.csv
test/adata_Test.h5ad            11.95 GB
validation/adata_Validation.h5ad 6.93 GB
```

今回は `train/adata_Training.h5ad` を取得・処理した(test/validationは未取得)。

### スキーマ・列構成

トイサンプルと**完全に同一**(obs: `batch`/`guide_id`/`target_gene`、
var: `gene_id`)。既存アダプタコードの変更は一切不要、
`run_adapter(h5ad_path=REAL_H5AD)` のみで動作した。

### 実行結果

- 総細胞数: 221,273、construct shape不整合: 0件
- target_gene symbol → Ensembl変換: **150ターゲット全件解決**(未解決0件)
- 遺伝子軸マッピング: 18,080遺伝子中399件未一致(2.2%、良好)
- `pseudobulk.parquet`: 151行、`guide_level.parquet`: 189行、
  `noise_model.parquet`: 17,681行。3テーブルともスキーマ検証を通過
  (`tests/test_adapters.py::test_vcc2025_real_adapter_output_passes_schema`)
- 処理時間: 44.5秒(chunk=200行のストリーミング読み込み)

### R3 サニティチェック(R4準拠のseed付き部分集合、15細胞/target・NTC500)

- KDチェック: **median self log2fc = -4.25**、評価可能146/150ターゲット、
  **有意&負の割合 95.9%**(4データセット中最良。Arc自身の高品質な
  production データであることを裏付ける)✅ PASS
- NTC二分割チェック: 0/10,609 有意 ✅ PASS

### ⚠️ 発見したバグ: `build_cell_level_adata`の全展開はスケールしない

トイサンプル(600細胞)用に書いた `build_cell_level_adata` を本物データ
(221,273細胞)にそのまま使ったところ、密行列展開で **17GB以上を消費し
増加を続けた**(R5違反)。`build_cell_level_adata_subsample`
(replogle/nadig/jiangと同じ、seed付きキャップ済みサブサンプル方式)を
新規実装して解消。`build_cell_level_adata`はトイサンプル専用と明記した。

### サイズ縮約

26MB / 15.48GB ≈ **0.17%**。新基準(`data/processed/`総サイズ<20GB)は
余裕でクリア。旧基準(1/100)も本物データでは軽々達成しており、
トイサンプルでの「未達」がテストデータの制約に起因していたという
Phase3時点の分析が正しかったことを裏付けている。

## 出力ファイル(本物データ版、上記トイサンプル版を上書き)

```
data/processed/vcc2025/pseudobulk.parquet   (151行)
data/processed/vcc2025/guide_level.parquet  (189行)
data/processed/vcc2025/noise_model.parquet  (17,681行)
合計 26MB
```

## 残作業

- test/validation partition は未取得(必要になったら同じ手順で取得可能)。
- kd_efficiencyは全batchプールの簡略版のまま(48 batch、本物データでも
  NTC細胞は限られるため、batch対応化の要否は要検討)。
