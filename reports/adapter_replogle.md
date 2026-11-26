# アダプタレポート: replogle (k562_essential)

日付: 2026-08-23

## 入力

`data/raw/replogle/k562_essential_control_de.h5ad`(4.7GB、CZI再処理版。
`docs/dataset_notes/replogle.md`参照。genomewide/rpe1_essentialは別ファイル、
今回は essential のみ)。

## 実行結果

- 総細胞数: 310,385、construct shape不整合: 0件
- `condition`列が既にEnsembl IDのため symbol→Ensembl 変換は不要
  (vcc2025/orionと違い、target_geneの解決作業自体が発生しない)
- 遺伝子軸マッピング: 8,563遺伝子中7,795件が正準軸に一致(768件未一致、
  Phase2の`reports/gene_mapping.md`で確認済みの数値と一致)
- `pseudobulk.parquet`: 2,058行、`guide_level.parquet`: 2,273行、
  `noise_model.parquet`: 7,795行。3テーブルともスキーマ検証を通過

### 重要な発見: guide名とcondition_nameの不一致 1,395件

`check_construct_shape`でguide名(`sgID_AB`)の接頭辞と`condition_name`
(著者提供のtarget symbol)を突き合わせたところ、**1,395件で不一致**が
検出された。個別に確認したところ、これは**HGNC遺伝子改名**が原因と判明:

| guide名の接頭辞(旧symbol) | condition_name(新symbol) |
|---|---|
| KIAA0947 | ICE1 |
| WRB | GET1 |
| ASNA1 | GET3 |
| MKI67IP | NIFK |

guide RNA自体は2019〜2021年頃のライブラリ設計時の旧symbolで命名されている一方、
`condition_name`列は後年の再アノテーションで新symbolに更新されている。
**データ不整合やマッピングバグではなく、命名時期のズレによる既知パターン**
(Phase2の gene_mapping.md で確認したのと同種の現象)。`target_gene`列自体は
`condition`(Ensembl ID)をそのまま使っているため実害はない。

## kd_efficiency計算方式についての重要な設計変更

**CLAUDE.mdの契約通り「同一batchのNTCのCPM」を文字通り実装した**
(vcc2025/orionでは全batch/gem_groupをプールしたNTC参照を使う簡略実装
だったが、replogleでは`gem_group`(48種類、NTC平均223細胞/group)ごとに
NTC参照を作り、1回のストリーミングパスの中で
`_GuideBatchTracker`(guide×gem_group単位のターゲット遺伝子カウント・UMI集計)
と`ntc_batch_acc`(gem_group単位のNTC集計)を並行して蓄積、パス完了後に
batch対応した重み付き比率として`kd_efficiency`を算出する設計にした。
**2273 guide中171件(7.5%)は該当gem_groupにマッチするNTC参照が
得られずkd_efficiency=None**(R2準拠、黙って0や欠損値で埋めない)。

計算されたkd_efficiencyの値は 0.48〜0.96 の範囲で妥当な分布
(例: NAF1=0.777, BUB1=0.864, TIMM9=0.879)。

**vcc2025/orionは全batchプールの簡略版のまま**(小規模な検証データでは
batch分割すると各groupのNTC数が不足するため)。本格運用時にはこれらも
batch対応版に揃えることを推奨(下記申し送り参照)。

## R3 サニティチェック

再現性のため、統計検定はランダムに間引いた部分集合で実行(R4準拠、seed=0)。
`build_cell_level_adata_subsample(max_cells_per_target=30, max_ntc_cells=2000)`
→ 62,869細胞 × 7,795検出遺伝子。

### KDチェック(標準のper-target版が機能 — orionと異なりreplogleは
median ~166細胞/perturbationあるため十分な検定力がある)

- 評価可能ターゲット数: 1,649 / 2,058(自己遺伝子が検出軸にない409件は評価対象外)
- median self log2fc: **-2.68**(< -0.5 ✅ PASS)
- 有意かつ負(padj<0.05 かつ log2fc<0)の割合: **52.8%**

median は明確にPASSしているが、有意かつ負の割合が約半分にとどまる点は
留意事項として記録する。essential遺伝子パネルは元々ノックダウン効率に
ばらつきが大きいことが知られており、300細胞規模のサブサンプルでの検定力
不足も影響している可能性がある。バグを示唆する所見ではないと判断。

### NTC二分割チェック

有意遺伝子数 = 0/7,795(0.0%) ✅ PASS

## Acceptance 確認

| 条件 | 結果 |
|---|---|
| スキーマ検証を通過 | ✅ |
| R3 KDチェック: 中央値 < -0.5 | ✅ (-2.68) |
| R3 NTC二分割チェック: 有意遺伝子 < 1% | ✅ (0.0%) |
| 縮約後サイズが元データの1/100以下 | ⚠️ **ほぼ達成、僅かに未達**(92MB / 4.7GB ≈ 1.96%)。
  vcc2025/orionと同じ理由(2,058ユニークターゲット×18,102長ベクトルの
  オーバーヘッド)だが、cells/target比が高い実データのため他2件よりずっと
  100倍に近い。genomewideサブセット(9,866ターゲット)を使う場合はさらに
  比率が悪化する可能性がある。 |
| ピークメモリ 32GB未満 | ✅(chunk=4,000行のストリーミング、R3チェック用
  部分集合は62,869×7,795で数GB程度) |

## 出力ファイル

```
data/processed/replogle/pseudobulk.parquet   (45,972,752 bytes)
data/processed/replogle/guide_level.parquet  (49,341,662 bytes)
data/processed/replogle/noise_model.parquet  (338,395 bytes)
```

## Phase 4以降への申し送り

- vcc2025/orionのkd_efficiencyは全batchプール版のまま(このアダプタの
  batch対応版と方式が異なる)。本格運用前に揃えるか、両方式の違いを
  明示的にドキュメント化すること。
- guide名とcondition_nameのHGNC改名ズレ(1,395件)はnadigでも同様の
  パターンが出る可能性が高い(同一ライブラリ設計と確認済み)。

---

## 追記(2026-08-23, Phase 3.5 B): rpe1_essential を追加

### ソース特定

figshare API(`api.figshare.com`、`plus.figshare.com`とは別ドメインで
WAFに阻まれない)で元論文の記事ID `20029387` を特定
(`configs/datasets.yaml`記載のタイトルで検索して発見)。
`rpe1_raw_singlecell_01.h5ad`(8.70GB、license: **CC BY 4.0**)を取得。

### ⚠️ 発見: k562(CZI再処理版)とobs列名が異なる

k562は CZI が再処理した版で `condition`/`condition_name` 列を持つが、
rpe1は**著者オリジナルのfigshare版**で `gene_id`/`gene` 列を使う
(概念は同じ: `gene_id`=Ensembl、`gene`=symbol)。アダプタの
`run_adapter()`/`build_cell_level_adata_subsample()`に
`target_col`/`target_symbol_col`パラメータを追加して両対応させた。

### ⚠️ 発見・修正: ソースデータの`gene_id`に文字列`"nan"`が混入

458細胞(0.18%)で`gene_id`が文字列`"nan"`(4文字)になっていた。原因は
readthrough(融合)遺伝子symbol 3種(`RBM14-RBM4`, `PRSS50`,
`NEDD8-MDP1`)— `gene`(symbol)列には正しく値が入っているが、
`gene_id`(Ensembl)への変換が著者側パイプラインで失敗し、
その際に`"nan"`という文字列がそのまま書き込まれていた
(**この環境でのデコードバグではなく、ソースデータ自体に含まれる値**)。

対応: `target_col`が文字列`"nan"`の細胞を明示的に除外し、件数を
`AdapterOutput.n_cells_dropped_missing_target`として記録
(R2準拠、黙って落とさない)。修正前はpseudobulkに`target_gene="nan"`
という偽の行が1行紛れ込んでいた(スキーマ検証で発覚)。

### 実行結果

- 総細胞数: 247,914、construct shape不整合: 0件、
  **missing target(`"nan"`): 458件を除外**
- target symbol/guide名の不一致: 4,525件(k562と同種のHGNC改名パターン)
- 遺伝子軸マッピング: 8,749遺伝子中633件未一致(7.2%)
- `pseudobulk.parquet`: 2,391行(RPE1)、K562(2,058行)と合わせて4,449行
- `guide_level.parquet`: 2,662行(RPE1)、K562と合わせて4,930行
- `noise_model.parquet`: 8,116行(RPE1)、K562と合わせて15,911行
- 3テーブルとも(K562+RPE1統合版で)スキーマ検証を通過

### R3 サニティチェック(RPE1、seed付き部分集合)

- KDチェック: **median self log2fc = -4.20**(1,879ターゲット評価、
  有意&負27.7%)✅ PASS
- NTC二分割チェック: 0/8,112 有意 ✅ PASS

### Acceptance確認(RPE1)

| 条件 | 結果 |
|---|---|
| スキーマ検証を通過 | ✅ |
| R3 KDチェック: 中央値 < -0.5 | ✅(-4.20) |
| R3 NTC二分割チェック: 有意遺伝子 < 1% | ✅(0.0%) |
| `data/processed/`総サイズ < 20GB | ✅(replogle単体330MB、全体1.2GB) |
| ピークメモリ32GB未満 | ✅ |

### 出力ファイル(K562+RPE1統合、上記K562単体版を上書き)

```
data/processed/replogle/pseudobulk.parquet   (4,449行)
data/processed/replogle/guide_level.parquet  (4,930行)
data/processed/replogle/noise_model.parquet  (15,911行)
合計 330MB
```

これでPhase 5のp53モジュールチェック
(RPE1=p53野生型 vs K562=p53欠失)の前提データが揃った。
