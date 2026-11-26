# アダプタレポート: nadig (Jurkat / HepG2)

日付: 2026-08-23

## 入力

GEO `GSE264667` から取得(`docs/dataset_notes/nadig.md`参照):
- `data/raw/nadig/jurkat_raw_singlecell_01.h5ad`(9.37GB)
- `data/raw/nadig/hepg2_raw_singlecell_01.h5ad`(5.61GB)

Phase1ではリモートbacked読み込み(fsspec、ダウンロード無し)で構造確認のみ
行ったが、今回のアダプタ実行では2ファイル×2パス(本集計+QCサブサンプル)
必要になる見込みで、リモートHTTP Range読み込みは1チャンク(2000行)あたり
約3秒かかることを実測(トータルで数十分規模になる見込み)。
ローカルディスクに216GB空きがあったため(R6の200GB上限に対し問題なし)、
`scripts/download.py`でローカルに取得してから処理する方針に切り替えた。

## 実行結果

- 総細胞数: 408,429(Jurkat 262,956 + HepG2 145,473)、construct shape不整合: 0件
- `.obs['gene']`(target symbol)はEnsemblではないため、vcc2025/orionと同様の
  symbol→Ensembl解決が必要(replogleの`condition`列と違いここは変換が要る)
- 遺伝子軸マッピング: 未解決symbol **21件**(HIST1/HIST2ヒストン遺伝子クラスタの
  旧命名が大半 — 例 `HIST1H2AB`, `HIST2H3A` — 現行のH2AC/H3C系命名への
  改名により orion のリファレンステーブルと一致しない。R2準拠で未解決のまま保持)
- `pseudobulk.parquet`: 4,788行(Jurkat 2,394 + HepG2 2,394ユニークターゲット)
- `guide_level.parquet`: 5,358行、`noise_model.parquet`: 19,856行
- 3テーブルともスキーマ検証を通過、両cell_lineとも正しく出現

### guide名とtarget symbolの不一致 7,132件(replogleと同種のパターン、再確認)

replogleと同じ現象(HGNC改名: `ATP5I`→`ATP5ME`, `TCEB2`→`ELOB`,
`KDELC2`→`POGLUT3`)が、同一ライブラリ設計のnadigでも確認できた。
件数がreplogle(1,395件)より多いのは、nadigの方が対象遺伝子数
(2,393×2株)が多く延べ検体数も多いため。`target_gene`列自体は
symbol解決後のEnsembl IDを使うため実害はない。

### kd_efficiency: replogleと同じbatch対応方式を再利用

`gem_group`単位のNTC参照によるbatch対応kd_efficiencyを実装
(replogleの`_GuideBatchTracker`をそのまま移植)。
5,358 guide中 **420件(7.8%)**が該当batchにNTC参照が無くkd_efficiency=None
(replogleの7.5%とほぼ同水準)。

## R3 サニティチェック

`build_cell_level_adata_subsample(cell_line, max_cells_per_target=15, max_ntc_cells=500, seed=0)`
による部分集合で検証(R4準拠)。

### KDチェック

| cell_line | n_checked | skipped(細胞数不足) | median log2fc | frac有意&負 | 判定 |
|---|---|---|---|---|---|
| Jurkat | 1,932 | 1 | **-3.32** | 20.9% | ✅ PASS |
| HepG2 | 1,940 | 0 | **-3.70** | 28.1% | ✅ PASS |

`qc.checks.kd_check`に**細胞数不足ターゲットの自動除外**を追加した
(Wilcoxonはグループサイズ≥2が必要。1件だけ細胞数1のターゲットが
Jurkatにあり、そのままだとscanpyがエラーで落ちていた。除外件数を
`n_targets_skipped_too_few_cells`として明示的に記録、黙って無視しない)。

### NTC二分割チェック

| cell_line | n_genes_tested | n_significant | 判定 |
|---|---|---|---|
| Jurkat | 8,123 | 0 | ✅ PASS(0.0%) |
| HepG2 | 8,848 | 0 | ✅ PASS(0.0%) |

## Acceptance 確認

| 条件 | 結果 |
|---|---|
| スキーマ検証を通過 | ✅ |
| R3 KDチェック: 中央値 < -0.5 | ✅ 両株とも(Jurkat -3.32, HepG2 -3.70) |
| R3 NTC二分割チェック: 有意遺伝子 < 1% | ✅ 両株とも0.0% |
| 縮約後サイズが元データの1/100以下 | ⚠️ ほぼ達成(217MB / 14.1GB ≈ 1.5%)。replogleと同様の理由 |
| ピークメモリ 32GB未満 | ✅(chunk=4,000行、QCサブサンプルは数万細胞規模) |

## 実装上の発見

- `qc.checks.kd_check`に`min_cells_per_target`ガードを追加(このタスクで
  発覚したバグ修正。細胞数1のグループでscanpyがValueErrorを送出して
  チェック全体がクラッシュしていた)。vcc2025/orion/replogleの既存チェックにも
  遡って適用され、挙動は変わらない(該当ケースが無かったため)。

## 出力ファイル

```
data/processed/nadig/pseudobulk.parquet   (108,996,611 bytes)
data/processed/nadig/guide_level.parquet  (117,685,804 bytes)
data/processed/nadig/noise_model.parquet  (714,545 bytes)
```

## symbol不一致の交絡診断(2026-08-23追記、Phase 3.5 #5)

guide名とtarget symbolの不一致(セルレベルで7,132件)が、実際には
**guide_id単位で見るとわずか77件**(全5,358 guideの1.4%)にすぎないことが
判明した(多数の細胞が同じguide_idを共有するため、セルレベルの件数は
guide数に細胞数を掛けた分だけ水増しされる)。

不一致のあるguide(77件)と無いguide(4,041件)でkd_efficiencyの分布を
比較したところ、**交絡は見られなかった**:

| mismatch | n(kd_efficiency算出済み) | 平均 | 中央値 | 逆方向(kd<0)の割合 |
|---|---|---|---|---|
| False(一致) | 4,041 | 0.782 | 0.871 | 1.8% |
| True(不一致) | 77 | **0.885** | **0.905** | **0.0%** |

不一致guideの方がむしろわずかに良好なkd_efficiencyを示し、逆方向
(ノックダウンになっていない)の割合も0%。**HGNC改名によるguide名と
symbolのズレは、実際のノックダウン挙動には全く影響していないと結論できる**
— 純粋な命名規則上の見た目のズレであり、データ品質やマッピングの
問題ではない。

## Phase 4以降への申し送り

- Phase 3で対象とした4データセット(vcc2025, orion, replogle, nadig)全てで
  R3サニティチェックをPASSした。jiangを除き、Phase 3のアダプタ実装は完了。
- K562(replogle)とJurkat(nadig)は共に本パイプラインで処理済みなので、
  Phase 5のクロスデータセット整合チェック(K562の`replogle`/`jiang`比較、
  ただしjiangは未着手のため実施不可)や、p53モジュールチェック
  (Jurkat=p53変異、他候補との対比)の準備が整っている。
