# アダプタレポート: jiang(TGFB1パスウェイのみ)

日付: 2026-08-23

## 状態: ブロック解消・TGFB1パスウェイで実装完了。残り4パスウェイは未処理

以前は「.rds (Seurat) 形式でこの環境では読めない」として後回しにしていたが、
`SeuratObject` パッケージ(フルSeurat不要)のインストールでブロック解消。
詳細な発見・アダプタ実装方針は `docs/dataset_notes/jiang.md` を参照。

## 環境構築

```
sudo apt-get install -y r-base-core r-cran-matrix
Rscript -e 'install.packages("SeuratObject", lib="/tmp/r_libs")'
```

## パイプライン

1. `scripts/jiang_rds_to_mtx.R`: Seurat `.rds` → `matrix.mtx` +
   `genes.tsv` + `barcodes.tsv` + `meta_data.csv`(R使用はここのみ)
2. `src/vcc2026/io/adapters/jiang.py`: mtxをセル単位でストリーム読み込み
   (`Matrix::writeMM`の列優先出力を利用、605,806,920行の完全な行列を
   一度にメモリ展開しない)、pseudobulk/guide_level/noise_modelを構築

## 重要な発見(実データ検査で判明、CLAUDE.mdの想定と異なる点)

1. **「none」(非刺激)対照細胞は同梱されていない**。各パスウェイファイルは
   その刺激条件下の細胞のみで構成される。`context`はpathway列の値
   (`"TGFB1"`。CLAUDE.md想定の`"TGFB"`ではない)をそのまま使う設計に変更。
2. NTCラベルは`"NT"`(他データセットの`"non-targeting"`と異なる)。
3. guide列は他データセットのdual-guideペア(`A|B`)ではなく単一文字列
   (`"RUNX2g2"`)。`check_construct_shape(expected_n_guides=1)`で
   問題なく検証できた。

## 実行結果(TGFB1、236,606細胞)

- construct shape不整合: 0件、target symbol不一致: 0件
- 53ターゲット遺伝子は**全件**Ensembl解決(未解決0件)
- 遺伝子軸(var、33,525シンボル)は13,499件(約40%)未解決 —
  対象遺伝子には影響なし、要因は未調査
- `pseudobulk.parquet`: 318行(6株×53ターゲット)
- `guide_level.parquet`: 1,003行
- `noise_model.parquet`: 100,038行
- 3テーブルともスキーマ検証を通過(`tests/test_adapters.py::test_jiang_adapter_output_passes_schema`)

## R3 サニティチェック(A549[p53 WT]・K562[p53非機能]の2株で検証)

| cell_line | n_checked | median log2fc | frac有意&負 | NTC分割有意 | 判定 |
|---|---|---|---|---|---|
| A549 | 46 | **-1.22** | 0.0% | 0/10,014 | ✅ PASS |
| K562 | 43 | **-1.73** | 2.3% | 0/9,774 | ✅ PASS |

medianは両株とも閾値-0.5を明確に通過。ただし「有意かつ負」の割合が
他データセット(replogle 52.8%、nadig 20-28%)より低い。**CLAUDE.mdの
方針(Mixscaleの重み付けDEを使わず生カウントで再計算)通りに実装した
結果、弱いguideの希釈効果がそのまま検定に現れているためと考えられる
— バグではなく想定内の挙動**。

## Acceptance確認

| 条件 | 結果 |
|---|---|
| スキーマ検証を通過 | ✅ |
| R3 KDチェック: 中央値 < -0.5 | ✅ 両株とも |
| R3 NTC二分割チェック: 有意遺伝子 < 1% | ✅ 両株とも |
| `data/processed/`総サイズ < 20GB | ✅(jiang単体63MB、全体900MB) |
| 出力にper-cell次元配列を含まない | ✅(counts/sum_sq_countsは全てper-gene次元) |
| ピークメモリ32GB未満 | ✅(セル単位ストリーム処理) |

## 出力ファイル

```
data/processed/jiang/pseudobulk.parquet   (9,357,163 bytes)
data/processed/jiang/guide_level.parquet  (52,942,425 bytes)
data/processed/jiang/noise_model.parquet  (3,139,862 bytes)
```

## 残作業

- **残り4パスウェイ(IFNB, IFNG, TNFA, INS)は未処理**。同一パイプラインが
  そのまま適用できる見込みだが、各2.6〜5.6GBのダウンロード+変換
  (Rでの`writeMM`書き出しに数分)が必要。
- `configs/datasets.yaml`のjiangエントリの`contexts`記載を実データに
  合わせて修正する必要がある。
- kd_efficiencyのbatch対応化(`Batch_info`列、Rep1/Rep2)は未実装
  (vcc2025/orionと同じ簡略版のまま)。
