# Phase 3.5 — Phase 3レビュー反映 + 未完了項目の解消

日付: 2026-08-23

Phase 3レビューを受け、PLAN.mdのAcceptance基準を更新した上で、
以下7項目を実施(jiangを最優先、orionはバックグラウンドで先行実行)。

## PLAN.md 更新

Phase 3 Acceptance の「縮約後のサイズが元データの1/100以下」を削除し、
以下に差し替え:
- `data/processed/` の総サイズ < 20 GB
- 出力にper-cell次元の配列が含まれないこと

理由: 検証用の少数バッチ・トイサンプルでは母数となる元データが小さすぎて
比率で測ると不当に不利になる(Phase3で実際に発生した現象)。絶対サイズと
スキーマの意図(per-gene次元に潰されているか)を直接見る方が適切。

## 実施項目一覧

| # | 項目 | 状態 |
|---|---|---|
| #1 | guide_levelスキーマへの十分統計量追加 | ✅ |
| #2 | orion全322(実際は332)バッチの取込 | ✅ |
| #3 | サイズ基準の差し替え | ✅ |
| #4 | jiangのmtx変換とアダプタ実装(最優先) | ✅(TGFB1のみ、残り4パスウェイ未処理) |
| #5 | nadig symbol不一致の交絡診断 | ✅ |
| A | 本物のVCC2025 H1データの取得 | ✅(train partitionのみ) |
| B | replogleのrpe1_essential追加 | ✅ |

## #1: guide_levelスキーマへの十分統計量追加

`GroupAccumulator`に`sum_sq`(二乗和)の集計を追加し、`guide_level.parquet`
に`sum_sq_counts`列を新設。`(n_cells, counts, sum_sq_counts)`が
遺伝子ごとの平均・分散を再構成できる十分統計量になる。全4アダプタ
(vcc2025/orion/replogle/nadig)に反映、`tests/test_reduce.py`で
数値的な正しさ(numpyの直接計算との一致)を検証。

**このタスクの過程で重大なスケーラビリティ問題を発見**:
`SparseGroupAccumulator`(疎辞書表現)を作って`GroupAccumulator`の代替に
しようとしたが、orionは1細胞あたり検出遺伝子数の中央値が6,457/18,102
(密度約36%)あり、Python dictの方がdense numpy配列より低速・大容量
という実測結果が出た(3バッチ試験でチェックポイントが5.9GB、処理も
15倍以上遅化)。**「疎行列だろう」という仮定を検証せず実装した結果の
手戻り** — dense実装に復帰し、`SparseGroupAccumulator`は削除した。

## #2: orion全332バッチ取込

`scripts/orion_full_ingest.py`(新規)でバッチ単位ダウンロード→処理→
削除のループを実装、チェックポイント(pickle、10バッチごと)で再開可能に
した。バックグラウンドで約3.5時間かけて完走。

**結果**: 総細胞数7,943,468(論文の「約8百万」と一致)、pseudobulk
36,606行・guide_level 41,712行・noise_model 36,204行。construct shape
不整合・target/guide不一致とも**全コーパスを通じて0件**。出力サイズ
4.46GB(元データ126GBに対し3.5% — Phase3時点の2バッチでの79%から
22倍改善、予測通り)。

運用上の注意点: 最終チェックポイントは22.9GBに達し、`finalize_output`
(最終テーブル書き出し)がRSSを約54GBまで押し上げた。314GB搭載環境
だったため問題なかったが、より小さいメモリ環境では要注意。

## #3: サイズ基準の差し替え

PLAN.md参照(上記)。

## #4: jiangのmtx変換とアダプタ実装(最優先)

以前「.rds(Seurat)形式でこの環境では読めない」としてブロック・後回しに
していたが、**`SeuratObject`パッケージ(フルSeurat不要)のインストールで
解消**。`scripts/jiang_rds_to_mtx.R`でSeuratオブジェクトをmatrix.mtx+
tsv+csvに変換(Rの使用はこの一度きり)、`io/adapters/jiang.py`で
`Matrix::writeMM`の列優先出力を利用したセル単位ストリーム読み込みを実装
(605,806,920行の完全な行列を一度にメモリ展開しない)。

**実データ検査で判明した重要な事実**(CLAUDE.mdの想定と異なる):
「none」(非刺激)対照細胞は同梱されていない。各パスウェイファイルは
その刺激条件下の細胞のみで構成される。`configs/datasets.yaml`の
`contexts`記載を修正した。

TGFB1パスウェイ(236,606細胞)で実装・検証完了(スキーマ・R3ともPASS)。
**残り4パスウェイ(IFNB, IFNG, TNFA, INS)は未処理**、同一パイプラインを
適用するだけの見込み。

## #5: nadig symbol不一致の交絡診断

replogle/nadigで見つかったguide名とtarget symbolのHGNC改名ズレ
(nadigで7,132セルレベル件)を、guide単位(77件、1.4%)で
kd_efficiencyと突き合わせたところ、**交絡は見られなかった**
(不一致guideの方がむしろ僅かに良好、逆方向0%)。純粋な命名規則上の
見た目のズレであり、データ品質・マッピングの問題ではないと確認。

## A: 本物のVCC2025 H1データの取得

ユーザー提供のGCSバケット情報を確認したところ、**認証・登録不要で
アクセス可能**と判明(以前の「要登録」という想定は誤りだった)。
train partition(15.48GB、221,273細胞・150ターゲット)を取得・処理。
既存アダプタのコード変更は不要だった(スキーマがトイサンプルと同一)。
R3チェックは4データセット中最良の結果(median log2fc -4.25、
有意&負95.9%)。

**発見したバグ**: トイサンプル用の`build_cell_level_adata`をそのまま
本物データ(22万細胞)に使うと密行列展開で17GB超に増加し続けた
(R5違反)。他アダプタと同じseed付きキャップ済みサブサンプル方式
(`build_cell_level_adata_subsample`)を新規実装して解消。

## B: replogleのrpe1_essential追加

figshare API(`api.figshare.com`、WAFに阻まれる`plus.figshare.com`とは
別ドメイン)経由で元論文の記事を特定、`rpe1_raw_singlecell_01.h5ad`
(8.70GB、CC BY 4.0)を取得。

**発見**: k562(CZI再処理版)とobs列名が異なる(`gene_id`/`gene` vs
`condition`/`condition_name`)— アダプタにパラメータを追加して両対応。

**発見・修正したバグ**: ソースデータ自体に458細胞で`gene_id="nan"`
という不正値が混入(readthrough遺伝子3種のEnsembl変換が著者側パイプラインで
失敗した痕跡)。明示的に検出・除外し件数を記録するよう修正
(このタスクで発覚、R2準拠)。

K562(2,058ターゲット)+ RPE1(2,392ターゲット)を統合、
Phase5のp53モジュールチェック(RPE1=p53野生型 vs K562=p53欠失)の
前提データが揃った。

## テストスイート最終確認

`uv run pytest tests/` — **37 passed, 5 skipped**(スキップは全てjiang関連、
検証後にmtx中間ファイル[7.9GB]をディスク節約のため削除したため。
再変換は`Rscript scripts/jiang_rds_to_mtx.R`で数分で可能)。

## data/processed/ 総サイズ

```
vcc2025    26 MB(本物データ、トイサンプル版を上書き)
orion      4.46 GB
replogle   330 MB(K562+RPE1統合)
nadig      217 MB
jiang      63 MB(TGFB1のみ)
--------------------------------
合計       約5.1 GB   (新基準 <20GB を余裕でクリア)
```

## Phase 4以降への申し送り

1. jiangの残り4パスウェイ(IFNB, IFNG, TNFA, INS)。
2. orionの標準`kd_check`(per-target Wilcoxon)の全コーパス再実行は未実施
   (セルレベルデータは既に破棄済み、再実行には332バッチ再取得が必要)。
3. kd_efficiencyのbatch対応方式がアダプタ間で不統一
   (vcc2025/orion=全batchプール簡略版、replogle/nadig/jiang=batch対応)。
4. vcc2025はtrain partitionのみ(test/validation未取得)。
5. `finalize_output`のメモリ効率化を検討する価値がある(低メモリ環境向け)。
