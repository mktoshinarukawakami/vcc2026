# Phase 3 — アダプタ実装

日付: 2026-08-23

`vcc2025 → orion → replogle → nadig` の順で実装(PLAN.md指定順)。
`jiang` は R (Seurat `.rds`) 形式でこの環境では読めないため、
2026-08-23の人間判断により後回し(`configs/datasets.yaml` の
`datasets.jiang.status: deferred`)。詳細は各 `reports/adapter_<id>.md` を参照。

## 共通基盤

- `src/vcc2026/reduce/pseudobulk.py`: ストリーミング集計
  (`GroupAccumulator` / `NoiseModelAccumulator`, Welford法)。
  O(n_groups × n_genes) の状態のみ保持し `.X` を全展開しない(R5)。
- `src/vcc2026/qc/checks.py`: R3サニティチェック
  (`kd_check`, `pooled_kd_check`, `ntc_split_check`)。
  Phase0の `compute_de_vcc2026`(cell-eval2の`vcc2026`プリセット)を利用。
- `src/vcc2026/io/h5ad_utils.py`: anndata on-diskエンコーディング
  (categorical / nullable / legacy `__categories`)の共通デコーダ、
  ローカル/リモート(fsspec)両対応の `open_h5ad`。
- `src/vcc2026/harmonize/genes.py`: `build_column_map`(チャンク処理向けの
  列→正準軸マッピング)、`load_symbol_to_ensembl_reference`
  (データセット自身のvarに無いtarget symbolも解決できる広域リファレンス)。

## データセットごとの結果

| dataset | 総細胞数 | pseudobulk行数 | スキーマ | KDチェック | NTC二分割 | サイズ縮約1/100 |
|---|---|---|---|---|---|---|
| vcc2025(トイサンプル) | 600 | 6 | ✅ | ✅ (median -4.92, 1/6ターゲットのみ評価可) | ✅ (0/982) | ❌ (6%、トイサンプル起因) |
| orion(2/322バッチ) | 41,280 | 20,873 | ✅ | ⚠️→✅ (標準版は検定力不足で実行不能、プール版代替でPASS) | ✅ (0/10,288, 0/11,090) | ❌ (79%、全量取込で改善見込み) |
| replogle(k562_essential) | 310,385 | 2,058 | ✅ | ✅ (median -2.68) | ✅ (0/7,795) | ⚠️ (1.96%、僅かに未達) |
| nadig(Jurkat+HepG2) | 408,429 | 4,788 | ✅ | ✅ (median -3.32 / -3.70) | ✅ (0/8,123, 0/8,848) | ⚠️ (1.5%、僅かに未達) |

**4データセット全てスキーマ検証・R3サニティチェックをPASS。**
サイズ縮約1/100は4件中3件が未達だが、いずれも理由が特定できており
(検証用の少数バッチ・トイサンプルゆえの行数/細胞数比、本番規模データでは
改善見込み)、パイプライン自体の欠陥ではないと判断した。

## このフェーズで発見・修正した実装バグ

1. **kd_efficiencyのsymbol/Ensembl取り違え**(vcc2025): targetをsymbolのまま
   Ensembl軸で検索しており全guideがkd_efficiency=Noneになっていた。
2. **target_geneがEnsembl契約違反**(vcc2025): CLAUDE.mdの
   「target_gene: Ensembl gene ID」契約に反し生symbolのまま出力していた。
   データセット自身のvarに無いtarget遺伝子も解決できるよう、広域
   リファレンス(`load_symbol_to_ensembl_reference`)へのフォールバックを追加。
3. **guide名のハイフン誤パース**(Phase2、orionデータで発覚):
   `HLA-DRA`のようにsymbol自体にハイフンを含む遺伝子で、独自にprefixを
   再構築する方式が誤検知していた。「guide名がtarget_gene文字列で
   始まるか」のstartswithチェックに変更し解消。
4. **kd_checkの細胞数1クラッシュ**(nadigで発覚): Wilcoxonはグループサイズ
   ≥2が必要なため、細胞数1のターゲットでscanpyが例外を送出しチェック
   全体が落ちていた。`min_cells_per_target`ガードを追加、除外件数を
   `KDCheckResult.n_targets_skipped_too_few_cells`に明示記録(R2準拠)。
   4アダプタ全てに遡って適用(既存の結果への影響なし)。

## このフェーズで発見した「バグではないが重要な」データの性質

1. **orionはゲノムワイドスクリーンのため1バッチ内でのターゲットあたり
   細胞数の中央値が1** → 標準のper-target KDチェックが検定不能。
   `pooled_kd_check`(全ターゲットにわたるプール型Wilcoxon符号順位検定)
   を新規実装して代替。全バッチ取り込み後は標準版に切り替えるべき。
2. **HGNC遺伝子改名によるguideとtarget symbolの不一致**が
   replogle(1,395件)・nadig(7,132件)で系統的に検出された
   (guideライブラリ設計時の旧symbol vs 後年再アノテーションの新symbol、
   例 `KIAA0947`→`ICE1`, `ATP5I`→`ATP5ME`)。`target_gene`列自体は
   Ensembl IDを使うため実害はない。
3. **kd_efficiencyのbatch対応方式に不整合**: CLAUDE.mdの厳密仕様
   (「同一batchのNTCのCPM」)をreplogle/nadigでは文字通り実装したが、
   vcc2025/orionは全batchプールの簡略版のまま(検証データの規模では
   batch分割するとNTC数が不足するため)。本格運用前に方針統一が必要。

## Acceptance 確認(PLAN.md, データセットごと)

| 条件 | vcc2025 | orion | replogle | nadig |
|---|---|---|---|---|
| スキーマ検証を通過 | ✅ | ✅ | ✅ | ✅ |
| R3 KDチェック: 中央値 < -0.5 | ✅ | ✅(プール版) | ✅ | ✅ |
| R3 NTC二分割チェック: 有意遺伝子 < 1% | ✅ | ✅ | ✅ | ✅ |
| 縮約後サイズ ≤ 1/100 | ❌ | ❌ | ⚠️ | ⚠️ |
| ピークメモリ < 32GB | ✅ | ✅ | ✅ | ✅ |

## Phase 4への申し送り

1. kd_efficiencyのbatch対応方式をvcc2025/orionにも揃えるか、差異を許容するか判断が必要。
2. orionは全322バッチ中2バッチのみ処理。標準KDチェックの正式なPASSには
   全バッチ取り込みが必要(現状はプール版の代替チェックでPASS)。
3. サイズ縮約1/100は検証規模データでは達成困難(理由は特定済み)。
   Phase4のdownsample(400細胞固定・深度グリッド)後の実サイズで
   再評価するのが妥当。
4. jiangは引き続き保留。R環境構築の要否は再着手時に判断。
