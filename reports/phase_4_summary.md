# Phase 4 サマリー — DE表生成基盤 + 並行タスク(a)〜(f)

日付: 2026-08-24

## 0. PLAN.md 改訂

Phase 4 を「400細胞固定 + 深度グリッド」から「(n_cells × depth) の2次元グリッド」に変更。
各グループは実際に到達可能な範囲のみダウンサンプルし(上方向の補間禁止)、到達可能な
最大値を記録する。受け入れ条件に vcc2025 の外挿テスト(下記)を最重要項目として追加。
DE表の生成対象を絞る旨(orionは効果量層化1,000〜2,000ターゲット)も明記。詳細は
`PLAN.md` の Phase 4 節を参照。

## 1. Phase 4 本体基盤(実装・テスト済み)

| モジュール | 内容 |
|---|---|
| `reduce/downsample.py` | (n_cells, depth) 2Dグリッド。`reachability()`(実測上限)、`subsample_cells()`(非復元抽出、上方補間で例外)、`binomial_thin_matrix()`(セルごとに自身のUMIを上限とする二項間引き)、`downsample_slice()`。全て `numpy.random.default_rng(seed)` (R4)。テスト10件 PASS。 |
| `reduce/select_targets.py` | 効果量(`self_log2fc`)による層化ターゲット選択。全数がキャップ以下ならそのまま通す。テスト4件 PASS。 |
| `scripts/build_de_tables.py` | グリッド点ごとに対象ターゲットをバッチ処理(メモリ上限対策、R5)、`cell_eval2` 経由でDE計算、`de_tables/{dataset}_{cell_line}_{context}_n{n}_d{d}_s{s}.parquet` を出力。**ファイル名にn_cellsを追加**(CLAUDE.md原文の `..._d{depth}_s{seed}.parquet` から変更 — 2次元グリッド化に伴う必然的な変更、`reports/depth_curve.md` に明記)。各(dataset,cell_line,context)ごとに `..._reachability.parquet` も出力。 |

## 2. vcc2025: フルスコープで実行完了

- 実データ(train, 221,273細胞)から max_cells_per_target=450, max_ntc_cells=2000 の
  seed付きサブサンプル(63,775細胞)を構築
- 全150ターゲット × 到達可能な全グリッド点(4 n_cells × 6 depth = 24点 × 5 seed = **120ファイル**)
  を生成、`de_table` スキーマ検証済み
- 到達可能性: 124/150ターゲットが n_cells=450 に到達、median_depth 実測 52,879(最小37,522)—
  全ターゲットが depth=20,000 に到達
- **[最重要] 外挿テスト**(`scripts/phase4_extrapolation_test.py`、`reports/depth_curve.md` に詳細):
  n_cells≤200・depth≤11kのグリッド点のみで `log(n_significant) ~ log(n_cells) + log(depth)`
  をフィットし (400, 20000) へ外挿 → 直接測定値と比較。
  **中央値相対誤差 83%、最大 892%**。単純な対数線形外挿は信頼できないという
  重要な負の結果(飽和効果が原因と分析、詳細は depth_curve.md)。
  **含意**: replogle/nadig/jiangのように(400,20k)に到達できないデータセットのDE表を
  同様の手法で外挿する設計は、そのままでは採用すべきでない。

## 3. orion: フルスコープは未実行(要確認)

Phase3.5#2の全332バッチ取込完了後、CLAUDE.md R5の設計通りセルレベルデータは
破棄済み。手元に残るPhase1由来の2フィクスチャバッチ(HCT116_Batch1等、
計41,280細胞)で試したところ、**NTC以外は1ターゲットあたり最大11細胞
(中央値1)** で、グリッドの最小点(n_cells=50)にすら届かない
(`reports/adapter_orion.md` で既に指摘されていた「1バッチでは検定力不足」問題と同じ)。

効果量層化1,000〜2,000ターゲットで実際にDE表を作るには、**全332バッチの
再ストリームが必要**(前回実績: 約3.5時間、ネットワーク126GB相当)。
今回のセッションでは実行せず、次のアクションとしてご相談したい
(下記「要確認事項」参照)。

## 4. jiang・replogle・nadig: DE表生成は未着手(follow-up)

インフラ(`build_de_tables.py`)は流用可能だが、時間予算の関係で今回は
vcc2025のみ実行。replogle(4,449ターゲット)・nadig(4,788ターゲット)は
ターゲット数が多く、フルスコープでの実行は別セッションでの計画的実行を推奨。

## 5. 並行項目(a)〜(f)

### (a) orion の per-target KD チェックを pseudobulk の log2FC から計算(再ストリーム不要)

`qc.checks.pseudobulk_kd_quality()` を実装。**全5データセットに適用**
(orionが主目的だが、手法は汎用なので全データセットに一貫適用)。
`pseudobulk.parquet` に `self_log2fc` / `kd_quality` 列を追加
(スキーマ更新、`reports/kd_quality_summary.csv`):

| dataset | n_targets | pass | fail | pass_rate |
|---|---|---|---|---|
| orion | 36,606 | 28,357 | 6,407 | 81.6% |
| jiang | 318 | 211 | 95 | 69.0% |
| replogle | 4,449 | 3,437 | 492 | 87.5% |
| nadig | 4,788 | 3,700 | 552 | 87.0% |
| vcc2025 | 151 | 148 | 1 | 99.3% |

### (b) KD失敗ターゲット × symbol不一致ターゲットの相関検定

`harmonize.guides.guide_level_symbol_mismatch()`(guide_level.parquetから事後再導出、
再ストリーム不要)。`reports/symbol_mapping_diagnosis.md` に出力。

- orion/jiang/vcc2025: symbol不一致ターゲットが実質0件、検定対象外
- **replogle**: 42ターゲットで不一致、Fisher exact p=0.0076 — 統計的に有意だが
  **不一致ターゲットの方がfail率が低い(0% vs 12.7%)**、懸念する方向ではない
- **nadig**: 68ターゲットで不一致、p=0.0015 — 同様に不一致の方がfail率低い(1.5% vs 13.2%)
- 結論: symbol不一致(HGNC改名)はKD品質の交絡要因ではない(Phase3.5#5のnadig診断と整合)

### (c) jiang残り4パスウェイ(バックグラウンド実行中)

| pathway | 状態 |
|---|---|
| IFNG | ✅ 完了(245,240細胞、不一致0件) |
| TNFA | ✅ 完了(386,631細胞、不一致0件) |
| IFNB | 🔄 実行中 |
| INS | ⏳ 待機 |

完了ごとに `data/processed/jiang/*.parquet` にマージ・スキーマ検証・
`kd_quality` 再計算まで自動実行(`scripts/jiang_remaining_pathways.py`)。

### (d) vcc2025 test/validation partition 取得

✅ 完了。`data/raw/vcc2025_real/{test,validation}/` に取得
(test: 11.95GB, validation: 6.93GB)。アダプタでの処理は未実施(取得のみが依頼内容)。

### (e) guide_level の十分統計量チェック

要求4項目(`target_cpm_observed`, `target_cpm_ntc_expected`, `batch_composition`,
`target_baseline_cpm`)は**いずれも未保存**。現状は最終スカラー`kd_efficiency`
のみで、計算に使った分子・分母は破棄済み。詳細は `reports/symbol_mapping_diagnosis.md`。

### (f) replogle rpe1 の "nan" 458細胞

**除外されている(集約されていない)**。`target_present`マスクで明示的に除外、
`n_cells_dropped_missing_target=458`として記録。実測確認: 現在の
`pseudobulk.parquet`に`target_gene=="nan"`行は0件。

## 6. ディスク使用量

```
data/processed/orion       4.2 GB
data/processed/de_tables   3.2 GB (vcc2025分のみ)
data/processed/replogle    330 MB
data/processed/nadig       217 MB
data/processed/jiang       201 MB (IFNG+TNFA+TGFB1、IFNB/INS未反映)
data/processed/vcc2025     26 MB
-----------------------------------
合計                        約8.1 GB   (基準 <20GB を維持)
```

## 7. テストスイート

`kd_quality`/`self_log2fc` をスキーマに追加したことで、既存の
`test_*_adapter_output_passes_schema` 系テストが一時的に failing になった
(raw `run_adapter()` 出力はこの2列を含まないため)。`tests/test_adapters.py`に
共有ヘルパー `_validate_tables()`(post-hocでpseudobulk_kd_qualityをマージしてから
検証)を追加して解消。`tests/test_schema.py`も同様に修正。加えて
`tests/test_downsample.py`(10件)、`tests/test_select_targets.py`(4件)、
`pseudobulk_kd_quality`のテスト(1件)を新規追加。

## 8. 要確認事項(ユーザー判断が必要)

**orionのDEテーブル生成(効果量層化1,000〜2,000ターゲット)には全332バッチの
再ストリームが必要**(セルレベルデータはPhase3.5#2完了後にR5設計通り破棄済み)。
前回実績: 約3.5時間・ネットワーク126GB相当。以下のいずれかをご指示ください:

1. 今すぐバックグラウンドで再ストリーム+DE表生成を開始する
2. 別セッション/後日に回す
3. スコープをさらに絞る(例: 100〜200ターゲットのみ、再ストリーム時間を短縮)

replogle(4,449ターゲット)・nadigのDE表生成についても同様に、フルスコープでの
実行タイミングをご相談したい。
