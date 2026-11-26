# Phase 0 — スケルトンと契約

日付: 2026-08-23

## やったこと

1. `uv init` でプロジェクト初期化。`pyproject.toml` に依存を固定
   (`anndata`, `scanpy`, `polars`, `pyarrow`, `pandera`, `numpy`, `scipy`,
   `zarr`, `h5py`, `tqdm`, `pyyaml`, `pytest`, `cell-eval2`)。GPU無し環境の
   ため `cell-eval2` は extras無しでインストール。
   - `pdex`(cell-eval2 が使う高速CPU DEバックエンド)は追加検討したが、
     インストールされる最新版 (0.1.28) の公開APIが cell-eval2 0.16.0 が
     期待する `from pdex import pdex` と非互換で `ImportError` になったため
     依存から外した。`de.backend="auto"` は pdex 不在時に自動で `scanpy`
     backendへフォールバックすることを確認済み(動作確認済み、正しい結果を返す)。
2. `src/vcc2026/schema.py` に CLAUDE.md の4テーブル
   (`pseudobulk` / `guide_level` / `de_table` / `noise_model`)の pandera
   スキーマを定義。各テーブルの主キーに `unique=` 制約を設定。
3. `src/vcc2026/de/recompute.py` に `compute_de_vcc2026()` を実装。
   自前で Wilcoxon を書かず、`cell_eval2.de_compute.compute_de` を
   `cell_eval2.config.EvalConfig.from_preset("vcc2026")` のパラメータで
   呼び出す薄いラッパー。プリセット (`vcc2026.yaml`) の中身を確認し、
   CLAUDE.md の DE レシピ(1e6正規化 / control平均>5CPMゲート / 両側
   Wilcoxon / log2fc = log2((mean+1e-9)/(mean+1e-9)) / per_pert BH /
   padj<0.05)と完全一致することを確認済み。
4. `configs/cell_lines.yaml` を作成。CLAUDE.md 記載の全11株 + H1 の
   canonical name・別名・lineage・`tp53_status`・`rb1_status`・
   `growth_mode`・`depmap_id` を記載。未確認項目は `VERIFY` コメント付きの
   `unknown`/`null`。RPE-1 の `tp53_status: wt` と Jurkat の
   `tp53_status: mutant` は `celltype_identification.md` の文献確認済み
   結果を反映。Context C の株名は未確定のため未収載。
5. `tests/fixtures/make_synthetic.py`: 既知の真値を仕込んだ合成 AnnData
   生成器(`numpy.random.default_rng(seed)` でシード制御、R4 準拠)。
   - 400遺伝子・24摂動ターゲット・ターゲットごと2 guide・NTC 4 batch
   - 12ターゲットに自己遺伝子への本物のノックダウン効果(log2fc=-2.5)を注入
   - 残り12ターゲットは真の null(どの遺伝子にも効果を注入しない)
   - 60遺伝子を意図的に低発現にし、5 CPM ゲートで落ちるようにした
6. `tests/test_schema.py`:
   - 合成データから4テーブルを組み立て、`vcc2026.schema.SCHEMAS` の
     検証を通過することを確認(`test_synthetic_tables_pass_schema`)
   - `compute_de_vcc2026` で DE 再計算し、仕込んだ真値を復元できることを
     確認(`test_de_recovers_seeded_ground_truth`):
     - 仕込んだ12ターゲット全てで自己遺伝子の log2fc < -1.0 かつ
       padj < 0.05(中央値 < -1.5)
     - 真の null 12ターゲットの (target, gene) 全ペアでの有意フラグの
       実測比率(経験的 FDR)が 10% 未満(名目 5% 近傍)

## Acceptance 確認

| 条件 | 結果 |
|---|---|
| `uv run pytest tests/test_schema.py` が通る | ✅ `2 passed`(seed=0, seed=1 双方で確認) |
| 合成データが4テーブルすべてのスキーマ検証を通過する | ✅ |
| 合成データで DE 再計算が仕込んだ真値を復元できる | ✅ 上記の通り |

## 既知の限界・Phase 1以降への申し送り

- `pdex` は現時点で cell-eval2 と非互換。将来的にどちらかのバージョンが
  更新されて互換になったら再導入を検討(`scanpy` backend で正しさは
  担保されているが速度面で劣る。Phase 3〜4 の実データ規模で律速に
  なるようなら要対応)。
- `configs/cell_lines.yaml` の `depmap_id` は全株未確認(`VERIFY`)。
  DepMap の実値取得は Step0 で「未実施事項」として記録済み、Phase 1 の
  スコープ外。
- `rb1_status` は全株 `unknown`。Cellosaurus/CCLE の個別確認が必要
  (Step0 の申し送り事項と同じ)。
- HEK293Tの `tp53_status`/`rb1_status` を `unknown` とした
  (SV40 large T による不活化の可能性を明記)。CLAUDE.md の p53モジュール
  チェック(Phase 5)で HEK293T を「p53非機能株」側に分類する根拠として
  重要なので、Phase 5 前に確定させること。
