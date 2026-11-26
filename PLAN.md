# 実装計画

各フェーズの **Acceptance** を満たすテストが通るまで次のフェーズに進まないこと。
フェーズ完了ごとに commit し、`reports/phase_N_summary.md` に結果を書く。

---

## Phase 0 — スケルトンと契約 (0.5 日)

**やること**

1. `uv init` でプロジェクト初期化。`pyproject.toml` に依存を固定
   (`anndata`, `scanpy`, `polars`, `pyarrow`, `pandera`, `numpy`, `scipy`,
   `zarr`, `h5py`, `tqdm`, `pyyaml`, `pytest`, `cell-eval2`)
2. `src/vcc2026/schema.py` に CLAUDE.md の 4 テーブルの pandera スキーマを定義
3. `configs/cell_lines.yaml` を作成。canonical name への別名マップと、
   各株の `tp53_status` / `rb1_status` / `lineage` / `growth_mode` / `depmap_id` を記載
4. 合成データ(既知の真値を持つ小さな AnnData)を生成する
   `tests/fixtures/make_synthetic.py` を書く

**Acceptance**

- `uv run pytest tests/test_schema.py` が通る
- 合成データが 4 テーブルすべてのスキーマ検証を通過する
- **合成データで DE 再計算が「仕込んだ真値」を復元できる**
  (差を入れた遺伝子が有意になり、入れていない遺伝子の FDR が 5% 前後に収まる)

> Phase 0 を飛ばさないこと。合成データでの検証がないまま実データに触ると、
> バグとデータの癖の区別がつかなくなる。

---

## Phase 1 — 調査(コードを書く前) (1 日)

**やること**

各データセットについて、**最小のサブセットだけ**ダウンロードして構造を調べる。

1. `scripts/inspect_dataset.py` を実装。引数は h5ad パス。出力:
   - shape、`.X` の dtype と整数性、`.raw` / `.layers` の有無
   - `.obs` 全列: 列名、dtype、ユニーク値数、上位 10 値
   - `.var` 全列: 同上。遺伝子 ID の形式(Ensembl / symbol / 両方)
   - NTC らしき値の候補(`non-targeting`, `NTC`, `control`, `neg` を含む値)
   - 1 細胞あたり UMI 中央値、検出遺伝子数中央値
   - guide 列があれば、1 細胞あたりの guide 数分布
2. 5 データセット分を実行し、`docs/dataset_notes/<id>.md` に結果を貼る
3. 各 notes の末尾に **「アダプタ実装方針」** を 5〜10 行で書く。
   特に: target gene 列、guide 列、NTC のラベル、バッチ列、
   シングル guide フィルタの条件、リファレンスゲノム版

**Acceptance**

- `docs/dataset_notes/` に 5 ファイル。すべて実出力を含む(推測の記述がない)
- CLAUDE.md の深度テーブルの「要確認」がすべて実測値で埋まっている
- **この時点で人間にレビューを依頼して停止すること**

---

## Phase 2 — ダウンロードとハーモナイズ基盤 (1 日)

**やること**

1. `scripts/download.py`: `configs/datasets.yaml` を読み、再開可能・
   チェックサム検証付きでダウンロード。HuggingFace は `huggingface_hub` の
   `snapshot_download(allow_patterns=...)` で必要ファイルのみ取得
2. `harmonize/genes.py`: 任意の遺伝子 ID リスト → 正規軸へのマッパ。
   - Ensembl バージョン番号の除去、symbol→Ensembl 変換(pyensembl か静的テーブル)
   - **マッピング失敗した遺伝子の件数とリストを必ずレポート出力**
   - 多対一(パラログや重複 symbol)は合算せず、警告を出して最も発現の高いものを採用
3. `harmonize/cell_lines.py`: 株名の正規化
4. `harmonize/guides.py`: guide→target gene マッピング、シングル guide 細胞のフィルタ

**Acceptance**

- 5 データセットすべてがダウンロード完了、チェックサム一致
- `reports/gene_mapping.md` に、データセットごとのマッピング率が出ている
- **マッピング率が 90% を下回るデータセットがあれば停止して報告**

---

## Phase 3 — アダプタ実装 (2〜3 日)

**1 データセットずつ**実装する。順序は `vcc2025` → `orion` → `replogle` →
`nadig` → `jiang`。

`vcc2025` を最初にする理由: 300 ターゲットで最小、Arc 自身のパイプライン、
深度が十分あって 20k UMI に落とせる唯一のデータ。基準点になる。

各アダプタの責務:
- 生 h5ad を chunk 読みし、`pseudobulk.parquet` と `guide_level.parquet` に縮約
- `noise_model.parquet` を NTC から構築
- `reports/adapter_<id>.md` に細胞数・摂動数・QC 統計を出力

**Acceptance(データセットごと)**

- スキーマ検証を通過
- **R3 の KD チェック**: ターゲット自身の log2FC の中央値 < -0.5
  (CRISPRi として妥当な範囲。満たさないなら guide マッピングが壊れている)
- **R3 の NTC 二分割チェック**: 有意遺伝子数 < 全遺伝子の 1%
- `data/processed/` の総サイズ < 20 GB
- 出力(`pseudobulk.parquet` / `guide_level.parquet` / `noise_model.parquet`)に
  per-cell 次元の配列が含まれないこと(2026-08-23 レビューで「縮約後のサイズが
  元データの 1/100 以下」から差し替え。理由: 検証用の少数バッチ・トイサンプル
  では母数となる元データが小さすぎて比率で測ると不当に不利になる
  [`reports/phase_3_summary.md`参照]。絶対サイズと「行あたりが per-gene 次元
  [正準軸長] に収まっており per-cell 次元を引きずっていないか」を直接見る方が
  スキーマの意図に合致する)
- ピークメモリが 32 GB 未満

---

## Phase 4 — DE 表の生成 (1 日)

**やること**

1. `reduce/downsample.py`: **(n_cells × depth) の2次元グリッド**でサブサンプル
   (細胞はランダム抽出、深度は二項間引き)。2026-08-24 改訂: 旧「400細胞固定 +
   深度グリッド」から変更。**各 (dataset, cell_line, context, target) グループ
   について、実際に到達可能な範囲のグリッド点のみを生成する。細胞数・深度とも
   実測値を超える方向への補間(上方外挿によるデータ生成)は禁止**。
   グリッド点ごとに使用した実際の n_cells・depth に加え、そのグループで
   **到達可能な最大 n_cells・最大 depth を必ず記録する**(下流の外挿モデルが
   参照するメタデータになる)。
2. `de/recompute.py`: cell-eval2 の `vcc2026` preset で DE 表を生成
3. (n_cells, depth) グリッド × シード 5 本で、到達可能な組み合わせのみ全生成
4. **DE表の生成対象を絞る**: `orion` は pseudobulk 上の全ターゲット
   (約36,000超)ではなく、効果量(自己 log2FC)でストラティファイした
   サブセット **1,000〜2,000 ターゲットのみ**を対象にする
   (全数化は Phase4 のスコープ外、必要になれば後日追加)
5. `reports/depth_curve.md`: 深度→n_real、細胞数→n_real の曲線を
   全データセット・全株でプロット

**Acceptance**

- `de_tables/`(絞り込み後のスコープ)が埋まっている
- 深度 → n_real が単調増加している(固定 n_cells のグリッド断面で確認。
  していなければ間引きが壊れている)
- 細胞数 → n_real も単調増加している
- **[Phase4で最も重要なテスト]** `vcc2025` について、
  **n_cells ≤ 200・depth ≤ 11,000 のグリッド点のみでフィットしたモデル**を
  **(400細胞, 20,000 UMI) へ外挿**し、同一条件 (400, 20k) で
  cell-eval2 の `vcc2026` preset を直接適用して得た**直接測定値**と比較、
  誤差を `reports/depth_curve.md` に報告する。
  vcc2025 は実際に (400, 20k) に到達可能な唯一のデータセットであり、
  それ以外のデータセット(到達不可)への外挿を信頼できるかどうかを
  検証できる**唯一の直接的な手段**であるため、最重要と位置づける。
- 各グループについて実際に到達可能な最大 (n_cells, depth) が
  メタデータとして記録されている

---

## Phase 5 — 統合検証 (0.5 日)

**やること**

1. `qc/checks.py` にクロスデータセット検証を実装
2. `reports/integration.md` を生成

**Acceptance**

- **p53 モジュールチェック**(R3)が通る。
  p53 WT 株と p53 非機能株で、RP 遺伝子 KD 時の CDKN1A 応答に明確な差が出る
- **K562 整合チェック**(R3): `replogle` と `jiang` の共通ターゲットで
  Δ のコサイン類似度中央値 > 0.3
- 株ペアごとの応答相関行列を出力し、
  文献値(K562/Jurkat ≈ 0.74、HepG2/RPE1 ≈ 0.75)とオーダーが合うことを確認
- `reports/coverage_matrix.md`: 各細胞株 × ターゲット遺伝子の被覆表。
  VCC の 300 ターゲットリストが入手できたらそれで絞った版も出す

---

## Phase 6 — カタログ API (0.5 日)

**やること**

`src/vcc2026/registry.py` に、下流のモデリングコードが使う薄い API を実装:

```python
reg = Registry("data/processed")

reg.delta(target="ENSG00000141510", cell_lines=["K562", "HepG2"])
    # -> (n_lines, n_genes) の log2FC 行列 + メタデータ

reg.de_table(dataset="orion", cell_line="HCT116", depth=16000, seed=0)

reg.coverage(targets=[...])   # -> どの株に実測があるかの bool 行列

reg.noise(cell_line="HepG2")  # -> 遺伝子ごとの NTC 統計
```

**Acceptance**

- 全メソッドに docstring と型注釈
- `tests/test_registry.py` が通る
- 任意のクエリが 1 秒以内に返る(parquet の predicate pushdown を使う)

---

## 進め方の指示

- 各フェーズの冒頭で、これから何をするかを 3 行で宣言してから着手する
- テストは実装と同時に書く。後回しにしない
- CLAUDE.md の「人間の判断が必要な箇所」に該当したら即座に停止して報告する
- Phase 1 完了時点で必ず一度停止し、人間のレビューを待つ
