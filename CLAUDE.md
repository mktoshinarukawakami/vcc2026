# VCC2026 — Perturbation Data Ingestion Pipeline

## このプロジェクトの目的

Arc Institute Virtual Cell Challenge 2026 に向けて、公開 Perturb-seq データ 5 種を
**統一スキーマの縮約表現**に変換するパイプラインを構築する。

最終成果物は「全細胞を保持したデータレイク」ではない。
**(dataset, cell_line, context, target_gene) を主キーとする数 GB の縮約テーブル群**である。
モデル学習はこの縮約表現の上で行う。

対象データセット:

| id | 細胞株 | 種別 |
|---|---|---|
| `orion` | HCT116, HEK293T | CRISPRi ゲノムワイド |
| `jiang` | A549, MCF7, HT29, HAP1, BxPC3, K562 × 5 刺激 | CRISPRi 約 219 遺伝子 |
| `replogle` | K562 (GW + Ess), RPE1 (Ess) | CRISPRi |
| `nadig` | Jurkat, HepG2 | CRISPRi essential |
| `vcc2025` | H1 hESC | CRISPRi 300 遺伝子 (10x Flex) |

---

## 絶対に守るルール(違反したらタスク失敗とみなす)

### R1. データ構造を推測で書かない

**各データセットのアダプタを書く前に、必ず `scripts/inspect_dataset.py` を実行して
実際の `.obs` / `.var` の列名・値域・dtype を確認し、
`docs/dataset_notes/<id>.md` に記録すること。**

`adata.obs['gene']` や `adata.obs['perturbation']` のような列名を
「たぶんこれだろう」で書くことを禁止する。データセットごとに命名は全部違う。
記録がない状態で書かれたアダプタは削除してやり直す。

### R2. 欠損を黙って埋めない

遺伝子軸のミスマッチ、guide 呼び出し不能な細胞、NTC の欠如などは
**必ず件数をログに出し、`reports/` に残す**。
`fillna(0)` や `reindex(...).fillna(0)` を無警告で使わない。
遺伝子軸の再インデックスで 0 埋めする場合は、
「元データに存在しなかった遺伝子」と「存在したが発現 0 の遺伝子」を
別のマスクで区別して保持すること。

### R3. 生物学的サニティチェックを通らないアダプタは完成とみなさない

各アダプタは以下を必ず通すこと(`tests/test_sanity.py`)。
これらは実装バグを検出する最強の手段である。

- **KD チェック(最重要)**: CRISPRi なので、ターゲット遺伝子自身の log2FC は
  強く負でなければならない。中央値が 0 付近または正なら、
  guide→gene マッピングか対照/摂動の向きが逆になっている。
- **NTC 二分割チェック**: NTC 細胞をランダムに 2 分割して DE を取ると、
  有意遺伝子数はほぼ 0 になるはず。多数出るなら正規化かバッチ処理が壊れている。
- **p53 モジュールチェック**: リボソームタンパク質遺伝子(RPL/RPS 系)の KD で、
  p53 野生型株(RPE1, HCT116, HepG2, A549, MCF7)では
  CDKN1A / MDM2 / GADD45A / SESN1 / ZMAT3 が有意に上昇し、
  p53 非機能株(K562, HEK293T, Jurkat, HT29)では上昇しない。
  この対比が出ないなら細胞株ラベルか正規化が疑わしい。
- **クロスデータセット整合チェック**: K562 は `replogle` と `jiang` の両方に存在する。
  共通ターゲットの Δ ベクトルのコサイン類似度中央値が 0.3 未満なら、
  遺伝子軸のハーモナイズが壊れている。

### R4. 決定論性

すべての乱数にシードを明示。`numpy.random.default_rng(seed)` を使い、
グローバル seed に依存しない。ダウンサンプルの seed は
`config` から渡し、結果ファイル名に埋め込む。

### R5. 大容量データの扱い

- ダウンロードは **再開可能・チェックサム検証あり**。既存ファイルは再取得しない。
- `data/raw/` は絶対に git に入れない(`.gitignore` で除外済み)。
- h5ad は必ず **backed mode か chunk 読み** で処理する。
  `sc.read_h5ad(path)` でフルロードするコードを書かない(数百 GB ある)。
- 中間表現は **parquet / zarr**。pickle 禁止。

### R6. 環境

- 依存は `pyproject.toml` に固定。`pip install` を都度実行しない。
- `uv` を使う。`uv sync` で環境が再現できる状態を保つ。
- `cell-eval2` は `pip install 'cell-eval2[gpu,gpudge]'`(GPU 無い環境では extras なし)。

### R7. 段階的に進める

`PLAN.md` のフェーズを順番に完了させる。
**各フェーズの受け入れ条件(acceptance criteria)を満たすテストが通るまで次に進まない。**
「とりあえず全部書いてから動かす」は禁止。

---

## 正規化スキーマ(これが契約)

すべてのアダプタは最終的に以下を出力する。

### `pseudobulk.parquet`

主キー: `(dataset_id, cell_line, context, target_gene)`

| カラム | 型 | 説明 |
|---|---|---|
| `dataset_id` | str | `orion` / `jiang` / `replogle` / `nadig` / `vcc2025` |
| `cell_line` | str | 正規化済み株名(`configs/cell_lines.yaml` の canonical name) |
| `context` | str | 刺激条件など。無ければ `"none"`(jiang は `IFNB`/`IFNG`/`TGFB`/`TNFA`/`INS`/`none`) |
| `target_gene` | str | Ensembl gene ID。NTC は `"non-targeting"` |
| `n_cells` | int | |
| `total_umi` | int | |
| `median_umi_per_cell` | float | |
| `counts` | list[int] | 正規遺伝子軸に沿ったカウント和ベクトル |
| `detected_mask` | list[bool] | 元データにその遺伝子が存在したか(R2 参照) |

### `guide_level.parquet`

主キー: `(dataset_id, cell_line, context, guide_id)`
+ `target_gene`, `n_cells`, `counts`, `kd_efficiency`

`kd_efficiency = 1 - (該当 guide の細胞でのターゲット遺伝子 CPM) / (同一 batch の NTC の CPM)`
値域は `[-inf, 1]` にクリップせず生値で保存し、フィルタは下流に任せる。

### `de_tables/{dataset_id}_{cell_line}_{context}_d{depth}_s{seed}.parquet`

主キー: `(target_gene, gene)`
+ `log2fc`, `pvalue`, `padj`, `is_significant`, `n_real`

**計算手続きは cell-eval2 の `vcc2026` preset に完全一致させること。**
自前で Wilcoxon を書かず、`cell_eval2` を呼ぶか、
呼べない場合は `docs/de_recipe.md` に書いた手続きを 1 行ずつ照合すること。
要点:

1. 細胞ごとに total を 1e6 に正規化
2. 対照群での平均発現 > 5 CPM の遺伝子のみを検定対象にする(**対照のみで判定**)
3. 両側 Wilcoxon rank-sum
4. log2FC = log2((摂動群の CPM 算術平均 + 1e-9) / (対照群の CPM 算術平均 + 1e-9))
5. BH 補正は **フィルタ後の遺伝子集合に対して、摂動ごとに独立に**適用
6. 有意 = `padj < 0.05`

### `noise_model.parquet`

主キー: `(dataset_id, cell_line, context, gene)`
+ NTC における `mean_cpm`, `var_cpm`, `detection_rate`, `nb_dispersion`

---

## 遺伝子軸について(要注意)

- **内部表現は必ず Ensembl gene ID (バージョン番号なし)**。gene symbol は使わない。
- 最終的な提出は VCC2026 の 18,533 遺伝子軸(`gene_names.csv`)に揃える必要があるが、
  このファイルはチャレンジ登録後に入手する。
  **未入手の間は `configs/canonical_genes.yaml` の `axis: "ensembl_protein_coding"` を使い、
  `gene_names.csv` が `data/external/` に置かれたら自動でそちらに切り替わる設計にすること。**
- Orion は GRCh38 2024-A リファレンス準拠。他は異なる可能性が高いので、
  各データセットのリファレンス版を `docs/dataset_notes/` に記録すること。

---

## 深度(sequencing depth)の扱い — 設計上の重要点

VCC2026 の採点リファレンスは **400 細胞 / median 20,000 UMI/cell**。
しかし公開データの多くはこれより浅い:

| dataset | 概算 median UMI/cell | 20k に到達可能か |
|---|---|---|
| `vcc2025` (H1, Flex) | > 50,000(論文値。本物の訓練データは未入手のため未実測 — Phase1時点ではチャレンジ登録待ち) | ✅ 可(未実測だが論文値から確度高) |
| `orion` | **実測 29,650**(HCT116_Batch1、1バッチのみ。バッチ間変動は要複数確認) | ✅ **可(実測更新。旧記載「⚠️ほぼ届く」から上方修正)** |
| `replogle` (k562_essential) | **実測 13,396**(`obs.UMI_count` 中央値、CZI再処理版。GWPS全体は未計測) | ❌ 不可 |
| `nadig` | **実測 Jurkat=10,160 / HepG2=15,641**(`obs.UMI_count` 中央値、各株全細胞) | ❌ 不可(両株とも) |
| `jiang` | 要確認(**ブロック中**: `.rds` (Seurat) 形式でこの Python 環境では読めない。`docs/dataset_notes/jiang.md` で人間の判断を仰いだ) | 要確認 |

*実測日: 2026-08-23。詳細根拠は各 `docs/dataset_notes/<id>.md` を参照。*

**カウントは間引けても増やせない。** したがって:

- 各データセットについて **複数深度**(例: 2k, 4k, 8k, 16k, および到達可能な最大値)で
  DE 表を作る。二項間引き(binomial thinning)を使う。
- 深度を明示的な共変量として保持し、下流の有意性モデルが
  「深度 20k のときの n_real」を外挿できるようにする。
- **深度を揃えずに DE 表を混ぜることを禁止する。** n_real は深度に強く依存するため、
  混ぜた瞬間に教師信号が壊れる。

同様に細胞数も 400 に固定すること(シードを変えて複数回サンプリング、既定 5 回)。

---

## ディレクトリ構成

```
vcc2026/
  CLAUDE.md              ← このファイル
  PLAN.md                ← フェーズ別タスクと受け入れ条件
  pyproject.toml
  configs/
    datasets.yaml        ← データセットレジストリ(URL, DOI, ライセンス)
    cell_lines.yaml      ← 株名正規化 + p53/RB1 等のステータス
    canonical_genes.yaml
  scripts/
    inspect_dataset.py   ← R1 で必須。生データの構造を調べて notes を吐く
    download.py
    build_all.py
  src/vcc2026/
    io/adapters/{orion,jiang,replogle,nadig,vcc2025}.py
    harmonize/{genes,guides,cell_lines}.py
    reduce/{pseudobulk,downsample}.py
    de/recompute.py
    qc/checks.py
    schema.py            ← pandera スキーマ定義
  tests/
  docs/dataset_notes/
  reports/               ← QC 図表とログ
  data/{raw,interim,processed,external}/   ← gitignore
```

---

## 人間の判断が必要な箇所(勝手に決めない、必ず質問する)

以下に遭遇したら**作業を止めて報告する**こと。推測で進めない。

1. ダウンロード URL / DOI が `configs/datasets.yaml` の記載と一致しない、
   またはアクセスできない
2. `.obs` に guide 情報も target gene 情報も見つからない
3. マルチ guide(1 細胞に複数 guide)のデータで、
   シングル guide 細胞のフィルタ基準が不明
4. サニティチェック R3 のいずれかが失敗し、原因が特定できない
5. ライセンス表記が `configs/datasets.yaml` の記載と異なる
6. ディスク使用量が 200 GB を超えそうになった場合
