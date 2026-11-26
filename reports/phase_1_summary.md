# Phase 1 — 調査(コードを書く前)

日付: 2026-08-23

## やったこと

1. `scripts/inspect_dataset.py` を実装。ローカルパスに加えて **http(s) URL を
   `fsspec` 経由の backed 読み込みで受け付ける**拡張を入れた
   (GEO の 5〜9GB クラスの h5ad を一切ダウンロードせずに `.obs`/`.var`/`.X`
   の構造だけ調べられる — R5 の「backed mode / chunk 読み」を徹底)。
   anndata の3種類の on-disk エンコーディング
   (plain array / modern categorical / legacy `__categories`)を解決する
   `_resolve_column` を実装し、`context_A.h5ad` で動作確認済み。
2. 5データセットのうち **4つ**(vcc2025, orion, replogle, nadig)の実構造を
   確認し、`docs/dataset_notes/<id>.md` に記録した。
   残る **jiang は R (Seurat `.rds`) 形式でこの Python 環境では読めず、
   ブロック中**(詳細は下記・`docs/dataset_notes/jiang.md`)。
3. 各 notes 末尾に「アダプタ実装方針」を記載。
4. `configs/datasets.yaml` の `VERIFY` マークのうち判明した項目を実測値で
   更新。`CLAUDE.md` の深度テーブルも実測値で更新。

## 取得した最小サブセット(ディスク使用量 5.3GB、上限200GBに対し余裕あり)

| dataset | 取得物 | サイズ | 手法 |
|---|---|---|---|
| vcc2025 | `H1-VCC-2025-training.h5ad`(cell-eval2同梱トイサンプル) | 4.8MB | 直接DL |
| orion | HCT116_Batch1 + HEK293T_Batch1 parquet + gene_metadata | 667MB | 直接DL(HF) |
| replogle | k562_essential control+DE h5ad(CZIミラー) | 4.7GB | 直接DL(S3) |
| nadig | jurkat + hepg2 raw h5ad(GEO, 9.4GB+5.6GB) | **0MB(未DL)** | **remote backed 読み込みのみ** |
| jiang | README のみ | 1.5KB | ブロック中(下記) |

## Acceptance 確認

| 条件 | 結果 |
|---|---|
| `docs/dataset_notes/` に5ファイル、すべて実出力を含む | ⚠️ **4/5**。jiang は構造未確認のためブロッカーの記録のみ |
| CLAUDE.md の深度テーブルの「要確認」が実測値で埋まっている | ⚠️ **4/5 埋まった**。jiang のみ未確認のまま(ブロック中) |
| この時点で人間にレビューを依頼して停止する | ✅ 今がその停止点 |

**Phase 1 は厳密には未完了(jiang が残っている)。** ただし PLAN.md の指示
「Phase 1 完了時点で必ず停止して報告」と、CLAUDE.md の複数の停止条件に
該当する事項が見つかったため、jiang の扱いを含めて人間の判断を仰ぐために
ここで一度立ち止まる。

---

## 人間の判断が必要な事項(CLAUDE.md の停止条件に該当)

### 1. jiang: R (Seurat `.rds`) 形式でこの環境では読めない 🔴 最重要

Zenodo (`10.5281/zenodo.14518762`) 自体はアクセス可能・ライセンスも
`cc-by-4.0` で確認済みだが、収録データは全て `.rds`(Seurat オブジェクト、
各2.6〜5.6GB)。この環境に R がなく、`.rds` は部分読み込みもできないため、
**「最小サブセットだけ調べる」が原理的に不可能**。

CLAUDE.md はこのデータセットを「文脈転写関数を学習するための最重要データ」
と位置づけている。選択肢:

- (a) R + Seurat + sceasy/zellkonverter をこの環境にインストールする
  (時間・ディスクコスト不明、フルセットアップは重い可能性)
- (b) 最小の TGFB1 ファイル(2.64GB)だけ試験取得し、R セットアップの
  実現可能性を先に検証する
- (c) 他4データセットを先に Phase 2〜5 まで進め、jiang は後回しにする
- (d) 別の入手経路(著者への問い合わせ等)を探す

詳細: `docs/dataset_notes/jiang.md`

### 2. orion のライセンスが `cc-by-nc-sa-4.0`(非商用)

`configs/datasets.yaml` は `license: "VERIFY"` のままだったが、
HuggingFace の card data で `cc-by-nc-sa-4.0` と確認できた。
**VCC2026 チャレンジでの学習データとしての利用が規約上問題ないか、
人間側での確認が必要**(Claude Code はチャレンジ規約にアクセスできない)。

### 3. vcc2025 の本物の訓練データは未入手

`cell-eval2` リポジトリ同梱のファイルは 600細胞・6ターゲットのみの
トイサンプルで、CLAUDE.md が要求する「300ターゲット・H1」の本物ではない。
本物の入手には `virtualcellchallenge.org` への登録が必要
(`configs/datasets.yaml` に記載済みの通り)。**登録作業は人間側で行う
必要がある。**

### 4. replogle: figshare への直接アクセスが WAF にブロックされる

`plus.figshare.com` への `curl` は AWS WAF のチャレンジページを返す。
CZI ミラー経由では成功したため実害はないが、`configs/datasets.yaml` の
ソース優先順位を figshare → CZI に入れ替えた。ブラウザ経由なら figshare
自体にもアクセスできる可能性があるが、自動化には不向きという認識で
問題ないか確認したい。

---

## 副次的な発見(判断は不要だが共有しておきたい事項)

- **orion の実データは h5ad ではなく Parquet**(1細胞1行、
  `gene_token_id`/`gene_expression` のトークン化疎リスト形式)。
  アダプタの実装方法が他4データセットと大きく異なる。
- **orion の NTC ラベルは `"Non-Targeting"`**(先頭大文字)。他データセットの
  `"non-targeting"` と表記が異なり、harmonize 層での正規化が必須。
- **orion は少なくとも1バッチで median UMI 29,650 を確認** — CLAUDE.md
  の「⚠️ほぼ届くが要確認」から「✅可」に上方修正できる可能性が高い
  (複数バッチでの追試が望ましい)。
- **replogle (k562_essential) に著者計算済みDE結果が同梱**
  (`.uns/de_results_wilcoxon`, 2,058ターゲット×~10,000遺伝子分、
  2000万行)。Phase 5 の交差検証用リファレンスとして有用。
- **nadig の obs 列構成は replogle と完全一致**(同一ライブラリ設計との
  記載通り)。アダプタコードを共通化できる見込み。
- nadig の実際のソースは `configs/datasets.yaml` に URL 未記載だったが、
  GEO `GSE264667` として特定・確認できた。

## 人間の判断結果(2026-08-23 追記)

| 事項 | 決定 |
|---|---|
| jiang (Rの`.rds`ブロッカー) | **後回し**。他4データセットのPhase 2〜5を先に進める。`configs/datasets.yaml` の `datasets.jiang.status: deferred` に反映済み |
| vcc2025 (本物データ未入手) | **当面トイサンプルのまま進める**。ユーザーは virtualcellchallenge.org に登録済みだが、サイトが未認証だとダウンロードリンクすら見せないクライアントサイドレンダリングのため、Claude Code 側からは取得不可。本物データの取得は先送り |
| orion (CC-BY-NC-SA-4.0 ライセンス) | **問題なし、Phase 2 で本格利用してよい** |

これで Phase 1 の停止条件はすべて解消。Phase 2(ダウンロードとハーモナイズ基盤)
に進める状態。

## Phase 2 以降への申し送り

- `scripts/inspect_dataset.py` の remote 読み込み機能は Phase 2/3 の
  ダウンロード判断(「本当に必要な分だけ取る」)にも再利用できる。
- orion 専用の parquet 検査経路(pyarrow ベース)を別途用意する必要がある
  (`inspect_dataset.py` は h5ad 前提)。
- ディスク使用量は現時点で 5.3GB。Phase 2 のフルダウンロード
  (orion だけで520GB規模)は R6 の200GB上限と真正面から衝突するため、
  **全データセットを同時にフル取得するのではなく、必要な部分だけを
  都度ストリーミング処理して破棄する設計が必須**(すでに
  `configs/datasets.yaml` の orion note に記載)。
