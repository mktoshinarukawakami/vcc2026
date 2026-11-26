# orion (X-Atlas/Orion, Huang et al. 2025)

調査日: 2026-08-23

## 取得したファイル(最小サブセット)

HuggingFace `Xaira-Therapeutics/X-Atlas-Orion` から:
- `data/raw/orion/LICENSE.md`, `README.md`
- `data/raw/orion/metadata/gene_metadata.parquet`(881,915 bytes)
- `data/raw/orion/data/HCT116_Batch1.parquet`(327,620,255 bytes)
- `data/raw/orion/data/HEK293T_Batch1.parquet`(370,263,016 bytes)

HCT116 が99バッチ、HEK293T が223バッチに分割されている(`data/{line}_Batch{N}.parquet`)。
各バッチ ~300-400MB。**フル取得は約520GB — Phase 2 で `streaming=True` /
`allow_patterns` を使った段階的取得が必須。**

⚠️ **重要な発見: `configs/datasets.yaml` に記載の「h5ad」ではなく Parquet 形式。**
1細胞1行、非ゼロ遺伝子のみを `gene_token_id`(int list)+ `gene_expression`
(float list)のトークン化リストとして格納する、ML学習向けの疎行列表現。
h5ad の CSR とは根本的に異なるパース方法が必要。

⚠️ **ライセンス: `cc-by-nc-sa-4.0`(HuggingFace card_data で確認)。**
`configs/datasets.yaml` は `license: "VERIFY"` のままだった。
**非商用(NC)ライセンスであり、VCC2026チャレンジでの利用可否は要確認
→ 人間の判断が必要(トリガー #5 に準ずる: ライセンスが要確認かつ利用制限がある)。**

## 実データのスキーマ(pyarrow で確認)

```
gene_token_id: list<int64>       # 非ゼロ遺伝子のトークンID(可変長)
gene_expression: list<double>    # 対応するカウント値
cell_barcode: string
sample: string                   # 例 'HCT116_Batch1'
num_features: int64              # 検出guide数(このバッチでは常に2 = dual guide)
guide_target: string             # 例 'ST14_P1P2-1|ST14_P1P2-2'
gene_target: string              # 例 'ST14'。NTC ラベルは 'Non-Targeting'(先頭大文字!)
n_genes_by_counts: int64
total_counts: double
total_counts_mt: double
pct_counts_mt: double
pass_guide_filter: int64         # HCT116_Batch1 では全行 1(既にフィルタ済み export)
```

`metadata/gene_metadata.parquet`(38,606 行、全バッチ共通のトークン空間):

```
ensembl_id: str      # 例 'ENSG00000290825'(バージョンなし)
gene_name: str        # 例 'DDX11L2'
gene_token_id: int64  # gene_token_id の逆引きキー
```

## 実測統計(HCT116_Batch1, 18,549 細胞)

- `gene_target` の NTC ラベル: **`"Non-Targeting"`**(datasets.yaml/CLAUDE.md
  の想定 `"non-targeting"` と大文字小文字が違う — ハーモナイズ時に正規化必須)
- `total_counts` 中央値: **29,650**(このバッチ限定。datasets.yaml記載の
  「median >16,000」より高いが、1バッチのみのサンプルなのでバッチ間変動の
  可能性あり。複数バッチでの確認が必要 — CLAUDE.md 深度テーブルの
  「⚠️ ほぼ届くが要確認」を「バッチによっては20k到達済み」に更新できる可能性)
- `n_genes_by_counts` 中央値: 6,457
- `pass_guide_filter` はこのバッチで全行 `1`(既にフィルタ済みで export
  されている可能性 — 他バッチも同様か要確認。フィルタ落ちした細胞は
  そもそもこの parquet に含まれていない可能性が高い → R2 の「除外件数を
  ログに残す」ためには、フィルタ前の生細胞数を別途知る必要がある)

## アダプタ実装方針

1. **h5ad 前提の `scripts/inspect_dataset.py` は orion には使えない。**
   別途 `orion` 専用の pyarrow ベースの検査経路が必要
   (`pass_guide_filter`, `gene_target` 分布などは今回 pandas で直接確認した)。
2. gene_token_id リストを `gene_metadata.parquet` の `gene_token_id → ensembl_id`
   で展開し、38,606トークン空間から canonical axis へ再インデックスする。
   疎リスト → 密ベクトルの変換はバッチ単位でチャンク処理し、1バッチ
   (~18,000細胞 × 300-400MB)ごとにメモリに乗る範囲で行う。
3. `gene_target` の `"Non-Targeting"` を harmonize 層で `"non-targeting"`
   に正規化する(他4データセットとの表記統一)。
4. `guide_target` はパイプ区切りの dual-guide ペア文字列
   (例 `ST14_P1P2-1|ST14_P1P2-2`)。vcc2025 と同形式。
5. `pass_guide_filter` が全バッチで常に1かどうか要確認。もし0の行が
   他バッチに存在すれば、それを guide 呼び出し不能セルとして R2 に従い
   件数をログに残して除外する。
6. cell_line は `sample` 列のプレフィックス(`HCT116_` / `HEK293T_`)から
   決定する。
7. Phase 2 のダウンロードは HuggingFace `huggingface_hub.snapshot_download`
   で `allow_patterns=["data/HCT116_*.parquet", ...]` を使い、
   バッチ単位で段階的に取得・処理・削除(ディスク容量 R6 の200GB上限対策)
   するパイプラインが必要。
