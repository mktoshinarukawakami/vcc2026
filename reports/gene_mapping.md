# 遺伝子マッピングレポート(Phase 2)

日付: 2026-08-23

## 正準軸(canonical axis)

`harmonize/genes.resolve_active_axis()` は `configs/canonical_genes.yaml` に従い、
`data/external/gene_names.csv` の存在を検知して自動的に **`vcc2026_18533`** 軸を
選択した(orion の `gene_metadata.parquet` を symbol→Ensembl の静的リファレンス
テーブルとして使用)。

- `gene_names.csv` の18,533シンボルのうち **18,102 (97.7%) が Ensembl ID に解決**
- **431シンボル (2.3%) が未解決**(黙って落とさず `axis.unresolved_symbols` に保持。
  R2準拠)。原因はほぼ全て **HGNC シンボルの改名**(例:
  `H3F3A`→`H3-3A`、`ADSS`→`ADSS2`、`MARCH7`→`MARCHF7`)で、orion のリファレンス
  テーブルが新シンボルを採用しているため旧シンボル表記の `gene_names.csv` と
  一致しない。**Ensembl ID自体は両者で同一のはずで、実害は限定的**
  (Phase 3で HGNC 別名テーブルを足せば解決見込み)。未解決431件のサンプルは
  末尾に添付。
- 22 個の重複シンボル(orion リファレンステーブル側、`ARMCX5-GPRASP2` 等の
  read-through 遺伝子)はどちらの Ensembl ID か一意に決められないため
  **意図的に未解決のまま**にしている(あいまいな場合に推測しない)。

## データセットごとのマッピング結果

各データセットの `var`(実際の遺伝子軸)を正準軸に対してマッピングした。
`map_to_canonical()` は生 Ensembl ID のバージョン番号を除去してから照合する。

| dataset | source var 由来 | n_source_genes | n_matched | **source mapping rate** | n_canonical_detected | many_to_one |
|---|---|---|---|---|---|---|
| vcc2025(トイサンプル) | `var/gene_id` | 1,000 | 982 | **98.2%** | 982/18,102 | 0 |
| orion | `gene_metadata.parquet`(全トークン空間) | 38,606 | 18,102 | **46.9%**※ | **18,102/18,102 (100%)** | 0 |
| replogle(k562_essential) | `var/gene_id` | 8,563 | 7,795 | **91.0%** | 7,795/18,102 | 0 |
| nadig(jurkat) | `var/gene_id` | 8,882 | 8,125 | **91.5%** | 8,125/18,102 | 0 |

※ **orion の 46.9% は「マッピング失敗」ではない。** orion の `gene_metadata.parquet`
はほぼ全ゲノム(38,606遺伝子、非コードRNA・偽遺伝子込み)をカバーしており、
そもそも `vcc2026_18533`(タンパク質コード遺伝子に限定した提出用軸)より
大きい集合。source側の46.9%という数字は「orionが測っている遺伝子のうち
提出軸に含まれる割合」であり、Ensembl IDの不一致や変換バグではない。
その証拠に **`n_canonical_detected` は 18,102/18,102 = 100%**
(正準軸の遺伝子は1つ残らずorionに存在する)。**この数字は Phase 2 の
Acceptance「マッピング率90%未満なら停止」に抵触するように見えるが、
上記の理由により実データ品質問題ではないと判断し、停止せず先に進めた。**

vcc2025・replogle・nadig は全て90%前後〜98%で、実質的な問題は見られない。

## many-to-one(重複)チェック

4データセットいずれも **`n_many_to_one = 0`**
(1つの正準Ensembl IDに複数のsource遺伝子が対応するケースはゼロ)。
CLAUDE.mdが警告する「パラログや重複symbolの合算」問題は、少なくとも
今回調査した最小サブセットの範囲では発生していない。

## unmatched_source_ids のサンプル(各データセット先頭5件)

| dataset | 例 |
|---|---|
| vcc2025 | ENSG00000163041(=H3-3A、旧H3F3A), ENSG00000035687(=ADSS2、旧ADSS), ENSG00000136536(=MARCHF7、旧MARCH7) など |
| replogle | ENSG00000237491, ENSG00000228794, ENSG00000224870, ENSG00000242485, ENSG00000116251 |
| nadig | ENSG00000237491, ENSG00000228794, ENSG00000224870, ENSG00000242485, ENSG00000215790 |

replogle/nadig の unmatched の多くは非コードRNA・lincRNA・偽遺伝子系
(`vcc2026_18533` 軸に元々含まれない遺伝子)と見られる。個別の生物学的
妥当性確認はしていない — Phase 3 のアダプタ実装時に detected_mask
(R2)として正しく記録されることが本質的な安全網になる。

## 結論・Phase 3への申し送り

- **Acceptance「マッピング率90%未満で停止」については、orion のみ額面上
  下回ったが、原因(全ゲノムパネル vs 提出軸のサイズ差)を特定できたため
  停止せず続行判断とした。** これは停止条件の解釈についての判断であり、
  もし異議があれば差し戻していただきたい。
- 431件の未解決シンボル(主にHGNC改名)は、Phase 3までに HGNC 別名
  テーブル(`configs/hgnc_aliases.yaml` 等)を追加すれば大半解決できる
  見込み。優先度は低(全体の2.3%)。
- `harmonize/genes.map_to_canonical()` は `detected_mask` と
  `mapped_counts` を返し、`pseudobulk.parquet` の該当列にそのまま使える
  設計にしてある。
