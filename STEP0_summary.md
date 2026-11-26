# Step 0: データ理解・細胞種同定・ベースライン統計(サマリー)

作成日: 2026-08-21

VCC 2026 (validation partition) の `context_A/B/C.h5ad` について、
本格的な摂動応答予測モデル設計に入る前段(Step 0)として行った
探索的解析のまとめ。詳細な根拠・生データは
[`celltype_identification.md`](./celltype_identification.md) と
各種CSVを参照。

---

## 0-1. データ構造

- `context_{A,B,C}.h5ad`: 各contextの **non-targeting(control)細胞のみ**
  (各18,400細胞、生カウント、18,533遺伝子、`obs`は`context`/`ntc_id`/
  `target_gene`のみで`cell_type`ラベルなし)。
- `manifest.json`: 300摂動遺伝子 × 3 context、各context
  control 18,400細胞・ground truth 138,400細胞(非公開)、
  1摂動あたり400細胞。
- `pert_counts.csv`: 摂動対象300遺伝子のリスト(essentiality/機能に
  関する一般遺伝子群。TP53/RB1/STK11等のp53・RBパスウェイ遺伝子は
  含まれない)。

## 0-2. 細胞種同定(control細胞の疑似バルク発現マーカーから推定)

| Context | 推定細胞種 | 確度 | ドナー性別(Y連鎖遺伝子で推定) |
|---|---|---|---|
| **A** | **Jurkat**(T細胞白血病株) | 高 | 男性 |
| **B** | **RPE-1**(hTERT-RPE1、網膜色素上皮株) | 高 | 女性 |
| **C** | 未特定(**基底気道上皮様**: `TP63`/`KRT5`/`KRT14`/`SCGB1A1`陽性) | 系統は高確度、株名は未特定 | 男性 |

- 判定根拠: 系譜特異的マーカー遺伝子パネル + 無バイアス高発現遺伝子抽出
  + 系譜マスターTF(`MITF`,`TP63`)+ 性染色体連鎖遺伝子(`DDX3Y`,`EIF1AY`,`UTY`)。
- **Context Cは既知の公開Perturb-seq株11種
  (HepG2, Jurkat, HCT116, HEK293T, K562, RPE1, A549, MCF7, HT29, HAP1, BxPC3)
  のいずれとも一致しない**ことを追加マーカー照合で確認済み(大腸・腎・肺胞・
  肝臓・乳腺・膵外分泌・骨髄系マーカーが全て陰性)。validation partitionと
  いう位置づけから、意図的なheld-out(未知)コンテキストの可能性が高い。

## 0-3. 変異ステータス・DepMapカバレッジ

| Context | 株 | TP53 | RB1/STK11 | DepMapカバレッジ |
|---|---|---|---|---|
| A | Jurkat | **変異(機能欠損)** — heterozygous nonsense変異が既報 | 未確認 | あり得る(がん株、Achillesパネル対象の可能性大、未取得) |
| B | RPE-1 | **野生型(WT)** — DNA損傷応答研究の標準対照株として使われる所以 | 未確認(近二倍体・正常様株のためWTの可能性が高いが未検証) | 低い可能性(非がん株、標準Achillesパネル外の可能性) |
| C | 未特定 | 不明 | 不明 | 不明(既知株と不一致のため低い可能性) |

→ AとBは「p53応答あり(B)/なし(A)」の好対照ペア。摂動対象300遺伝子自体には
  p53/RBパスウェイ遺伝子は含まれないため、これは**二次的なストレス応答の
  出やすさ**に効いてくる要因。

## 0-4. ベースライン発現統計(Layer 3 検出力モデル用)

Control細胞プールを疑似バルク1サンプルとして算出(CPM = カウント合計比)。

**5 CPMゲート(BHのm)**

| Context | m(CPM>5遺伝子数) | 全18,533中の割合 |
|---|---|---|
| A | 9,923 | 53.5% |
| B | 9,610 | 51.9% |
| C | 10,124 | 54.6% |

**摂動対象300遺伝子のうち「未発現(5CPM未満)→応答なし予測」**(context非共通):

| Context | 該当数 | 遺伝子 |
|---|---|---|
| A | 1/300 | `S100A11` |
| B | 5/300 | `KIF21B`, `PHF11`, `PSMB9`, `ZKSCAN3`, `ZNF25` |
| C | 6/300 | `DRG2`, `KIF21B`, `PARP3`, `RBM4B`, `VIM`, `ZNF324` |

**分散・ドロップアウト率**: 300標的×3contextで算出済み(`target_gene_baseline_stats.csv`)。
高発現遺伝子はFano因子3〜35の強い過分散を示すため、素の分散をそのまま検出力
モデルへ投入せず、gene-wise dispersion shrinkage(edgeR/DESeq2型)を推奨。

## 0-5. 出力ファイル一覧(`/home/azureuser/vcc/`)

| ファイル | 内容 |
|---|---|
| `celltype_identification.md` | 本サマリーの詳細版(method全文・根拠・出典URL) |
| `STEP0_summary.md` | 本ファイル(要約) |
| `gene_stats_context_{A,B,C}.csv` | 全18,533遺伝子 × (CPM, mean_count, dropout_rate, variance, fano_factor, pass_5CPM_gate) |
| `target_gene_baseline_stats.csv` | 摂動対象300遺伝子 × 3context の同統計 + `predicted_no_response`フラグ |

## 0-6. 既知の限界・未実施事項(Step 1以降の候補)

- Context Cの株名は未確定(系統[基底気道上皮]までは高確度)。STR/SNP
  フィンガープリンティングやデータ提供元ドキュメントがあれば確定可能。
- RB1/STK11の変異ステータスは未直接確認(Cellosaurus/CCLE個別確認が必要)。
- DepMap Chronos依存性スコアは実際の値を未取得(depmap.org公開データの
  バルクダウンロードが必要、Jurkat行 × 300遺伝子で抽出可能)。
- 上記CPM/分散はすべてcontrol(非摂動)細胞のみから算出したベースライン。
  実際の摂動 vs control検定にはperturbation側疑似バルクとgene-wise
  dispersion推定が別途必要。
