# Context A / B / C 細胞種同定メモ

作成日: 2026-08-21

## 背景

`context_A.h5ad`, `context_B.h5ad`, `context_C.h5ad` の `obs` には
`context`, `ntc_id`, `target_gene` のみが格納されており、細胞種
(cell type)を示すラベルは存在しない。`uns` も空。`manifest.json`
にもcontext A/B/Cが何の細胞種かは明記されていない。

各h5adファイルは各contextの **non-targeting (control) 細胞のみ**
(各18,400細胞、生カウント、18,533遺伝子)を含む。
`target_gene`カテゴリも `non-targeting` の1種類のみだった。

## Method

1. 各h5adのX(CSR形式スパース行列, 生カウント)から、遺伝子ごとの
   疑似バルク平均発現 (`sum(counts)/n_cells`) と発現細胞割合
   (`n_cells_expressing/n_cells`) を計算。
2. 系譜特異的マーカー遺伝子パネル(免疫系, 上皮系, 間葉系, 肝細胞,
   内皮, 神経, 幹細胞, 筋, 骨, 膵臓, 脂肪細胞など)と照合し、
   各contextで高発現しているマーカーを抽出。
3. ハウスキーピング/ミトコンドリア/リボソーム遺伝子を除外した上で、
   各contextの発現細胞割合>50%かつ発現量上位の遺伝子を無バイアスに
   抽出し、追加の細胞種同定手がかりとした。
4. 系譜マスター転写因子(`TP63`, `MITF`など)と性染色体連鎖遺伝子
   (`DDX3Y`, `EIF1AY`, `UTY`)を追加確認し、ドナー性別を推定して
   細胞株の同定精度を上げた。

使用ツール: `h5py`, `numpy` (uv経由、venv不要)。scanpy/anndataは
本タスクでは不要だった(生のHDF5構造を直接読み取り)。

## Result

| Context | 推定細胞種 | 確度 | 根拠 |
|---|---|---|---|
| **A** | **Jurkat**(T細胞白血病株、未成熟CD4+ T細胞) | 高 | `CD3D/E/G`, `TRAC`, `TRBC1`, `CD2`, `CD5`, `CD7`, `LEF1`, `TCF7` 高発現。`PTCRA`(pre-TCRα, 未成熟胸腺細胞マーカー)陽性、`CD4`陽性/`CD8A`・`CD8B`陰性という典型的なJurkat表現型。Y連鎖遺伝子(`DDX3Y`,`EIF1AY`,`UTY`)陽性=男性由来(Jurkatの由来と一致) |
| **B** | **RPE-1**(網膜色素上皮由来株、hTERT-RPE1) | 高 | `MITF`(RPE/メラノサイトのマスター転写因子)陽性、`VIM`が極めて高発現しつつ`KRT7/8/17`も共発現(RPE1に特徴的な間葉様・上皮混合表現型)、`CDKN2A`高発現。Y連鎖遺伝子が完全に陰性=女性由来(RPE1の由来と一致) |
| **C** | **ケラチノサイト/扁平上皮系**(HaCaT様、基底細胞様) | 中〜高(系譜は高確度、株名は推定) | `TP63`(扁平上皮・基底細胞のマスター転写因子)が非常に高発現(99.5%細胞)。`KRT5/14/13/15`(基底ケラチン)、`ITGB4/ITGA6`(基底膜接着分子・ヘミデスモソーム)、`CDH1`陽性。Y連鎖遺伝子陽性=男性由来(HaCaTの由来と一致するが他候補も否定できない) |

## 補足・限界

- h5adに`cell_type`メタデータが含まれていないため、上記は発現プロファイルからの
  推定であり、実測ラベルによる検証ではない。
- A(Jurkat)とB(RPE-1)はマーカーの一致度・特異性が非常に高く確度が高い。
- Cは「扁平上皮/ケラチノサイト系統」という同定は確実性が高いが、
  具体的な株名(HaCaTなど)は他候補(A431等、ただしA431は女性由来のため
  男性由来という本データの所見とは矛盾)もあり参考情報。

## 追加調査(2026-08-21追記): DepMap依存性/変異ステータス/既存Perturb-seqとの重複

ユーザーからの追加観点(DepMap依存性スコア、TP53/RB1/STK11変異ステータス、
既存Perturb-seq公開株[HepG2, Jurkat, HCT116, HEK293T, K562, RPE1, A549,
MCF7, HT29, HAP1, BxPC3]との重複)を受けて追加確認した。

### 1. Context Cの候補リスト照合(追加マーカー)

上記11候補のうちA=Jurkat, B=RPE-1は既に一致。残りの候補についてContext Cで
系統特異マーカーを追加確認した結果、**いずれも一致しなかった**:

| 候補株 | 想定系統 | 確認マーカー | Context Cでの結果 |
|---|---|---|---|
| HCT116, HT29 | 大腸 | `CDX2`,`VIL1`,`MUC2`,`MUC13`,`CEACAM5` | 全て検出限界以下 |
| HEK293T | 腎(胎児由来) | `PAX8`,`PAX2`,`LRP2` | 全て検出限界以下 |
| A549 | 肺胞(腺癌) | `NKX2-1`,`SFTPC`,`SFTPB`,`NAPSA` | ほぼ検出限界以下(`NKX2-1`は微弱) |
| HepG2 | 肝臓 | `ALB`,`AFP`,`HNF4A`,`APOB` | 全て検出限界以下(前回確認済み) |
| MCF7 | 乳腺 | `ESR1`,`GATA3`,`PGR` | 全て検出限界以下〜微弱 |
| BxPC3 | 膵外分泌 | `PRSS1`,`CPA1`,`CELA3A`,`AMY2A` | 全て検出限界以下 |
| K562, HAP1 | 骨髄系/赤芽球系 | `GATA1`,`KLF1`,`HBB`,`MPO` | 全て検出限界以下(前回確認済み) |

一方でContext Cは `TP63`(基底細胞マスターTF, 99.5%細胞で高発現)、
`KRT5/14/13/15`(基底ケラチン)に加え、`SCGB1A1`(気道クラブ細胞マーカー,
mean=8.3, 55.5%細胞)、`FOXA1`(内胚葉/気道系TF, 77.8%細胞)が陽性という
**気道基底上皮(basal airway epithelium)様のシグネチャー**を示した。
候補として調べた免疫不死化気管支上皮株 HBEC3-KT は女性ドナー由来と判明し、
Context C(Y連鎖遺伝子陽性=男性由来)とは性別が矛盾するため除外した。

**結論: Context Cは提示された11の既知公開Perturb-seq株のいずれとも
一致しない可能性が高い。** validation partition (`manifest.json`の
`"partition": "val"`)であることを踏まえると、これは意図的に用意された
未知/held-outな細胞コンテキスト(汎化性能を測るための新規株)である
可能性が高い。具体的な株名の特定は本データだけでは困難(基底気道上皮/
扁平上皮系という系統推定までが限界)。

### 2. TP53/RB1/STK11変異ステータス(Web検索による確認)

| Context | 株 | TP53 | RB1 / STK11 | 出典 |
|---|---|---|---|---|
| A | Jurkat | **変異(機能欠損)**: heterozygous nonsense mutation。加えてNOTCH1活性化変異、PTEN変異、MSH2/MSH6変異(MSI-high)も報告 | 直接のデータ未確認(Jurkat RB1-KO派生株がCellosaurusに存在すること自体は親株がRB1保持である傍証。STK11は未確認) | [A genome-wide survey of mutations in the Jurkat cell line (PMC5941560)](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC5941560/), [Cellosaurus Jurkat CVCL_0065](https://www.cellosaurus.org/CVCL_0065) |
| B | RPE-1 | **野生型(WT)**: 親株のhTERT-RPE1はTP53 WTを維持することが明記されており、まさにこの性質のためDNA損傷応答・ゲノム安定性研究の"正常対照"として広く使われる。ただし継代培養中にp53喪失クローンが選択されうる点は要注意 | 直接のデータ未確認(近二倍体核型を維持する"正常様"株という性質から、RB1/STK11もWTである可能性が高いが未検証) | [Robust p53 phenotypes in telomerase-immortalized human cells (PMC11837864)](https://pmc.ncbi.nlm.nih.gov/articles/PMC11837864/) |
| C | 未確定 | 不明(株が特定できていないため調査不可) | 不明 | — |

**実務上のポイント(ユーザー指摘の通り)**: A(Jurkat)はp53機能欠損のため、
摂動後のDNA損傷応答/p53標的遺伝子誘導プログラムは弱い・出ない可能性が高い。
B(RPE-1)はp53 WTのため、同プログラムが正常に誘導される可能性が高い。
両者は好対照の「p53応答あり/なし」のペアになっている。

なお `pert_counts.csv` の摂動対象300遺伝子(`ABCD1`,`ACLY`,`ADNP`,...)を
`TP53/MDM2/MDM4/ATM/ATR/CHEK1/CHEK2/CDKN1A/RB1/STK11/CDKN2A/BAX/NOTCH1/PTEN`
と突合したところ **一致なし**。つまりp53/RBパスウェイ自体は摂動対象では
なく、あくまで300遺伝子摂動に対する**二次的な(細胞株依存の)ストレス応答**
としてp53ステータスが効いてくる、という位置づけ。

### 3. DepMap依存性スコアのカバレッジ

- **Jurkat**: がん細胞株としてDepMap/Project Achillesの主要CRISPRスクリーニング
  パネル(1000株超)に含まれている可能性が高い(白血病株は広くカバーされている)。
  300遺伝子分のChronos/CERESスコアを取得するには depmap.org の公開ダウンロード
  (CRISPR gene effect行列)からJurkat行 × 300遺伝子列を抽出する必要があり、
  本セッションではファイルサイズの都合上バルクダウンロードは未実施。
- **RPE-1**: 非がん(hTERT不死化)株であるため、DepMap Achillesの主要パネルには
  **含まれていない可能性が高い**(個別研究(Hart lab, Sabatini lab等)での
  CRISPR生存スクリーニングデータは存在するが、DepMap標準リリースとは別ソース)。
  依存性の事前分布が必要な場合はRPE-1特異的な公開CRISPRスクリーニング論文
  (例: Hart et al. 2015 "High-Resolution CRISPR Screens..."、あるいは
  Replogle et al. 2022のRPE-1 genome-wide Perturb-seq自体のガイドドロップアウト)
  を参照するのが妥当。
- **Context C**: 株が特定できていないためDepMapカバレッジも不明。上記の通り
  既知11株と一致しないため、DepMapに存在する可能性自体が低い。

### 4. 次のアクション候補(未実施・要望があれば対応)

- depmap.org の公開CRISPR gene effect matrix(CSV)をダウンロードし、
  Jurkat行 × `pert_counts.csv`の300遺伝子で実際のChronos依存性スコアを抽出。
- Cellosaurus/COSMIC/CCLE MutationsデータでJurkat・RPE-1のRB1/STK11状態を
  直接確認(現状はTP53のみ確度高く確認済み)。
- Context Cについて、STR/SNPフィンガープリンティングや提供元(このVCCデータの
  配布元)のドキュメント・READMEが別途あればそれを確認するのが最も確実。

## Layer 3 検出力モデル用ベースライン統計(2026-08-21追記)

Control(non-targeting)細胞から、実験デザイン(BH多重検定のmと、
摂動対象300遺伝子の応答予測)に必要な統計量を計算した。

### Method

各contextについて、control細胞プール全体を1つの疑似バルクサンプルとして扱い、
遺伝子ごとに以下を算出(全て生カウントから直接計算、正規化は今回CPMのみ):

- **CPM**(疑似バルク) = `sum(counts_g) / sum(counts_all_genes) × 10^6`
  (個々の細胞のCPMではなく、control細胞全体をプールした集計値。
  独立フィルタリングとしてBHの妥当性を保つ標準的な方法)
- **mean_count_per_cell** = `sum(counts_g) / n_cells`
- **variance** = 細胞間の生カウントの分散(母分散, `E[X²]-E[X]²`)
- **fano_factor** = `variance / mean`(1に近いほどPoisson的、大きいほど過分散)
- **dropout_rate** = ゼロカウント細胞の割合 = `1 - (発現細胞数/n_cells)`

5 CPMゲート: `CPM > 5` を通過する遺伝子を「検定対象になりうる遺伝子」と定義。

計算対象: 全18,533遺伝子(3ファイル分)+ 摂動対象300遺伝子に絞った専用テーブル。

出力ファイル(このディレクトリ):
- `gene_stats_context_A.csv` / `_B.csv` / `_C.csv` — 全18,533遺伝子 ×
  (CPM, mean_count_per_cell, dropout_rate, variance, fano_factor, pass_5CPM_gate)
- `target_gene_baseline_stats.csv` — 摂動対象300遺伝子 × 3コンテキストの
  上記統計 + `predicted_no_response`(5 CPMゲート未通過 = 応答なし予測)

### Result 1: 5 CPMゲートを通過する遺伝子数(BHの母数 m)

| Context | n_cells | total_counts | m(CPM>5通過遺伝子数) | 全遺伝子中の割合 |
|---|---|---|---|---|
| A (Jurkat) | 18,400 | 388,857,059 | **9,923** | 53.5% |
| B (RPE-1)  | 18,400 | 367,814,894 | **9,610** | 51.9% |
| C (未特定・基底気道上皮様) | 18,400 | 389,280,268 | **10,124** | 54.6% |

→ BH補正のmはコンテキストごとに約9,600〜10,100で、全18,533遺伝子の約半分。
  3コンテキスト共通で使う場合は最小のB(m=9,610)に合わせるか、
  コンテキストごとに個別のmを使うかは検定設計次第(後者を推奨:
  コンテキストごとに実際にテストする遺伝子集合が異なるため)。

### Result 2: 摂動対象300遺伝子のうち「5 CPM未満(=応答なし予測)」

300遺伝子中、ベースラインで5 CPM未満だった遺伝子(CRISPRiしても
転写レベルの変化が検出限界以下と予測される最重要フラグ):

| Context | 該当数 | 遺伝子 |
|---|---|---|
| A (Jurkat) | 1 / 300 | `S100A11` (CPM=0.12, dropout=99.8%) |
| B (RPE-1)  | 5 / 300 | `KIF21B`(CPM=0.22), `PHF11`(4.54), `PSMB9`(0.80), `ZKSCAN3`(2.61), `ZNF25`(1.84) |
| C (未特定) | 6 / 300 | `DRG2`(3.48), `KIF21B`(2.00), `PARP3`(4.95), `RBM4B`(4.62), `VIM`(2.02), `ZNF324`(4.81) |

**重要な所見**: この「応答なし予測」フラグはコンテキスト依存で、共通ではない
(例: `VIM`はA・Bでは非常に高発現(CPM 1626, 6132)だがCでは低発現(CPM 2.0)で
ゲート未通過。`KIF21B`はB・Cで未通過だがAでは通過)。したがって
「ターゲット遺伝子が発現していない→応答なしと予測すべき」という判定は
**コンテキストごとに個別に適用する必要がある**(全context共通のブラックリスト
は作れない)。`target_gene_baseline_stats.csv`の`predicted_no_response`列に
context×遺伝子単位でフラグ済み。

### Result 3: 分散・ドロップアウト率(検出力モデル用)

`target_gene_baseline_stats.csv`に300遺伝子×3コンテキスト分の
variance / fano_factor / dropout_rateを格納済み。傾向:

- 高発現遺伝子(例: `VIM`, `S100A11`, `PSMB9` がそれぞれ発現しているcontext)は
  fano_factorが3〜35程度まで大きく上昇(強い過分散、Poissonでは説明不可 →
  NB検出力モデルの分散パラメータ推定に生カウントのfano_factorをそのまま使うのは
  不適切で、gene-wise dispersion推定(edgeR/DESeq2型のshrinkage推定)を推奨)。
- 低発現・境界遺伝子(5 CPM近辺)はdropout_rateが80〜99%台に達し、
  検出力が構造的に低い(ゼロ過剰でNB分散推定も不安定になりやすい点に注意)。
- 摂動対象300遺伝子全体のCPM分布(中央値): A=58.0, B=42.9, C=44.2
  (最小〜最大: A: 0.12〜1626, B: 0.22〜6132, C: 2.00〜2353)。

### 補足・注意点

- 上記のCPM・分散はすべて**control細胞のみ**から算出したベースライン。
  実際の検定(摂動 vs control)ではperturbation側の疑似バルクも同様に
  計算し、DESeq2/edgeR等でgene-wise dispersion shrinkageをかけるのが
  標準的な流れ(このメモの値はその前段のスクリーニング用)。
- 5 CPMという閾値はユーザー指定に従ったもので、絶対的な基準ではない
  (もし解析パイプラインが別の閾値・別の正規化(TPM等)を使う場合は
  再計算が必要)。
- fano_factorはNaNの場合(mean=0)は空欄にしている。

## 解析スクリプト

`/tmp/claude-1000/-home-azureuser-vcc/a06f543b-1301-42ad-b338-16fedfb14af2/scratchpad/` に以下を保存(セッション終了後は消える可能性あり):
- `celltype_id.py` — マーカーパネルによる疑似バルク発現計算
- `top_genes.py` — 無バイアスな高発現遺伝子抽出
- `extra_markers.py` — 性染色体遺伝子・系譜TFの追加確認
- `context_C_more.py` — Context C候補株リストとの追加マーカー照合
- `gene_stats.py` — 5 CPMゲート・300標的遺伝子ベースライン・分散/ドロップアウト率の算出
