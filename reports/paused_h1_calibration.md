# 中断点: H1 転写検証 / κ-λ 較正 (2026-08-27 停止)

## 中断理由

ユーザー指摘: H1 での κ 較正は、VCC2026 の A/B/C が orion (HCT116/HEK293T) や
replogle/nadig (K562, RPE1, Jurkat, HepG2) の株から**遠い場合にのみ**有効な代理。
A/B/C がこれらの株に近ければ、H1(多能性幹細胞、あらゆる分化株から遠い)での較正値は
本番の挙動と大きくズレる可能性がある。**先に A/B/C の細胞株同定
(`scripts/identify_context.py`, `reports/context_identification.md`) を行う必要がある。**
この作業はその同定結果待ちで一時停止。

## 完成したもの(このまま使える)

### 1. δ の compositional bias 診断 — 数学的に確定した結論

`scripts/nmae_diagnosis.py` → `reports/nmae_diagnosis.md`
`scripts/nmae_diagnosis_b.py` → `reports/nmae_diagnosis_b.md` (条件A/B/C/D切り分け)
`scripts/delta_centering_experiment.py` → `reports/delta_centering.md` (centering各種試行、失敗)
`scripts/delta_centering_exact.py` → `reports/delta_centering_exact.md` (**決定的な反証**)

**確定した結論**:
- self_log2fc(ターゲット自身)の質量損失を一律再分配しても non-target 遺伝子への
  系統バイアスは実質ゼロ(条件B ≈ 条件A)。
- downstream delta を適用すると gate該当(実測対照CPM≥5) non-target 遺伝子の
  pred_lfc 中央値が +0.04 前後、正の割合63%前後にシフトする(条件C)。
- **この+0.04シフトは renormalization のバグではない。** セル単位で厳密に
  加重合計を保存する(数学的に compositional artifact をゼロにすることが保証された)
  実装に置き換えても、同じ+0.04が再現した。つまり「多数の遺伝子がわずかに底上げされ、
  少数の遺伝子が大きく抑制される」という非対称構造の下で中央値が正に寄るのは、
  合計保存制約下での必然的な統計的帰結であり、修正すべきバグではない。
- δ の centering(重み付き平均法・Jensen補正済み線形法・中央値法いずれも)は
  この+0.04を消せない。**②のレンダラ設計を centering 方向で進める根拠はない。**

### 2. H1 実データでの転写そのものの検証 — 部分完了、強い経験的裏付けあり

`scripts/h1_transfer_verification.py` → 実行中断(下記参照)、`reports/h1_transfer_verification.md`
は**まだ書き出されていない**(スクリプトはループ完了後に一括で書く設計だったため、
中断時点で未生成)。ただし個々の κ 実行結果は
`data/interim/h1_transfer_verification/kappa_{0.05,0.1,0.15,0.2}/agg_results.csv`
に残っており、以下を既に確認済み:

**検証1(参照側 compositional 構造、実測データのみ)**: スクリプトの `verification1()`
関数は実行されたはずだが、標準出力ログに値が記録されていない(grep で見つからず) —
**再開時に真っ先に再実行して値を確認すること**(この関数はコストが低く数秒で終わる)。

**検証2+3a(κ sweep, λ=1.0, v4スタイルレンダラ + 実測 cell-eval2 スコアリング)**:
100件の実測 H1 held-out ターゲットに対し、実際に `cell-eval2 run --preset vcc2026`
を回して得た **本物の** `de_wilcoxon_lfc_nmae`:

| kappa | nmae_median | nmae_mean | pds_median |
|---|---|---|---|
| 0.05 | 1.058 | 1.061 | 0.545 |
| 0.10 | 1.186 | 1.200 | 0.545 |
| 0.15 | 1.337 | 1.346 | 0.566 |
| 0.20 | 1.438 | 1.461 | 0.520 |
| 0.30 | (未完了、プロセスkill済み) | | |
| 0.50〜1.0 | 未実行 | | |

**kappa=0.15 での H1 実測 NMAE median=1.337 は、実際の A/B/C 提出(v4-k015, kappa=0.15,
lambda=1.0)の real NMAE=1.398 と非常に近い。** これは強い状況証拠:
(a) NMAE は kappa に対して単調増加(kappa=0.05でも既に1.058、1.0を下回る点が
    このレンジには存在しない)、
(b) H1(orionと全く異なる幹細胞株)でも A/B/C 実測とほぼ同じ NMAE 水準が再現する
    ことから、**「転写そのものが逆方向」という仮説が、少なくとも H1 については
    強く支持される**。ただし今回の一時停止理由(A/B/C の株がorion/replogle/nadigに
    近ければH1較正はズレる)により、この数値をそのままA/B/C設計に使うのは早計。

**検証3b(λ sweep, kappa=0.3固定)**: 未実行(kappa=0.3の実行中に中断したため、
lambda sweep のループには到達していない)。

### まだ手を付けていないこと

- `verification1()` の実測出力値の確認(再実行のみで良い、安価)。
- kappa=0.3, 0.5, 0.75, 1.0 の実行(kappa=0.3は中断時に kill、ディレクトリ
  `data/interim/h1_transfer_verification/kappa_0.3/` に不完全な中間ファイルが
  残っている可能性があるため、再開時は削除してから再実行すること)。
- lambda sweep (0.1, 0.25, 1.0, 4.0, 16.0 @ kappa=0.3) 全体。
- `reports/h1_transfer_verification.md` の生成(スクリプト末尾で一括書き出しの
  ため、中断時点では存在しない — 再開後、既存の `data/interim/h1_transfer_verification/kappa_*`
  ディレクトリを再利用するようスクリプトを改修すれば、既に終わった分の再計算は不要)。

## 未提出の資産

- `data/interim/vcc_submission_v4_k040/prediction_v4_k040.vcc`: κ=0.40 の検証提出用
  ファイル(v4設計、centering無し)、まだ提出していない。今回の一連の診断結果を
  踏まえると、この検証枠自体の意義が薄れている可能性がある(centering/kappa単体
  スイープではなく、株同定の結果を踏まえた再設計が先)。

## 再開時に最初にすべきこと

1. `reports/context_identification.md`(現在作業中)の結論を確認する。
2. A/B/C が orion/replogle/nadig/jiang のいずれかの株に近いと判定された場合:
   H1較正値は参考程度に留め、**同定された近縁株の実測データ**があればそちらで
   同様の κ/λ 較正をやり直す。
3. A/B/C がどの手元株にも近くないと判定された場合:
   H1較正(このファイルの数値)を暫定的な設計根拠として採用してよい。
4. いずれの場合も、`verification1()` の値をまず確認し、compositional構造が
   実データとどれだけ整合するかを見てから、κ sweep を完走させる。
