# 完了済み3 artifactの独立算術照合

作成UTC: 2026-10-19T06:19:30.608223+00:00。**VERIFIED:** completed `best.json` / `zero.json` / `mean_of_other_contexts.json`のscalarのみを読んだ。新しい評価・fit・matrix decode・他candidate・process/log pollは実施していない。

**主比較bestはFAIL、selected alpha=None。下表のbest alpha=1はINFORMATION_ONLY / NOT_SELECTEDであり、採用候補・選択alpha・official scoreではない。** zeroもalpha=None。meanはVAL alpha=1.0を選んだが最終FAILで、selected resultとalpha1 infoは完全一致した。guide leakageは **NOT_CHECKED**。TEST結果からwinnerを選び直さない。

全数値は`gates_alpha1_info.per_fold`のreference-amplitude条件。zeroはpure zero、meanはpure meanを同条件で測ったbaselineである。

## 実測metric水準

| fold | candidate/reference | centered | strong Q4 | top100 | MSE | same-target | PDS-like |
|---|---|---:|---:|---:|---:|---:|---:|
| F1 | safe_analog_v0 | 0.060705471 | 0.183106521 | 0.610000000 | 0.984980183 | 0.794953671 | 0.787536553 |
| F1 | zero | 0.000000000 | 0.000000000 | 0.000000000 | 1.000000000 | 0.500000000 | 0.500000000 |
| F1 | mean_of_other_contexts | 0.140016988 | 0.339151763 | 0.660000000 | 0.945931908 | 0.877001333 | 0.818599935 |
| F1 | best α1 info | 0.173592349 | 0.329556264 | 0.690000000 | 0.951263507 | 0.792948136 | 0.782281828 |
| F2 | safe_analog_v0 | 0.010199062 | 0.013172693 | 0.510000000 | 0.999094390 | 0.609994116 | 0.608475411 |
| F2 | zero | 0.000000000 | 0.000000000 | 0.000000000 | 1.000000000 | 0.500000000 | 0.500000000 |
| F2 | mean_of_other_contexts | 0.020331716 | 0.024448022 | 0.520000000 | 0.998996167 | 0.595435415 | 0.610390780 |
| F2 | best α1 info | 0.015970835 | 0.010797761 | 0.510000000 | 0.998883808 | 0.531217563 | 0.549391049 |
| F3 | safe_analog_v0 | 0.009102812 | 0.011018390 | 0.510000000 | 0.999280657 | 0.583336282 | 0.589862336 |
| F3 | zero | 0.000000000 | 0.000000000 | 0.000000000 | 1.000000000 | 0.500000000 | 0.500000000 |
| F3 | mean_of_other_contexts | 0.017964199 | 0.016605537 | 0.510000000 | 0.999442303 | 0.576054391 | 0.603984949 |
| F3 | best α1 info | 0.017097481 | 0.016397633 | 0.515000000 | 0.999298781 | 0.563217595 | 0.563847362 |
| F4 | safe_analog_v0 | 0.070723065 | 0.107870019 | 0.590000000 | 0.990092572 | 0.832473774 | 0.845469730 |
| F4 | zero | 0.000000000 | 0.000000000 | 0.000000000 | 1.000000000 | 0.500000000 | 0.500000000 |
| F4 | mean_of_other_contexts | 0.206206234 | 0.329860977 | 0.750000000 | 0.914766230 | 0.869293208 | 0.846006955 |
| F4 | best α1 info | 0.230514212 | 0.382006904 | 0.770000000 | 0.902306015 | 0.765017875 | 0.734806306 |

## best α1診断 − baselineの差

以下は全metricの単純差`best−baseline`。MSEのみ負が改善で、他5項目は正が改善。relative MSE reductionも別列に示す。

| fold | baseline | Δcentered | Δstrong Q4 | Δtop100 | ΔMSE | Δsame-target | ΔPDS-like | MSE relative reduction |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| F1 | safe_analog_v0 | +0.112886878 | +0.146449743 | +0.080000000 | -0.033716676 | -0.002005535 | -0.005254725 | +3.423082% |
| F1 | zero | +0.173592349 | +0.329556264 | +0.690000000 | -0.048736493 | +0.292948136 | +0.282281828 | +4.873649% |
| F1 | mean_of_other_contexts | +0.033575361 | -0.009595499 | +0.030000000 | +0.005331599 | -0.084053197 | -0.036318107 | -0.563635% |
| F2 | safe_analog_v0 | +0.005771773 | -0.002374932 | +0.000000000 | -0.000210582 | -0.078776553 | -0.059084362 | +0.021077% |
| F2 | zero | +0.015970835 | +0.010797761 | +0.510000000 | -0.001116192 | +0.031217563 | +0.049391049 | +0.111619% |
| F2 | mean_of_other_contexts | -0.004360881 | -0.013650261 | -0.010000000 | -0.000112359 | -0.064217852 | -0.060999731 | +0.011247% |
| F3 | safe_analog_v0 | +0.007994669 | +0.005379243 | +0.005000000 | +0.000018123 | -0.020118687 | -0.026014974 | -0.001814% |
| F3 | zero | +0.017097481 | +0.016397633 | +0.515000000 | -0.000701219 | +0.063217595 | +0.063847362 | +0.070122% |
| F3 | mean_of_other_contexts | -0.000866719 | -0.000207904 | +0.005000000 | -0.000143522 | -0.012836796 | -0.040137587 | +0.014360% |
| F4 | safe_analog_v0 | +0.159791147 | +0.274136884 | +0.180000000 | -0.087786557 | -0.067455899 | -0.110663424 | +8.866500% |
| F4 | zero | +0.230514212 | +0.382006904 | +0.770000000 | -0.097693985 | +0.265017875 | +0.234806306 | +9.769398% |
| F4 | mean_of_other_contexts | +0.024307978 | +0.052145926 | +0.020000000 | -0.012460215 | -0.104275333 | -0.111200649 | +1.362120% |

## 照合結果と限界

**算術照合PASS:** 3 candidates×4 folds×6 metricsの72個の保存deltaを独立再計算し、最大residual=0.0。3 artifact間のSafe reference差は厳密に0。zeroの24個の期待特性は実データ保存値で完全一致した（全fold: centered/strong/top100=0、MSE=1、same-target/PDS-like=.5）。

bestはF1/F4でmeanよりcenteredとtop100が高いが、全4 foldでmeanよりsame-targetとPDS-likeが低い。best MSEはmeanよりF1で悪化、F2/F3/F4で低下した。これはalpha1診断差の説明だけで、主比較のalpha=None/FAILを変更しない。

NaN/Inf・axis・leakage gate flagsはartifact報告値で、元matrixからの再監査を行っていない。guide NOT_CHECKEDをleakage=0の証明へ置換しない。sealed proxyからofficial Overallを計算していない。

## 出典SHA-256

- [best.json](/home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A2_linear/work/decide/best.json): `2ea13b11ec6aeb02611cbfe320913cc15faa8353ba7ada166164dbc20bd716c2`、46,615 bytes、既存reported runtime 1349.9 s。
- [zero.json](/home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A2_linear/work/decide/zero.json): `cb17eb909d052e5e5fbb3e6fe42ad8ba52eeebeb375fcfd3345502d28341499f`、7,582 bytes、既存reported runtime 873.2 s。
- [mean_of_other_contexts.json](/home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A2_linear/work/decide/mean_of_other_contexts.json): `f0f7a20e60a7ebc28c53f98bc84a67220293a2bddbaafe900ad3b5c158b6c0b9`、13,669 bytes、既存reported runtime 888.9 s。

## 作業・resource記録

新規出力は本MDと同名JSONのみ、exclusive createで既存fileを上書きしない。JSONは全精度float値・比較方向・72算術receipt・24 zero-property receiptを保存し、後のformatter集計と独立に比較できる。

初回schema読取りの実測wall 0.02秒、peak RSS 12,332 KiB。生成処理の書込み前wall 0.001034秒、process peak RSS 17,980 KiB。これらは各commandの値であり、全task peakの推測ではない。heavy jobs 0、Safe書込み0、submit/upload 0。
