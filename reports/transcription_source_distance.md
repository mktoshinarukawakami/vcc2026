# Which control-only distance predicts the transfer-vs-coexpr regime?

Regime signal = coexpr_acc - transfer_acc (positive -> lean co-expression, the hold-out is 'far' from Orion). Jurkat +0.040, RPE1 -0.041.

A distance metric 'works' if it ranks Jurkat > RPE1 (Jurkat farther).

| line | coexpr_minus_transfer_acc | n_shared | d1_1-pearson_all | d2_1-spearman_all | d3_1-pearson_var2k | d4_1-pearson_TF | d5_mean_abs_log2ratio |
|---|---|---|---|---|---|---|---|
| Jurkat | 0.0400 | 8035 | 0.3129 | 0.2949 | 0.8784 | 0.3916 | 0.8632 |
| RPE1 | -0.0410 | 8089 | 0.3385 | 0.3316 | 0.6077 | 0.4232 | 0.9329 |

- **d1_1-pearson_all**: Jurkat 0.3129 vs RPE1 0.3385 -> wrong order
- **d2_1-spearman_all**: Jurkat 0.2949 vs RPE1 0.3316 -> wrong order
- **d3_1-pearson_var2k**: Jurkat 0.8784 vs RPE1 0.6077 -> PREDICTS regime (Jurkat farther)
- **d4_1-pearson_TF**: Jurkat 0.3916 vs RPE1 0.4232 -> wrong order
- **d5_mean_abs_log2ratio**: Jurkat 0.8632 vs RPE1 0.9329 -> wrong order