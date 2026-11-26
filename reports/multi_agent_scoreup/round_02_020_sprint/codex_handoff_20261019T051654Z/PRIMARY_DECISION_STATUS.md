# 主比較bestの判定記録（全候補集計前）

VERIFIED: 0.2 sprintのPB routeは停止。事前登録主比較bestはVALでeligible alphaがなく、選択alpha=None、保存済み判定FAIL。STATEはNOT_EVALUATED。guide定義未決のためTrack Aは暫定で、guide leakageはNOT_CHECKED。gate変更・緩和・再実行は行っていない。

この記録は主比較の確定済み出力だけを転記する。残り候補の診断実行とbaseline比較は継続中で、SEALED_RESULTS/21項目最終報告の代わりではない。後続TEST結果から主比較候補を変更しない。

根拠: [best.json](/home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A2_linear/work/decide/best.json)、SHA-256 `2ea13b11ec6aeb02611cbfe320913cc15faa8353ba7ada166164dbc20bd716c2`。runtime=1349.9 s（context読込後の計測）。

## VAL alpha選択

| alpha | eligible | median Δcentered cosine | median MSE相対低下 | median ΔPDS-like | PDS guard |
|---|---|---:|---:|---:|---|
| 0.25 | False | 0.06050300 | 0.02238434 | -0.02492392 | False |
| 0.5 | False | 0.05936243 | 0.01849071 | -0.04252778 | False |
| 0.75 | False | 0.05678999 | 0.01626850 | -0.05027237 | False |
| 1.0 | False | 0.05542777 | 0.01511662 | -0.05441264 | False |

## alpha=1 TEST（参考用。選択されたalphaではない）

選択alphaにおけるTEST fold metricsはNOT_APPLICABLE。以下を選択結果へ昇格しない。

| fold | centered cosine | strong quartile cosine | top-100 sign | MSE proxy | same-target retrieval | PDS-like |
|---|---:|---:|---:|---:|---:|---:|
| F1 | 0.17359235 | 0.32955626 | 0.69000000 | 0.95126351 | 0.79294814 | 0.78228183 |
| F2 | 0.01597084 | 0.01079776 | 0.51000000 | 0.99888381 | 0.53121756 | 0.54939105 |
| F3 | 0.01709748 | 0.01639763 | 0.51500000 | 0.99929878 | 0.56321759 | 0.56384736 |
| F4 | 0.23051421 | 0.38200690 | 0.77000000 | 0.90230602 | 0.76501787 | 0.73480631 |

| gate | PASS folds / required | result |
|---|---|---|
| axis_mask_exact | 4/4 | PASS |
| centered_cosine | 1/3 | FAIL |
| leakage_zero | 4/4 | PASS |
| mse_proxy | 0/3 | FAIL |
| nonfinite_zero | 4/4 | PASS |
| pds_like | 1/3 | FAIL |
| same_target_retrieval | 0/3 | FAIL |
| strong_quartile_cosine | 1/3 | FAIL |
| top100_sign | 2/3 | FAIL |

全統計gate同時PASS=0/4。NaN/Inf=0は保存済みnonfinite_zeroからの推論で、axis/maskは全4 fold PASS。検出可能leakage gateはPASSだが、guide/cell ledgerによる完全な非漏洩証明ではない。zero/meanとの差は他候補の完了後に集計する。

記録UTC: 2026-10-19T05:48:31.858676+00:00。今回開始したheavy job=0、submit/upload=0、Safe production変更=0。
