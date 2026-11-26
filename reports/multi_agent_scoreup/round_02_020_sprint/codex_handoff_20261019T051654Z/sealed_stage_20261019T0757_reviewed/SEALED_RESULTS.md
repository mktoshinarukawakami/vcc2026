# Track A A2 sealed results

Track A結果は **guide定義未決のため暫定**。Track B stopped at data admissibility; these results do not resolve its STOP_RECORD or authorize a submission.

VERIFIED best candidate verdict: **FAIL**. STATE: **NOT_EVALUATED**. Guide leakage: **NOT_CHECKED**.

**0.2 sprintのPB routeは停止** — bestの凍結gateがFAILのため、ユーザーの事前ルールを適用。STATEはNOT_EVALUATEDであり、STATEも実測FAILだったとは主張しない。gateの変更・緩和は行わない。

This report formats persisted A4 output only. No predictions, new metrics, model refits, or source NPZ reads were performed. All TEST metric values are VERIFIED as stored in the hashed source files; their external validity remains provisional.

## Frozen identities and provenance

- Split SHA-256: `22a4950e50a282fd0e018384212621f3293d69add5606bad3301571e3929ad60`
- Selection SHA-256: `ed3536db9c8de8e082757c8e59edb1a511027826be467d86b1eb2b3f089b3de4`
- grid_v1a SHA-256: `63758c57d78823c67109f78119240b8ae09131d48dc9e48207edd0fc20ae4576`
- Gene axis SHA-256: `e7f9a3f37c34fac61d98d2478eceec0806e2dffd19df49c7b9eb2f258fa42529`
- Gene mask SHA-256: `c780b38205e980516f7b17867cd17d69de10062a03c308afec2ff15f27ddae31`; n=6721
- All frozen A2/A4 code hashes and all 12 inner-selection file hashes were rechecked. Source NPZ hashes below are frozen declarations and were not rehashed in this formatting step.

VERIFIED documented grid history: split frozen 07:46:07 JST; grid_v1a mtime 07:57:40 JST; first documented inner metric smoke completed 08:21:53 JST on 2026-10-19. A3 recommended training-label KD gating for weak HEK293T R3. grid_v1a = grid_v1 × kd_gate {null, −0.5}, 332 configurations; features remain ungated. UNVERIFIED: absolute historical absence of any earlier real-data metric. See included static audit provenance.

## Fold and nested-selection identities

| Fold | Held-out context | VAL targets | TEST targets | Frozen family | Frozen configuration |
|---|---|---|---|---|---|
| F1 | K562_essential | 376 | 423 | tensor | tensor-5f519ce9fe |
| F2 | HCT116 | 3448 | 3672 | ridge_stack | ridge_stack-809c6f7f82 |
| F3 | HEK293T | 3496 | 3722 | ridge_stack | ridge_stack-5b405298b3 |
| F4 | RPE1 | 409 | 453 | tensor | tensor-6dccb4ce17 |

Inner winners are selections within input contexts, not sealed TEST metric summaries. The candidate named best uses its frozen per-fold family/configuration. No production winner is admitted here.

## Candidate overview

Statistical gate cells below show candidate − Safe for cosine, sign and retrieval/PDS metrics. The MSE gate cell instead shows the relative reduction (Safe − candidate) / Safe; 0.20 means a 20% reduction. These gate cells differ from the absolute metric levels in the comparison tables.

| Candidate | Selected VAL alpha | Selected verdict | Alpha=1 informational verdict | Runtime seconds |
|---|---|---|---|---|
| best | None — primary TEST NOT_APPLICABLE | FAIL | FAIL | 1349.9 |
| mean_of_other_contexts | 1 | FAIL | FAIL | 888.9 |
| zero | None — primary TEST NOT_APPLICABLE | FAIL | FAIL | 873.2 |
| ridge_stack | None — primary TEST NOT_APPLICABLE | FAIL | FAIL | 1679.2 |
| tensor | None — primary TEST NOT_APPLICABLE | FAIL | FAIL | 1392.1 |
| rrr | None — primary TEST NOT_APPLICABLE | FAIL | FAIL | 1136 |
| mean | 1 | FAIL | FAIL | 1742.5 |

## best

VAL alpha table (stored predeclared selection rule):

| Alpha | Eligible | Median MSE relative reduction | Median Δcentered cosine | Median Δstrong quartile | Median ΔPDS | PDS guard | Integrity | Reason |
|---|---|---|---|---|---|---|---|---|
| 0.25 | False | 0.02238433983 | 0.06050299877 | 0.08807577719 | -0.02492391977 | False | True |  |
| 0.5 | False | 0.01849070681 | 0.05936243311 | 0.08466667933 | -0.04252778419 | False | True |  |
| 0.75 | False | 0.01626850196 | 0.05678998853 | 0.07066817087 | -0.05027237254 | False | True |  |
| 1 | False | 0.0151166153 | 0.05542776702 | 0.06949576962 | -0.05441264308 | False | True |  |

Alpha selection reason: no eligible alpha. One global alpha is selected on VAL by the frozen rule; outer TEST never selects alpha.

### Primary TEST at selected alpha

**NOT_APPLICABLE: no eligible VAL alpha.** Persisted selected verdict is FAIL (reason: no alpha). Alpha=1 below is information only and is not a chosen alpha.

### Alpha=1 TEST — information only

VERIFIED persisted verdict: **FAIL**.

| Gate | F1 | F2 | F3 | F4 | Passed / required | Gate result |
|---|---|---|---|---|---|---|
| centered_cosine ≥ 0.15 | 0.1128868777; FAIL | 0.005771773403; FAIL | 0.007994668582; FAIL | 0.1597911472; PASS | 1 / 3 | FAIL |
| strong_quartile_cosine ≥ 0.2 | 0.1464497428; FAIL | -0.002374932335; FAIL | 0.005379242557; FAIL | 0.2741368844; PASS | 1 / 3 | FAIL |
| top100_sign ≥ 0.05 | 0.08; PASS | 0; FAIL | 0.005; FAIL | 0.18; PASS | 2 / 3 | FAIL |
| mse_proxy ≥ 0.2 | 0.0342308164; FAIL | 0.0002107732681; FAIL | -1.813653771e-05; FAIL | 0.08866499899; FAIL | 0 / 3 | FAIL |
| same_target_retrieval ≥ -1e-12 | -0.002005534828; FAIL | -0.07877655284; FAIL | -0.02011868679; FAIL | -0.06745589873; FAIL | 0 / 3 | FAIL |
| pds_like ≥ -0.01 | -0.005254725331; PASS | -0.05908436198; FAIL | -0.02601497434; FAIL | -0.1106634238; FAIL | 1 / 3 | FAIL |
| nonfinite_zero (all folds) | PASS | PASS | PASS | PASS | 4 / 4 | PASS |
| axis_mask_exact (all folds) | PASS | PASS | PASS | PASS | 4 / 4 | PASS |
| leakage_zero (all folds) | PASS | PASS | PASS | PASS | 4 / 4 | PASS |

Joint statistical passes: 0/4 (diagnostic). Each statistical gate independently requires ≥3/4; each integrity gate requires 4/4.

Differences are candidate − baseline; negative MSE is better. Values are stored metrics, and differences are arithmetic only. Pure zero/mean baselines use their alpha=1 informational records.

| Fold | Metric | Candidate | Safe analog | ΔSafe | Zero | ΔZero | Mean other | ΔMean |
|---|---|---|---|---|---|---|---|---|
| F1 | centered_cosine | 0.1735923487 | 0.06070547099 | 0.1128868777 | 0 | 0.1735923487 | 0.1400169881 | 0.0335753606 |
| F1 | strong_quartile_cosine | 0.3295562637 | 0.1831065209 | 0.1464497428 | 0 | 0.3295562637 | 0.3391517627 | -0.009595498973 |
| F1 | top100_sign | 0.69 | 0.61 | 0.08 | 0 | 0.69 | 0.66 | 0.03 |
| F1 | mse_proxy | 0.9512635069 | 0.9849801827 | -0.03371667579 | 1 | -0.04873649313 | 0.9459319077 | 0.005331599178 |
| F1 | same_target_retrieval | 0.7929481362 | 0.794953671 | -0.002005534828 | 0.5 | 0.2929481362 | 0.8770013333 | -0.08405319709 |
| F1 | pds_like | 0.7822818281 | 0.7875365534 | -0.005254725331 | 0.5 | 0.2822818281 | 0.818599935 | -0.03631810695 |
| F2 | centered_cosine | 0.01597083528 | 0.01019906188 | 0.005771773403 | 0 | 0.01597083528 | 0.02033171581 | -0.004360880528 |
| F2 | strong_quartile_cosine | 0.01079776081 | 0.01317269314 | -0.002374932335 | 0 | 0.01079776081 | 0.02444802211 | -0.0136502613 |
| F2 | top100_sign | 0.51 | 0.51 | 0 | 0 | 0.51 | 0.52 | -0.01 |
| F2 | mse_proxy | 0.9988838077 | 0.9990943901 | -0.0002105823898 | 1 | -0.001116192339 | 0.9989961667 | -0.0001123590141 |
| F2 | same_target_retrieval | 0.5312175628 | 0.6099941157 | -0.07877655284 | 0.5 | 0.03121756284 | 0.5954354153 | -0.06421785246 |
| F2 | pds_like | 0.5493910494 | 0.6084754114 | -0.05908436198 | 0.5 | 0.04939104944 | 0.61039078 | -0.06099973056 |
| F3 | centered_cosine | 0.01709748061 | 0.009102812029 | 0.007994668582 | 0 | 0.01709748061 | 0.01796419911 | -0.0008667185003 |
| F3 | strong_quartile_cosine | 0.01639763251 | 0.01101838995 | 0.005379242557 | 0 | 0.01639763251 | 0.01660553669 | -0.0002079041855 |
| F3 | top100_sign | 0.515 | 0.51 | 0.005 | 0 | 0.515 | 0.51 | 0.005 |
| F3 | mse_proxy | 0.9992987809 | 0.9992806575 | 1.812349133e-05 | 1 | -0.0007012190523 | 0.9994423032 | -0.0001435222962 |
| F3 | same_target_retrieval | 0.5632175949 | 0.5833362817 | -0.02011868679 | 0.5 | 0.0632175949 | 0.5760543907 | -0.01283679585 |
| F3 | pds_like | 0.5638473621 | 0.5898623364 | -0.02601497434 | 0.5 | 0.0638473621 | 0.6039849491 | -0.04013758702 |
| F4 | centered_cosine | 0.2305142125 | 0.07072306527 | 0.1597911472 | 0 | 0.2305142125 | 0.2062062341 | 0.02430797831 |
| F4 | strong_quartile_cosine | 0.3820069036 | 0.1078700192 | 0.2741368844 | 0 | 0.3820069036 | 0.3298609772 | 0.05214592642 |
| F4 | top100_sign | 0.77 | 0.59 | 0.18 | 0 | 0.77 | 0.75 | 0.02 |
| F4 | mse_proxy | 0.9023060151 | 0.990092572 | -0.0877865569 | 1 | -0.09769398491 | 0.9147662304 | -0.01246021527 |
| F4 | same_target_retrieval | 0.7650178749 | 0.8324737737 | -0.06745589873 | 0.5 | 0.2650178749 | 0.8692932075 | -0.1042753326 |
| F4 | pds_like | 0.734806306 | 0.8454697298 | -0.1106634238 | 0.5 | 0.234806306 | 0.8460069546 | -0.1112006486 |

### Integrity detail

Raw counts and detailed axis/leakage audit objects are not retained by sealed_decision. A true nonfinite_zero flag implies 0; a false flag leaves the count UNKNOWN. Guide leakage is NOT_CHECKED in every fold, irrespective of detected_leakage_zero.

| Mode | Fold | NaN/Inf count | Axis/mask exact | Detected leakage zero | Guide leakage |
|---|---|---|---|---|---|
| alpha1_information_only | F1 | 0 | True | True | NOT_CHECKED |
| alpha1_information_only | F2 | 0 | True | True | NOT_CHECKED |
| alpha1_information_only | F3 | 0 | True | True | NOT_CHECKED |
| alpha1_information_only | F4 | 0 | True | True | NOT_CHECKED |

Fit fingerprints identical VAL vs TEST: `{"F1": true, "F2": true, "F3": true, "F4": true}` (null for untrained references).


## mean_of_other_contexts

VAL alpha table (stored predeclared selection rule):

| Alpha | Eligible | Median MSE relative reduction | Median Δcentered cosine | Median Δstrong quartile | Median ΔPDS | PDS guard | Integrity | Reason |
|---|---|---|---|---|---|---|---|---|
| 0.25 | True | 0.01199670415 | 0.02920405079 | 0.04236974675 | 0.02571293257 | True | True |  |
| 0.5 | True | 0.02368325496 | 0.04322019693 | 0.06815357188 | 0.0202790886 | True | True |  |
| 0.75 | True | 0.02299786346 | 0.04715455002 | 0.07659999206 | 0.01274553212 | True | True |  |
| 1 | True | 0.02230670146 | 0.04973482651 | 0.0808788726 | 0.004916355413 | True | True |  |

Alpha selection reason: selected. One global alpha is selected on VAL by the frozen rule; outer TEST never selects alpha.

### Primary TEST at selected alpha 1.0

VERIFIED persisted verdict: **FAIL**.

| Gate | F1 | F2 | F3 | F4 | Passed / required | Gate result |
|---|---|---|---|---|---|---|
| centered_cosine ≥ 0.15 | 0.07931151711; FAIL | 0.01013265393; FAIL | 0.008861387082; FAIL | 0.1354831689; FAIL | 0 / 3 | FAIL |
| strong_quartile_cosine ≥ 0.2 | 0.1560452418; FAIL | 0.01127532896; FAIL | 0.005587146743; FAIL | 0.221990958; PASS | 1 / 3 | FAIL |
| top100_sign ≥ 0.05 | 0.05; PASS | 0.01; FAIL | 0; FAIL | 0.16; PASS | 2 / 3 | FAIL |
| mse_proxy ≥ 0.2 | 0.03964371635; FAIL | 9.831240834e-05; FAIL | -0.0001617621499; FAIL | 0.07608009974; FAIL | 0 / 3 | FAIL |
| same_target_retrieval ≥ -1e-12 | 0.08204766226; PASS | -0.01455870038; FAIL | -0.007281890936; FAIL | 0.03681943386; PASS | 2 / 3 | FAIL |
| pds_like ≥ -0.01 | 0.03106338162; PASS | 0.001915368587; PASS | 0.01412261269; PASS | 0.0005372247944; PASS | 4 / 3 | PASS |
| nonfinite_zero (all folds) | PASS | PASS | PASS | PASS | 4 / 4 | PASS |
| axis_mask_exact (all folds) | PASS | PASS | PASS | PASS | 4 / 4 | PASS |
| leakage_zero (all folds) | PASS | PASS | PASS | PASS | 4 / 4 | PASS |

Joint statistical passes: 0/4 (diagnostic). Each statistical gate independently requires ≥3/4; each integrity gate requires 4/4.

Differences are candidate − baseline; negative MSE is better. Values are stored metrics, and differences are arithmetic only. Pure zero/mean baselines use their alpha=1 informational records.

| Fold | Metric | Candidate | Safe analog | ΔSafe | Zero | ΔZero | Mean other | ΔMean |
|---|---|---|---|---|---|---|---|---|
| F1 | centered_cosine | 0.1400169881 | 0.06070547099 | 0.07931151711 | 0 | 0.1400169881 | 0.1400169881 | 0 |
| F1 | strong_quartile_cosine | 0.3391517627 | 0.1831065209 | 0.1560452418 | 0 | 0.3391517627 | 0.3391517627 | 0 |
| F1 | top100_sign | 0.66 | 0.61 | 0.05 | 0 | 0.66 | 0.66 | 0 |
| F1 | mse_proxy | 0.9459319077 | 0.9849801827 | -0.03904827497 | 1 | -0.05406809231 | 0.9459319077 | 0 |
| F1 | same_target_retrieval | 0.8770013333 | 0.794953671 | 0.08204766226 | 0.5 | 0.3770013333 | 0.8770013333 | 0 |
| F1 | pds_like | 0.818599935 | 0.7875365534 | 0.03106338162 | 0.5 | 0.318599935 | 0.818599935 | 0 |
| F2 | centered_cosine | 0.02033171581 | 0.01019906188 | 0.01013265393 | 0 | 0.02033171581 | 0.02033171581 | 0 |
| F2 | strong_quartile_cosine | 0.02444802211 | 0.01317269314 | 0.01127532896 | 0 | 0.02444802211 | 0.02444802211 | 0 |
| F2 | top100_sign | 0.52 | 0.51 | 0.01 | 0 | 0.52 | 0.52 | 0 |
| F2 | mse_proxy | 0.9989961667 | 0.9990943901 | -9.822337565e-05 | 1 | -0.001003833325 | 0.9989961667 | 0 |
| F2 | same_target_retrieval | 0.5954354153 | 0.6099941157 | -0.01455870038 | 0.5 | 0.09543541531 | 0.5954354153 | 0 |
| F2 | pds_like | 0.61039078 | 0.6084754114 | 0.001915368587 | 0.5 | 0.11039078 | 0.61039078 | 0 |
| F3 | centered_cosine | 0.01796419911 | 0.009102812029 | 0.008861387082 | 0 | 0.01796419911 | 0.01796419911 | 0 |
| F3 | strong_quartile_cosine | 0.01660553669 | 0.01101838995 | 0.005587146743 | 0 | 0.01660553669 | 0.01660553669 | 0 |
| F3 | top100_sign | 0.51 | 0.51 | 0 | 0 | 0.51 | 0.51 | 0 |
| F3 | mse_proxy | 0.9994423032 | 0.9992806575 | 0.0001616457875 | 1 | -0.0005576967561 | 0.9994423032 | 0 |
| F3 | same_target_retrieval | 0.5760543907 | 0.5833362817 | -0.007281890936 | 0.5 | 0.07605439075 | 0.5760543907 | 0 |
| F3 | pds_like | 0.6039849491 | 0.5898623364 | 0.01412261269 | 0.5 | 0.1039849491 | 0.6039849491 | 0 |
| F4 | centered_cosine | 0.2062062341 | 0.07072306527 | 0.1354831689 | 0 | 0.2062062341 | 0.2062062341 | 0 |
| F4 | strong_quartile_cosine | 0.3298609772 | 0.1078700192 | 0.221990958 | 0 | 0.3298609772 | 0.3298609772 | 0 |
| F4 | top100_sign | 0.75 | 0.59 | 0.16 | 0 | 0.75 | 0.75 | 0 |
| F4 | mse_proxy | 0.9147662304 | 0.990092572 | -0.07532634163 | 1 | -0.08523376964 | 0.9147662304 | 0 |
| F4 | same_target_retrieval | 0.8692932075 | 0.8324737737 | 0.03681943386 | 0.5 | 0.3692932075 | 0.8692932075 | 0 |
| F4 | pds_like | 0.8460069546 | 0.8454697298 | 0.0005372247944 | 0.5 | 0.3460069546 | 0.8460069546 | 0 |

### Alpha=1 TEST — information only

VERIFIED persisted verdict: **FAIL**.

| Gate | F1 | F2 | F3 | F4 | Passed / required | Gate result |
|---|---|---|---|---|---|---|
| centered_cosine ≥ 0.15 | 0.07931151711; FAIL | 0.01013265393; FAIL | 0.008861387082; FAIL | 0.1354831689; FAIL | 0 / 3 | FAIL |
| strong_quartile_cosine ≥ 0.2 | 0.1560452418; FAIL | 0.01127532896; FAIL | 0.005587146743; FAIL | 0.221990958; PASS | 1 / 3 | FAIL |
| top100_sign ≥ 0.05 | 0.05; PASS | 0.01; FAIL | 0; FAIL | 0.16; PASS | 2 / 3 | FAIL |
| mse_proxy ≥ 0.2 | 0.03964371635; FAIL | 9.831240834e-05; FAIL | -0.0001617621499; FAIL | 0.07608009974; FAIL | 0 / 3 | FAIL |
| same_target_retrieval ≥ -1e-12 | 0.08204766226; PASS | -0.01455870038; FAIL | -0.007281890936; FAIL | 0.03681943386; PASS | 2 / 3 | FAIL |
| pds_like ≥ -0.01 | 0.03106338162; PASS | 0.001915368587; PASS | 0.01412261269; PASS | 0.0005372247944; PASS | 4 / 3 | PASS |
| nonfinite_zero (all folds) | PASS | PASS | PASS | PASS | 4 / 4 | PASS |
| axis_mask_exact (all folds) | PASS | PASS | PASS | PASS | 4 / 4 | PASS |
| leakage_zero (all folds) | PASS | PASS | PASS | PASS | 4 / 4 | PASS |

Joint statistical passes: 0/4 (diagnostic). Each statistical gate independently requires ≥3/4; each integrity gate requires 4/4.

Differences are candidate − baseline; negative MSE is better. Values are stored metrics, and differences are arithmetic only. Pure zero/mean baselines use their alpha=1 informational records.

| Fold | Metric | Candidate | Safe analog | ΔSafe | Zero | ΔZero | Mean other | ΔMean |
|---|---|---|---|---|---|---|---|---|
| F1 | centered_cosine | 0.1400169881 | 0.06070547099 | 0.07931151711 | 0 | 0.1400169881 | 0.1400169881 | 0 |
| F1 | strong_quartile_cosine | 0.3391517627 | 0.1831065209 | 0.1560452418 | 0 | 0.3391517627 | 0.3391517627 | 0 |
| F1 | top100_sign | 0.66 | 0.61 | 0.05 | 0 | 0.66 | 0.66 | 0 |
| F1 | mse_proxy | 0.9459319077 | 0.9849801827 | -0.03904827497 | 1 | -0.05406809231 | 0.9459319077 | 0 |
| F1 | same_target_retrieval | 0.8770013333 | 0.794953671 | 0.08204766226 | 0.5 | 0.3770013333 | 0.8770013333 | 0 |
| F1 | pds_like | 0.818599935 | 0.7875365534 | 0.03106338162 | 0.5 | 0.318599935 | 0.818599935 | 0 |
| F2 | centered_cosine | 0.02033171581 | 0.01019906188 | 0.01013265393 | 0 | 0.02033171581 | 0.02033171581 | 0 |
| F2 | strong_quartile_cosine | 0.02444802211 | 0.01317269314 | 0.01127532896 | 0 | 0.02444802211 | 0.02444802211 | 0 |
| F2 | top100_sign | 0.52 | 0.51 | 0.01 | 0 | 0.52 | 0.52 | 0 |
| F2 | mse_proxy | 0.9989961667 | 0.9990943901 | -9.822337565e-05 | 1 | -0.001003833325 | 0.9989961667 | 0 |
| F2 | same_target_retrieval | 0.5954354153 | 0.6099941157 | -0.01455870038 | 0.5 | 0.09543541531 | 0.5954354153 | 0 |
| F2 | pds_like | 0.61039078 | 0.6084754114 | 0.001915368587 | 0.5 | 0.11039078 | 0.61039078 | 0 |
| F3 | centered_cosine | 0.01796419911 | 0.009102812029 | 0.008861387082 | 0 | 0.01796419911 | 0.01796419911 | 0 |
| F3 | strong_quartile_cosine | 0.01660553669 | 0.01101838995 | 0.005587146743 | 0 | 0.01660553669 | 0.01660553669 | 0 |
| F3 | top100_sign | 0.51 | 0.51 | 0 | 0 | 0.51 | 0.51 | 0 |
| F3 | mse_proxy | 0.9994423032 | 0.9992806575 | 0.0001616457875 | 1 | -0.0005576967561 | 0.9994423032 | 0 |
| F3 | same_target_retrieval | 0.5760543907 | 0.5833362817 | -0.007281890936 | 0.5 | 0.07605439075 | 0.5760543907 | 0 |
| F3 | pds_like | 0.6039849491 | 0.5898623364 | 0.01412261269 | 0.5 | 0.1039849491 | 0.6039849491 | 0 |
| F4 | centered_cosine | 0.2062062341 | 0.07072306527 | 0.1354831689 | 0 | 0.2062062341 | 0.2062062341 | 0 |
| F4 | strong_quartile_cosine | 0.3298609772 | 0.1078700192 | 0.221990958 | 0 | 0.3298609772 | 0.3298609772 | 0 |
| F4 | top100_sign | 0.75 | 0.59 | 0.16 | 0 | 0.75 | 0.75 | 0 |
| F4 | mse_proxy | 0.9147662304 | 0.990092572 | -0.07532634163 | 1 | -0.08523376964 | 0.9147662304 | 0 |
| F4 | same_target_retrieval | 0.8692932075 | 0.8324737737 | 0.03681943386 | 0.5 | 0.3692932075 | 0.8692932075 | 0 |
| F4 | pds_like | 0.8460069546 | 0.8454697298 | 0.0005372247944 | 0.5 | 0.3460069546 | 0.8460069546 | 0 |

### Integrity detail

Raw counts and detailed axis/leakage audit objects are not retained by sealed_decision. A true nonfinite_zero flag implies 0; a false flag leaves the count UNKNOWN. Guide leakage is NOT_CHECKED in every fold, irrespective of detected_leakage_zero.

| Mode | Fold | NaN/Inf count | Axis/mask exact | Detected leakage zero | Guide leakage |
|---|---|---|---|---|---|
| primary_test | F1 | 0 | True | True | NOT_CHECKED |
| primary_test | F2 | 0 | True | True | NOT_CHECKED |
| primary_test | F3 | 0 | True | True | NOT_CHECKED |
| primary_test | F4 | 0 | True | True | NOT_CHECKED |
| alpha1_information_only | F1 | 0 | True | True | NOT_CHECKED |
| alpha1_information_only | F2 | 0 | True | True | NOT_CHECKED |
| alpha1_information_only | F3 | 0 | True | True | NOT_CHECKED |
| alpha1_information_only | F4 | 0 | True | True | NOT_CHECKED |

Fit fingerprints identical VAL vs TEST: `null` (null for untrained references).


## zero

VAL alpha table (stored predeclared selection rule):

| Alpha | Eligible | Median MSE relative reduction | Median Δcentered cosine | Median Δstrong quartile | Median ΔPDS | PDS guard | Integrity | Reason |
|---|---|---|---|---|---|---|---|---|
| 0.25 | False | 0 | 1.734723476e-18 | 0 | 0 | True | True |  |
| 0.5 | False | 0 | 0 | 0 | 0 | True | True |  |
| 0.75 | False | 0 | 0 | 0 | 0 | True | True |  |
| 1 | False | -0.006489722124 | -0.04172422179 | -0.05507073572 | -0.2239536023 | False | True |  |

Alpha selection reason: no eligible alpha. One global alpha is selected on VAL by the frozen rule; outer TEST never selects alpha.

### Primary TEST at selected alpha

**NOT_APPLICABLE: no eligible VAL alpha.** Persisted selected verdict is FAIL (reason: no alpha). Alpha=1 below is information only and is not a chosen alpha.

### Alpha=1 TEST — information only

VERIFIED persisted verdict: **FAIL**.

| Gate | F1 | F2 | F3 | F4 | Passed / required | Gate result |
|---|---|---|---|---|---|---|
| centered_cosine ≥ 0.15 | -0.06070547099; FAIL | -0.01019906188; FAIL | -0.009102812029; FAIL | -0.07072306527; FAIL | 0 / 3 | FAIL |
| strong_quartile_cosine ≥ 0.2 | -0.1831065209; FAIL | -0.01317269314; FAIL | -0.01101838995; FAIL | -0.1078700192; FAIL | 0 / 3 | FAIL |
| top100_sign ≥ 0.05 | -0.61; FAIL | -0.51; FAIL | -0.51; FAIL | -0.59; FAIL | 0 / 3 | FAIL |
| mse_proxy ≥ 0.2 | -0.01524885232; FAIL | -0.0009064308217; FAIL | -0.0007198603699; FAIL | -0.01000656736; FAIL | 0 / 3 | FAIL |
| same_target_retrieval ≥ -1e-12 | -0.294953671; FAIL | -0.1099941157; FAIL | -0.08333628168; FAIL | -0.3324737737; FAIL | 0 / 3 | FAIL |
| pds_like ≥ -0.01 | -0.2875365534; FAIL | -0.1084754114; FAIL | -0.08986233644; FAIL | -0.3454697298; FAIL | 0 / 3 | FAIL |
| nonfinite_zero (all folds) | PASS | PASS | PASS | PASS | 4 / 4 | PASS |
| axis_mask_exact (all folds) | PASS | PASS | PASS | PASS | 4 / 4 | PASS |
| leakage_zero (all folds) | PASS | PASS | PASS | PASS | 4 / 4 | PASS |

Joint statistical passes: 0/4 (diagnostic). Each statistical gate independently requires ≥3/4; each integrity gate requires 4/4.

Differences are candidate − baseline; negative MSE is better. Values are stored metrics, and differences are arithmetic only. Pure zero/mean baselines use their alpha=1 informational records.

| Fold | Metric | Candidate | Safe analog | ΔSafe | Zero | ΔZero | Mean other | ΔMean |
|---|---|---|---|---|---|---|---|---|
| F1 | centered_cosine | 0 | 0.06070547099 | -0.06070547099 | 0 | 0 | 0.1400169881 | -0.1400169881 |
| F1 | strong_quartile_cosine | 0 | 0.1831065209 | -0.1831065209 | 0 | 0 | 0.3391517627 | -0.3391517627 |
| F1 | top100_sign | 0 | 0.61 | -0.61 | 0 | 0 | 0.66 | -0.66 |
| F1 | mse_proxy | 1 | 0.9849801827 | 0.01501981734 | 1 | 0 | 0.9459319077 | 0.05406809231 |
| F1 | same_target_retrieval | 0.5 | 0.794953671 | -0.294953671 | 0.5 | 0 | 0.8770013333 | -0.3770013333 |
| F1 | pds_like | 0.5 | 0.7875365534 | -0.2875365534 | 0.5 | 0 | 0.818599935 | -0.318599935 |
| F2 | centered_cosine | 0 | 0.01019906188 | -0.01019906188 | 0 | 0 | 0.02033171581 | -0.02033171581 |
| F2 | strong_quartile_cosine | 0 | 0.01317269314 | -0.01317269314 | 0 | 0 | 0.02444802211 | -0.02444802211 |
| F2 | top100_sign | 0 | 0.51 | -0.51 | 0 | 0 | 0.52 | -0.52 |
| F2 | mse_proxy | 1 | 0.9990943901 | 0.000905609949 | 1 | 0 | 0.9989961667 | 0.001003833325 |
| F2 | same_target_retrieval | 0.5 | 0.6099941157 | -0.1099941157 | 0.5 | 0 | 0.5954354153 | -0.09543541531 |
| F2 | pds_like | 0.5 | 0.6084754114 | -0.1084754114 | 0.5 | 0 | 0.61039078 | -0.11039078 |
| F3 | centered_cosine | 0 | 0.009102812029 | -0.009102812029 | 0 | 0 | 0.01796419911 | -0.01796419911 |
| F3 | strong_quartile_cosine | 0 | 0.01101838995 | -0.01101838995 | 0 | 0 | 0.01660553669 | -0.01660553669 |
| F3 | top100_sign | 0 | 0.51 | -0.51 | 0 | 0 | 0.51 | -0.51 |
| F3 | mse_proxy | 1 | 0.9992806575 | 0.0007193425437 | 1 | 0 | 0.9994423032 | 0.0005576967561 |
| F3 | same_target_retrieval | 0.5 | 0.5833362817 | -0.08333628168 | 0.5 | 0 | 0.5760543907 | -0.07605439075 |
| F3 | pds_like | 0.5 | 0.5898623364 | -0.08986233644 | 0.5 | 0 | 0.6039849491 | -0.1039849491 |
| F4 | centered_cosine | 0 | 0.07072306527 | -0.07072306527 | 0 | 0 | 0.2062062341 | -0.2062062341 |
| F4 | strong_quartile_cosine | 0 | 0.1078700192 | -0.1078700192 | 0 | 0 | 0.3298609772 | -0.3298609772 |
| F4 | top100_sign | 0 | 0.59 | -0.59 | 0 | 0 | 0.75 | -0.75 |
| F4 | mse_proxy | 1 | 0.990092572 | 0.009907428014 | 1 | 0 | 0.9147662304 | 0.08523376964 |
| F4 | same_target_retrieval | 0.5 | 0.8324737737 | -0.3324737737 | 0.5 | 0 | 0.8692932075 | -0.3692932075 |
| F4 | pds_like | 0.5 | 0.8454697298 | -0.3454697298 | 0.5 | 0 | 0.8460069546 | -0.3460069546 |

### Integrity detail

Raw counts and detailed axis/leakage audit objects are not retained by sealed_decision. A true nonfinite_zero flag implies 0; a false flag leaves the count UNKNOWN. Guide leakage is NOT_CHECKED in every fold, irrespective of detected_leakage_zero.

| Mode | Fold | NaN/Inf count | Axis/mask exact | Detected leakage zero | Guide leakage |
|---|---|---|---|---|---|
| alpha1_information_only | F1 | 0 | True | True | NOT_CHECKED |
| alpha1_information_only | F2 | 0 | True | True | NOT_CHECKED |
| alpha1_information_only | F3 | 0 | True | True | NOT_CHECKED |
| alpha1_information_only | F4 | 0 | True | True | NOT_CHECKED |

Fit fingerprints identical VAL vs TEST: `null` (null for untrained references).


## ridge_stack

VAL alpha table (stored predeclared selection rule):

| Alpha | Eligible | Median MSE relative reduction | Median Δcentered cosine | Median Δstrong quartile | Median ΔPDS | PDS guard | Integrity | Reason |
|---|---|---|---|---|---|---|---|---|
| 0.25 | False | 0.02434003013 | 0.03914418531 | 0.06418256943 | -0.03862665939 | False | True |  |
| 0.5 | False | 0.02045640725 | 0.04881397992 | 0.0848815059 | -0.0606332211 | False | True |  |
| 0.75 | False | 0.0181822674 | 0.04835125844 | 0.08333319851 | -0.07093216325 | False | True |  |
| 1 | False | 0.01747290568 | 0.04802238544 | 0.08045359414 | -0.07565956593 | False | True |  |

Alpha selection reason: no eligible alpha. One global alpha is selected on VAL by the frozen rule; outer TEST never selects alpha.

### Primary TEST at selected alpha

**NOT_APPLICABLE: no eligible VAL alpha.** Persisted selected verdict is FAIL (reason: no alpha). Alpha=1 below is information only and is not a chosen alpha.

### Alpha=1 TEST — information only

VERIFIED persisted verdict: **FAIL**.

| Gate | F1 | F2 | F3 | F4 | Passed / required | Gate result |
|---|---|---|---|---|---|---|
| centered_cosine ≥ 0.15 | 0.07408197189; FAIL | 0.005771773403; FAIL | 0.007994668582; FAIL | 0.1318445036; FAIL | 0 / 3 | FAIL |
| strong_quartile_cosine ≥ 0.2 | 0.1689769839; FAIL | -0.002374932335; FAIL | 0.005379242557; FAIL | 0.1919374318; FAIL | 0 / 3 | FAIL |
| top100_sign ≥ 0.05 | 0.03; FAIL | 0; FAIL | 0.005; FAIL | 0.11; PASS | 1 / 3 | FAIL |
| mse_proxy ≥ 0.2 | 0.03250452907; FAIL | 0.0002107732681; FAIL | -1.813653771e-05; FAIL | 0.1014148907; FAIL | 0 / 3 | FAIL |
| same_target_retrieval ≥ -1e-12 | 0.04946052234; PASS | -0.07877655284; FAIL | -0.02011868679; FAIL | 0.01629744672; PASS | 2 / 3 | FAIL |
| pds_like ≥ -0.01 | -0.05626701623; FAIL | -0.05908436198; FAIL | -0.02601497434; FAIL | -0.09387270703; FAIL | 0 / 3 | FAIL |
| nonfinite_zero (all folds) | PASS | PASS | PASS | PASS | 4 / 4 | PASS |
| axis_mask_exact (all folds) | PASS | PASS | PASS | PASS | 4 / 4 | PASS |
| leakage_zero (all folds) | PASS | PASS | PASS | PASS | 4 / 4 | PASS |

Joint statistical passes: 0/4 (diagnostic). Each statistical gate independently requires ≥3/4; each integrity gate requires 4/4.

Differences are candidate − baseline; negative MSE is better. Values are stored metrics, and differences are arithmetic only. Pure zero/mean baselines use their alpha=1 informational records.

| Fold | Metric | Candidate | Safe analog | ΔSafe | Zero | ΔZero | Mean other | ΔMean |
|---|---|---|---|---|---|---|---|---|
| F1 | centered_cosine | 0.1347874429 | 0.06070547099 | 0.07408197189 | 0 | 0.1347874429 | 0.1400169881 | -0.005229545225 |
| F1 | strong_quartile_cosine | 0.3520835048 | 0.1831065209 | 0.1689769839 | 0 | 0.3520835048 | 0.3391517627 | 0.01293174215 |
| F1 | top100_sign | 0.64 | 0.61 | 0.03 | 0 | 0.64 | 0.66 | -0.02 |
| F1 | mse_proxy | 0.9529638657 | 0.9849801827 | -0.03201631698 | 1 | -0.04703613432 | 0.9459319077 | 0.007031957993 |
| F1 | same_target_retrieval | 0.8444141934 | 0.794953671 | 0.04946052234 | 0.5 | 0.3444141934 | 0.8770013333 | -0.03258713993 |
| F1 | pds_like | 0.7312695372 | 0.7875365534 | -0.05626701623 | 0.5 | 0.2312695372 | 0.818599935 | -0.08733039786 |
| F2 | centered_cosine | 0.01597083528 | 0.01019906188 | 0.005771773403 | 0 | 0.01597083528 | 0.02033171581 | -0.004360880528 |
| F2 | strong_quartile_cosine | 0.01079776081 | 0.01317269314 | -0.002374932335 | 0 | 0.01079776081 | 0.02444802211 | -0.0136502613 |
| F2 | top100_sign | 0.51 | 0.51 | 0 | 0 | 0.51 | 0.52 | -0.01 |
| F2 | mse_proxy | 0.9988838077 | 0.9990943901 | -0.0002105823898 | 1 | -0.001116192339 | 0.9989961667 | -0.0001123590141 |
| F2 | same_target_retrieval | 0.5312175628 | 0.6099941157 | -0.07877655284 | 0.5 | 0.03121756284 | 0.5954354153 | -0.06421785246 |
| F2 | pds_like | 0.5493910494 | 0.6084754114 | -0.05908436198 | 0.5 | 0.04939104944 | 0.61039078 | -0.06099973056 |
| F3 | centered_cosine | 0.01709748061 | 0.009102812029 | 0.007994668582 | 0 | 0.01709748061 | 0.01796419911 | -0.0008667185003 |
| F3 | strong_quartile_cosine | 0.01639763251 | 0.01101838995 | 0.005379242557 | 0 | 0.01639763251 | 0.01660553669 | -0.0002079041855 |
| F3 | top100_sign | 0.515 | 0.51 | 0.005 | 0 | 0.515 | 0.51 | 0.005 |
| F3 | mse_proxy | 0.9992987809 | 0.9992806575 | 1.812349133e-05 | 1 | -0.0007012190523 | 0.9994423032 | -0.0001435222962 |
| F3 | same_target_retrieval | 0.5632175949 | 0.5833362817 | -0.02011868679 | 0.5 | 0.0632175949 | 0.5760543907 | -0.01283679585 |
| F3 | pds_like | 0.5638473621 | 0.5898623364 | -0.02601497434 | 0.5 | 0.0638473621 | 0.6039849491 | -0.04013758702 |
| F4 | centered_cosine | 0.2025675689 | 0.07072306527 | 0.1318445036 | 0 | 0.2025675689 | 0.2062062341 | -0.003638665243 |
| F4 | strong_quartile_cosine | 0.299807451 | 0.1078700192 | 0.1919374318 | 0 | 0.299807451 | 0.3298609772 | -0.03005352617 |
| F4 | top100_sign | 0.7 | 0.59 | 0.11 | 0 | 0.7 | 0.75 | -0.05 |
| F4 | mse_proxy | 0.889682442 | 0.990092572 | -0.10041013 | 1 | -0.110317558 | 0.9147662304 | -0.02508378833 |
| F4 | same_target_retrieval | 0.8487712204 | 0.8324737737 | 0.01629744672 | 0.5 | 0.3487712204 | 0.8692932075 | -0.02052198715 |
| F4 | pds_like | 0.7515970228 | 0.8454697298 | -0.09387270703 | 0.5 | 0.2515970228 | 0.8460069546 | -0.09440993182 |

### Integrity detail

Raw counts and detailed axis/leakage audit objects are not retained by sealed_decision. A true nonfinite_zero flag implies 0; a false flag leaves the count UNKNOWN. Guide leakage is NOT_CHECKED in every fold, irrespective of detected_leakage_zero.

| Mode | Fold | NaN/Inf count | Axis/mask exact | Detected leakage zero | Guide leakage |
|---|---|---|---|---|---|
| alpha1_information_only | F1 | 0 | True | True | NOT_CHECKED |
| alpha1_information_only | F2 | 0 | True | True | NOT_CHECKED |
| alpha1_information_only | F3 | 0 | True | True | NOT_CHECKED |
| alpha1_information_only | F4 | 0 | True | True | NOT_CHECKED |

Fit fingerprints identical VAL vs TEST: `{"F1": true, "F2": true, "F3": true, "F4": true}` (null for untrained references).


## tensor

VAL alpha table (stored predeclared selection rule):

| Alpha | Eligible | Median MSE relative reduction | Median Δcentered cosine | Median Δstrong quartile | Median ΔPDS | PDS guard | Integrity | Reason |
|---|---|---|---|---|---|---|---|---|
| 0.25 | False | 0.02277041853 | 0.06864713484 | 0.1006808401 | -0.02412461161 | False | True |  |
| 0.5 | False | 0.01893655845 | 0.07045814227 | 0.09822788499 | -0.04177689586 | False | True |  |
| 0.75 | False | 0.01663784006 | 0.06723913001 | 0.08379075657 | -0.05068532115 | False | True |  |
| 1 | False | 0.01540861736 | 0.06386218735 | 0.07996977342 | -0.05578930673 | False | True |  |

Alpha selection reason: no eligible alpha. One global alpha is selected on VAL by the frozen rule; outer TEST never selects alpha.

### Primary TEST at selected alpha

**NOT_APPLICABLE: no eligible VAL alpha.** Persisted selected verdict is FAIL (reason: no alpha). Alpha=1 below is information only and is not a chosen alpha.

### Alpha=1 TEST — information only

VERIFIED persisted verdict: **FAIL**.

| Gate | F1 | F2 | F3 | F4 | Passed / required | Gate result |
|---|---|---|---|---|---|---|
| centered_cosine ≥ 0.15 | 0.1128868777; FAIL | 0.007328496881; FAIL | 0.0138321966; FAIL | 0.1597911472; PASS | 1 / 3 | FAIL |
| strong_quartile_cosine ≥ 0.2 | 0.1464497428; FAIL | 0.005082063169; FAIL | 0.008262652001; FAIL | 0.2741368844; PASS | 1 / 3 | FAIL |
| top100_sign ≥ 0.05 | 0.08; PASS | 0; FAIL | 0.01; FAIL | 0.18; PASS | 2 / 3 | FAIL |
| mse_proxy ≥ 0.2 | 0.0342308164; FAIL | 0.0001238330455; FAIL | 7.482160014e-05; FAIL | 0.08866499899; FAIL | 0 / 3 | FAIL |
| same_target_retrieval ≥ -1e-12 | -0.002005534828; FAIL | -0.08543000874; FAIL | -0.05280737398; FAIL | -0.06745589873; FAIL | 0 / 3 | FAIL |
| pds_like ≥ -0.01 | -0.005254725331; PASS | -0.07023643775; FAIL | -0.05332637956; FAIL | -0.1106634238; FAIL | 1 / 3 | FAIL |
| nonfinite_zero (all folds) | PASS | PASS | PASS | PASS | 4 / 4 | PASS |
| axis_mask_exact (all folds) | PASS | PASS | PASS | PASS | 4 / 4 | PASS |
| leakage_zero (all folds) | PASS | PASS | PASS | PASS | 4 / 4 | PASS |

Joint statistical passes: 0/4 (diagnostic). Each statistical gate independently requires ≥3/4; each integrity gate requires 4/4.

Differences are candidate − baseline; negative MSE is better. Values are stored metrics, and differences are arithmetic only. Pure zero/mean baselines use their alpha=1 informational records.

| Fold | Metric | Candidate | Safe analog | ΔSafe | Zero | ΔZero | Mean other | ΔMean |
|---|---|---|---|---|---|---|---|---|
| F1 | centered_cosine | 0.1735923487 | 0.06070547099 | 0.1128868777 | 0 | 0.1735923487 | 0.1400169881 | 0.0335753606 |
| F1 | strong_quartile_cosine | 0.3295562637 | 0.1831065209 | 0.1464497428 | 0 | 0.3295562637 | 0.3391517627 | -0.009595498973 |
| F1 | top100_sign | 0.69 | 0.61 | 0.08 | 0 | 0.69 | 0.66 | 0.03 |
| F1 | mse_proxy | 0.9512635069 | 0.9849801827 | -0.03371667579 | 1 | -0.04873649313 | 0.9459319077 | 0.005331599178 |
| F1 | same_target_retrieval | 0.7929481362 | 0.794953671 | -0.002005534828 | 0.5 | 0.2929481362 | 0.8770013333 | -0.08405319709 |
| F1 | pds_like | 0.7822818281 | 0.7875365534 | -0.005254725331 | 0.5 | 0.2822818281 | 0.818599935 | -0.03631810695 |
| F2 | centered_cosine | 0.01752755876 | 0.01019906188 | 0.007328496881 | 0 | 0.01752755876 | 0.02033171581 | -0.002804157051 |
| F2 | strong_quartile_cosine | 0.01825475631 | 0.01317269314 | 0.005082063169 | 0 | 0.01825475631 | 0.02444802211 | -0.006193265796 |
| F2 | top100_sign | 0.51 | 0.51 | 0 | 0 | 0.51 | 0.52 | -0.01 |
| F2 | mse_proxy | 0.9989706691 | 0.9990943901 | -0.0001237209011 | 1 | -0.00102933085 | 0.9989961667 | -2.54975254e-05 |
| F2 | same_target_retrieval | 0.5245641069 | 0.6099941157 | -0.08543000874 | 0.5 | 0.02456410695 | 0.5954354153 | -0.07087130836 |
| F2 | pds_like | 0.5382389737 | 0.6084754114 | -0.07023643775 | 0.5 | 0.03823897367 | 0.61039078 | -0.07215180633 |
| F3 | centered_cosine | 0.02293500863 | 0.009102812029 | 0.0138321966 | 0 | 0.02293500863 | 0.01796419911 | 0.004970809514 |
| F3 | strong_quartile_cosine | 0.01928104195 | 0.01101838995 | 0.008262652001 | 0 | 0.01928104195 | 0.01660553669 | 0.002675505258 |
| F3 | top100_sign | 0.52 | 0.51 | 0.01 | 0 | 0.52 | 0.51 | 0.01 |
| F3 | mse_proxy | 0.9992058897 | 0.9992806575 | -7.476777778e-05 | 1 | -0.0007941103214 | 0.9994423032 | -0.0002364135653 |
| F3 | same_target_retrieval | 0.5305289077 | 0.5833362817 | -0.05280737398 | 0.5 | 0.0305289077 | 0.5760543907 | -0.04552548304 |
| F3 | pds_like | 0.5365359569 | 0.5898623364 | -0.05332637956 | 0.5 | 0.03653595688 | 0.6039849491 | -0.06744899225 |
| F4 | centered_cosine | 0.2305142125 | 0.07072306527 | 0.1597911472 | 0 | 0.2305142125 | 0.2062062341 | 0.02430797831 |
| F4 | strong_quartile_cosine | 0.3820069036 | 0.1078700192 | 0.2741368844 | 0 | 0.3820069036 | 0.3298609772 | 0.05214592642 |
| F4 | top100_sign | 0.77 | 0.59 | 0.18 | 0 | 0.77 | 0.75 | 0.02 |
| F4 | mse_proxy | 0.9023060151 | 0.990092572 | -0.0877865569 | 1 | -0.09769398491 | 0.9147662304 | -0.01246021527 |
| F4 | same_target_retrieval | 0.7650178749 | 0.8324737737 | -0.06745589873 | 0.5 | 0.2650178749 | 0.8692932075 | -0.1042753326 |
| F4 | pds_like | 0.734806306 | 0.8454697298 | -0.1106634238 | 0.5 | 0.234806306 | 0.8460069546 | -0.1112006486 |

### Integrity detail

Raw counts and detailed axis/leakage audit objects are not retained by sealed_decision. A true nonfinite_zero flag implies 0; a false flag leaves the count UNKNOWN. Guide leakage is NOT_CHECKED in every fold, irrespective of detected_leakage_zero.

| Mode | Fold | NaN/Inf count | Axis/mask exact | Detected leakage zero | Guide leakage |
|---|---|---|---|---|---|
| alpha1_information_only | F1 | 0 | True | True | NOT_CHECKED |
| alpha1_information_only | F2 | 0 | True | True | NOT_CHECKED |
| alpha1_information_only | F3 | 0 | True | True | NOT_CHECKED |
| alpha1_information_only | F4 | 0 | True | True | NOT_CHECKED |

Fit fingerprints identical VAL vs TEST: `{"F1": true, "F2": true, "F3": true, "F4": true}` (null for untrained references).


## rrr

VAL alpha table (stored predeclared selection rule):

| Alpha | Eligible | Median MSE relative reduction | Median Δcentered cosine | Median Δstrong quartile | Median ΔPDS | PDS guard | Integrity | Reason |
|---|---|---|---|---|---|---|---|---|
| 0.25 | False | 0.01279676703 | 0.0435795127 | 0.06670586281 | -0.03287861555 | False | True |  |
| 0.5 | False | 0.00802788086 | 0.03535638484 | 0.0462635368 | -0.06290901269 | False | True |  |
| 0.75 | False | 0.005900143279 | 0.02873260409 | 0.02348736942 | -0.08028677725 | False | True |  |
| 1 | False | 0.004868027573 | 0.02539770376 | 0.02174015063 | -0.08672345608 | False | True |  |

Alpha selection reason: no eligible alpha. One global alpha is selected on VAL by the frozen rule; outer TEST never selects alpha.

### Primary TEST at selected alpha

**NOT_APPLICABLE: no eligible VAL alpha.** Persisted selected verdict is FAIL (reason: no alpha). Alpha=1 below is information only and is not a chosen alpha.

### Alpha=1 TEST — information only

VERIFIED persisted verdict: **FAIL**.

| Gate | F1 | F2 | F3 | F4 | Passed / required | Gate result |
|---|---|---|---|---|---|---|
| centered_cosine ≥ 0.15 | 0.07451571248; FAIL | -0.006783154716; FAIL | -0.005383467188; FAIL | 0.1303121894; FAIL | 0 / 3 | FAIL |
| strong_quartile_cosine ≥ 0.2 | 0.06300998068; FAIL | -0.006687229012; FAIL | -0.006315201818; FAIL | 0.2375363778; PASS | 1 / 3 | FAIL |
| top100_sign ≥ 0.05 | 0.06; PASS | -0.01; FAIL | -0.01; FAIL | 0.15; PASS | 2 / 3 | FAIL |
| mse_proxy ≥ 0.2 | 0.01520325465; FAIL | -9.615816058e-05; FAIL | -0.000441062316; FAIL | 0.04598757425; FAIL | 0 / 3 | FAIL |
| same_target_retrieval ≥ -1e-12 | -0.04353355069; FAIL | -0.1091128785; FAIL | -0.07131727343; FAIL | -0.0919728848; FAIL | 0 / 3 | FAIL |
| pds_like ≥ -0.01 | -0.04193136365; FAIL | -0.085983499; FAIL | -0.0717079717; FAIL | -0.1034694954; FAIL | 0 / 3 | FAIL |
| nonfinite_zero (all folds) | PASS | PASS | PASS | PASS | 4 / 4 | PASS |
| axis_mask_exact (all folds) | PASS | PASS | PASS | PASS | 4 / 4 | PASS |
| leakage_zero (all folds) | PASS | PASS | PASS | PASS | 4 / 4 | PASS |

Joint statistical passes: 0/4 (diagnostic). Each statistical gate independently requires ≥3/4; each integrity gate requires 4/4.

Differences are candidate − baseline; negative MSE is better. Values are stored metrics, and differences are arithmetic only. Pure zero/mean baselines use their alpha=1 informational records.

| Fold | Metric | Candidate | Safe analog | ΔSafe | Zero | ΔZero | Mean other | ΔMean |
|---|---|---|---|---|---|---|---|---|
| F1 | centered_cosine | 0.1352211835 | 0.06070547099 | 0.07451571248 | 0 | 0.1352211835 | 0.1400169881 | -0.004795804629 |
| F1 | strong_quartile_cosine | 0.2461165016 | 0.1831065209 | 0.06300998068 | 0 | 0.2461165016 | 0.3391517627 | -0.09303526108 |
| F1 | top100_sign | 0.67 | 0.61 | 0.06 | 0 | 0.67 | 0.66 | 0.01 |
| F1 | mse_proxy | 0.9700052781 | 0.9849801827 | -0.01497490455 | 1 | -0.02999472189 | 0.9459319077 | 0.02407337043 |
| F1 | same_target_retrieval | 0.7514201203 | 0.794953671 | -0.04353355069 | 0.5 | 0.2514201203 | 0.8770013333 | -0.125581213 |
| F1 | pds_like | 0.7456051897 | 0.7875365534 | -0.04193136365 | 0.5 | 0.2456051897 | 0.818599935 | -0.07299474527 |
| F2 | centered_cosine | 0.00341590716 | 0.01019906188 | -0.006783154716 | 0 | 0.00341590716 | 0.02033171581 | -0.01691580865 |
| F2 | strong_quartile_cosine | 0.006485464132 | 0.01317269314 | -0.006687229012 | 0 | 0.006485464132 | 0.02444802211 | -0.01796255798 |
| F2 | top100_sign | 0.5 | 0.51 | -0.01 | 0 | 0.5 | 0.52 | -0.02 |
| F2 | mse_proxy | 0.9991904611 | 0.9990943901 | 9.60710788e-05 | 1 | -0.0008095388702 | 0.9989961667 | 0.0001942944544 |
| F2 | same_target_retrieval | 0.5008812372 | 0.6099941157 | -0.1091128785 | 0.5 | 0.0008812372069 | 0.5954354153 | -0.0945541781 |
| F2 | pds_like | 0.5224919124 | 0.6084754114 | -0.085983499 | 0.5 | 0.02249191241 | 0.61039078 | -0.08789886759 |
| F3 | centered_cosine | 0.003719344841 | 0.009102812029 | -0.005383467188 | 0 | 0.003719344841 | 0.01796419911 | -0.01424485427 |
| F3 | strong_quartile_cosine | 0.00470318813 | 0.01101838995 | -0.006315201818 | 0 | 0.00470318813 | 0.01660553669 | -0.01190234856 |
| F3 | top100_sign | 0.5 | 0.51 | -0.01 | 0 | 0.5 | 0.51 | -0.01 |
| F3 | mse_proxy | 0.9997214025 | 0.9992806575 | 0.0004407450411 | 1 | -0.0002785975026 | 0.9994423032 | 0.0002790992535 |
| F3 | same_target_retrieval | 0.5120190083 | 0.5833362817 | -0.07131727343 | 0.5 | 0.01201900825 | 0.5760543907 | -0.06403538249 |
| F3 | pds_like | 0.5181543647 | 0.5898623364 | -0.0717079717 | 0.5 | 0.01815436474 | 0.6039849491 | -0.08583058439 |
| F4 | centered_cosine | 0.2010352547 | 0.07072306527 | 0.1303121894 | 0 | 0.2010352547 | 0.2062062341 | -0.005170979442 |
| F4 | strong_quartile_cosine | 0.345406397 | 0.1078700192 | 0.2375363778 | 0 | 0.345406397 | 0.3298609772 | 0.01554541974 |
| F4 | top100_sign | 0.74 | 0.59 | 0.15 | 0 | 0.74 | 0.75 | -0.01 |
| F4 | mse_proxy | 0.9445606163 | 0.990092572 | -0.04553195567 | 1 | -0.05543938369 | 0.9147662304 | 0.02979438595 |
| F4 | same_target_retrieval | 0.7405008889 | 0.8324737737 | -0.0919728848 | 0.5 | 0.2405008889 | 0.8692932075 | -0.1287923187 |
| F4 | pds_like | 0.7420002344 | 0.8454697298 | -0.1034694954 | 0.5 | 0.2420002344 | 0.8460069546 | -0.1040067202 |

### Integrity detail

Raw counts and detailed axis/leakage audit objects are not retained by sealed_decision. A true nonfinite_zero flag implies 0; a false flag leaves the count UNKNOWN. Guide leakage is NOT_CHECKED in every fold, irrespective of detected_leakage_zero.

| Mode | Fold | NaN/Inf count | Axis/mask exact | Detected leakage zero | Guide leakage |
|---|---|---|---|---|---|
| alpha1_information_only | F1 | 0 | True | True | NOT_CHECKED |
| alpha1_information_only | F2 | 0 | True | True | NOT_CHECKED |
| alpha1_information_only | F3 | 0 | True | True | NOT_CHECKED |
| alpha1_information_only | F4 | 0 | True | True | NOT_CHECKED |

Fit fingerprints identical VAL vs TEST: `{"F1": true, "F2": true, "F3": true, "F4": true}` (null for untrained references).


## mean

VAL alpha table (stored predeclared selection rule):

| Alpha | Eligible | Median MSE relative reduction | Median Δcentered cosine | Median Δstrong quartile | Median ΔPDS | PDS guard | Integrity | Reason |
|---|---|---|---|---|---|---|---|---|
| 0.25 | True | 0.009929611608 | 0.04633562501 | 0.0714037655 | 0.03993434606 | True | True |  |
| 0.5 | True | 0.01587882725 | 0.05435101182 | 0.09086580727 | 0.04181622169 | True | True |  |
| 0.75 | True | 0.01511366041 | 0.056104758 | 0.09212438896 | 0.03907635494 | True | True |  |
| 1 | True | 0.01487706995 | 0.05682982611 | 0.09436860365 | 0.03585414801 | True | True |  |

Alpha selection reason: selected. One global alpha is selected on VAL by the frozen rule; outer TEST never selects alpha.

### Primary TEST at selected alpha 1.0

VERIFIED persisted verdict: **FAIL**.

| Gate | F1 | F2 | F3 | F4 | Passed / required | Gate result |
|---|---|---|---|---|---|---|
| centered_cosine ≥ 0.15 | 0.09027980176; FAIL | 0.01093003416; FAIL | 0.008806734384; FAIL | 0.1512948241; PASS | 1 / 3 | FAIL |
| strong_quartile_cosine ≥ 0.2 | 0.16768444; FAIL | 0.0156769821; FAIL | 0.004309200929; FAIL | 0.2464538458; PASS | 1 / 3 | FAIL |
| top100_sign ≥ 0.05 | 0.06; PASS | 0.01; FAIL | 0; FAIL | 0.17; PASS | 2 / 3 | FAIL |
| mse_proxy ≥ 0.2 | 0.02885087416; FAIL | -0.0001287922735; FAIL | -0.0002243358017; FAIL | 0.03694552986; FAIL | 0 / 3 | FAIL |
| same_target_retrieval ≥ -1e-12 | 0.08682621312; PASS | -0.007905244485; FAIL | -0.009432644874; FAIL | 0.04271425502; PASS | 2 / 3 | FAIL |
| pds_like ≥ -0.01 | 0.09745330689; PASS | 0.0009402880375; PASS | 0.01465230453; PASS | 0.03824063764; PASS | 4 / 3 | PASS |
| nonfinite_zero (all folds) | PASS | PASS | PASS | PASS | 4 / 4 | PASS |
| axis_mask_exact (all folds) | PASS | PASS | PASS | PASS | 4 / 4 | PASS |
| leakage_zero (all folds) | PASS | PASS | PASS | PASS | 4 / 4 | PASS |

Joint statistical passes: 0/4 (diagnostic). Each statistical gate independently requires ≥3/4; each integrity gate requires 4/4.

Differences are candidate − baseline; negative MSE is better. Values are stored metrics, and differences are arithmetic only. Pure zero/mean baselines use their alpha=1 informational records.

| Fold | Metric | Candidate | Safe analog | ΔSafe | Zero | ΔZero | Mean other | ΔMean |
|---|---|---|---|---|---|---|---|---|
| F1 | centered_cosine | 0.1509852727 | 0.06070547099 | 0.09027980176 | 0 | 0.1509852727 | 0.1400169881 | 0.01096828465 |
| F1 | strong_quartile_cosine | 0.350790961 | 0.1831065209 | 0.16768444 | 0 | 0.350790961 | 0.3391517627 | 0.01163919826 |
| F1 | top100_sign | 0.67 | 0.61 | 0.06 | 0 | 0.67 | 0.66 | 0.01 |
| F1 | mse_proxy | 0.9565626434 | 0.9849801827 | -0.0284175393 | 1 | -0.04343735664 | 0.9459319077 | 0.01063073567 |
| F1 | same_target_retrieval | 0.8817798841 | 0.794953671 | 0.08682621312 | 0.5 | 0.3817798841 | 0.8770013333 | 0.004778550861 |
| F1 | pds_like | 0.8849898603 | 0.7875365534 | 0.09745330689 | 0.5 | 0.3849898603 | 0.818599935 | 0.06638992527 |
| F2 | centered_cosine | 0.02112909603 | 0.01019906188 | 0.01093003416 | 0 | 0.02112909603 | 0.02033171581 | 0.0007973802269 |
| F2 | strong_quartile_cosine | 0.02884967524 | 0.01317269314 | 0.0156769821 | 0 | 0.02884967524 | 0.02444802211 | 0.004401653132 |
| F2 | top100_sign | 0.52 | 0.51 | 0.01 | 0 | 0.52 | 0.52 | 0 |
| F2 | mse_proxy | 0.9992230657 | 0.9990943901 | 0.0001286756379 | 1 | -0.0007769343111 | 0.9989961667 | 0.0002268990135 |
| F2 | same_target_retrieval | 0.6020888712 | 0.6099941157 | -0.007905244485 | 0.5 | 0.1020888712 | 0.5954354153 | 0.006653455898 |
| F2 | pds_like | 0.6094156994 | 0.6084754114 | 0.0009402880375 | 0.5 | 0.1094156994 | 0.61039078 | -0.0009750805495 |
| F3 | centered_cosine | 0.01790954641 | 0.009102812029 | 0.008806734384 | 0 | 0.01790954641 | 0.01796419911 | -5.465269818e-05 |
| F3 | strong_quartile_cosine | 0.01532759088 | 0.01101838995 | 0.004309200929 | 0 | 0.01532759088 | 0.01660553669 | -0.001277945814 |
| F3 | top100_sign | 0.51 | 0.51 | 0 | 0 | 0.51 | 0.51 | 0 |
| F3 | mse_proxy | 0.9995048319 | 0.9992806575 | 0.0002241744274 | 1 | -0.0004951681162 | 0.9994423032 | 6.252863991e-05 |
| F3 | same_target_retrieval | 0.5739036368 | 0.5833362817 | -0.009432644874 | 0.5 | 0.07390363681 | 0.5760543907 | -0.002150753937 |
| F3 | pds_like | 0.604514641 | 0.5898623364 | 0.01465230453 | 0.5 | 0.104514641 | 0.6039849491 | 0.0005296918415 |
| F4 | centered_cosine | 0.2220178894 | 0.07072306527 | 0.1512948241 | 0 | 0.2220178894 | 0.2062062341 | 0.01581165525 |
| F4 | strong_quartile_cosine | 0.354323865 | 0.1078700192 | 0.2464538458 | 0 | 0.354323865 | 0.3298609772 | 0.02446288776 |
| F4 | top100_sign | 0.76 | 0.59 | 0.17 | 0 | 0.76 | 0.75 | 0.01 |
| F4 | mse_proxy | 0.9535130773 | 0.990092572 | -0.03657949468 | 1 | -0.0464869227 | 0.9147662304 | 0.03874684694 |
| F4 | same_target_retrieval | 0.8751880287 | 0.8324737737 | 0.04271425502 | 0.5 | 0.3751880287 | 0.8692932075 | 0.005894821153 |
| F4 | pds_like | 0.8837103675 | 0.8454697298 | 0.03824063764 | 0.5 | 0.3837103675 | 0.8460069546 | 0.03770341284 |

### Alpha=1 TEST — information only

VERIFIED persisted verdict: **FAIL**.

| Gate | F1 | F2 | F3 | F4 | Passed / required | Gate result |
|---|---|---|---|---|---|---|
| centered_cosine ≥ 0.15 | 0.09027980176; FAIL | 0.01093003416; FAIL | 0.008806734384; FAIL | 0.1512948241; PASS | 1 / 3 | FAIL |
| strong_quartile_cosine ≥ 0.2 | 0.16768444; FAIL | 0.0156769821; FAIL | 0.004309200929; FAIL | 0.2464538458; PASS | 1 / 3 | FAIL |
| top100_sign ≥ 0.05 | 0.06; PASS | 0.01; FAIL | 0; FAIL | 0.17; PASS | 2 / 3 | FAIL |
| mse_proxy ≥ 0.2 | 0.02885087416; FAIL | -0.0001287922735; FAIL | -0.0002243358017; FAIL | 0.03694552986; FAIL | 0 / 3 | FAIL |
| same_target_retrieval ≥ -1e-12 | 0.08682621312; PASS | -0.007905244485; FAIL | -0.009432644874; FAIL | 0.04271425502; PASS | 2 / 3 | FAIL |
| pds_like ≥ -0.01 | 0.09745330689; PASS | 0.0009402880375; PASS | 0.01465230453; PASS | 0.03824063764; PASS | 4 / 3 | PASS |
| nonfinite_zero (all folds) | PASS | PASS | PASS | PASS | 4 / 4 | PASS |
| axis_mask_exact (all folds) | PASS | PASS | PASS | PASS | 4 / 4 | PASS |
| leakage_zero (all folds) | PASS | PASS | PASS | PASS | 4 / 4 | PASS |

Joint statistical passes: 0/4 (diagnostic). Each statistical gate independently requires ≥3/4; each integrity gate requires 4/4.

Differences are candidate − baseline; negative MSE is better. Values are stored metrics, and differences are arithmetic only. Pure zero/mean baselines use their alpha=1 informational records.

| Fold | Metric | Candidate | Safe analog | ΔSafe | Zero | ΔZero | Mean other | ΔMean |
|---|---|---|---|---|---|---|---|---|
| F1 | centered_cosine | 0.1509852727 | 0.06070547099 | 0.09027980176 | 0 | 0.1509852727 | 0.1400169881 | 0.01096828465 |
| F1 | strong_quartile_cosine | 0.350790961 | 0.1831065209 | 0.16768444 | 0 | 0.350790961 | 0.3391517627 | 0.01163919826 |
| F1 | top100_sign | 0.67 | 0.61 | 0.06 | 0 | 0.67 | 0.66 | 0.01 |
| F1 | mse_proxy | 0.9565626434 | 0.9849801827 | -0.0284175393 | 1 | -0.04343735664 | 0.9459319077 | 0.01063073567 |
| F1 | same_target_retrieval | 0.8817798841 | 0.794953671 | 0.08682621312 | 0.5 | 0.3817798841 | 0.8770013333 | 0.004778550861 |
| F1 | pds_like | 0.8849898603 | 0.7875365534 | 0.09745330689 | 0.5 | 0.3849898603 | 0.818599935 | 0.06638992527 |
| F2 | centered_cosine | 0.02112909603 | 0.01019906188 | 0.01093003416 | 0 | 0.02112909603 | 0.02033171581 | 0.0007973802269 |
| F2 | strong_quartile_cosine | 0.02884967524 | 0.01317269314 | 0.0156769821 | 0 | 0.02884967524 | 0.02444802211 | 0.004401653132 |
| F2 | top100_sign | 0.52 | 0.51 | 0.01 | 0 | 0.52 | 0.52 | 0 |
| F2 | mse_proxy | 0.9992230657 | 0.9990943901 | 0.0001286756379 | 1 | -0.0007769343111 | 0.9989961667 | 0.0002268990135 |
| F2 | same_target_retrieval | 0.6020888712 | 0.6099941157 | -0.007905244485 | 0.5 | 0.1020888712 | 0.5954354153 | 0.006653455898 |
| F2 | pds_like | 0.6094156994 | 0.6084754114 | 0.0009402880375 | 0.5 | 0.1094156994 | 0.61039078 | -0.0009750805495 |
| F3 | centered_cosine | 0.01790954641 | 0.009102812029 | 0.008806734384 | 0 | 0.01790954641 | 0.01796419911 | -5.465269818e-05 |
| F3 | strong_quartile_cosine | 0.01532759088 | 0.01101838995 | 0.004309200929 | 0 | 0.01532759088 | 0.01660553669 | -0.001277945814 |
| F3 | top100_sign | 0.51 | 0.51 | 0 | 0 | 0.51 | 0.51 | 0 |
| F3 | mse_proxy | 0.9995048319 | 0.9992806575 | 0.0002241744274 | 1 | -0.0004951681162 | 0.9994423032 | 6.252863991e-05 |
| F3 | same_target_retrieval | 0.5739036368 | 0.5833362817 | -0.009432644874 | 0.5 | 0.07390363681 | 0.5760543907 | -0.002150753937 |
| F3 | pds_like | 0.604514641 | 0.5898623364 | 0.01465230453 | 0.5 | 0.104514641 | 0.6039849491 | 0.0005296918415 |
| F4 | centered_cosine | 0.2220178894 | 0.07072306527 | 0.1512948241 | 0 | 0.2220178894 | 0.2062062341 | 0.01581165525 |
| F4 | strong_quartile_cosine | 0.354323865 | 0.1078700192 | 0.2464538458 | 0 | 0.354323865 | 0.3298609772 | 0.02446288776 |
| F4 | top100_sign | 0.76 | 0.59 | 0.17 | 0 | 0.76 | 0.75 | 0.01 |
| F4 | mse_proxy | 0.9535130773 | 0.990092572 | -0.03657949468 | 1 | -0.0464869227 | 0.9147662304 | 0.03874684694 |
| F4 | same_target_retrieval | 0.8751880287 | 0.8324737737 | 0.04271425502 | 0.5 | 0.3751880287 | 0.8692932075 | 0.005894821153 |
| F4 | pds_like | 0.8837103675 | 0.8454697298 | 0.03824063764 | 0.5 | 0.3837103675 | 0.8460069546 | 0.03770341284 |

### Integrity detail

Raw counts and detailed axis/leakage audit objects are not retained by sealed_decision. A true nonfinite_zero flag implies 0; a false flag leaves the count UNKNOWN. Guide leakage is NOT_CHECKED in every fold, irrespective of detected_leakage_zero.

| Mode | Fold | NaN/Inf count | Axis/mask exact | Detected leakage zero | Guide leakage |
|---|---|---|---|---|---|
| primary_test | F1 | 0 | True | True | NOT_CHECKED |
| primary_test | F2 | 0 | True | True | NOT_CHECKED |
| primary_test | F3 | 0 | True | True | NOT_CHECKED |
| primary_test | F4 | 0 | True | True | NOT_CHECKED |
| alpha1_information_only | F1 | 0 | True | True | NOT_CHECKED |
| alpha1_information_only | F2 | 0 | True | True | NOT_CHECKED |
| alpha1_information_only | F3 | 0 | True | True | NOT_CHECKED |
| alpha1_information_only | F4 | 0 | True | True | NOT_CHECKED |

Fit fingerprints identical VAL vs TEST: `{"F1": true, "F2": true, "F3": true, "F4": true}` (null for untrained references).

## Caveats and metric semantics

Editorial review: the archived inference that past parallel work violated a serial rule is **SUPERSEDED**. The overlapping launches are VERIFIED; prior authorization is UNKNOWN. The original audit file is preserved, and the embedded JSON explicitly records this correction. No metric or gate changed.

- The pre-existing decide runner uses --no-verify-sha: original NPZ SHA values were recorded at cache preparation, while decide checks ZIP member CRC/size and contract validation. No fresh original-PB SHA recomputation was performed by this Codex turn; current original-PB SHA equality remains UNVERIFIED.
- Historical inner-worker wrapper source identity is UNKNOWN: per-task rows retain model fingerprints but no code hashes; frozen source hashes establish current identity only. a2_sealed.py mtime follows some worker launches, but mtime alone does not prove a semantic change. Prior parallel-job authorization UNKNOWN.
- Track A is provisional pending the user's guide-separation definition; Track B stopped at data admissibility.
- Guide leakage NOT_CHECKED: source NPZ files lack guide identifiers; a zero detected count cannot establish guide disjointness.
- Cell/guide ledgers are absent from this PB evaluation; direct undeclared data access and label under-declaration are outside the automated audit.
- Shared libraries reduce effective fold independence; HEK293T KD is weak; gene-panel overlap with the VCC panel is zero in the four-way shared set.
- safe_analog_v0 has 13 documented production fidelity gaps; this local evaluation was not calibrated against the leaderboard.
- STATE NOT_EVALUATED; no STATE-versus-linear empirical winner, leaderboard projection, or probability of reaching 0.175 can be established from these files.
- No eligible alpha means primary TEST metrics NOT_APPLICABLE, even though alpha=1 informational metrics exist.
- Persisted outputs omit detailed raw integrity objects and own-amplitude diagnostics; missing information remains NOT_PERSISTED or UNKNOWN.
- Historical A2 worker logs show concurrent heavy selection jobs. This report tooling starts no heavy job and changes no Safe artifact.

Centered cosine and sign center across targets per gene and take target medians. Strong quartile is ceil(N/4) largest true raw response norms. MSE is the ratio of summed squared errors to true energy with one nonnegative optimal amplitude per fold. Same-target retrieval is the mean centered cosine-distance midrank score; PDS-like is its uncentered version. Retrieval excludes all evaluation target genes. Candidate PB rows are rescaled to Safe-analog row norms before rendering. These are local proxies, not official leaderboard scores.

## Full source identities

| Source | SHA-256 |
|---|---|
| /home/user/vcc/reports/multi_agent_scoreup/round_02_020_sprint/codex_handoff_20261019T051654Z/CACHE_INFO_BEFORE_CLEANUP.json | `54b471c2e6d701d11d1f947972147da06b2a7e6352907729f030f9b16a41759b` |
| /home/user/vcc/reports/multi_agent_scoreup/round_02_020_sprint/codex_handoff_20261019T051654Z/INPUT_HASH_VERIFICATION_SCOPE.md | `ad772f10356c41f0977115bb16be961bb6e43a59344249ab999143dd466af316` |
| /home/user/vcc/reports/multi_agent_scoreup/round_02_020_sprint/codex_handoff_20261019T051654Z/SOURCE_TIMELINE_AUDIT.md | `cd86c6f7a06c733fd1161ffdcf714f412ed2d6d9914f6e727636a773c14f569c` |
| /home/user/vcc/reports/multi_agent_scoreup/round_02_020_sprint/codex_handoff_20261019T051654Z/build_sealed_reports_v4.py | `18a2829b8f6fde676acaf224888046c174172a2865ee3e71844faf2031ba765d` |
| /home/user/vcc/reports/multi_agent_scoreup/round_02_020_sprint/codex_handoff_20261019T051654Z/decide_audit_findings.json | `c5610985d18e006862e9f346ac8b7963243769019ef7d369cd505deb537723b6` |
| /home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A2_linear/a2_sealed.py | `a5999c54266fc19cfa6e98c309043adb3bd8a2ed3dd077adce206cb69ad342aa` |
| /home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A2_linear/grid_v1a.json | `63758c57d78823c67109f78119240b8ae09131d48dc9e48207edd0fc20ae4576` |
| /home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A2_linear/linear_tensor_pb.py | `4b78926acec9c523f419dc2acc589b9b2df32d9823f728da0184861abd2f8966` |
| /home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A2_linear/selection_frozen.json | `ed3536db9c8de8e082757c8e59edb1a511027826be467d86b1eb2b3f089b3de4` |
| /home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A2_linear/selection_frozen.json.sha256 | `81fd368e48399f330bb91660c47391ae0f1ca59cba7bf0e4b85f7f2bb7a7a88b` |
| /home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A2_linear/work/decide/best.json | `2ea13b11ec6aeb02611cbfe320913cc15faa8353ba7ada166164dbc20bd716c2` |
| /home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A2_linear/work/decide/mean.json | `446691fda385a7d1d301f80901a3a115680adc0b735dab2911d75d9970cb6fb2` |
| /home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A2_linear/work/decide/mean_of_other_contexts.json | `f0f7a20e60a7ebc28c53f98bc84a67220293a2bddbaafe900ad3b5c158b6c0b9` |
| /home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A2_linear/work/decide/ridge_stack.json | `d40454f41a90a1dfea75f081d40199127b324b6095e2746627ec99248a5a717f` |
| /home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A2_linear/work/decide/rrr.json | `48ca42d073c1f3602f0f2009b71952f21537033fde22b6619de294c69076878f` |
| /home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A2_linear/work/decide/tensor.json | `218a0fd16c113f6061f3bdc8773c39dcda7dd5596ec4f202230a80f6c5644839` |
| /home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A2_linear/work/decide/zero.json | `cb17eb909d052e5e5fbb3e6fe42ad8ba52eeebeb375fcfd3345502d28341499f` |
| /home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A2_linear/work/logs/decide.log | `2974b77f242f64941870e1017acb67040bdd467d1b3c25c6666c00d94a0dc06a` |
| /home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A2_linear/work/select/F1__HCT116.jsonl | `7dbbd0152ad7a20100a298969d5e9b1f68fa449b58a3c5a0c13f32fe3681d5b9` |
| /home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A2_linear/work/select/F1__HEK293T.jsonl | `dbd34d5b1855d7a0429c1d940d8ce914730b88d7c720dd985f39cd77a313428a` |
| /home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A2_linear/work/select/F1__RPE1.jsonl | `d9ba2411cb3a6d475f8906990fbc2d2ba793eafe5d66f1a6499717db5aefdc13` |
| /home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A2_linear/work/select/F2__HEK293T.jsonl | `6e2888efed918f5342a466ae58c46e2e4ff1959978a806019d1986b136035a57` |
| /home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A2_linear/work/select/F2__K562_essential.jsonl | `3d03202d3e048d57f74416ae1feda1941670bbe4fb94f01e5a18311a009344c3` |
| /home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A2_linear/work/select/F2__RPE1.jsonl | `7b4b3704daaf41f36cbb343815909654a1a0c556b32fb4db00263fa401569f7a` |
| /home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A2_linear/work/select/F3__HCT116.jsonl | `b79c0d523fa291f4c0a50bdb1b1441c95e222c939dab5a6546f425d921bdd560` |
| /home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A2_linear/work/select/F3__K562_essential.jsonl | `2b35a66d21b98adc208d045e41a200d2fd3ec5caca39462bfe23858cd0e26a5a` |
| /home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A2_linear/work/select/F3__RPE1.jsonl | `e4d27b52e745f860a82084e9f50a77db34584ed11ae7bfd67e34aafe02d5534a` |
| /home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A2_linear/work/select/F4__HCT116.jsonl | `106c3e9ed8b89d497a7e819be6e82fd8d1a9c5518ba03ce647d2d40528e07f6c` |
| /home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A2_linear/work/select/F4__HEK293T.jsonl | `3e0345de29797d0ac4614d74e48e693596fbf7aec1279a2d63e192b9c70f175c` |
| /home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A2_linear/work/select/F4__K562_essential.jsonl | `cd5b76844fb8fb794355f22a4ceeff1eb3a1c3d0614cab4ff2482a590de85b5f` |
| /home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A4_sealed/PROTOCOL.md | `271805c54532897c9e956369cc551349ba98875d6cfc080525ebc8ec2e923c51` |
| /home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A4_sealed/a4sealed/__init__.py | `64b628be94df4c4533946e54daf5ced2da90e8983a106178bf755d3f1d4ce65d` |
| /home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A4_sealed/a4sealed/common.py | `29800ce6bfcb3646fdd497dabc893fbb64e4f0bb27a8dcf90f1ad8585158e0a3` |
| /home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A4_sealed/a4sealed/data.py | `f7f5820e776f4bfe18c9f8d4ba463cbc6c85356578f69ee8594eb8de71eb428f` |
| /home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A4_sealed/a4sealed/evaluate.py | `7a68651853fda4286be07149ba1726ee38ad49c2bdc3721b846c7f6eb73bb12d` |
| /home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A4_sealed/a4sealed/gates.py | `761d9b18d7aad1f4b1c34b7525a876cf6a13e572747e86622d8116c8f722c44b` |
| /home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A4_sealed/a4sealed/metrics.py | `0b33d66527d28f758c127c75ae2ab27b61cbec674de89448c1394cacf74f474b` |
| /home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A4_sealed/a4sealed/predictors.py | `69f3c68d6cf666fd69a56e884506c55ec57f34926aefe5e79b504ea02d58a74a` |
| /home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A4_sealed/freeze_split.py | `c6db19bbcaffc0653135214e78b800891d913703b55aa7a3165826872e9c224f` |
| /home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A4_sealed/split_manifest.json | `22a4950e50a282fd0e018384212621f3293d69add5606bad3301571e3929ad60` |
| /home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A4_sealed/split_manifest.json.sha256 | `3a37bb52c2e2a60400b044e4f25c7ff21ca52c5cf440dfd9a2d7bc1eb0373e45` |

## Frozen source NPZ declarations (not rehashed here)

| Context | SHA-256 |
|---|---|
| H1 | `1e1c1bf9a9abf398319a036518b55e053c560da2e9d2c637f60c3e76d7fa1dc3` |
| HCT116 | `b256865db1ea948e7d846426c7cdd4b2aec3c3c486b1ce8680d6c632393a2bde` |
| HEK293T | `6c19142c4a7632faf9f64ece63831142d3df4a374c9ccf55683e45c04a047da7` |
| HepG2 | `bba38504c418e164c1c0465d3a5637002e3e8ce94239f2cb048be2507b93f6b9` |
| Jurkat | `3abc4cd1641102ccb2c0b02e07686b25f5867ad3000f513c47e6decadc0e96b9` |
| K562_essential | `005df2d7601e73146f23f6a0c567dee43305b957d030605918812085c5f8e834` |
| K562_gwps | `6038d3e2a8a1a8af1a86f47aa78efb1c3f2ef12248470faf783a3dbcdb3e111a` |
| RPE1 | `d4fa7dfd76cd7b800cb644438dc0b4b85bdac9bbf9f26fc973aee2cd9c185f1b` |

## Reporting work

Generated UTC: 2026-10-19T07:53:33.252599+00:00. Formatter-only actions: Safe changes=0; evaluations started=0; submissions=0; cache deletion=0. This report originates in local staging. Later installation into the requested Safe report directory and authorized disposable-cache removal are separate steps recorded in main-repo FINAL_VERIFICATION.json, CACHE_CLEANUP_RECORD.json and WORK_LOG.jsonl. The unique formatter worklog records its own writes, elapsed time and maximum RSS.
