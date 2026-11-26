# Candidate inventory supporting evidence

UTC 2026-10-19T08:46:32.800979+00:00 / JST 2026-10-19T17:46:32.800979+09:00。指定した既存記録の範囲だけを整理した補助証拠で、filesystem/server全候補の網羅ではない。root指定の最終4ファイルは編集しない。

**VERIFIED: READY_AND_UNSUBMITTED=0。今日NO_GO、unused slot可。PBはclosed_rejected_by_preregistered_gatesで閉鎖、seed-only validationは禁止。** 添付の最新方針は旧seed案・gate緩和案・今日枠消化の意向より優先される。PB再開条件A/BはVERIFIEDではなく、救済案を作らない。

live account/team/can_submit/in-flight/UTC usage/remaining/current validation許可はすべてUNKNOWN。既保存のhistorical Safe team=Toshiとlive確認を混同しない。API/token/authアクセス0。

| category | scoped count |
|---|---:|
| READY_AND_UNSUBMITTED | 0 |
| SUBMITTED | 14 |
| STALE | 5 |
| REJECTED | 7 |
| INCOMPLETE | 6 |

## 提出済み（entry IDで再提出対象から除外）

| name | entry ID | known result |
|---|---|---|
| 開運 | `lfD3rspQggRNtv7xLPk3` | 0.1472507019449523 |
| 伊賀の天然水 | `ype734zrhtdZ8LGTBp6o` | 0.14832746314824918 |
| とき315号 | `PkiARQlHT5NWSSLT6x4k` | 0.14863153463695933 |
| キムライプ | `CNsPgYm1wFlOfDL3MVHU` | 0.1487040829809214 |
| ara-jiru | `GM7DsmsreiFZ3EE9VqAi` | 0.1482358544691318 |
| production-valcheck-v1 | `hJ6rKdMfhVja1qIBo3zH` | 0.14943430570404284 |
| clip_mult=0.85 | `iXHORXBQDdPqD2c2D5N4` | 0.07917 |
| bound_anchor mult=1.0 / sushi | `QYrbAS8VRAaDwgEyEIev` | 0.02216 |
| pc=1e5 / soba | `5EoOre7APIsC4kdP8Aes` | 0.11196 |
| pb=0.3 / katsudon | `Lkvjvy1PLaFYM12ZsjNM` | 0.1315 |
| CPM=1.2 pb=.2 | `W0o0y369SFZyuxpAd94L` | 0.1245 |
| voteagree_punchnorm / fire oneday black | `OyOjAqGwmZPOMmHKU2kL` | 0.1421 |
| pairswap K=2000 | `puN0JCpTPBXqqNo6gEBx` | UNKNOWN score; submission record exists |
| pairswap K500 f=.2 / lunch pack | `rfyS6jAViOuw81seD202` | UNKNOWN score; submission record exists |

## Track Aの7 JSON — 全件FAIL、比較referenceを区別

| file/candidate | kind | selected alpha | status |
|---|---|---|---|
| best | preregistered_primary_inner_selected_candidate | None | FAIL / closed_rejected_by_preregistered_gates |
| ridge_stack | linear_family_diagnostic | None | FAIL / closed_rejected_by_preregistered_gates |
| tensor | linear_family_diagnostic | None | FAIL / closed_rejected_by_preregistered_gates |
| rrr | linear_family_diagnostic | None | FAIL / closed_rejected_by_preregistered_gates |
| mean | linear_family_diagnostic | 1.0 | FAIL / closed_rejected_by_preregistered_gates |
| zero | reference_baseline_not_new_model | None | FAIL / closed_rejected_by_preregistered_gates |
| mean_of_other_contexts | reference_baseline_not_new_model | 1.0 | FAIL / closed_rejected_by_preregistered_gates |

bestはinner選択済み事前登録主候補。ridge_stack/tensor/rrr/meanはfamily評価、zero/mean_of_other_contextsはreferenceであり、7個の独立した新submission候補とは数えない。alpha=Noneの場合のalpha1 infoはNOT_SELECTED診断だけ。guide leakageはNOT_CHECKED、official scoreへの換算なし。JSONごとのSHAは同名補助JSONに保存。

## STALE / INCOMPLETE

| category | name | reason/status |
|---|---|---|
| STALE | old Slot A k=200 / m-per-context | Pre-fix historical artifact. Later ledger records B seed-stream defect and corrected C amplitude; no current Safe-code/seed/provenance audit. Never promote old ready label. |
| STALE | norm13 | Historical unsubmitted build, later deleted in user-approved 2026-10-09 cleanup. Current artifact completeness UNKNOWN, no readiness claim. |
| STALE | voteagree_on_mamadooru | Historical unsubmitted original build. Its directory appears in 10/09 deletion list; different matched-norm version was submitted as fire oneday black. |
| STALE | CPM=.9 / pb=.2 | Old READY label explicitly made moot by 9/25 closed amplitude search; no current-code prereg/audit. |
| STALE | bound_anchor mult=.85 | Held sibling, then 2026-09-05 user rejected bound_anchor outright. Classed STALE old family plan, not a claimed prereg gate FAIL. |
| INCOMPLETE | state_pb_v1 | Synthetic mechanics smoke only; no real sealed STATE benchmark or audited completed submission artifact. |
| INCOMPLETE | KOLF2.1J metadata-only | No candidate integration/artifact; zero-download preflight after 10/22 only; heavy download not approved. |
| INCOMPLETE | reliability-weighted integration | HOLD until a new source passes source-internal and cross-screen reliability; no completed artifact. |
| INCOMPLETE | context-conditioned gain | POST_FINAL_ONLY; no current ready candidate. |
| INCOMPLETE | old Slot B norm reweight on k100 | Original held script is not a complete artifact; later different-base w2 experiment is SUBMITTED as キムライプ. |
| INCOMPLETE | uniform-cap-only diagnostic conditional proposal | Proposed only on Safe hard_fail. Actual result self_best, hard_fail false; no completed audited preregistered unsubmitted candidate. |

**STATEはreal NOT_EVALUATED/HOLDで、FAILへ書き換えない。** old Slot Aはpre-fix/old lineageとしてSTALEのまま。過去artifactをREADYへ昇格させない。

## 歴史的pending表示の上書き対応

| old label | resolved id | later evidence |
|---|---|---|
| clip .85 held/NOT submitted | clip085 | SUBMITTED; later explicit entry ID and result |
| bound_anchor mult1 awaiting slot | bound-anchor-sushi | SUBMITTED / large regression; family rejected |
| bound_anchor mult.85 held | old-bound-anchor085 | STALE; family explicitly rejected by user 09/05 |
| soba score PENDING | soba | SUBMITTED; earlier ledger summary gives published Overall .11196 |
| katsudon also queued/not yet submitted | katsudon | SUBMITTED; prior 09/24 section has entry ID/result |
| CPM1.2 READY/PENDING | cpm12 | SUBMITTED; search closed 09/25 |
| CPM.9 READY | old-cpm09 | STALE; explicitly moot on search closure |
| voteagree_on_mamadooru built/awaiting decision | old-voteagree-mamadooru | STALE/deleted; do not confuse with submitted matched-norm version |
| fire oneday black score PENDING | fire-oneday-black | SUBMITTED; later result in same section |
| norm13 not yet prepped/submitted | old-norm13 | STALE/deleted 10/09 |
| pairswapK2000 score PENDING | pairswap-k2000 | SUBMITTED entry exists; final score UNKNOWN in inspected section |
| pairswapf.2 not yet / score PENDING | pairswap-f02 | SUBMITTED 10/03; final score UNKNOWN in inspected section; route closed |
| SlotA k200 built/prepped NOT SUBMITTED | old-slot-a-k200 | STALE pre-fix artifact |
| SlotB norm script NOT BUILT | old-slot-b-script | INCOMPLETE original plan, superseded by different-base submitted w2 |
| 開運 score PENDING | kaiun | SUBMITTED published result follows |
| キムライプ prep+submit in progress / PENDING | kimuraipu | SUBMITTED published result follows |
| expression-gain BUILT/PREPPED NOT SUBMITTED / PENDING | arajiru | SUBMITTED ara-jiru result follows |

出典: [self_best_checksums.md](/home/user/vcc/reports/self_best_checksums.md)、各保存status、A2 completed JSON、A1 STATE_AUDIT、Round1 plans。正確なpath/line/entry/SHAは同名JSONに記録。大容量artifactやSafe .vccの再hashは担当外なので実施していない。

## Checks / resources

全SUBMITTEDにentry IDあり、全idはunique、17件のpending override参照先あり、7 Track A JSON verdictはFAIL、READY=0、STATEはNOT_EVALUATED、old Slot AはSTALE。new large download、fit/evaluation/build/render/prep/submit、commit、Safe変更、pulmonary参照は0。

書込み前のstdlib処理wall 0.002726秒、process peak RSS 18,276 KiB。全task peak/runtimeは未測定。
