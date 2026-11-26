# A6 Red Team — final implementation review

2026-10-18 JST。**最終判定: HOLD_NEEDS_DATA。** metadata-only STOP と bounded synthetic mechanics の実装はレビュー範囲内で確認できた。今回発見した実装上の critical/major issue は修正版で解消した。実データ候補の適格性・品質は未証明であり、real fitting/evaluation、production 統合、0.175/0.20 の到達宣言へ進めない。

## Evidence と監査範囲

- Evidence Pack MANIFEST SHA-256: **`41b51553a9573465ef4068da9a51317566f637f08abe0e3c69ea16b6e01d008b`**。初回監査で 42 files/1,151,585 bytes の hash/size 一致を確認済み。
- final [artifact_hashes.json](implementation_checks/artifact_hashes.json) SHA-256: **`eb8909ffaec0c7a926a49cd2325dcda7461ac757bd51a79927f5a998dee4790b`**。独立に 28 files/2,470,849 bytes を照合し、不一致 0。
- final runtime code/protocol/grid/reference binding の canonical SHA-256: **`28371abe62d0931d1ac80d5939404c20f43cd51df9b24d25484a5c51aada5dc7`**。A4 attempt02、最終 metadata receipt、今回 independent canary が同じ runtime を対象とする。個々の hash と canary 結果は [red_team_final.json](red_team_final.json) に保存。
- parent が final ready/freeze を通知した後に、変更された guards/preflight/synthetic/protocol/tests を再読した。initial report と cross-review、継承・Safe・production code/config/cache/env は変更していない。
- A6 は許可後に in-memory synthetic canary を実行した。新規 real fit/real metrics/real response payload decode/full training/network/Git/Safe write は 0。toy selection 5 runs を行った事実は学習 0 と一括しない。preflight の `lfc/dcpm` は header inspection のみで、返される配列は targets/genes/detected/n_cells に限られる。[preflight.py](implementation/preflight.py:99)

## VERIFIED / SOURCE_DERIVED

**VERIFIED:** code と artifact の hash、静的な call path、12 の independent synthetic checks。canary は 1.291 s、peak RSS 112,044 KiB、address-space 1 GiB/CPU 60 s/BLAS 1 thread、filesystem mutation 0。outer response を NaN にしても選択・予測が不変、freeze 後の license/control key/cell count 変更は outer truth 読出し前に Blocked、direct fit の UNKNOWN proof は row access 前に Blocked、empty namespace と cross-context unresolved control reuse は FAIL、grid tamper は Blocked、NaN/actual mask mismatch は metrics なし。

**SOURCE_DERIVED:** writer 保存の [attempt02 result](implementation_checks/synthetic_tests_attempt_02/result.json) は 39 tests PASS、wall 2.3026 s、peak RSS 121,052 KiB。original pytest output の hash も照合済み。この suite を A6 が再実行したという記録ではない。planted recovery、outer/test label isolation、namespaces/repeated controls、proof/input/code/grid/mask tamper、metric hand conventions、per-gate/joint disagreement の canary を含む。

最終 [admissibility.json](implementation_checks/real_metadata_preflight_after_review/admissibility.json) SHA-256 は **`ae37e4158093c2f9f22b2c6a4a8c9cc9855f70222f23ea8e31c174cbb95489dd`**、[STOP_receipt.json](implementation_checks/real_metadata_preflight_after_review/STOP_receipt.json) は **`fd278f9f0ba66fe5f4d3db9d85bf40c1947e53a776407ebd776f78fbb1ad7d05`**。status=BLOCKED、admissible=false、leakage_zero=null、response payload decode=0、real fit/metric=0 を保持する。8 source は適格集合と認定されていない。draft は accepted/frozen real split ではない。

## 発見した実装問題と修正確認

| 指摘 | 修正版の証拠・状態 |
|---|---|
| receipt schema 変更で pinned SHA 照合を避け、verified reuse を名乗れる | [preflight.py:167](implementation/preflight.py:167) の exact schema AND receipt SHA だけが certified flag を作り、[light_file:94](implementation/preflight.py:94) がその flag を要求。legacy/wrong schema は UNKNOWN、expected schema/wrong hash は Blocked。独立 mocked-metadata canary で確認。**RESOLVED** |
| freeze 後に Proof/Meta/n_cells が変わっても leakage PASS を固定表示する | [metadata_sha:86](implementation/synthetic.py:86)、[recipe:207](implementation/synthetic.py:207)、[evaluate_outer:215](implementation/synthetic.py:215) が hash を再確認し、audit-derived status を渡す。license/control/count mutation は truth 前に拒否。**RESOLVED** |
| direct toy fit が proof gate を迂回 | [fit:102](implementation/synthetic.py:102) が全 training tasks の admission PASS を response row read 前に要求。UNKNOWN license の direct call で拒否。**RESOLVED** |
| empty/mismatched control namespace、cross-context pool reuse が検査されない | [guards.py:45](implementation/guards.py:45) の nonempty key/namespace 検査、[:65](implementation/guards.py:65) の unresolved reuse count を確認。shared control でも perturbation-cell overlap を 0 と別表示できる。**RESOLVED** |

限定された metadata/toy 経路について、新しい未解消 critical/major code defect は **0**。これは実データ候補の Red Team critical=0 や採用条件の達成を意味しない。

## 維持された境界

- 現実の fitting API は存在せず、metadata CLI は常に STOP。root [hash/identity receipt](prepared_PB_hash_identity.json) SHA `11b11198d6a1b8de7054f2fd6c2e96cf9cf53195d175d49cbc7fc8acedd39403` を再利用するモードは **PASS_ROOT_HASH_RECEIPT_IDENTITY_REUSED**。A4 が再 full hash したとは表記しない。byte identity/hash は科学的適格性とは別。
- H1 は [A3 cross-review](cross_review/A3_reviews_A4.md) の official-source/hash-bound **CC0 1.0 overlay** を持つ。historical registry の UNVERIFIED 文言は保存する。H1 license の旧 UNKNOWN はこの evidence update で閉じるが、繰返し control pool の問題は残る。Nadig raw license UNKNOWN は閉じない。
- Strict **all-input** guide disjointness を保持し、query-source features に例外を作らない。known guide reuse は条件違反として FAIL、unknown cell lineage は UNKNOWN。guide reuse と実際の同一 cell/response truth の再利用を同一視しない。literal barcode だけを別 namespace 間の cell identity としない。
- six-config scalar/shared-two-coefficient ridge と four alpha 候補は **toy mechanism**。選択は各 outer の training contexts 内の inner LOCO のみ。train/val/test の label access を分け、outer/test label selection/global pooling はない。[select_outer](implementation/synthetic.py:161)
- [metrics.py](implementation/metrics.py) は inherited A4 metrics と byte-identical (`0b33d66527d28f758c127c75ae2ab27b61cbec674de89448c1394cacf74f474b`)。primary scale-optimal MSE、centering-before-own-gene-mask、truth raw-norm strong quartile、sign/rank/tie/target-mask conventions を変更していない。新しい fixed/unit MSE、norm/count/coverage は **別名の診断**。oracle MSE を deployed m に使わず official MSE と換算しない。
- per-gate 3/4 (3-fold は 3/3) を返し、joint criterion は **NOT_ADOPTED_PROPOSAL**。衝突時 HOLD_PROTOCOL。[gates](implementation/evaluation.py:88)。A6 initial の保守的提案を承認済み規則へ昇格していない。Safe reference と candidate の integrity は全 folds 必須。
- reference は `safe_analog_minimal_vote_proxy` で、production Safe/full inherited analog ではない。omitted donor/controls/cis/emitter/CPM-norm/calibration を列挙し、fixed 3:1:1 も synthetic comparator の定数。Safe の weights/norm/source/fallback/seed/m policy は未変更。zero-row semantics を救済で変えていない。

## UNRESOLVED — 実データ側の veto

1. known all-input guide overlaps により current draft fold の strict rule が FAIL。target-label split だけで leakage 0 に読み替えない。
2. source 全体の guide/cell membership・alias/canonical target blocks が未認証。Orion Batch1 は full ledger の代用にならず、GWPS bulk は actual cell/guide identity ledger を持たない。
3. H1 38,176 control keys は三 partitions に重複し、114,528 independent control cells の扱いを支持しない。control provenance/reliability の failure であり、held-out perturbation truth leakage の証明ではない。
4. Nadig raw license は UNKNOWN。H1 CC0 update や DE-summary license で代用しない。STATE の実利用適合・checkpoint training overlap も A1 HOLD のまま。
5. real selection recipe/reference fidelity/production units・axis/masks/coverage、統合環境と実資源、accepted real sealed split は未完成。full training/D/render/prep/submission へ進めない。
6. real-data Safe/linear/STATE metrics、MSE/PDS/REACH/FID impact、winner、alpha、D/E/F transfer、Overall 0.175/0.20 forecast は **N/A/UNKNOWN**。synthetic PASS はこれらを補わない。

## blind spots / INFERENCES / HYPOTHESES

Proof completeness と synthetic origin は **caller が宣言する scope** であり、raw-data authenticity の認証ではない。toy store を public object として任意に作れることを security sandbox と宣伝していない。低水準 helper の certified flag は trusted preflight の結果を受ける設計であり、real acceptance を新設する際には source whitelist と証拠を別途 bind する必要がある。

Tests は deterministic planted data の機構・反証に有意だが、assay/source shift、guide efficacies、実 missingness、real label coverage、small fold uncertainty、full PB memory を測らない。actual prediction mask は code path の mask hash と shape で確認し、独立に生成された raw prediction の gene/target identity を認証する production adapter は未実装。runtime binding は code/protocol/grid/reference、fixture/report hash は snapshot が補完し、現在の依存 package lock の変更や arbitrary caller の正しさまで証明しない。

HYPOTHESIS は control-conditioned transfer が MSE 方向を改善し得ることだけ。現在の synthetic reference と同じ planted response を生成した recovery test から、その改善率や PDS/REACH/FID、0.20 の確率を推測しない。資源の実測は今回の小さな guard/test の範囲に限る。full-axis STATE historical probe の不確実性は [A6→A1 review](cross_review/A6_reviews_A1.md) のまま。

## verdict / confidence / change conditions

**HOLD_NEEDS_DATA 維持。** GO_LIGHTWEIGHT 相当として認める範囲は、完成した read-only metadata STOP の記録と synthetic mechanism の再利用まで。今回の限定実装の修正確認には high confidence、real predictive quality/transfer/score には評価可能な evidence がない。

再開条件は、source/license/guide/cell/control/alias の証拠と current admissibility PASS、結果前に固定した training-context-only selection と accepted evaluation rules、reference/units/axis/mask 契約、実資源 budget を揃えた別の具体的 plan。必要な gate/guide policy 解釈変更は承認なしに採用しない。両 candidate の実 gates FAIL なら PB route STOP。今回の結果を heavy work の承認とせず、人間の次段階判断へ報告する。

