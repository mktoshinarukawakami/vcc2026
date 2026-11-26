# A4 → A5 cross-review

2026-10-18 JST。Reviewed report: [production_integration.md](../agents/production_integration.md)、SHA-256 `e01eb43d85801e616986433f65a7efb874a1e761b50e3a8ca3480d04153f13c6`。Raw audit: [A5_evidence/audit.json](../agents/A5_evidence/audit.json)、SHA-256 `c7edf725326591a81c3b4d454c11f408ab043a5d7dbe22f79138bf5c0169aad0`。Evidence Pack SHA-256 `41b51553a9573465ef4068da9a51317566f637f08abe0e3c69ea16b6e01d008b`。

**A5のHOLD_NEEDS_DATAに合意する。** PB-artifact境界の設計は合理的だが、実データfit/evaluation、production昇格、full D/render/prepは進められない。このreviewはreport/raw auditとproduction sourceのread-only照合であり、response配列・新指標・testを実行していない。書込みは本reportのみ。

## 合意した点

- A5 auditに記録されたPack 42項目は全てhash/size一致、production source/config 11項目はSafe bytes一致。A4は記録全項目のPASSを確認したが、大型predictionを再hashしたと主張しない。[raw audit](../agents/A5_evidence/audit.json)
- Comparatorは **Safe ANALOG proxy**。継承A4はctrl basis欠落、z-ramp/NTC bound/promoter/capをskipし、query集合もproduction 300-panelと異なる。productionはpooled control compositionとPB exponent `m/3`、自己KD overwriteを使う。unit Dのanalytic renderとscale-optimal proxyからofficial MSE20%減・Stage 1 score・whole Safe parityを導けない。[proxy source](../inherited/A4_sealed/a4sealed/predictors.py:195)、[analytic space](../inherited/A4_sealed/a4sealed/data.py:176)、[production render](../../../../scripts/production/render_contexts.py:99)
- 実際のcalibrationはm=1のB/claimからmを導き、**m>1.7でSTOP、clampなし**。PB hash変更なら新しいchallenger固有calibrationが必要で、数値mのコピーや探索は禁止。Policy不変とmの数値不変は異なる。[m policy](../../../../src/vcc2026/production/m_policy.py:85)、[artifact binding](../../../../src/vcc2026/production/m_policy.py:111)
- **m≤1.65は現行gateではない。** Frozen Fのm=1.6596656604は1.65を超えるが1.7以内。継承DR-11を必須化するとSafe自身を失格にするため、A5の訂正は正しい。2.43% headroom/4.69% B低下の算術はclaim一定という条件付き推論として扱う。[frozen m](../evidence_pack/safe_frozen/BASELINE_FACTS.yaml:84)、[production cap](../../../../configs/production.yaml:38)、[継承DR-11](../inherited/A5_integration/INTEGRATION_PLAN.md:159)
- **R-Eは未承認proposalであり救済策ではない。** `exp2/log1p`、cis restoration、cap、claimの変化を無視してm-cap回避を保証できない。既存energy multiplierをauthorized Safe behaviorへ昇格せず、失敗後に導入しない。[継承R-E](../inherited/A5_integration/INTEGRATION_PLAN.md:105)
- 全NPZを展開するresource案は不適格。A5の約7.75 GiBは全member、A4の約7.73 GiBはlfc+dcpmのみで、数値差は対象の差。6 GiB capにはいずれも収まらない。166-config gridや3並列6 GiBを軽量とみなさず、host limiterの実効性が不明なら大容量jobを始めない。[A5 resource判断](../agents/production_integration.md:80)、[production launcher](../../../../configs/production_resources.yaml:1)
- account、backup operator、final CLI、official final input、host GPU/powerは過去PASSやsandbox snapshotから現在READYにしない。`official_final` は実際にplaceholderである。[adapter](../../../../src/vcc2026/production/adapters/official_final.py:21)

## 修正・限定が必要な点

1. **H1 licenseは更新可能。** A5の「H1 license UNVERIFIED」は継承registryの正確な記述だが、A3の一次資料照合でH1 CC0 1.0が確認された。初回reportは固定し、synthesisでこの更新を採用する。H1三partitionの同じ38,176 NTC poolを114,528独立cellsとして扱う問題、Nadig license UNKNOWN、Orion/GWPS provenance不足は解消しない。[A3の更新](A3_reviews_A4.md:17)、[H1 control ledger](../agents/A3_evidence/H1_full_guide_metadata.json:13)
2. **Guide ruleはlabel限定へ移行しない。** A5の「query responseはinference inputとして宣言可」は許可featureの区別として妥当だが、strict all-input guide-disjoint条件への免除ではない。A3でK562/RPE1 2,171 pairs、Orion2株19,812 pairsの共有を確認済み。missing guideはUNKNOWN、共有guideは現行ruleでFAIL。global target-label splitだけでzero leakageとしない。[strict条件と実測](A3_reviews_A4.md:9)、[継承監査](../inherited/A4_sealed/a4sealed/data.py:230)
3. **Alphaはtraining-context内nested選択に限定する。** A5の「selection splitとfinal testを区別」は必要だが十分ではない。外側valをalphaに使わず、各outerのtraining contexts内inner LOCOだけでHP/alphaを選ぶ。別outerのinner結果をpoolすると当該holdout truthが選択に回り込む。継承A4のouter-val ruleは再利用しない。[A5記述](../agents/production_integration.md:72)、[現行outer-val経路](../inherited/A4_sealed/a4sealed/evaluate.py:57)
4. **Fallbackとzero rowの不整合を閉じる。** Frozen Safeはcovered source rowsのpanel meanをuncovered targetへ補う。継承A5 DR-6はzero candidate row→Safe rowとする一方、継承A4 `rescale_rows()` はzeroをzeroのままにし、alpha=1ではzero予測になる。同じblend規則という記述は不正確。zero-source、zero-norm、unmeasured genesを別々に記録し、固定Safe fallbackを黙って変更しない。[Safe fallback](../../../../scripts/renderer_pds_topline.py:368)、[DR-6](../inherited/A5_integration/INTEGRATION_PLAN.md:154)、[実blend](../inherited/A4_sealed/a4sealed/gates.py:30)
5. **Own-gene/maskの操作位置を固定する。** Safeはvote後に自己geneを0にし、その後context処理・promoter・anti-share/norm/cap、renderで自己KDをoverwriteする。最終Safe PBを受け取った後に「norm前だから」と再zeroするとalpha=0のbyte parityが壊れ得る。Stageごとのaxis/mask/coverageと実prediction `pred_mask` を監査し、0 fillを測定値と扱わない。[vote後zero](../../../../scripts/build_vcc_submission_v11_topline.py:304)、[pb_final順序](../../../../src/vcc2026/production/neighbors.py:173)、[render自己KD](../../../../scripts/production/render_contexts.py:148)
6. **R-Eへのscale不変性主張も継承しない。** Dをg倍してからanalytic `exp2/log1p` renderした結果は一般にg倍のresponseではない。render後の最適scalar MSEやcosineが、render前のgに不変とは言えない。A5のnonlinearity指摘を支持し、継承R-Eの「A4 metrics invariant」を保証として使わない。[継承主張](../inherited/A5_integration/INTEGRATION_PLAN.md:115)、[変換式](../inherited/A4_sealed/a4sealed/data.py:176)

## Missing evidence / critical veto

guide/cell namespaceを含む完全provenance、H1 controlsの重複扱い、Nadig許諾、Orion全cell ledger、GWPS実guide/cell対応、alias付きtarget membership、actual pred/source mask、nested access log、fixed comparator fidelity、enforceable resource evidenceが未完。Safe/cache/sourceweights/emitter/seed/neighbor/fallback/m policyの変更や、proxy PASSをproduction PASSへ読み替えることはcritical veto。Stage 1 threshold、median-cosine .90 parity、m≤1.65、R-Eは過去proposalであり現行user gateの代わりにしない。

A5のSource/cache isolationにも合意する。cacheはspec/control/source/config/code/git/upstream identity全てをbindし、別policyのadoption/relabel pathは存在しない。read-only Safe artifact利用の設計を、Safe cacheの書換え・challenger provenanceの偽装へ拡張しない。[cache契約](../../../../src/vcc2026/production/cache.py:3)

## What may proceed

Metadata-only admissibility audit、BLOCKED draft split、guard/schema/mask/representation修正の設計、合成データ専用nested ridge・metric/gate・fallback canaryはcross-review gate解除後に実装可能。実データfit/evaluation、accepted/frozen sealed manifest、full production wrapper、R-E適用、D build/render/prep/submissionはSTOPを維持する。今回は実装releaseを受けておらず、本review以外のcode/tests/outputを書いていない。

結論: A5のHOLDを維持。Source上のcalibration/resource/proxy区別は高信頼。Fallback実装一致、whole Safe fidelity、D/E/F改善、現operator readinessは未証明。H1 license更新だけで全体STOPを解除しない。
