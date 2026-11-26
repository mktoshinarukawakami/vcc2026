# Round 2 Track A 報告 — guide定義未決の暫定結果

作成: 2026-10-19T16:57:44.597662+09:00。既存sealed decisionを集計した報告。新しいfit・評価・提出は行っていない。

**Track Aの結果は、guide定義未決のため暫定である。** Track Aは既存8 PB・凍結split・凍結nested selectionを使う系統で、Track B（`/home/user/vcc/worktrees/020-sprint-round2`）は実データ資格判定でSTOPした別系統である。Track BのSTOPをTrack Aのmetric FAILと混同せず、Track Aの数値をsubmission資格の証明にも使わない。

**VERIFIED:** Track Bの[STOP_RECORD.json](/home/user/vcc/worktrees/020-sprint-round2/reports/multi_agent_scoreup/round_02_020_sprint/STOP_RECORD.json)は、全8 NPZのguide/cell ledger欠如、厳格all-input guide条件でK562_essential/RPE1の2,171組とHCT116/HEK293Tの19,812組の共有、完全なOrion cell ledger不在、H1 controlの同じ38,176 tuplesの3 partition再利用、Nadig raw licence UNKNOWNを記録する。共有libraryだけではcell/response再利用の証明にならないが、定義を人間が確定するまで免除しない。Track Aのguide leakageは **NOT_CHECKED** と記載する。Track Bのsplitはaccepted=falseのBLOCKED_DRAFTである。[Track B報告](/home/user/vcc/worktrees/020-sprint-round2/reports/multi_agent_scoreup/round_02_020_sprint/ROUND2_REPORT.md)

**VERIFIED:** 既存decideは7候補を完了し、凍結済み主比較`best`は **FAIL**。VAL選択alphaは **None（eligibleなし）**。

**0.2 sprintのPB routeは停止** — bestの凍結gateがFAILのため、ユーザーの事前ルールを適用。STATEはNOT_EVALUATEDであり、STATEも実測FAILだったとは主張しない。gateの変更・緩和は行わない。

集計は[SEALED_RESULTS.md](/home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A2_linear/SEALED_RESULTS.md)と同じディレクトリのsealed_results.jsonを参照。TEST結果から候補・gateを変更していない。

表記は **VERIFIED**＝指定したローカル証拠で確認、**ESTIMATE**＝仮定付き計算、**UNKNOWN**＝不明とする。過去の実測と今回の実行を区別する。指定21項目は今回の依頼文の順番を展開したものであり、旧Track B USER_HANDOFF §23の34項目を21項目だったとは扱わない。

## 1. Hardware

**VERIFIED（2026-10-17 11:30:44 JSTの記録）:** Intel Core Ultra 7 366H、16 cores、RAM 26,047 MiB、swap 49,152 MiB。Intel内蔵GPUのみでNVIDIA GPU/CUDAはない。root空き467 GiB、data約400 GBは同時点の値で、現在値とは区別する。local STATE本学習は行えず、cloud/Colab/HPCの割当はUNKNOWNである。[hardware_preflight.md](/home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/hardware_preflight.md)

## 2. STATE licence

**VERIFIED（保存済みaudit）:** codeはCC BY-NC-SA 4.0で、公開modelには別のNon-Commercial LicenceとAUPがある。A1は条件付き利用可能という読解を示したが、利用主体・商業スポンサー・賞金・VCC2026の外部model規則・disclosure経路の適合はUNKNOWNである。運用判定は **STATE HOLD** のまま。本報告は新しい法的判断ではない。ユーザー指定の`-m`のみ・`-d`禁止を維持する。[STATE_AUDIT.md §2/§10](/home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A1_state/STATE_AUDIT.md)

## 3. STATE repository / commit

**VERIFIED（既存audit）:** 公式候補は[ArcInstitute/state](https://github.com/ArcInstitute/state)。既存smokeは`arc-state==0.11.1`で、tag v0.11.1は`cc22e694f9d16b2a817fc91d115d58650b69c745`、wheel SHA-256は`087a8c12ac4931dd5cb5275cf0eaef8b6d660cf2b422ec769a86859fcd463bf2`。過去に固定したmainは`9bbfe78a434a55205e4de834e1ea99f85f7a3add`（0.11.3）で、現在のupstream HEADはUNKNOWN。新規fetchやcheckpoint取得は行っていない。[STATE_AUDIT.md §1/§3](/home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A1_state/STATE_AUDIT.md)

## 4. STATE smoke

**VERIFIED（過去のsyntheticのみ）:** 2,250 cells×400 genes、3 contexts、15 targetsのtiny CPU smokeでpreprocess/train/predict/infer/reload/resumeのmechanicsを確認した。300 stepsは約30秒、peak RSS約0.70 GiB、infer shapeは750×400、NaN/Infは0。同seedのweightsと予測はbit-identicalだった。own checkpointのinfer/resumeには`TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD=1`が必要だった。300–500 steps内にperturbation directionは回復せず、centered cosineは約0である。mechanics PASSをquality PASSへ換算しない。今回の新STATE runは0。[STATE_AUDIT.md §6](/home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A1_state/STATE_AUDIT.md)

## 5. STATEの資源見積り

**VERIFIED（過去のtutorial-sized synthetic probe）:** 18,533 genes、30 stepsが315.02秒・5.38 GiB、20 stepsが561.85秒・5.69 GiBだった。**ESTIMATE:** A1のiteration速度外挿は40,000 stepsで32–159時間/run、whole-command wallの単純外挿では約117–312時間/runになる。後者はstartup等を含み、実データ学習の保証ではない。保存済み公式T4 logの約1.25 it/sからは約8.9時間/run、4 folds＋productionの5 runsで約45 T4-hours、2 seedsなら約89 T4-hoursとなる。提案環境はGPU VRAM≥16 GB、RAM≥64 GB、disk≥100 GBだが、実際のVRAM使用量・費用・allocation・期限内完了はUNKNOWNである。新規cloud実行には人間の決定が必要。[STATE_AUDIT.md §7/§8](/home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A1_state/STATE_AUDIT.md)

## 6. Available datasets

**VERIFIED（A3構築記録）:** 既存PBは次の8 contexts。2026-10-19 14:18:11 JSTのstat合計は5,746,558,003 bytes（5.352 GiB）で、再読込・再生成していない。

| context | targets | detected genes /18,533 | median cells/target | A3 median-self-LFC KD判定 |
|---|---:|---:|---:|---|
| K562_essential | 2,057 | 7,795 | 121 | PASS |
| K562_gwps | 9,853 | 7,541 | 183 | PASS |
| HCT116 | 18,293 | 18,102 | 150 | PASS |
| HEK293T | 18,311 | 18,102 | 200 | weak PASS（median −0.60） |
| RPE1 | 2,390 | 8,116 | 72 | PASS |
| Jurkat | 2,393 | 8,125 | 83 | PASS |
| HepG2 | 2,393 | 8,866 | 45 | PASS |
| H1 | 300 | 17,681 | 1,071 | PASS |

ここでのPASSはA3のmedian own-gene LFC<−0.5というKD基準で、CLAUDE R3の全項目やguide/cell/licence資格の新しい完全証明ではない。A3はNadigのupstream union-mask bugを新NPZ内で補正したが、production sourceは変更していない。431 unresolved symbolsは全contextでundetectedである。4-way共有essential targetsに現VCC panelは0件で、panel coverageはHCT116/HEK293Tが各300、GWPS 271、H1 25、他4 contexts 0。CD4/VIP/KOLF/hidden truthは使用しない。[DATA_REPORT.md](/home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A3_data/DATA_REPORT.md)

## 7. Split hash

**VERIFIED（fresh SHA-256照合）:** `split_manifest.json`は`22a4950e50a282fd0e018384212621f3293d69add5606bad3301571e3929ad60`。F1 K562_essential（全K562を入力・training labelsから除外）、F2 HCT116、F3 HEK293T、F4 RPE1。manifestのtrain/VAL/TEST targetsは10,940/3,606/3,832、共通gene maskは6,721。frozen fileは上書きしていない。

`selection_frozen.json`も`ed3536db9c8de8e082757c8e59edb1a511027826be467d86b1eb2b3f089b3de4`と一致する。guide/cell/sourceの未解決事項はhash一致とは別に残る。[split_manifest.json](/home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A4_sealed/split_manifest.json)、[selection_frozen.json](/home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A2_linear/selection_frozen.json)

元PBの全SHA再計算は今回NOT_PERFORMED。既存decideは--no-verify-shaで、cache作成時のSHA確認記録と実行時のCRC/size・contract確認に依存する。現時点の元PB全SHA一致はUNVERIFIED。[入力hash検証範囲](/home/user/vcc/reports/multi_agent_scoreup/round_02_020_sprint/codex_handoff_20261019T051654Z/INPUT_HASH_VERIFICATION_SCOPE.md)。

## 8. Linear design

**VERIFIED:** mean、ridge_stack、reduced-rank regression、tensorを固定gridで比較した。outer training contexts内のinner context holdoutとinner VALだけでmodelを選び、outer held-out responseをmodel選択に使わない。12 inner tasks、最大1,000 query targets/task、grid_v1aは332 configs、KD gateはNone/−0.5。masked source availabilityとmasked basis projectionでundetectedを扱う。

**VERIFIED（DESIGNの記録）:** split freezeは10/19 07:46:07 JST、grid_v1a作成07:57:40、cache-only計算08:02、最初のinner real-data metricは約08:21だった。grid拡張理由はtraining-label KD filterで、同じphase-2ではmissing-gene処理・memory handling・nested selectionも改訂された。過去に先行metricが一切存在しなかったことの独立証明はUNVERIFIEDである。独立した全履歴復元までは行っていない。grid SHAは`63758c57d78823c67109f78119240b8ae09131d48dc9e48207edd0fc20ae4576`。[DESIGN.md phase 2](/home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A2_linear/DESIGN.md)

## 9. STATE held-out metrics

**NOT_EVALUATED:** STATEの実データsealed benchmarkはない。synthetic mechanics smokeとreal held-out改善を分けて報告する。STATEはHOLDであり、未測定値をzeroや推定metricで補わない。

## 10. Linear held-out metrics

主比較候補は、TEST前にinner選択を凍結した **`best`** である。後続candidateのTEST結果は診断に限り、TESTを見て主比較候補やwinnerを差し替えない。`safe_analog_v0`、`zero`、`mean_of_other_contexts`との差を同じfold/maskで示す。

**VERIFIED（保存済みTEST出力）:** 以下はalpha=1（参考用。VALで選択されていない）。主比較の選択alphaにおけるTEST metricsはNOT_APPLICABLEである。

| fold | centered cosine | strong quartile | top-100 sign | MSE proxy | same-target retrieval | PDS-like |
|---|---:|---:|---:|---:|---:|---:|
| F1 | 0.17359235 | 0.32955626 | 0.69000000 | 0.95126351 | 0.79294814 | 0.78228183 |
| F2 | 0.01597084 | 0.01079776 | 0.51000000 | 0.99888381 | 0.53121756 | 0.54939105 |
| F3 | 0.01709748 | 0.01639763 | 0.51500000 | 0.99929878 | 0.56321759 | 0.56384736 |
| F4 | 0.23051421 | 0.38200690 | 0.77000000 | 0.90230602 | 0.76501787 | 0.73480631 |

Safe/zero/meanとの差、他候補の診断、全alpha表、integrityは[SEALED_RESULTS.md](/home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A2_linear/SEALED_RESULTS.md)に収録。

[独立baseline照合](/home/user/vcc/reports/multi_agent_scoreup/round_02_020_sprint/codex_handoff_20261019T051654Z/BASELINE_COMPARISON_VERIFICATION.md)：保存済み72差分とSafe参照値の一致を確認（新規評価なし）。

次表は **inner selection専用** で、outer TEST metrics、Safeとの差、hard gate結果ではない。

| outer fold | inner選択family | inner median centered cosine | inner median MSE proxy |
|---|---|---:|---:|
| F1 | tensor | 0.05812225140847607 | 0.993607779383463 |
| F2 | ridge_stack | 0.1605278310156038 | 0.9518157901807358 |
| F3 | ridge_stack | 0.16043597010753918 | 0.9527929836087956 |
| F4 | tensor | 0.04919715422708697 | 0.9977599636550274 |

## 11. Safe held-out metrics

sealed比較referenceは`safe_analog_v0`で、実production Safeそのものではない。control-covariance deflation、z-ramp、NTC clip、promoter override、2–50 kb cap等、13件のfidelity差が記録されている。

**VERIFIED（同じTEST fold/mask）:**

| fold | centered cosine | strong quartile | top-100 sign | MSE proxy | same-target retrieval | PDS-like |
|---|---:|---:|---:|---:|---:|---:|
| F1 | 0.06070547 | 0.18310652 | 0.61000000 | 0.98498018 | 0.79495367 | 0.78753655 |
| F2 | 0.01019906 | 0.01317269 | 0.51000000 | 0.99909439 | 0.60999412 | 0.60847541 |
| F3 | 0.00910281 | 0.01101839 | 0.51000000 | 0.99928066 | 0.58333628 | 0.58986234 |
| F4 | 0.07072307 | 0.10787002 | 0.59000000 | 0.99009257 | 0.83247377 | 0.84546973 |

**VERIFIED（過去のofficial validation）:** production-valcheck-v1はOverall **0.149434**、PDS 0.818242、MSE 0.919140、NMAE 0.953395、FID 0.504858、REACH 0.136674、JAC 0.030873。これらは今回のheld-out fold値ではない。[Safe evidence pack](/home/user/vcc_mock_rehearsal/reports/multi_agent/round1/evidence_pack/production-valcheck-v1/)、[A4 PROTOCOL §9](/home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A4_sealed/PROTOCOL.md)

## 12. Hard gate結果

**VERIFIED（凍結rule）:** centered cosine差≥+.15、strong-quartile差≥+.20、top100 sign差≥+.05、MSE proxy≥20%低下、same-target retrieval非悪化、PDS-like差≥−.01を、それぞれ3/4 folds以上で要求する。NaN/Inf=0、axis/mask exact、leakage=0は全foldで要求する。per-gate達成fold数と全gate同時達成fold数を区別する。guideは **NOT_CHECKED** で、leakageの総合的な0証明とは扱わない。

主比較の選択alphaでの判定は **FAIL**。理由はno eligible VAL alpha。選択alphaのfold判定はNOT_APPLICABLE。以下はalpha=1の参考判定で、選択結果へ昇格しない。

統計gate欄はcandidate−Safeの差で、MSEのみ(Safe−candidate)/Safeの相対低下率を示す（0.20=20%低下）。以下は絶対metric値ではない。

| gate | F1 | F2 | F3 | F4 | PASS folds / required | result |
|---|---|---|---|---|---|---|
| centered_cosine | 0.11288688; FAIL | 0.00577177; FAIL | 0.00799467; FAIL | 0.15979115; PASS | 1/3 | FAIL |
| strong_quartile_cosine | 0.14644974; FAIL | -0.00237493; FAIL | 0.00537924; FAIL | 0.27413688; PASS | 1/3 | FAIL |
| top100_sign | 0.08000000; PASS | 0.00000000; FAIL | 0.00500000; FAIL | 0.18000000; PASS | 2/3 | FAIL |
| mse_proxy | 0.03423082; FAIL | 0.00021077; FAIL | -0.00001814; FAIL | 0.08866500; FAIL | 0/3 | FAIL |
| same_target_retrieval | -0.00200553; FAIL | -0.07877655; FAIL | -0.02011869; FAIL | -0.06745590; FAIL | 0/3 | FAIL |
| pds_like | -0.00525473; PASS | -0.05908436; FAIL | -0.02601497; FAIL | -0.11066342; FAIL | 1/3 | FAIL |
| nonfinite_zero | PASS | PASS | PASS | PASS | 4/4 | PASS |
| axis_mask_exact | PASS | PASS | PASS | PASS | 4/4 | PASS |
| leakage_zero | PASS | PASS | PASS | PASS | 4/4 | PASS |

全統計gate同時PASSは0/4 folds（参考値）。

**0.2 sprintのPB routeは停止** — bestの凍結gateがFAILのため、ユーザーの事前ルールを適用。STATEはNOT_EVALUATEDであり、STATEも実測FAILだったとは主張しない。gateの変更・緩和は行わない。

完成したsealed結果がFAILなら、事前ruleに従い **「0.2 sprintのPB routeは停止」** とする。未完了・不明を測定FAILへ置換しない。gateの変更・緩和は実行していない。[A4 PROTOCOL §8](/home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A4_sealed/PROTOCOL.md)

## 13. Winner

採用判断の主対象は事前登録済み`best`で、後続TESTを用いたpost-hoc winner選択は認めない。STATEはreal NOT_EVALUATED/HOLDのため、STATEがlinearを上回ったとは主張できない。`best`の凍結gate結果とデータ資格が採用可否を決め、gate FAILまたはguide定義未解決のままproduction候補へ昇格しない。inner family winnerは第10項の選択記録に限定する。

**VERIFIED 採用winner:** Safe維持（新PB候補の採用なし）。主比較bestはFAILでPB route停止。STATE対linearの実測優劣はNOT_DETERMINED。

## 14. Alpha

候補は{0.25,0.5,0.75,1.0}で、A4のouter VAL ruleに従い単一global alphaを選ぶ。eligibleなしはNone/FAILとなる。alpha=1のTEST診断を使ってalphaを変更しない。grid parameterのkappaとblend alphaを混同しない。

| candidate | VAL alpha | selected verdict | alpha=1 informational verdict |
|---|---|---|---|
| best | None | FAIL | FAIL |
| mean_of_other_contexts | 1.0 | FAIL | FAIL |
| zero | None | FAIL | FAIL |
| ridge_stack | None | FAIL | FAIL |
| tensor | None | FAIL | FAIL |
| rrr | None | FAIL | FAIL |
| mean | 1.0 | FAIL | FAIL |

## 15. Score projection

候補固有のofficial Overall予測は **UNKNOWN**。sealed proxyはleaderboardに校正されておらず、local改善からofficial scoreを作らない。**ESTIMATE（A6の2つのmap）:** MSE .75、REACH .22、FID .515、PDS .81、NMAE/JACはSafe固定というscenarioはOverall **.1950–.1974**。元briefの約.203を達成見込みとして再使用しない。PDSをSafeに保つ別scenarioは約.1972–.2005で、数値はscore map依存である。[RED_TEAM.md §1](/home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A6_redteam/RED_TEAM.md)

## 16. Overall 0.175到達見込み

到達確率は **UNKNOWN**。**ESTIMATE:** A5の簡易slopeはMSE約.785を示したが、A6の2つのmapでは他成分固定で約.767–.773、PDS=.81ならMSE約.75が必要だった。Stage-1-onlyでMSE .75/PDS .81というscenarioはOverall約.1756–.1761で、実測結果ではない。

承認済みStage 1 ruleは、STOP条件（Overall<.165、MSE>.86、PDS<.80、FID<.49）を先に適用し、それに該当せずOverall≥.175、MSE≤.80、PDS≥.81ならPROCEED、その間は人間判断である。推定scoreでこのruleを満たした扱いにはしない。[handover §7](/home/user/vcc/CODEX_HANDOVER_2026-10-19.md)、[RED_TEAM.md M8](/home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A6_redteam/RED_TEAM.md)

## 17. Overall 0.20への道筋

**ESTIMATE・条件付き:** guide/cell/source licence資格を確定し、凍結sealed gateを満たすPB候補だけをproduction feasibilityへ進める。別worktree・cache・run IDに隔離し、承認済みの一変数Stage 1 validationを行い、実測PROCEEDの後だけStage 2のCPM directionへ進む。現時点で>.20を裏付ける実測証拠はない。A6はproxy校正、ceiling、shared-library依存、Safe-analog fidelity、finalへの転移に重大な留保を付けている。[INTEGRATION_PLAN.md](/home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A5_integration/INTEGRATION_PLAN.md)、[RED_TEAM.md](/home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A6_redteam/RED_TEAM.md)

## 18. Blockersと人間の承認境界

guide-separation定義、完全なguide/cell/control lineage、Nadig licence、H1 control reuse、弱いOrion KD、Safe-analog parityとleaderboard校正、STATE licence/GPU/one-hot label ruleが未解決である。final側はbackup operator（10/21期限）、10/22公開後の実ファイル確認とofficial_final adapter、m_cap 1.7超のfallback、最終prep watchdog経路、200 GB超diskの判断が必要。[handover §5/§10](/home/user/vcc/CODEX_HANDOVER_2026-10-19.md)

承認なしにcommit/tag/push、full D build、render、prep、STATE本学習、大容量download、Safe変更へ進まない。submit/uploadにはユーザーの明示承認と指定messageの両方が必要で、`-m`のみ・`-d`禁止。VCC tokenはinline環境変数だけで扱い、ファイル・ログ・出力へ保存しない。frozen split/selection/evidence pack/planは上書きしない。R1に従い、official_finalのコード実装は実データ確認後である。gate緩和・STATE licence解釈の採用・read-only Safe artifact再利用routeも人間判断に留める。[AGENTS.md](/home/user/vcc/AGENTS.md)、[CLAUDE.md](/home/user/vcc/CLAUDE.md)

過去inner workerごとのwrapper source identityは **UNKNOWN**。JSONLにsource hash/launch timestampはなく、model fingerprintはfamilyとfitted stateのhashである。現行a2_sealed.pyのmtimeは一部worker開始後だが、mtimeだけで意味変更を断定できない。凍結時の現行code hash一致を各worker起動版の証明とは扱わない。過去並列実行の承認有無も **UNKNOWN**。[監査記録](/home/user/vcc/reports/multi_agent_scoreup/round_02_020_sprint/codex_handoff_20261019T051654Z/SOURCE_TIMELINE_AUDIT.md)。

**VERIFIED（固定source/config）:** 旧prepの設定は上限指定なし、runnerは23G/8Gで、現行6G/2Gの承認枠と異なる。旧経路を再現するには新たな資源例外承認または別経路の人間判断が必要。6G/2G下の小規模/full prepの成功可否はUNKNOWN。[資源境界補足](/home/user/vcc/reports/multi_agent_scoreup/round_02_020_sprint/codex_handoff_20261019T051654Z/FINAL_PREP_RESOURCE_BOUNDARY.md)。

## 19. 実行したheavy jobとresource

**VERIFIED（このCodex引継ぎ文書作業）:** 新規fit、STATE run、full D build、render、prep、大容量downloadは各0。以前から走っているsealed decisionの観察・集計と、新しいmodel job起動を区別する。

過去のTrack AにはA1 synthetic smoke/probe、A3 PB extraction、A2 cache/nested selection/decisionがある。coordinatorの既存ログ監査によれば、W1–W4は10/19 **08:24:06 JST**、W5は **08:47:39 JST**開始で、heavy worker並行の異常がある。過去jobがserialだったとは報告しない。exact全履歴launch数とaggregate peakはUNKNOWNであり、今回の新規job数へ混ぜない。[A2既存work logs](/home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A2_linear/work/logs/)

| candidate | persisted runtime (seconds) |
|---|---:|
| best | 1349.9 |
| mean_of_other_contexts | 888.9 |
| zero | 873.2 |
| ridge_stack | 1679.2 |
| tensor | 1392.1 |
| rrr | 1136.0 |
| mean | 1742.5 |

runtimeはcmd_decide内でcontexts読込後から計測された値で、全command wall timeとは異なる。
初回ホスト観測（14:17:48 JST）のbest scopeはmemory.current=4,000,067,584 bytes、memory.peak=6,442,414,080 bytes、oom=0、oom_kill=0。その後の完了時resourceは作業記録の既存timeログ採取を参照。

完了済み既存commandのtime -v記録（RSSとcgroup memory.peakは別指標）:

| candidate | command elapsed | maximum RSS KiB | exit |
|---|---:|---:|---:|
| best | 23:11.70 | 13772792 | 0 |
| mean_of_other_contexts | 15:16.06 | 13956404 | 0 |
| zero | 14:57.60 | 13927444 | 0 |
| ridge_stack | 28:07.94 | 13358668 | 0 |
| tensor | 24:19.64 | 12032692 | 0 |
| rrr | 19:46.22 | 13341064 | 0 |
| mean | 30:19.16 | 13490448 | 0 |

[resource記録](/home/user/vcc/reports/multi_agent_scoreup/round_02_020_sprint/codex_handoff_20261019T051654Z/DECIDE_RESOURCE_SUMMARY.json)。

今後の>1 GB jobはserialで`systemd-run --user --scope -p MemoryMax=6G -p MemorySwapMax=2G`を必須とする。A3の旧10G extraction例外を新規jobの許可として使わない。既存runを無断再実行しない。

**VERIFIED（明示承認済み例外）:** 集計保存・稼働終了確認後、`/home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A2_linear/_tmp_uncompressed`を削除した。削除前のapparent bytes=8,319,883,859、allocated bytes=8,319,922,176。このZIP_STORED cacheは再生成可能で、元のA3 PBを削除していない。[削除記録](/home/user/vcc/reports/multi_agent_scoreup/round_02_020_sprint/codex_handoff_20261019T051654Z/CACHE_CLEANUP_RECORD.json)

## 20. Safe変更数

**VERIFIED（今回の担当作業）:** Safe productionのcode/config/D/seed/m/cache/artifact変更は **0**。Safeはgit `2745444872fc8f68910bd55a35364b4f925f84bf`、production-valcheck-v1、Overall .149434で凍結したまま扱う。ユーザーが今回明示したsealed集計ファイルと完了後の一時cache削除は、実施有無・path・bytesを第19項と最終照合で別記する。報告用の限定例外をSafe model変更許可へ広げない。

## 21. Submit数と最終照合

**VERIFIED（今回）:** submit/upload数は **0**。新規entry、token取得・保存、leaderboard照会を伴うtuningは行っていない。既存Safeの過去validation entryを今回の提出へ数えない。

**VERIFIED:** 最終検証PASS。split/selection/grid、A2/A4 code、Safe evidence MANIFEST/planのhashは初回観測と一致し、Safe HEADは2745444、tracked diffは空。大容量元データの全hash再計算は行っていない。[検証記録](/home/user/vcc/reports/multi_agent_scoreup/round_02_020_sprint/codex_handoff_20261019T051654Z/FINAL_VERIFICATION.json)、[作業記録](/home/user/vcc/reports/multi_agent_scoreup/round_02_020_sprint/codex_handoff_20261019T051654Z/WORK_LOG.jsonl)、[10/22準備文書](/home/user/vcc/reports/multi_agent_scoreup/round_02_020_sprint/codex_handoff_20261019T051654Z/FINAL_RELEASE_PREPARATION.md)。今回の例外的書込みは指定集計2ファイルだけ、一時cache削除は第19項のとおり。

[10/22準備の入口・資源枠補足](/home/user/vcc/reports/multi_agent_scoreup/round_02_020_sprint/FINAL_RELEASE_PREPARATION.md)。

この報告の後は停止し、人間の判断を待つ。実測gate FAILならPB route停止を維持し、approvalなしに次のheavy stageやsubmissionへ進まない。
