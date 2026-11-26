# Round 2 Track A 報告 — 暫定・集計待ち

2026-10-19 JST。本ファイルは文書組み立て用の新規テンプレートであり、sealed decisionの完了報告ではない。`[[...]]` はcoordinatorが実測証拠で置換し、別の新規最終報告へ保存する。

**Track Aの結果は、guide定義未決のため暫定である。** Track Aは既存8 PB・凍結split・凍結nested selectionを使う系統で、Track B（`/home/user/vcc/worktrees/020-sprint-round2`）は実データ資格判定でSTOPした別系統である。Track BのSTOPをTrack Aのmetric FAILと混同せず、Track Aの数値をsubmission資格の証明にも使わない。

**VERIFIED:** Track Bの[STOP_RECORD.json](/home/user/vcc/worktrees/020-sprint-round2/reports/multi_agent_scoreup/round_02_020_sprint/STOP_RECORD.json)は、全8 NPZのguide/cell ledger欠如、厳格all-input guide条件でK562_essential/RPE1の2,171組とHCT116/HEK293Tの19,812組の共有、完全なOrion cell ledger不在、H1 controlの同じ38,176 tuplesの3 partition再利用、Nadig raw licence UNKNOWNを記録する。共有libraryだけではcell/response再利用の証明にならないが、定義を人間が確定するまで免除しない。Track Aのguide leakageは **NOT_CHECKED** と記載する。Track Bのsplitはaccepted=falseのBLOCKED_DRAFTである。[Track B報告](/home/user/vcc/worktrees/020-sprint-round2/reports/multi_agent_scoreup/round_02_020_sprint/ROUND2_REPORT.md)

[[SEALED_SUMMARY]]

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

**VERIFIED（fresh SHA-256照合）:** `split_manifest.json`は`22a4950e50a282fd0e018384212621f3293d69add5606bad3301571e3929ad60`。F1 K562_essential（全K562をtraining labelsから除外）、F2 HCT116、F3 HEK293T、F4 RPE1。manifestのtrain/VAL/TEST targetsは10,940/3,606/3,832、共通gene maskは6,721。frozen fileは上書きしていない。

`selection_frozen.json`も`ed3536db9c8de8e082757c8e59edb1a511027826be467d86b1eb2b3f089b3de4`と一致する。guide/cell/sourceの未解決事項はhash一致とは別に残る。[split_manifest.json](/home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A4_sealed/split_manifest.json)、[selection_frozen.json](/home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A2_linear/selection_frozen.json)

## 8. Linear design

**VERIFIED:** mean、ridge_stack、reduced-rank regression、tensorを固定gridで比較した。outer training contexts内のinner context holdoutとinner VALだけでmodelを選び、outer held-out responseをmodel選択に使わない。12 inner tasks、最大1,000 query targets/task、grid_v1aは332 configs、KD gateはNone/−0.5。masked source availabilityとmasked basis projectionでundetectedを扱う。

**VERIFIED（DESIGNの記録）:** split freezeは10/19 07:46:07 JST、grid_v1a作成07:57:40、cache-only計算08:02、最初のinner real-data metricは約08:21だった。grid追加理由はtraining-label KD filter、missing-gene処理、memory handling、nested selectionへの置換である。独立した全履歴復元までは行っていない。grid SHAは`63758c57d78823c67109f78119240b8ae09131d48dc9e48207edd0fc20ae4576`。[DESIGN.md phase 2](/home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A2_linear/DESIGN.md)

## 9. STATE held-out metrics

**NOT_EVALUATED:** STATEの実データsealed benchmarkはない。synthetic mechanics smokeとreal held-out改善を分けて報告する。STATEはHOLDであり、未測定値をzeroや推定metricで補わない。

## 10. Linear held-out metrics

主比較候補は、TEST前にinner選択を凍結した **`best`** である。後続candidateのTEST結果は診断に限り、TESTを見て主比較候補やwinnerを差し替えない。`safe_analog_v0`、`zero`、`mean_of_other_contexts`との差を同じfold/maskで示す。

[[LINEAR_METRICS]]

次表は **inner selection専用** で、outer TEST metrics、Safeとの差、hard gate結果ではない。

| outer fold | inner選択family | inner median centered cosine | inner median MSE proxy |
|---|---|---:|---:|
| F1 | tensor | 0.05812225140847607 | 0.993607779383463 |
| F2 | ridge_stack | 0.1605278310156038 | 0.9518157901807358 |
| F3 | ridge_stack | 0.16043597010753918 | 0.9527929836087956 |
| F4 | tensor | 0.04919715422708697 | 0.9977599636550274 |

## 11. Safe held-out metrics

sealed比較referenceは`safe_analog_v0`で、実production Safeそのものではない。control-covariance deflation、z-ramp、NTC clip、promoter override、2–50 kb cap等、13件のfidelity差が記録されている。

[[SAFE_ANALOG_METRICS]]

**VERIFIED（過去のofficial validation）:** production-valcheck-v1はOverall **0.149434**、PDS 0.818242、MSE 0.919140、NMAE 0.953395、FID 0.504858、REACH 0.136674、JAC 0.030873。これらは今回のheld-out fold値ではない。[Safe evidence pack](/home/user/vcc_mock_rehearsal/reports/multi_agent/round1/evidence_pack/production-valcheck-v1/)、[A4 PROTOCOL §9](/home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A4_sealed/PROTOCOL.md)

## 12. Hard gate結果

**VERIFIED（凍結rule）:** centered cosine差≥+.15、strong-quartile差≥+.20、top100 sign差≥+.05、MSE proxy≥20%低下、same-target retrieval非悪化、PDS-like差≥−.01を、それぞれ3/4 folds以上で要求する。NaN/Inf=0、axis/mask exact、leakage=0は全foldで要求する。per-gate達成fold数と全gate同時達成fold数を区別する。guideは **NOT_CHECKED** で、leakageの総合的な0証明とは扱わない。

[[GATE_TABLE]]

完成したsealed結果がFAILなら、事前ruleに従い **「0.2 sprintのPB routeは停止」** とする。未完了・不明を測定FAILへ置換しない。gateの変更・緩和は実行していない。[A4 PROTOCOL §8](/home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A4_sealed/PROTOCOL.md)

## 13. Winner

採用判断の主対象は事前登録済み`best`で、後続TESTを用いたpost-hoc winner選択は認めない。STATEはreal NOT_EVALUATED/HOLDのため、STATEがlinearを上回ったとは主張できない。`best`の凍結gate結果とデータ資格が採用可否を決め、gate FAILまたはguide定義未解決のままproduction候補へ昇格しない。inner family winnerは第10項の選択記録に限定する。

## 14. Alpha

候補は{0.25,0.5,0.75,1.0}で、A4のouter VAL ruleに従い単一global alphaを選ぶ。eligibleなしはNone/FAILとなる。alpha=1のTEST診断を使ってalphaを変更しない。grid parameterのkappaとblend alphaを混同しない。

[[ALPHA]]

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

## 19. 実行したheavy jobとresource

**VERIFIED（このCodex引継ぎ文書作業）:** 新規fit、STATE run、full D build、render、prep、大容量downloadは各0。以前から走っているsealed decisionの観察・集計と、新しいmodel job起動を区別する。

過去のTrack AにはA1 synthetic smoke/probe、A3 PB extraction、A2 cache/nested selection/decisionがある。coordinatorの既存ログ監査によれば、W1–W4は10/19 **08:24:06 JST**、W5は **08:47:39 JST**開始で、heavy worker並行の異常がある。過去jobがserialだったとは報告しない。exact全履歴launch数とaggregate peakはUNKNOWNであり、今回の新規job数へ混ぜない。[A2既存work logs](/home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A2_linear/work/logs/)

[[DECIDE_RESOURCES]]

今後の>1 GB jobはserialで`systemd-run --user --scope -p MemoryMax=6G -p MemorySwapMax=2G`を必須とする。A3の旧10G extraction例外を新規jobの許可として使わない。既存runを無断再実行しない。

[[CACHE_CLEANUP]]

## 20. Safe変更数

**VERIFIED（今回の担当作業）:** Safe productionのcode/config/D/seed/m/cache/artifact変更は **0**。Safeはgit `2745444872fc8f68910bd55a35364b4f925f84bf`、production-valcheck-v1、Overall .149434で凍結したまま扱う。ユーザーが今回明示したsealed集計ファイルと完了後の一時cache削除は、実施有無・path・bytesを第19項と最終照合で別記する。報告用の限定例外をSafe model変更許可へ広げない。

## 21. Submit数と最終照合

**VERIFIED（今回）:** submit/upload数は **0**。新規entry、token取得・保存、leaderboard照会を伴うtuningは行っていない。既存Safeの過去validation entryを今回の提出へ数えない。

[[FINAL_CHECKS]]

この報告の後は停止し、人間の判断を待つ。実測gate FAILならPB route停止を維持し、approvalなしに次のheavy stageやsubmissionへ進まない。
