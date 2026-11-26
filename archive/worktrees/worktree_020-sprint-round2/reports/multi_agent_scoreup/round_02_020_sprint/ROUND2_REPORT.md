# VCC 2026 Round 2 軽量研究報告

2026-10-18 JST。**軽量監査・実装・報告を完了、実データbenchmarkはHOLD_NEEDS_DATA／BLOCKED。** 6名の独立分析・相互レビュー、Safeと既存成果物の監査、最小ridgeとsealed評価の合成実装を完了した。修正後の合成39 testsとRed Teamの独立追加canary12件はPASS。実データのfit・評価・候補採用は0件である。

## 1–5. RepositoryとSafe

|報告項目|結果|
|---|---|
|1 repository root|/home/user/vcc（元branch master、HEAD 9a6defb657d60e559bb51cff22b539dbdca50754）|
|2 research worktree / branch|/home/user/vcc/worktrees/020-sprint-round2 / research/020-sprint-round2|
|3 Safe code SHA|2745444872fc8f68910bd55a35364b4f925f84bf。freeze record・Safe HEAD・research baseと一致|
|4 Safe preservation|Safe tracked変更0。source11件、Round1 50件、frozen pack37件、新pack42件、既存Round2 139件の照合。大型prediction2件/.vccもhash一致。詳細は保存監査|
|5 Safe Overall / classification|0.14943430570404284、self_best / production_sanity_pass / not strong_pass|

Safeの保存されたraw metricsはPDS0.818242、MSE0.919140、NMAE0.953395、FID0.504858、REACH0.136674、JAC0.030873。これは過去validation entry `hJ6rKdMfhVja1qIBo3zH` の値であり、今回のheld-out metricsではない。[凍結結果](evidence_pack/safe_frozen/result/production_valcheck_v1_result.json)、[大型成果物照合](safe_current_verification.json)、[独立保存監査](final_preservation_review.md) を参照。

Round1の不足した要求filenameは、ユーザー承認に従い [対応表](round1_authoritative_mapping.md) で既存authoritative reportへ結び付けた。歴史的council承認を作っていない。既存Round2のtext/code139件（2,940,849 bytes）をコピーして再利用し、PB行列5.75GBは複製していない。除外された `pulmonary_vascular_remodeling*` は今回の継続作業で参照・変更していない。

## 6–8. Agent判定とhardware

|6 candidate / 7 agent verdict|結果|
|---|---|
|state_pb_v1|HOLD_NEEDS_DATA|
|linear_tensor_pb_v1|HOLD_NEEDS_DATA|
|conditional CPM direction|開始条件未成立、今回NOT_IMPLEMENTED|
|A1 / A2 / A3 / A4 / A5 / A6初回|全員HOLD_NEEDS_DATA。各roleは独立に証拠を照合した後、相互レビューへ進んだ|

初回6件とcross-review6件は [初回manifest](initial_reports_manifest.json)、[相互レビューmanifest](cross_review_manifest.json) にhash固定。意見の違い、hard veto、SOURCE_DERIVEDとUNKNOWNの区別は [Coordinator集約](COORDINATOR_SYNTHESIS.md) に記録する。

8 hardwareはvisible RAM25.44GiB、available約22.8GiB、swap48GiB、disk free約439GiB。sandboxにNVIDIA tooling/deviceは見えず、既存STATE環境はCPU build。host GPU全体とhost processは観測できないため、heavy processなしは今回のユーザー申告として記録する。cloud/HPCのallocation、GPU VRAM、価格、期限内完了はUNKNOWN。[hardware_preflight.json](hardware_preflight.json) を参照。

研究用Python3.11.16環境は既存packageから分離コピーし、numpy2.0.2/scipy1.17.1/PyYAML6.0.3/pytest9.1.1のimport確認PASS。production環境・system packageを変更していない。環境作成時のmissing shimと修正は [bootstrap記録](environment_bootstrap.json) に残す。

## 9–11. STATE provenance、smoke、資源見積り

9 公式候補は [ArcInstitute/state](https://github.com/ArcInstitute/state)。既存smokeはPyPI arc-state0.11.1で、tag v0.11.1のSHAは `cc22e694f9d16b2a817fc91d115d58650b69c745`。過去pinned mainは `9bbfe78a434a55205e4de834e1ea99f85f7a3add`、2026-10-18のlive latestはUNKNOWN。installed source108件はRECORDと一致したが、wheelとGit commitのbitwise attestationまではない。

codeはCC BY-NC-SA4.0、公開modelには別noncommercial model license/AUPがある。当チームの利用主体・スポンサー・目的との適合、実checkpointのpretraining fold contaminationは未確定。既知の不適合とUNKNOWNを区別し、現時点はHOLD。[STATE独立監査](agents/state_engineer.md) に公式出典と取得制約を記録した。

10 既存synthetic smokeをmechanicsだけに再利用した。3contexts、400genes、15perts、300stepsのtiny CPU runは30.09s／peak RSS0.703GiB、checkpoint load、infer shape(750,400)、同seed42 tensors一致、infer NaN/Inf0。perturbation directionは300–500steps内に回復しておらずquality PASSではない。global target-block証明もない。今回の新STATE runは0件。

11 full-axisの過去短時間synthetic probeは30steps315.02s／5.379GiB、20steps561.85s／5.686GiB。40,000stepsへの単純wall外挿は1run約117–312hで、実データ/foldsへの保証ではない。local CPU full trainingは実用性不足で現承認でも禁止。cloud/HPCは計画のみ、time/VRAM/cost UNKNOWN。小型smokeの時間をfull規模へ流用しない。

## 12–14. Available dataとsealed split

12 既存PB候補は以下の8contexts。target/gene headerとbyte hashは現時点で照合した。detected、median cells、NTCは旧構築記録由来で、新しいresponse計算ではない。全件train/validation/testのadmissibilityはBLOCKED。exact source path/hash/bytes、control/guide、license、reliabilityは [data_inventory.tsv](data_inventory.tsv) に記録する。

|Context|targets|detected /18,533 genes|historical median cells /target|historical NTC|現在のlicense証拠|
|---|---:|---:|---:|---:|---|
|K562_essential|2,057|7,795|121|10,691|Replogle CC BY4 source-derived|
|K562_gwps|9,853|7,541|183|77,484（estimate）|Replogle CC BY4 source-derived|
|HCT116|18,293|18,102|150|165,777|Orion CC BY-NC-SA4、既存human approval|
|HEK293T|18,311|18,102|200|218,838|Orion CC BY-NC-SA4、既存human approval|
|RPE1|2,390|8,116|72|11,485|Replogle CC BY4 source-derived|
|Jurkat|2,393|8,125|83|12,013|Nadig raw固有license UNKNOWN|
|HepG2|2,393|8,866|45|4,976|Nadig raw固有license UNKNOWN|
|H1|300|17,681|1,071|114,528（重複pool）|公式CC0 1.0をA3が確認|

H1のNTCは38,176個の同じ(cell,batch,guide) tupleが3partitionに存在し、3独立poolではない。全8PBに完全なguide/cell/batch ledgerがない。Orion全体のraw ledgerはローカルに残っておらず、GWPS cell/depthは推計を含む。CD4、VIP、KOLF、hidden response truthは利用していない。

13 `sealed_split_manifest.json/tsv` は **BLOCKED_DRAFT、accepted=false、frozen=false**。stored symbol SHA256のstable target-blockと4つのcontext候補を記録したが、alias/guide connected-component membership、RPE1資格、cell lineageは未認証。accepted split SHAはnull。draft hashは [sealed_benchmark.json](sealed_benchmark.json) とmanifestに参照され、accepted science hashとは区別する。

14 厳格all-input guide-disjoint条件で、K562_essential↔RPE1の2,171 guide pairsとHCT116↔HEK293Tの19,812 pairsの共有がFAIL。共有libraryだけで細胞・responseの再利用を断定しないが、現ruleを黙って免除しない。leakage_zero=null、cell/response漏洩はUNKNOWN。Nadig raw licenseとH1control provenanceもSTOP。[STOP_RECORD.json](STOP_RECORD.json)、[最終metadata監査](implementation_checks/real_metadata_preflight_after_review/admissibility.json) を参照。

## 15–21. Model、評価、gate、alpha

15 合成専用最小baselineはscalar ridgeまたは2係数stack、lambda{.001,.01,.1}の固定6config。outer training contexts内のinner LOCOでmodel/alphaを選ぶ。query source featuresとquery/test labelsを区別し、outer response・outer結果pool・leaderboardを選択に使わない。real fitting APIは未実装である。

|報告項目|結果|
|---|---|
|16 Safe held-out metrics|NOT_EVALUATED。保存されたofficial baselineと区別|
|17 linear held-out metrics|NOT_EVALUATED|
|18 STATE smoke / benchmark|既存synthetic mechanicsのみ。real benchmark NOT_EVALUATED|
|19 hard gates|全実データgate NOT_EVALUATED。preconditionはBLOCKED|
|20 preliminary performance winner|未選択。linearは次のfeasibility priority|
|21 alpha|未選択。候補.25/.50/.75/1.00は維持し、production mは変更0|

centered cosine+.15、strong quartile+.20、top100 sign+.05、MSE proxy20%減、same-target非悪化、PDS-like≥−.01、NaN/Inf0、leakage0、3/4または3/3の要求を保持した。per-gateとjoint提案を混同しない。全必須metric、measured mask、norm/cell-count診断を合成コードで検証するが、新referenceはminimal synthetic vote proxyでproduction Safe parityは未証明。MSEのscale-optimal scalarは評価統計でありdeployment mへ戻さない。

修正後suiteは**39 PASS**、launcher wall2.302610s／peak RSS121,052KiB（約118MiB）。RLIMIT_AS1GiB、CPU/wall600s、BLAS1で実行した。初回24 PASSとtargeted attemptsのoriginal logも保存した。最終metadata doctorは期待どおりexit2/BLOCKED、0.224981s／61,904KiB、response payload decode0、real fit/metrics0。8NPZのhashはrootのSHA-pinned fresh hash/identity receiptを再利用して照合した。[実装報告](implementation/IMPLEMENTATION_REPORT.md)、[修正後test receipt](implementation_checks/synthetic_tests_attempt_02/result.json) を参照。

独立Red Team指摘に対応し、receiptのschema+SHA検査、選択後Meta/Proof/n_cells変更検出、control namespace/reuse、直接fit入口のproof検査を追加した。Red Teamの独立in-memory canary12/12 PASSは1.291s／112,044KiB、1GiB/CPU60s/BLAS1の範囲。metadata+toy実装のopen critical/majorは0だが、real source blockersは残る。最終reviewは [red_team_final.md](red_team_final.md) に記録する。合成PASSを生物学的品質やpromotionの許可に換算していない。

## 22–24. Overallへの道筋とblockers

22 Overall0.175への数値根拠は現在ない。資格PASS→accepted sealed design→最小linear比較→PB gates/Stage1/production feasibilityという仮説上の経路だけを提示する。

23 Overall0.20はaspirational target。prior STATE smokeはdirectionを回復せず、実held-out改善は未測定、4-way shared essential targetsに現panel targetsがなく、PB proxyからofficial Overall/PDS/REACH/FIDへの換算も未証明。この証拠で0.20到達を主張できない。STATEを選ぶには全gateとlinear比MSE10%改善/cosine+.05、期限内resource、Red Team critical0が必要。

24 blockerはcomplete guide/cell/control lineage、strict guide rule FAIL、Nadig raw license、H1非独立control、STATE利用条件/input/checkpoint、real Safe reference units/parity、accepted manifest、real enforceable resource plan。current account/login、backup operator、official final CLI/input、physical powerも未解消/未確認のreadiness項目としてA5 reportに記録した。Safeがfrozenであることだけでfinal readinessを宣言しない。

## 25–34. 実行数、変更、次の判断

|報告項目|今回の継続作業|
|---|---:|
|25 heavy/full training runs|0|
|26 large dataset/checkpoint downloads（KOLF含む）|0|
|27 D builds|0|
|28 renders|0|
|29 prep runs|0|
|30 submit / upload|0|
|31 Safe production changes|0|
|33 local commits / push|0 /0|

軽量環境作成・metadata/opaque hash監査・合成pytestは実施済み。過去のSTATE smoke/probe/prep/validation件数は今回の実行数に含めない。system package変更0、source/emitter/seed/m調整0。新研究領域の容量snapshotは約201.3MB、環境193.8MB、inherited2.94MB、その他report等約4.48MB。これはA5計測時点で、最終文書分は少し増える。大きなSafe/PB元データをnew output容量に数えない。

32 新規変更は研究worktreeのAGENTS.mdとRound2 report配下のみ。production tracked変更0、Safe HEAD unchanged、base..HEAD新commit0。exact paths・bytes・SHA256は最終 `ARTIFACT_MANIFEST.json` と `SHA256SUMS.txt`、Git snapshotは [final_git_resource_audit.md](final_git_resource_audit.md) と最終closeout receiptに記録する。環境ファイルと合成tmp fixturesのhashはreport/code一覧とは別の計測範囲で、commit/stagingはしていない。

34 推奨はsource固有licenseとnamespaced ledgerを揃え、guide定義とaccepted sealed設計を事前に確定すること。その後の最小linear lightweight実験を [next_experiment_draft.yaml](next_experiment_draft.yaml) に具体化したが、execute_now=false。データSTOPを免除しない。今回の軽量reportで停止し、full STATE / D / render / prep / submission / Safe変更へ進まない。

判定記録: [round2_decision.yaml](round2_decision.yaml)。成果物の案内: [COORDINATOR_SYNTHESIS.md](COORDINATOR_SYNTHESIS.md)、[candidate_scorecard.tsv](candidate_scorecard.tsv)、[state_vs_linear.md](state_vs_linear.md)、[sealed_benchmark.json](sealed_benchmark.json)、[red_team_final.md](red_team_final.md)。
