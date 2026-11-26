# 10/22 final execution runbook — readiness only

2026-10-19。PB closure受理、seed-only禁止、today NO_GO、Safe production-valcheck-v1凍結を維持する。今日のbuild/render/prep/submit/upload/downloadは実行しない。この文書は将来の実行承認ではない。

## 優先順と開始条件

研究candidateよりfinal readinessを優先する。backup operator checklist → login/re-authentication → official_final adapter readiness → input preflight → prep watchdog → m>1.7 STOP_FOR_M_REVIEW → resource consistency → final Safe build/runbookの順で未解決事項を埋める。

backup operatorはunresolved、期限2026-10-21でformal final submit blocker。current identity/team/can_submit/quotaはUNKNOWN。tokenを読出し・取得・保存しない。実確認は本人の[login runbook](/home/user/vcc/docs/final_login_runbook.md)に従い、cached identityで代替しない。

official_finalはplaceholderのまま。synthetic契約検査は外部official formatの仕様ではなく、実入力のR1検査に先行する内部readiness検査だけである。10/22の実ファイルを観測・記録するまで完成扱いにしない。

## 公開後の19段階

各段階の証拠を新規final作業場所へ保存する。Safe凍結worktree・旧mock orchestrator・旧prep attemptを変更/再開しない。下流stageのために上流STOPを回避しない。

| 順序 | 段階 | 必要な確認と境界 |
|---:|---|---|
| 1 | CLI/version/login/team | 本人によるfresh read-only identity、team ID、can_submit、blockers。自動loginやaccount変更なし |
| 2 | official input hashes | 公式manifestと実ファイルのhash/provenance。取得元/format/licence不一致はSTOP。大容量取得は別承認 |
| 3 | official adapter | 実入力をR1検査・dataset notesへ記録後にだけ実装。unknown field/曖昧mappingでSTOP |
| 4 | normalized spec | context-specific ordered target list、可変cells-per-targetを保持。共通unionや400への書換えをしない |
| 5 | context/target/gene | 正確な順序、重複、欠損、axis/hash、context固有targetを確認 |
| 6 | control integrity | 実controlの出所、file/hash、context/assay、欠損/混入/再利用を確認。hidden truthは使わない |
| 7 | source coverage | 既存Safe sourceと新panelのcoverage。unknownはunknownとして報告 |
| 8 | gene mapping | 実gene ID/Ensembl対応、unmapped件数、detected/missing maskを記録。silent zero fillなし |
| 9 | neighbor pairs | 実context-target/controlに基づくpairとgateのprovenance。policyは勝手に変更しない |
| 10 | memory/disk/runtime | resource SOTとlauncher/scopeを一致させる。旧Safe envelopeと現行6G/2Gの差は人間判断までBLOCKED |
| 11 | Safe D build | 別final作業場所/cache/outputで、同じ凍結モデルを用いる。full D buildの明示承認が必要 |
| 12 | calibration | derived mとinput/D/hashを検証。m>1.7はSTOP_FOR_M_REVIEW。clamp/fallback/m=1.7続行は禁止 |
| 13 | render | canonical400条件外はSTOP。別途render承認、固定spec/seed/policyと資源scopeを確認 |
| 14 | output validation | counts/shape/context-target-block/axis/NaNInf/claim等、実outputの検証証拠 |
| 15 | prep dry-run | 監視接続・資源上限・TMPDIR/disk・format validationを確認。full prep承認の代替ではない |
| 16 | Safe full prep | 新しいfinal attempt、承認済み資源、共通ruleset/hashのwatchdog、開始/停止担当。旧mockの試行枠を使わない |
| 17 | Safe artifact verification | COMPLETE/process exit/hashとspec/inputsの対応。未完了artifactはREADYにしない |
| 18 | Safe artifact freeze | 新しいfinal artifact/evidenceをimmutableに固定。現在のvalidation Safeを上書きしない |
| 19 | optional challenger zero-download checks | Safe完成後だけ。研究categoryと新しい独立根拠/planを別に審査し、heavyを自動開始しない |

上の順序はsubmitの許可を含まない。正式submitはbackup解決、採用entry/規則の確認、fresh quota/in-flight、ユーザー指定messageを伴う明示承認がそろった後にだけ行う。

## mのSTOPとreport

新規readiness領域のm guardは運用検査の準備実装であり、Safe既存pipelineを変更しない。1.69/1.70は有効calibration artifactがある場合だけ続行判定、>1.70、NaN、Inf、<=0、missing artifactは停止する。STOP reportはcontext、required m、B/claim at m=1 / m=1.7 / required m、claim、D energy、calibration input hashes、CPM/PB D hashes、resolved spec SHAを持つ。

未作成resolved specや未測定量はUNKNOWN/NOT_CREATEDとして残す。m²則による値はESTIMATEとして実測値と区別する。estimated B/claimを追加renderの実測と呼ばない。STOPを解除したり別mで続行したりしない。

## Watchdogと資源の接続

mockで成功した修正後sourceをSHAで固定し、新しいmock/production readiness pathは同一canonical rulesetとhashを使う。threshold緩和をしない。必要monitorはAC、sleep-on-AC、reboot、SwapFree、memory PSI、CPU/I/O progress、clock jump、OOM、process exit、COMPLETE、artifact hash。

fixtureのpure evaluator PASSはlive collector・systemd scope接続・prep launcher接続のPASSではない。collector/platform adapterと実効cgroup capの確認が未完なら、実prepを開始しない。旧orchestratorをimport/実行して監視の代用にしない。

現行instruction6G/2G、旧dmat/render23G/8G、prep引数省略、host swap条件、TMPDIR/disk条件を混同しない。単一のpending-review resource policyに差を列挙し、承認された値とlauncherを一致させるまで停止する。大きい値への自動統一も、計測済みSafe envelopeの書換えもしない。

## 未解決の人間判断

backup operatorと引継ぎ証拠、現在の認証/team/quota、10/22実入力/format、m上限超過時のreview担当、final prepの資源例外または別経路、disk>200GBと追加増分、AC/sleep/reboot/collector運用、final採用entryとscore可視性/提出上限/外部data規則が残る。主催者質問は今回送信しない。

PB routeを救済しない。source研究はmetadata/provenance/control/availability/coverage/checksum/split-half/cross-screen feasibilityと見積りまで。source具体化前に数値gateを作らず、選択後の取得前に新planを作り、結果前にgateを固定する。今日中に候補を完成させず、Safe完成前にchallenger heavy jobを始めない。
