# Prep watchdog / resource consistency readiness audit

UTC 2026-10-19T09:45:16.917079+00:00 / JST 2026-10-19T18:45:16.917079+09:00。

**VERIFIED: 新規のpure snapshot evaluatorを実装し、synthetic unittest 26/26 PASS。operational activationはNOT_DONE。** Safe production/mock source、model、prediction、prep format、resource envelopeは変更していない。実processを起動・停止する接続は作っていない。本日はNO_GO、PB closed、seed-only prohibitedを維持する。

## 実装と共有ruleset

`watchdog_rules.py` はprestart / running trace / completionの供給済みsnapshotを検証する。mock / productionは同一engineと`RULESET.json`を使用し、canonical JSON SHA-256は **`3518cf50636b2d436dc8e9f10bc08bf670d19cc11f5a18c03b0cf1e3e39e2e4f`**。変更されたrulesetは拒否する。sourceの旧冒頭docstringではなく、修正後`a2_prepare` / `a2_watch` / `a2_judge`を根拠にした。unsafe orchestratorはimportしていない。

| monitor | 現行の正確な条件・作用 |
|---|---|
| AC | prestart online必須。runtime offline **>60秒**でSTOP、復帰で連続時間をreset |
| sleep on AC | prestartはnever必須。旧sourceにruntime sleep設定pollはない。供給された変更は観察記録だけで、新thresholdは作らない |
| reboot | prestart pendingはSTOP、runtime pendingはOBSERVEDのみ |
| SwapFree / usage | prestart free≥45 GiB、runtime free<8 GiBまたは使用率≥90%でSTOP |
| PSI | prep cgroup full avg60≥50%が300秒連続でSTOP。読取不能かつscope存在はMONITOR_UNAVAILABLE |
| CPU/I/O/fs progress | 1800秒でfs markerとtemp数不変、cgroup CPU差<60秒、tree CPU差<60秒、tree rchar+wchar+read_bytes+write_bytes差<64 MiB、swap増>0.25 GiBかつ直近300秒でも増加、の全条件でSTOP |
| sample / clock | sample gap>30秒、wall-monotonic差の絶対値>10秒、journal clock jumpでSTOP。旧sample5秒/journal15秒/reboot60秒はrulesetに保持するがschedulerは未実装 |
| OOM / exit | journal OOMはSTOP。非zero/signal exitは成功にしない。exit0だけでCOMPLETEへ進めない |
| COMPLETE / hash | wrapper/prep rc0、state PASS、gate COMPLETE、非empty artifact、実hash/sidecar/record/stateの4者一致、検証済み入力・dimensions・targets・prep完了・metadata・unchanged inputs/dry run・OOMなし・submit artifactなしの証拠が必要 |
| 観察のみ | MemAvailable<1 GiB、prep scope swap peak>4 GiBはOBSERVED。旧MemAvailable停止条件は復活させない |

数値parity 18/18項目をAST定数抽出・固定source文字列照合で確認。sourceはparseしただけで実行していない。snapshot欠損・NaN/Inf・unknown CPU/IOやscopeは、0埋めせずreadinessをblockする。これは新たな数値thresholdの緩和ではない。

## テスト

`python3 -B` + stdlib `unittest`、26件PASS、elapsed 0.104491秒、最大RSS 22,012 KiB。境界値のstrict/inclusive、AC/PSI reset、no-progress全条件と各progressによる解除、OOM、clock、exit、COMPLETE/hash不一致、欠損/非有限値、mode/hash一致と改変拒否、入力不変、resource衝突時のblockを確認した。実mock rehearsalやproduction prepの成功を表すテストではない。詳細は`TEST_RESULT.json` / `TEST_OUTPUT.txt`。

## Resource source of truth案と衝突

**唯一の提案policy:** `RESOURCE_POLICY_PENDING_REVIEW.json`（SHA canonical `b0bdcb1297d668e950a9dbd35670dcd198a902b8fb6025b2ff24cf1a45043c2c`）。statusはPENDING_HUMAN_REVIEW、launch_authorized=false、operational_activation=NOT_DONE。`resource_policy.py`はsnapshotのYAML/launcher/documentation/effective scopeが同じpolicy SHAと値を指すか検証し、衝突はSTOP_RESOURCE_POLICY_REVIEW。大きいcapを選ばず、Safe設定を書換えない。すべて値が一致しても本draftだけで実行許可にならない。

| source | dmat | render | prep | outer runner |
|---|---|---|---|---|
| 旧Safe YAML | 23G/8G | 23G/8G | none/none | 専用項目なし |
| 旧launcher | YAML由来23G/8G | YAML由来23G/8G |別scopeで両上限指定を省略 | 23G/8Gが既定 |
| 現行ユーザー枠 | 6G/2G | 6G/2G | 6G/2G | job適用範囲を要確認 |
| 今回の実効scope測定 | UNKNOWN | UNKNOWN | UNKNOWN | UNKNOWN |

旧`run_pipeline.py`は`memory_max=none`でMemoryMaxとMemorySwapMax指定を省略する。外wrapperだけで別scopeも制限済みとは扱わない。hostのfree swap45 GiBはscopeのswap cap2Gと別条件。diskの旧watchdogは80 GiB、production YAMLは`min_free_gb:80`、shellは`df -BG`値≥80を使用するため、raw表現とsourceを保持した。data約400 GBは引継書の過去記録で、現使用量はUNKNOWN。200 GB超の追加利用判断は未解決。resource監査は **STOP_RESOURCE_POLICY_REVIEW**、詳細は`RESOURCE_CONSISTENCY_AUDIT.json`。

人間が最終prepの資源例外または別経路、disk allocation、実collector/監視wrapper/attempt記録/停止担当を決めるまで起動しない。旧Safe/mock driverやorchestratorを再開しない。6G/2G下の小規模/full prepの成否は未計測のためUNKNOWN。

## Source anchors（Safe orchestrate.py）

| function | lines |
|---|---|
| phase_c | 204–238 |
| a2_identity_audit | 595–707 |
| a2_prepare | 710–777 |
| a2_watch | 780–967 |
| a2_judge | 970–1054 |

## Limits

- No collector, scheduling, real PSI/AC/sleep/reboot/CPU/IO sampling, process launch/stop or operational production wiring is implemented or run. operational_activation=NOT_DONE.
- Pure evaluator compares caller-supplied artifact hash strings; it does not hash or validate a real prediction/.vcc. Completion assertions remain collector/evidence-provider proof obligations.
- Numeric comparisons and source prestart/runtime distinctions are preserved; this is not a byte-identical port. Missing scope or required CPU/IO evidence blocks readiness rather than silently treating None as zero.
- Sleep-on-AC was a prestart check in the corrected source, not a runtime poll. The evaluator can record a supplied runtime sleep-change observation but adds no unsupported numerical stop threshold.
- Production/mock mode labels share the same engine and canonical rules hash, but the original Safe/mock orchestrator is unchanged and does not load this new ruleset.
- Final-specific metadata/context/dimensions assertions must come from the real input/adapter validation after release; synthetic booleans are not proof of official readiness.
- Historical prep used a different resource envelope. No automatic 23G/8G/uncapped override of current6G/2G is allowed. Actual live scope and disk state remain UNKNOWN.

## Source hashes / 作業記録

| fixed source | SHA-256 |
|---|---|
| /home/user/vcc_mock_rehearsal/reports/mock_def/attempt2_resume/orchestrate.py | `3fb2b3f738227b9bf08f50ec1061c94170a1b9d12f16f0e8ea84cfb3619522a5` |
| /home/user/vcc_mock_rehearsal/configs/production_resources.yaml | `3dbfc1dc5f5b2ae815a404df5ed541fa365a2829815b93dccf9b996dddc073b2` |
| /home/user/vcc_mock_rehearsal/configs/production.yaml | `e62885857a62d2c25a907920b13af3f2875ce188ac0d0a3f04fa2714b039a1e6` |
| /home/user/vcc_mock_rehearsal/scripts/production/mock_def_rehearsal.py | `6c48aa0c81ae42a5d83698a27bde67b3a57755c22174055dde04f4584ccc8f2b` |
| /home/user/vcc_mock_rehearsal/scripts/production/run_pipeline.py | `2ec6b435ce8fa2e8f03c299f24a4eddda220f4902364cd0a51560f8e8a4109c1` |
| /home/user/vcc_mock_rehearsal/scripts/production/prep_and_submit.sh | `4f089a17f4472372910ce9cb84f6cdf697e69afcab10b9415654e4a3c3b14395` |
| /home/user/vcc_mock_rehearsal/docs/production_schedule.md | `470aa14b10c59796160d8fcb7a04a77c6dd0684a597005855f9a3ea7d4a9f617` |
| /home/user/vcc/AGENTS.md | `902b549393fb744fbb5ea9589cf8c64d76421ccb8475f0a7f29b33efb11bb93d` |
| /home/user/vcc/CLAUDE.md | `44fdfed41041c795f2faa1bd6c05247e81a3ab11f199811beace0dc23bb5d891` |
| /home/user/vcc/CODEX_HANDOVER_2026-10-19.md | `528bd0ffa245ddbccce85e7c23dbea45afe123310e10aadf9ffc47647d8db219` |
| /home/user/.codex/attachments/73d58a30-3364-480b-80d1-470d8bfd1213/Pasted text.txt | `90a4e0ec0425503dbd2861b8d91d606d3c97172087832c58fa0eb1ffe1c58874` |

source小hashの前後一致: True。audit生成phaseは0.082780秒、RSS 25,348 KiB。先行読書を含む全作業時間とaggregate peakはUNKNOWN。読取は明示pathのcat/sed/AST parse、小hash計算。新規コード・JSON・audit・test記録は本watchdog/内だけ。実監視/process起動/host設定変更、heavy、download、prep、submit、upload、Safe/production編集、commitは各0。
