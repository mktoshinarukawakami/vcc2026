# 保存境界・Safe readiness 読取専用監査

監査snapshot: 2026-10-18T04:14:50.783965+00:00。既存証拠の保存確認のみ。**global parent PASS、source適格性PASS、実装完成PASS、候補性能PASSは宣言しない**。A4は `implementation_owner.json` に指定された新規implementationを書込み中であり、そのsource/output/testは本監査対象外。

機械可読結果: `final_preservation_review.json` SHA-256 **`e013562854f6b9a8524eb82d5bc87b49b07c1a8a5300b9cc2785297e6b5871d8`**。各ファイルのexpected/actual SHA、stat、11 source/configの三者比較、対象Git読取結果を保存した。

## 対象内で確認できた保存状態

| 対象 | 今回の確認 |
|---|---|
| Safe | HEAD `2745444872fc8f68910bd55a35364b4f925f84bf`、branch `production/mock-def-rehearsal`。対象外pathを除くHEAD対tracked差分0。HEAD/branchは監査前後で一致。 |
| Production source/config | 指定11ファイルがSafe現在bytes＝research現在bytes＝凍結SHAのGit blob。初回A5 source hashとも一致。全11digestはJSON `production_11_checks`。 |
| 旧Round 1 | 正本 `/home/user/vcc_mock_rehearsal/reports/multi_agent/round1/` のchecksum50/50一致。 |
| 凍結Safe pack | 同正本 `evidence_pack/production-valcheck-v1/` のmanifest37/37一致。research Evidence Packも42/42一致。 |
| inherited | inventory139/139一致。intakeが記録したSafe側の元139ファイルもそれぞれhash/size一致。 |
| 初回報告 / cross-review | manifests記録の6/6、6/6がcurrent bytesと一致。報告本文は変更していない。 |
| PB receipt | checksum list19件とroot full-hash receiptのexpected/actualが一致。current size19/19一致、監査中stat安定。小さい11text/code/metadataは再hash一致、大きい8NPZはreceiptを再利用。 |
| 大きいSafe artifacts | rootが全hashした3ファイルのreceiptを再利用。current size一致、mtimeはreceiptファイルより後ではなく、監査中statは安定。約42GBを再hashしていない。 |

## Receiptの限界

大きいSafe receiptは全hash時のbefore/after size/mtime安定を記録するが、基準となる`mtime_ns`値自体は保存していない。PB receiptにも元mtime値がない。従って**現在mtimeが過去hash時と同一という照合は不可能**。今回size一致、receiptファイルmtimeとの時間順、今回の監査前後stat一致は確認したが、これらを新しい独立content hashの代わりとは言わない。mtimeを保存して改変する場合も排除できない。今回は変更を示す証拠がなく、親の新しい全hash receiptを再利用するという限定した扱い。

| Safe artifact | receiptで一致したSHA-256 |
|---|---|
| `/home/user/vcc/data/interim/production_runs/mock_def_full/prediction.h5ad` | `e5dbf21fc0c4f2df587f14d7d3d8b27821205d2e67bceb6d621599d2a3cdfe72` |
| `/home/user/vcc/data/interim/production_runs/validation_leaderboard/production_valcheck_v1/prediction_ABC.h5ad` | `14fd66691beb9690cbc4a488edea689bb7ef03f27407138c4b35995cdd0303c7` |
| `/home/user/vcc/data/interim/production_runs/validation_leaderboard/production_valcheck_v1/production_valcheck_v1.vcc` | `fd75b979074719ecd2fe75a3483a5e1cb1026823696df2aa75ae812e2f59195c` |

Safeの旧report treeが不変と確認できるのは、intake139、旧Round1の50、frozen pack37の**inventoryで覆われた範囲**。未登録report/cache/envを含む全treeの過去inventoryはなく、未登録fileの追加/削除/変更不存在は証明していない。既存環境packageの全bytesも再監査していない。

## 正本・参照manifestのdigest

| 記録 | 今回SHA-256 |
|---|---|
| 旧Round1 `SHA256SUMS_ROUND1.txt` | `50136977ad71d9e30a7dde285dbcffc151f23921a0b548388528c1e31f68435b` |
| 旧Safe pack `MANIFEST.json` | `41537e38a53414a1ef6facc0617065a0f8bc78fc0cbf305af22ac7068cdcd476` |
| `evidence_pack/MANIFEST.json` | `41b51553a9573465ef4068da9a51317566f637f08abe0e3c69ea16b6e01d008b` |
| `handoff_intake.json` | `1a2b7528b192273ba3dbaff040b567732117d5882b073203c29bbb4fe617b000` |
| `inherited_inventory.json` | `0d8583436dbeae5d2c7083ff6ebc9eebdd28c6a1b53f3becd825789e5d151c63` |
| `initial_reports_manifest.json` | `2a52c33bc79537d9cd30b09d7f7236b47b524ab32bc1e12f97578a2b2218c5aa` |
| `cross_review_manifest.json` | `ed659a2cff26cd934bf2bb2ec9bc273971a407b7c186ccd0f723e5f93fe3d626` |
| `safe_current_verification.json` | `f1dda540df6fc81a6951893b519b802ec217e69f2d5c14df594c0eb53ceaeaff` |
| `prepared_PB_integrity.json` | `0a50d71fd1b223ef94e40742e7f1c376d2183c303d110a5a37e4b6431f8ad84a` |

上記参照ファイルは監査中もhash/size/mtimeが安定。個別139/50/37/42/6/6の全digestはJSONに列挙している。

## Research隔離・許可された共有Git metadata変更

Research root `/home/user/vcc/worktrees/020-sprint-round2`、branch `research/020-sprint-round2`、HEAD/merge-baseはSafe凍結SHAと一致。cache `.research_cache`、output `research_outputs`、env `.venv` はresearch root内に分離し、Safe worktree環境へ書き込まない。`pyvenv.cfg` はsystem-site-packages=false、既存 `environment_smoke.json` はisolated-prefix PASS。package byte integrityを新たに認証したものではない。

ユーザーが承認したresearch branch/worktree作成は、共有Git directoryに `refs/heads/research/020-sprint-round2` と `/home/user/vcc/worktrees/020-sprint-round2` のworktree登録、および通常のobject/ref bookkeepingを追加し得る。これをSafe source/branch変更と混同しない。本A5はGitを読み取っただけで、branch作成・commit・index変更・push等は0。新規report/sourceはresearch所有者の許可pathに限る。

全 `pulmonary_vascular_remodeling*` directoryを探索/読出し/書込みしていない。Git tracked diffには対象外pathのexcludeを指定し、それらのGit statusは取得・引用していない。global親worktree statusやuntracked全treeは監査していない。

## Safe readinessは既存記録の状態

| 項目 | 根拠と現在の限界 |
|---|---|
| Backup operator | 2026-10-15正式checkはunresolvedによるSTOP、記録deadline10/21。現在解決した証拠なし。`reports/final_spec/account_check_20261015_formal.json:16,24`。 |
| Account/login | 10/15 validation checkはactive/can_submit、PASS。現在のlogin/revocationはUNKNOWN。credential閲覧・login・network操作0。`reports/final_spec/account_check_20261015.json:2,11,24`。 |
| Final CLI | mock記録はvcc0.2.0、tool-tree SHA `55e9a906e34cce2afce6e3b0a0d0d53004294e3d41d48b03be6a3fa2e76171c2`。実final版との互換性UNKNOWN。`reports/mock_def/j_attempt3_result.json:78`。 |
| Official final adapter | version0-placeholder、NotImplementedErrorのまま。今回11三者bytes比較対象。`src/vcc2026/production/adapters/official_final.py:21,30`。 |
| Prep watchdog | 旧mock attempt3はpassed_yellow、no watchdog stops、低memavailable/高swap記録。watchdog SHA `3fb2b3f738227b9bf08f50ec1061c94170a1b9d12f16f0e8ea84cfb3619522a5`。過去operator exceptionを次run承認として流用しない。`reports/mock_def/j_attempt3_result.md:3,6,10`。 |
| m>1.7 STOP | clampせず停止するsourceを保存。旧test sourceのcap caseと旧guard/test PASS記録あり。今回testsを実行していない。`src/vcc2026/production/m_policy.py:93`; `tests/production/test_item2b_m_policy.py:81`; `reports/final_spec/run_logs/item2_m_calibration_guard_20261015-121133.log:8`。 |
| Official input preflight | 旧production71tests PASSとmock/noncanonical例は存在。実official final inputでは未確認。`reports/final_spec/run_logs/pytest_20261015-120455.log:8`。 |
| Disk/swap/power | 大disk TMPDIR/minfree80GB、dmat/render23G+8Gswap、prep uncapped。10/16 power復旧/AC snapshotとsleep/AC-loss/reboot履歴あり。現在AC/sleep/rebootと未来run資源はUNKNOWN。`configs/production.yaml:64`; `configs/production_resources.yaml:9`; `reports/mock_def/attempt2_resume/host_power_restore2.json:2,5,10,17`。 |

readinessの上記relative sourceはSafe worktree/root凍結sourceを指す。読んだ全sourceの今回hashはJSON `readiness_source_hashes`。新規認証・外部照会・physical power操作はしていない。

## 完了範囲

書込みは新規 `final_preservation_review.md` / `.json` の2件だけ。source/model/Safe/cache/env変更、fit/training/tests/D build/render/prep/submit/upload/downloadは0。主要hash/stat/Git監査は約0.56秒、peak RSS約23MiB（tool overheadと文書作成を除く）。A4のactive implementation/outputはhashもtestもせず、完成検証・候補benchmarkの判定は別段階に残す。
