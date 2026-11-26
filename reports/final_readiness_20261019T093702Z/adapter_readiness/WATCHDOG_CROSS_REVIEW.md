# Read-only watchdog/resource cross-review

2026-10-19 JST。別担当のwatchdog filesをread-onlyで確認した。該当filesを編集せず、real monitor/process/launcherを起動せず、相手のtest suiteも再実行していない。

**VERIFIED:** `watchdog/watchdog_rules.py`、RULESET.json/sha256、resource_policy.py、RESOURCE_POLICY_PENDING_REVIEW.json、test_watchdog.pyと既存26 PASS receiptを確認した。Safeの旧orchestrate.pyはimport/実行せず、訂正済みa2_prepare/a2_watch/a2_judgeのsource本文だけを確認した。初期superseded loopではなく、L490以後の訂正済みsourceを比較元とする。

| rule | corrected historical source / new pure evaluator |
|---|---|
| PSI | prep cgroup full avg60≥50が連続300秒でSTOP |
| swap | used≥90%でSTOP、SwapFree<8 GiBでSTOP |
| AC | offline>60秒でSTOP |
| monitor / clock | sample gap>30秒、wall-monotonic差のabs>10秒でSTOP |
| no progress | 1800秒、fs/filecount変化なし、cgroup/tree CPU差<60秒、tree I/O差<64 MiB、swap増>.25 GiBかつ直近300秒でも増加 |
| corrected OBSERVE | MemAvailable<1 GiBとruntime reboot pendingはOBSERVE。これは旧成功sourceの明示訂正で、今回追加した緩和ではない |
| prep swap>4 GiB | OBSERVEのみというJルールを維持 |

canonical RULESET SHAは **3518cf50636b2d436dc8e9f10bc08bf670d19cc11f5a18c03b0cf1e3e39e2e4f** と一致した。mock/productionは同一ruleset/hashを用いる。resource policyは6G/2Gと旧Safe envelopeの矛盾を停止として返し、上限の自動引上げ・Safe envelope変更・launch許可はしない。結果は常に`operational_activation=NOT_DONE`で、fixtureのPASSをproduction接続済みと扱っていない。

## 具体的なrobustness指摘

**VERIFIED canary:** `audit_resource_plan`へ、他は整合したsynthetic observationで`render.launcher.memory_max_bytes=[]`を渡すと、INVALID conflictを追加した後の`set(limits)`で`TypeError: unhashable type: 'list'`になる。structured `STOP_RESOURCE_POLICY_REVIEW`結果へ到達しない。

これはunsafe launchを許す問題ではなく、malformed resource metadataを明瞭なSTOP reportへ変換する入力処理の不足である。ownerへ「無効値をlimits tupleへ加えず、INVALID conflictを保持して返すnegative regression case」を推奨した。rootへ報告済みで、他担当fileは未修正。

本レビューは現在のcore threshold/source構造と純粋関数の確認に限定する。host collector、real process tree取得、scope signal/stop、production wiring、real COMPLETE/hashの動作は **NOT_DONE / NOT_EVALUATED**。real watchdog activationやfinal prepは引き続き別承認・別証拠が必要である。
