# Backup operator checklist — unresolved

2026-10-19。期限2026-10-21。VERIFIED: Safeの既存configはunresolvedで、formal final submit blockerを維持する。本作業はchecklistと手順の準備だけで、人間やaccountを選定していない。

- [ ] 人間がprimaryとbackup担当者を確定する。
- [ ] backup本人が自分の権限・team membership・有効credentialの管理経路を確認する。token共有はしない。
- [ ] 両担当者が[login runbook](/home/user/vcc/docs/final_login_runbook.md)を確認し、fresh identity、team ID、can_submit、blockersをread-onlyで確認する。
- [ ] backupがoperator不在時の停止・連絡・runbook参照・artifact照合手順を説明できることを人間が確認する。
- [ ] local/remote保存先、端末へのアクセス、AC/睡眠/reboot状態の監視担当を確定する。
- [ ] artifact path/hash一覧を引き継ぐ。hash照合だけで正式final D/E/F成果物と誤認しない。
- [ ] finalの資源例外/別経路、watchdog、m上限STOP、disk、試行数、停止・再開担当を決定する。
- [ ] 解決の証拠と日時をsecretなしで新規記録へ残し、人間がresolvedを承認する。
- [ ] Safe configは変更せず、承認されたfinal作業場所へのaccount-check設定反映方法を人間が決める。

現在の実account/team/can_submit/blockers/quotaはUNKNOWN。上記項目は本作業では未完了であり、read-only helperのsynthetic PASSでチェックを付けない。

## 引継ぎartifact一覧

| artifact | path | SHA256確認範囲 |
|---|---|---|
| Safe validation `.vcc` | `/home/user/vcc_mock_rehearsal/data/interim/production_runs/validation_leaderboard/production_valcheck_v1/production_valcheck_v1.vcc` | 期待SHA `fd75b979074719ecd2fe75a3483a5e1cb1026823696df2aa75ae812e2f59195c`。今回のfresh照合は[SAFE_RECHECK.json](SAFE_RECHECK.json)参照 |
| Safe evidence pack | `/home/user/vcc_mock_rehearsal/reports/multi_agent/round1/evidence_pack/production-valcheck-v1/` | MANIFEST期待SHA `41537e38a53414a1ef6facc0617065a0f8bc78fc0cbf305af22ac7068cdcd476`。全大容量artifactの再hashを意味しない |
| Accepted PB closure | `/home/user/vcc/reports/validation_leaderboard/pb_route_final_closure.md` | 受理済み・変更禁止、report-only commitに保存 |
| Final D/E/F artifact | UNKNOWN / NOT_BUILT | 10/22実入力待ち。validation artifactをfinalと扱わない |

## 将来のsubmit手順（文書のみ、今回禁止）

fresh identity/quotaとbackup解決 → 実final入力hash → normalized spec/control/axis/target検査 → 資源/監視承認 → 新しいfinal作業場所で承認済みbuild/calibration/render/validate/prep → artifact照合・freeze → ユーザーの1件の明示承認と指定message → duplicate/in-flight再確認 → `vcc submit <承認済みartifact> -m <指定message>`。中断時は新entryを作らず停止し、同一entry resumeを人間が判断する。secretはinline環境変数のみ。
