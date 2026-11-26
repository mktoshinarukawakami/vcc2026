# Final login / re-authentication runbook

2026-10-19。文書とローカル検査helperのみ。Codexはlogin、credential取得、account変更、token共有を実行していない。

VERIFIED: 保存済みloginはrevokedとして扱い、読出し・再利用・自動login・logoutをしない。現在のaccount/team/can_submit/quotaはUNKNOWN。有効tokenはまだ提供されていない。今日の提出はNO_GO、PBはclosed_rejected_by_preregistered_gates、seed-only提出は禁止である。

## Primary operator

1. 人間が操作担当者と対象teamを確認する。期待teamはToshi、team IDは`Fw2nY4ZmIxMozDnzFKPC`。期待値は現在の認証実体の証明ではない。
2. `vcc --version`、`vcc --help`、`vcc whoami --help`を確認する。今回確認済みversionは0.2.0。versionやhelpが変わっていれば停止して手順を再確認し、自動upgradeしない。
3. 担当者本人が有効なcredentialを管理する。Codexへcredential取得やloginを代行させない。必要な再認証は人間が行い、失効済みtokenを試さない。token再発行の既存tokenへの影響は人間が確認し、無断で他のoperatorの認証を失効させない。
4. 下のread-only確認を本人の端末で実施する。`vcc login`による永続保存は使わず、各コマンドへ一時的に`VCC_TOKEN`を渡す。値をコマンド文字列、ファイル、`.env`、ログ、issue、commitへ書かない。
5. fresh server identity、team ID/name、`can_submit is true`、空のblockersを確認する。cached identity、missing field、認証失敗、network failure、team不一致、blockerありはSTOP。missingを「問題なし」に補完しない。

## Secretを保存しないread-only確認コマンド（人間が実行、今回は未実行）

以下はBash用。tokenは非表示の`read`からメモリにだけ入り、historyに残るコマンド行には値を展開して記入しない。subshell内でxtraceを止め、終了時に変数を破棄する。外部loggingへtokenの値を渡さない。実際のtoken文字列をこの文書に貼り込まない。

```bash
(
  set +x
  set -o pipefail
  trap 'unset vcc_readiness_token' EXIT
  IFS= read -r -s -p 'VCC token (local operator only): ' vcc_readiness_token
  printf '\n'
  test -n "$vcc_readiness_token" || exit 2
  VCC_TOKEN="$vcc_readiness_token" /home/user/.local/bin/vcc whoami --json |
    python3 /home/user/vcc/reports/final_readiness_20261019T093702Z/operator_readiness/account_readiness_check.py
)
```

helperはwhoamiの生JSONをstdinだけで受け、email/name/token/token_sourceや任意のblocker本文を保存・再表示しない。出力は期待teamと真偽のcheckだけ。APIを呼ぶ機能やlogin/submit機能を持たない。synthetic test PASSは実accountのPASSではない。

## Backup operator

1. 人間がbackup担当者を選び、本人の利用権限・team membership・引継ぎ経路を確認する。Codexは人間の選定、account作成、credential取得、token共有を行わない。
2. backup本人が自分の認証経路で同じversion/helpとread-only identity確認を行う。primaryのtokenをコピーする手順は設けない。
3. 引継ぎ確認には日時、担当者が確認したteam ID、can_submit、blocker有無、runbook版、artifact path/hashを残す。secretは残さない。担当者の連絡情報は人間が管理し、この公開/commit可能な文書へ記入しない。
4. `backup_operator_status: unresolved`はformal final submit blockerのまま。期限は2026-10-21。identity checkのPASSだけでresolvedへ変更しない。Safeの`configs/submit_account.yaml`を編集せず、解決の証拠と承認済みfinal作業場所への設定反映を別に判断する。

## Quotaと実行の境界

現在のCLI helpに専用quota commandはない。installed APIの`get_limits`はread-only `GET /api/cli/submissions/limits`を使うが、今回呼んでいない。将来の確認は有効tokenをコマンドごとに渡す承認済みread-only手順を使い、raw identityやsecretを保存しない。UTC日使用数、in-flight、残quota、validation/finalの許可がUNKNOWNならsubmitしない。

login/identity PASSはsubmitの許可ではない。backup解決、input/spec/resource/watchdog/artifactの確認、ユーザーの明示承認と指定messageが別に必要。提出は`-m`のみ、`-d`は禁止。duplicateは禁止し、中断時は同一entryのresumeを人間判断する。今日のNO_GO、PB閉鎖、seed-only禁止をこのrunbookで解除しない。

## STOP条件

revoked/expired/invalid token、cached identity、serverへ到達不能、version/help相違、team ID/name不一致、missing identity field、can_submit不明/false、blockers非空/不明、backup未解決、quota/in-flight不明、別accountへの切替が必要な場合は停止する。token再試行・自動login・account変更・test submissionで回避しない。
