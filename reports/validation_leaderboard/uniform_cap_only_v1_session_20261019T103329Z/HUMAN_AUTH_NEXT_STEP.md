# uniform-cap-only-v1 — 本人認証の次の手順

ユーザー回答: **未完了（本人による認証が必要）**。
現在は **STOP_PENDING_HUMAN_FRESH_LOGIN_AND_LIVE_QUOTA**。先行STATUS_REPORTの「回答待ち」はこの回答で更新された。build/render/prep/submit/uploadはいずれも0。

今回の1件提出と指定messageの承認は受領済み。いま必要なのは、本人のfresh認証とlive gateの確認である。旧NO_GOと旧login runbookは当時の記録として保存した。

## 本人の端末で実行するidentity確認

以下を**ご本人のBash端末**で実行する。Codexは実行していない。有効なtokenは非表示入力へだけ入れ、チャット・ファイル・ログ・コマンド文字列へ貼り付けない。保存済みrevoked loginは使用しない。`vcc login`によるcredential保存も行わない。

```bash
/home/user/.local/bin/vcc --version --json
```

今回監査したversionは0.2.0。異なる場合は自動upgradeせず手順を再確認する。

```bash
(
  set +x
  set -o pipefail
  trap 'unset uniform_cap_vcc_token' EXIT
  IFS= read -r -s -p 'VCC token (local operator only): ' uniform_cap_vcc_token
  printf '\n'
  test -n "$uniform_cap_vcc_token" || exit 2
  VCC_TOKEN="$uniform_cap_vcc_token" /home/user/.local/bin/vcc whoami --json |
    python3 /home/user/vcc/reports/final_readiness_20261019T093702Z/operator_readiness/account_readiness_check.py
)
```

helperはprivate fieldを出力せず、期待team Toshi / Fw2nY4ZmIxMozDnzFKPC、fresh identity、can_submit、blockersの検査結果だけを返す。token値は送らず、**versionとhelperの出力**だけを共有する。tokenを所有していない場合は、その状況だけを知らせる。

このPASSはidentityの確認に限られる。実行時刻、現在UTC日の使用数、validation残枠>=1、全teamのin-flightなし、validation A/B/C受付中も必要。installed CLIのlimits契約はlimit_reachedのみであり、残数や受付中を推定しない。本人の公式portal/sessionに明示される非秘密の確認結果を共有する。確認できない項目はUNKNOWNのままとし、build前STOPを維持する。

quota確認や受付確認のためにentryを作ったり、test submitしたりしない。認証失敗時は停止して原因を確認し、tokenを再表示しない。Codexへのcredential共有・代行login・自動upgrade・候補buildはこの手順に含めない。
