# Support-aware review preparation / automatic review stop

**VERIFIED: 実監査は未実行（0回）。** 自動承認レビューが実行前に2回拒否した。support-aware科学判定はpending / NOT_RUNであり、FAILと判定しない。元candidateは`STOP_ONE_VARIABLE_OUTPUT_AUDIT_FAIL`、元eligible_for_prep=falseのまま。旧plan・FAIL・診断結果・model・prediction・Dを変更していない。

今回の添付には監査規則修正と新規1回の監査、PASS後のprepが明示されている。原文SHAと引用を`EXECUTION_AUTHORIZATION_EVIDENCE.json`に保存した。同じコマンドを、その承認根拠を示して一度再審査へ出したが、レビューは添付を本人の明示承認として受理しなかった。迂回・間接実行は行わない。具体的なsupport-awareルール修正と1回の実行について、チャット本文での確認が必要になっている。

| 指定項目 | 状態 |
|---|---|
|1. original FAIL preservation|VERIFIED。旧FAIL SHA `005bed007f1b57775e82bbbae92d85bb83156719bb329e662a84566ea91e025e` 不変|
|2. support-aware audit script/hash|実装・独立review済み。`support_aware_audit.py` SHA `c7d56713bbae8864769c5d53dc358b183bf89b4829bed197816dea849621fa73`|
|3. unit proof|4/4 PASS。renderと同じ.venv-ce / NumPy2.4.6でも4/4 PASS。control数学11 tests、主監査/launcher6 tests、prep frontend8 tests、artifact adapter7 tests PASS|
|4. effective changed target数|UNKNOWN_NOT_COMPUTED。実control_pと全D差分から計算するコードを用意。数をhard-codeしない|
|5. zero-support-only target数|新監査はUNKNOWN_NOT_COMPUTED。以前の診断で8 context-target組を確認済みだが、新監査の結果として流用しない|
|6. actual changed target数|保存済み診断は177（A0/B85/C92）。新監査の再確認はNOT_RUN|
|7. unexpected/missing effective target数|新監査はUNKNOWN_NOT_COMPUTED|
|8. support-aware PASS/FAIL|pending / NOT_RUN。自動レビューの実行拒否を科学的FAILにしない|
|9. prediction hash再確認|新監査の前後hashはNOT_RUN。最後の完了済み診断のSHAは`bfa81530c616ed3b1f33d9d07ffc3d1c4c8c8c3d0687e13942b9558d854522a8`。新監査では全byteを前後に再hashする設計|
|10. dry-run|NOT_RUN。support-aware PASSが前提|
|11. full prep|NOT_RUN。元成功watchdog `3fb2b3f738227b9bf08f50ec1061c94170a1b9d12f16f0e8ea84cfb3619522a5`を同一rules / 既承認uncapped scopeで使用するfrontendは準備済み|
|12. .vcc SHA|NOT_CREATED|
|13. artifact status|NOT_BUILT_PENDING_SUPPORT_AWARE_REVIEW。独立decoder / 900block比較を維持した別operator例外adapterは準備済み|
|14. human auth/quota|UNKNOWN。認証・token操作0。build前の認証は要求しない|
|15. entry ID|NONE（提出なし）|
|16. score/rank|UNKNOWN / NOT_SUBMITTED。score_seen=false|
|17. original planとの比較|元metric予測・decision thresholds・plan SHA `68a2aa03fdda876785e36e3e66ce6c9093ed232c795279f00284e272cfa0f162`を維持。モデル/PB/D/m/seed/cap/prediction不変|
|18. submit count|0、upload0、render0、prep0|
|19. Safe変更|0。tracked diff0、小さな凍結reference5件のSHA不変。大容量artifactを全件再hashしたとは主張しない|

`OPERATOR_EXCEPTION_RECORD.yaml`はscore前のpost_hoc_rule_correction=trueとして凍結済み（review状態pending、別結果でのみ確定）。監査はexact-zero / positive supportを元emitterの`control_moments`実関数と同じ256行float64演算で再計算する。denseとのfloat64ビット一致をtoyで検証し、元renderと同じ数値環境に固定した。元comparatorは変更せず、同じstrict FAILの再現を必須とする。期待集合と保存済み900block由来のactual集合を独立生成する。

監査コードは1回の実実行markerを排他的に作る。現時点ではmarker、実attempt directory、path-A結果、SUPPORT_AWARE_AUDIT.jsonはいずれも存在しない。canonical監査結果JSON/MD/TSVは未実行状態を偽装するために作らず、1回の実行用に空けてある。

承認後の範囲も固定: support-aware FAILなら閉鎖、救済・再監査・rerenderなし。PASS時のみprep dry-runの64GiB / 2.52e9 gate、次に既存watchdogによるfull prep、全artifact監査を通す。完成後はREADY_FOR_HUMAN_AUTH_AND_SUBMIT / STOP_PENDING_HUMAN_EPHEMERAL_AUTHで停止。本人によるephemeral認証とteam ID・can_submit・blockers・inflight・quota・validation受付の全PASSが提出の前提。今回の最新messageを使用し最大1entry、元metric基準を維持する。閉鎖PB route / seed-only禁止 / Safe凍結は不変。

テスト/監査scriptは報告領域の新規ファイルだけ。heavy job、AC sleep変更、download、commit/tag/push、production変更は0。各toytestの時間・RSSは個別JSONに保存。実ジョブ時間/RSSは未実行のためNOT_RUN。準備作業全体の経過時間は計測しておらずUNKNOWN。

証拠: [原文承認の照合](EXECUTION_AUTHORIZATION_EVIDENCE.json)、[自動レビュー拒否と保全確認](AUTOMATIC_REVIEW_STOP.json)、[凍結operator例外](OPERATOR_EXCEPTION_RECORD.yaml)、[source manifest](SOURCE_MANIFEST.json)、[4 toy proofs](SUPPORT_AWARE_UNIT_TESTS.json)、[render環境での再確認](unit_proof_render_env/SUPPORT_AWARE_UNIT_TESTS.json)、[prep経路確認](prep_integration/PREP_INTEGRATION_REVIEW.json)、[artifact独立review](artifact_review/independent_review_prep/INDEPENDENT_REVIEW.json)。
