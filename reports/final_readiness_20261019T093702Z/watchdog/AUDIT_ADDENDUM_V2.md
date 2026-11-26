# Watchdog audit addendum v2 — malformed resource limits

UTC 2026-10-19T09:47:47.807376+00:00。

**VERIFIED: robustness bugを修正し、27/27 synthetic tests PASS。operational activationはNOT_DONE。**

Cross-reviewで、list/dict型capをINVALID記録後に比較setへ渡してTypeErrorになる問題を発見した。修正前の独立再現は`RESOURCE_MALFORMED_LIMIT_REPRO_V1.json`に保存した。元の26件テストはこの型エラーを検出していなかった。実workload/productionへの影響はない。

新規readinessディレクトリ内の`resource_policy.py`だけを修正し、型検証を通ったscalar pairだけを比較する。list/dict/bool/NaN/Infは構造化したINVALID conflictとSTOP_RESOURCE_POLICY_REVIEWを返し、launch許可や代替capを生成しない。`test_watchdog.py`に5種類×2cap項目のregression subtestsを追加した。

テストattempt2: 27件PASS、0.158534秒、最大RSS22,524 KiB。`TEST_RESULT_V2.json` / `TEST_OUTPUT_V2.txt`が最新。元の`TEST_RESULT.json` / `TEST_OUTPUT.txt` / `AUDIT.md` / `AUDIT.json`は履歴として保存し上書きしていない。

RULESET、pending resource policy、watchdog evaluator、既存resource auditの各byte hashは元auditと一致する。canonical ruleset SHAは `3518cf50636b2d436dc8e9f10bc08bf670d19cc11f5a18c03b0cf1e3e39e2e4f`。threshold変更=0、Safe/production編集=0、実monitor/process起動/host設定変更=0、heavy/prep/submit/upload=0。

修正後source SHA:

- resource_policy.py: `1ea674c6b6b3e4327f7ace92868b55a2af0e54a4317d11e8606521c20115425f`
- test_watchdog.py: `2129a95d24cc5d981b470e8a0e4a6336ec2eefddc53ac7b57e54fb5bc6b68b23`

本addendumはprototypeの入力型エラー修正であり、watchdog実運用接続や資源例外の承認を意味しない。
