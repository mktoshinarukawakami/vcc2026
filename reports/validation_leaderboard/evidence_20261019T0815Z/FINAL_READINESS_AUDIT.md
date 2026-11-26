# Official-final readiness audit（source確認のみ）

記録UTC: 2026-10-19T08:45:45.924412+00:00。JST: 2026-10-19T17:45:45.924412+09:00。

**VERIFIED（最新ユーザー方針）:** 本日は **NO_GO**。READY_AND_UNSUBMITTEDは **none**。PBは **closed_rejected_by_preregistered_gates**、seed-only validation submissionは禁止。提出枠を埋めるために候補を作らず、古いartifactをREADYへ昇格させない。本監査はofficial-final準備文書と軽量な固定source確認だけである。

## 確認結果と残る境界

| 項目 | 今回のsource確認 | 次段階へ進む条件 |
|---|---|---|
| backup operator | **VERIFIED**: Safe configは `unresolved`、期限 **2026-10-21**。account_checkは正式submit時に未解決ならSTOP | 人間がoperator、アクセス/引継ぎ経路、解決の証拠を確定。Safe configを本作業で編集しない |
| official_final adapter | **VERIFIED**: `0-placeholder`、`NotImplementedError`。final ID/列名/formatは **UNKNOWN** | 10/22公開予定の実ファイルをR1で検査・記録してから、新規作業場所で実装判断。今回コードは書かない |
| m_cap | **VERIFIED**: 設定1.7超は `MPolicyStop`、clampなし | fallbackは **UNKNOWN**。超過時は停止し、人間が新policy/別経路を決定 |
| watchdog | **VERIFIED**: 通常 `prep_and_submit.sh` 自体には成功した修正後watchdogの接続がない | final用の独立wrapper/attempt record/停止・再開手順を決定。旧Safe orchestratorを再開しない |
| memory/swap | **VERIFIED**: 旧prepは上限指定なし、runnerは23G/8G。現行の6G/2Gとは異なる | 同じ旧経路には新しい明示的資源例外承認または別経路の人間判断が必要。6G/2Gでの完了可否は **UNKNOWN** |
| disk | **UNVERIFIED（引継書の過去記録）**: data約400 GB、200 GBの人間判断境界を超えている。現在容量は **UNKNOWN** | 新規大容量取得/build前に追加容量・保存先・増分上限を人間が決定。既存物を勝手に削除しない |
| login/account/quota | **UNVERIFIED（引継書の過去記録）**: stored loginはrevoked。現在の認証状態・実account/team・can_submit・quotaは **UNKNOWN** | root担当のhelp/presence確認と、必要時の許可済みread-only確認を区別。login/account変更はしない |

## 最終runbookで埋める項目（文書案、未実行）

1. backup operatorを10/21までに確定し、担当者が不在時の引継ぎ手順を残す。configの期待teamを現在のログイン実体の証明にしない。
2. 公開情報と実ファイルを確認し、R1検査、ordered context/target/gene軸、cell数、controlとsource hashを新規evidenceへ記録する。公開前にformatを推測してadapterを書かない。
3. Safe外の新規作業場所、cache/output/run ID、exact source/configを記録する。Safe code/config/D/seed/m/cache/artifactとfrozen fileを編集しない。
4. m_cap fallback、資源上限、watchdog経路、AC/reboot監視、disk/TMPDIR、試行数、停止担当者を人間が確定する。host free swap≥45 GiBという開始条件はscope swap上限2Gを増やさない。外側wrapperだけで別scopeも制限済みとは仮定しない。
5. full D/build/render/prepは各承認境界を越えない。旧mockのprep承認・試行記録はfinalへ流用せず、旧Safe driver/orchestratorを再開しない。現行ユーザー方針では本日これらは実行禁止。
6. final score可視性、どのentryがfinalか、final期間の上限、外部data/STATE適合は **UNKNOWN**。質問案は文書に留め、今回主催者へ送信しない。
7. 将来のsubmit/uploadは人間の明示承認と指定messageが必要で、`-m`のみ。現在のNO_GOを自動で解除しない。tokenはユーザーが必要時に渡し、保存・echo・ログ出力しない。

旧 `docs/production_schedule.md` は2026-10-09のdraftであり、自動download/tag/rebuild等の古い予定を含む。現在の添付方針とAGENTS/CLAUDEの承認境界が優先する。scheduleの記載だけでは実行を許可されない。

**UNVERIFIED（過去実測の引継書記録）:** clean run約7–10時間、prep22–27分・約35 GiB swap。これはfinal実データや6G/2Gでの実測ではない。**UNKNOWN:** final入力の容量、必要資源、所要時間。小規模/full prepの成功・失敗を未計測のまま断定しない。

## 実施範囲と資源

本文作成前に添付ユーザー方針を全文読了。固定sourceの明示pathを `cat` / `rg` で読み、下表の小さいsource/configだけをSHA-256計算した。credentialファイル・token・環境変数は読んでいない。CLI/login/API/account変更、heavy job、model評価、download、build、render、prep、submit/upload、Safe変更、外部送信は各0。

metadata/hash再読取・文書生成の計測開始は 2026-10-19T08:45:45.916583+00:00。計測時間・最大RSS・source再照合結果は同名JSONに保存する。先行する読書を含む全作業時間と先行readコマンドの最大RSSは未計測のため **UNKNOWN**。

## 今回計算した小さいsource/configのSHA-256

Safeの大きなartifact全体のhashは本監査では再計算していない。下表の同一性をSafe全成果物の不変証明へ広げない。

| path | bytes | SHA-256 |
|---|---:|---|
| /home/user/.codex/attachments/5e52aab9-59db-4a78-9c61-256c59fab560/Pasted text.txt | 6496 | `3193dfc999a2f91d8ad6b64eaf91565279394a3d8268a013b28c652e87fda7d8` |
| /home/user/vcc/AGENTS.md | 1434 | `902b549393fb744fbb5ea9589cf8c64d76421ccb8475f0a7f29b33efb11bb93d` |
| /home/user/vcc/CLAUDE.md | 11148 | `44fdfed41041c795f2faa1bd6c05247e81a3ab11f199811beace0dc23bb5d891` |
| /home/user/vcc/CODEX_HANDOVER_2026-10-19.md | 23686 | `528bd0ffa245ddbccce85e7c23dbea45afe123310e10aadf9ffc47647d8db219` |
| /home/user/vcc_mock_rehearsal/configs/submit_account.yaml | 565 | `83b48c71cfce957280ccec2b80774f94ec7dea3ba72a52ccc3dd6fde2e6f4e24` |
| /home/user/vcc_mock_rehearsal/configs/production.yaml | 3422 | `e62885857a62d2c25a907920b13af3f2875ce188ac0d0a3f04fa2714b039a1e6` |
| /home/user/vcc_mock_rehearsal/configs/production_resources.yaml | 769 | `3dbfc1dc5f5b2ae815a404df5ed541fa365a2829815b93dccf9b996dddc073b2` |
| /home/user/vcc_mock_rehearsal/src/vcc2026/production/adapters/official_final.py | 1678 | `2de83b92e4cd07f94e2e3a976cae16f0af611dc0c9a81a35b94bb1f9cedda7c3` |
| /home/user/vcc_mock_rehearsal/src/vcc2026/production/m_policy.py | 7665 | `7afd45bdb5219ec493bcce0fbb7e1e18921e8be5b3222787566d13f9f618424c` |
| /home/user/vcc_mock_rehearsal/scripts/production/account_check.py | 4016 | `2c621e132a082be3157cb367e3fea22f84636da12d69754b4be841045d7c0bdd` |
| /home/user/vcc_mock_rehearsal/scripts/production/prep_and_submit.sh | 7226 | `4f089a17f4472372910ce9cb84f6cdf697e69afcab10b9415654e4a3c3b14395` |
| /home/user/vcc_mock_rehearsal/scripts/production/run_pipeline.py | 36292 | `2ec6b435ce8fa2e8f03c299f24a4eddda220f4902364cd0a51560f8e8a4109c1` |
| /home/user/vcc_mock_rehearsal/scripts/production/mock_def_rehearsal.py | 22243 | `6c48aa0c81ae42a5d83698a27bde67b3a57755c22174055dde04f4584ccc8f2b` |
| /home/user/vcc_mock_rehearsal/reports/mock_def/attempt2_resume/orchestrate.py | 58913 | `3fb2b3f738227b9bf08f50ec1061c94170a1b9d12f16f0e8ea84cfb3619522a5` |
| /home/user/vcc_mock_rehearsal/docs/production_schedule.md | 3541 | `470aa14b10c59796160d8fcb7a04a77c6dd0684a597005855f9a3ea7d4a9f617` |
