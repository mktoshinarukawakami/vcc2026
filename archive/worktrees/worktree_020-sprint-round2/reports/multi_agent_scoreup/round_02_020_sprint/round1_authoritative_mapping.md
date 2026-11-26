# Round 1 正本対応の補足

2026-10-18 JST。ユーザーが既存資料を正本とする新規対応表を承認した。旧 Round 1 の成果物・hash・結論は変更していない。本書は歴史的な承認・合議・dissentを新たに捏造するものではない。

正本 directory: `/home/user/vcc_mock_rehearsal/reports/multi_agent/round1/`。

| 引き継ぎ仕様の名称 | 現存する根拠 | 扱い |
|---|---|---|
| ROUND1_INDEX.md | 同名ファイル | 正本 |
| COORDINATOR_SYNTHESIS.md | 同名ファイル | 正本 |
| next_experiment_draft.yaml | 同名ファイル | 既存 draft、実装許可ではない |
| candidate_scorecard.tsv | candidate_scorecard.yaml | 既存形式を正本として参照 |
| council_decision.yaml | COORDINATOR_SYNTHESIS.md、candidate_scorecard.yaml | 記載された判断のみ参照。独立した council decision artifact は存在しない |
| council_consensus.md | COORDINATOR_SYNTHESIS.md、cross_review/ | 記載された一致のみ参照 |
| council_dissent.md | COORDINATOR_SYNTHESIS.md、cross_review/ | 記載された相違・unknownのみ参照 |
| evidence_manifest.json | evidence_pack/production-valcheck-v1/MANIFEST.json、SHA256SUMS_ROUND1.txt | 凍結 hash 正本 |
| production_valcheck_v1_result.md/json | ../validation_leaderboard/ 内の同名ファイル、Evidence Pack 内コピー | 同一 bytes を確認済み |

Round 1 の既存 checksum 50件と Evidence Pack 37件は読み取り監査で一致。A=metadata-only、B=HOLD、C=POST_FINAL_ONLY を保持する。今回の作業許可は新たなユーザー引き継ぎと継続指示に基づき、Round 1 draftを拡張して解釈しない。
