# STATE vs linear: 実行可能性と未測定の品質

2026-10-18 JST。両candidateはHOLD_NEEDS_DATA。性能上のwinnerは未選択。Safe production-valcheck-v1を保持する。

|項目|STATE|linear|
|---|---|---|
|機構の根拠|既存synthetic smokeのmechanics PASS|新しい合成ridge/guards39 tests PASS、独立追加canary12件PASS|
|今回の実データheldout指標|NOT_EVALUATED|NOT_EVALUATED|
|全hard gates|NOT_EVALUATED|NOT_EVALUATED|
|資源|local CPU full trainingは不適、cloud/HPC未確定|最小ridgeのCPU lightweightが次の実装候補|
|採用判定|なし|なし|

STATEを選ぶ条件は全hard gate PASS、linearよりmedian MSE proxy10%以上良い、centered cosine+0.05以上、期限内resource、Red Team critical0。現在はいずれの比較値もない。linearを次の実装候補とするのは資源と検証容易性に基づく優先順位で、性能勝利ではない。

alphaは未選択。候補0.25/0.50/0.75/1.00を保持し、外側responseやleaderboardで調整しない。production m/B-claim/emitter/source/collapse/seedは固定のまま。

Overall0.175または0.20への数値的な到達根拠は現在ない。PB proxy gateが成立してもofficial Overall/MSE/PDS/REACH/FIDの改善を保証しない。Stage1のproxy確認・production feasibilityの別承認を経て初めてofficial比較を検討する。conditional CPM candidateは今回未実装。
