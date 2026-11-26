# 10/19提出へ向けた既存ledgerの確認

作成UTC: 2026-10-19T08:07:12.599933+00:00。VERIFIEDは指定ローカル保存証拠の確認、UNKNOWNは未確認。新しいAPI/auth・model評価・build/render/prep・提出は行っていない。

**最新確認提出は2026-10-16のproduction-valcheck-v1（Overall 0.14943430570404284）。今日2026-10-19 UTCの使用数と残枠はUNKNOWN。** 下記6保存statusに10/19の提出は0件だが、server全提出の「今日0件」を証明しない。10/16のremaining=1やprecheck spent=0はその日の過去snapshotで、今日へ流用しない。UTC日次枠の10/19はJST 10/19 09:00–10/20 08:59:59、次のUTC日付はJST 10/20 09:00から。

## 確認した直近の提出記録

| UTC submission timestamp（保存値） | model | entry | Overall | status |
|---|---|---|---:|---|
| 2026-10-06T15:33:25.534308Z | 開運 | `lfD3rspQggRNtv7xLPk3` | 0.147250701944952 | published |
| 2026-10-07T09:52:42.434885Z | 伊賀の天然水 | `ype734zrhtdZ8LGTBp6o` | 0.148327463148249 | published |
| 2026-10-07T23:23:51.908527Z | とき315号 | `PkiARQlHT5NWSSLT6x4k` | 0.148631534636959 | published |
| 2026-10-09T11:19:02.540828Z | キムライプ | `CNsPgYm1wFlOfDL3MVHU` | 0.148704082980921 | published |
| 2026-10-10T12:15:20.102971Z | ara-jiru | `GM7DsmsreiFZ3EE9VqAi` | 0.148235854469132 | published |
| 2026-10-16T07:49:45+00:00 | production-valcheck-v1 | `hJ6rKdMfhVja1qIBo3zH` | 0.149434305704043 | published |

Safeの既提出.vcc SHAは`fd75b979074719ecd2fe75a3483a5e1cb1026823696df2aa75ae812e2f59195c`。同一候補を再提出しない。最新確認はこの指定証拠の範囲であり、全account/server履歴の網羅を主張しない。

## 古いpending表示と候補の適格性

`submissions_since_1005.md`は10/9編纂・10/8までの短表、`self_best_checksums.md`は10/10結果までで、先頭CURRENTは9/10のまま。現在のSafe定義は10/16の凍結packが優先される。古い見出しのREADY/PENDING/NOT SUBMITTEDだけを抽出すると、既に提出・閉鎖・削除された候補を再び候補と誤認する。

| 候補/経路 | VERIFIEDな後続証拠 | 今日のshortlist上の扱い |
|---|---|---|
| production-valcheck-v1そのもの | 10/16既提出・自己ベスト、single-variable ablationではない | 再提出対象外。比較元として凍結 |
| Round 2 linear/STATE PB | bestは事前ruleでalpha=None/FAIL。STATEはreal NOT_EVALUATED/HOLD | 失敗gateを緩めて今日提出する経路にしない |
| uniform-cap-only diagnostic | Safeの凍結planはhard_fail時だけの条件案。実結果はself_bestでhard_fail=false | 既承認の待機候補とは扱えない。今日の新方針で再提案するなら別preregが必要 |
| KOLF / reliability / context-gain（Round 1） | next_experimentはDRAFT。KOLFは10/22公開後zero-downloadだけ、reliability HOLD、context-gain POST_FINAL | 今日の提出候補ではない |
| 旧Slot A k200 | 10/5未提出表示は残るが、その後10/8とき315号へ系統更新。B seed/C m修正やCPM cap差を含む | 新Safeに対する一変数候補の証拠なし。古いartifactを今日の改善候補にしない |
| norm13 / voteagree_on_mamadooru | 古い未提出候補。10/9cleanup記録で該当build dirs削除。voteagreeのmatched-norm版は10/1 fire oneday blackとして提出済み | ready artifactと誤認しない |
| target-expression reweight | 10/10見出しNOT SUBMITTEDの下でara-jiru提出・結果確定 | pendingではなく既敗退。再提出しない |
| CPM amplitude .9 / 1.2 / 1.5 | 9/25にCPM軸閉鎖。.9はmoot、1.2は既提出で悪化、1.5はcontext Bでfit失敗 | closed route。古いREADY表示を使わない |
| k400/fine amplitude | ledgerがK562 auditの具体的actionable findingまでON HOLD | 新しい支持証拠・事前登録・承認なしに開始しない |

**現資料だけで、未提出・準備済み・新Safeから一変数・有効preregあり、の全条件を満たす新候補は未確認。** 今日提出を目指す新しいユーザー方針は受け取るが、過去の条件案を既承認と見なしたり、failed PB gateを解除したりしない。次に具体化するcandidateは新Safeとの一変数差、予測、判定rule、artifact identityを新規planとして凍結し、必要なheavy工程の明示承認とsubmit messageを得る必要がある。これは新候補を準備する手順であり、提出不可能という推定ではない。

## 再利用しない既敗退の根拠

| 実験 | 結果/判定 |
|---|---|
| posterior wall: PB donor-SVD4→0 | Overall .1261、PDS .775、MSE .956。旧baseから大幅悪化 |
| キムライプ: target norm² allocation | Overall .148704だがとき315比MSE +.003151悪化。事前ruleはexpression indexへ切替 |
| ara-jiru: expression gain α=.5 | Overall .1482358544691318、とき315比MSE +.005928悪化。表現量reweightも改善根拠にならなかった |
| CPM1.2 | Overall .1245 vs yakisoba .1362。CPM/pb amplitude探索は9/25で閉鎖 |

ローカルPDS-only改善を実提出改善の根拠にしない。とき315号はk変更に加えてB/CのCPM-neighbor-cap差があり、過去の差を純粋なk効果へ帰属しない。

## 出典・resource

- [submissions_since_1005.md](/home/user/vcc/reports/submissions_since_1005.md)
- [self_best_checksums.md](/home/user/vcc/reports/self_best_checksums.md)
- [production_valcheck_v1_result.md](/home/user/vcc_mock_rehearsal/reports/validation_leaderboard/production_valcheck_v1_result.md)
- [next_experiment_draft.yaml](/home/user/vcc_mock_rehearsal/reports/multi_agent/round1/next_experiment_draft.yaml)
- [production_valcheck_v1_plan.yaml](/home/user/vcc_mock_rehearsal/reports/multi_agent/round1/evidence_pack/production-valcheck-v1/result/production_valcheck_v1_plan.yaml)

全status/plan source SHAは同名JSONに保存。stdlib status監査commandはwall .04秒、peak RSS17,192 KiB、exit0。全task runtime/peakは未測定。新規heavy/eval/build/render/prep/submit/API/auth/commit/Safe変更はすべて0。VCC tokenや保存credentialへアクセスしていない。
