# 今日のvalidation提出へ向けた候補準備確認

作成: 2026-10-19T08:09:42.055321+00:00。**DRAFT / 人間の方針選択待ち**。新しい実験の事前登録・実行承認・提出承認を示す文書ではない。

## 結論

**VERIFIED（確認したローカル記録の範囲）:** 新Safeから一変数で比較でき、未提出で、現時点で提出準備を完了した改善候補は確認できない。最新の保存済み提出は2026-10-16のproduction-valcheck-v1（Overall0.14943430570404284）。今日2026-10-19 UTCの実使用数・残枠・in-flight・account状態は **UNKNOWN**。10/16の残枠を今日へ流用しない。saved loginはrevokedであり、照会にもユーザーが渡す新tokenが必要。

**VERIFIED:** Track Aは全7候補FAIL、bestの選択alpha=None。PB route停止・guide定義未解決を維持する。今日枠を使う意向だけを、gate変更やfailed候補提出への承認とは解釈しない。

[提出履歴・旧候補監査](/home/user/vcc/reports/multi_agent_scoreup/round_02_020_sprint/codex_handoff_20261019T051654Z/SUBMISSION_LEDGER_REVIEW_20261019.md)、[独立ルート監査](/home/user/vcc/reports/multi_agent_scoreup/round_02_020_sprint/submission_route_audit_20261019T080755Z/INDEPENDENT_ROUTE_AUDIT.md)。

## 直ちに出せるように見えるが使えない候補

| 候補 | VERIFIEDな状態 |
|---|---|
| Safe production-valcheck-v1 | 既提出。同一candidateの新entryでの再提出は禁止。元planの1件枠は消費済み |
| expression gain | 古いNOT SUBMITTED見出しの下にara-jiruとして提出済み・敗退の結果がある |
| mctx-b095 / corrected k200 / norm reweight | それぞれ伊賀の天然水、とき315号、キムライプとして提出済み |
| original Slot-A k200 | 当時未提出だがm/seedの後続修正あり。現在Safeから一変数のcandidateとはみなせない |
| KOLF / reliability / context gain | metadata-only / HOLD / POST_FINAL。新しいheavy・提出へ進む承認はない |
| Nadig detected-mask修正 | SafeはV11_NO_STRUCT=1、実3sourceはHCT116/HEK293T/K562-GWPS。Nadig optional structureは無効で、この修正をSafe改善策とは扱えない |

## 選べる方針と具体化すべき内容

### A. PB停止を維持して別の改善仮説を選ぶ

新しい改善候補は **UNKNOWN / 未選択**。既存の失敗・閉鎖済みamplitude/emitter案を単に枠消費のため再開しない。新仮説はSafeとの差を一変数に限定し、実装前に証拠・採否rule・必要stage・資源を固定する。本日提出できるという根拠はまだない。

neighbor-policy-onlyの因果切り分けは独立した診断候補になり得るが、改善予測はUNKNOWN。Safeのuniform cap・calibrated m・keyed seedsの複合導入を分解する目的で、元planのhard_fail時だけの条件案は今回はtriggerしていない。新規承認とvalidation-only profileが必要で、これを既承認候補へ読み替えない。

### B. Safeのglobal_seedだけ変えた再現性試験を選ぶ

これは **未承認の具体案** であり、スコア改善策ではない。例としてseedを事前に111101から111102へ1回だけ変え、keyed_v1、モデル・source・近傍policy・calibration rule・k等を維持する。seed番号は未採用で、候補を複数試してleaderboardで選ぶことはしない。

**VERIFIED（source）:** global_seedはrenderのcell draw/IPF/collapseに加え、D構築のz-ramp n_pred/delta/boundにも使われる。従って、これはrenderだけの乱数試験とは呼べない。spec SHAが全cache keyに入り、変更後specで旧Dをcacheとしてrelabelできない。通常経路では別cacheでの再構築が必要である。SafeのDを複製すれば自動的に正しいseed試験になる、とは扱わない。

calibrationのruleを固定する場合、mは新しい入力/乱数で再算出され得る。その派生値の変化を固定mと混同しない。mまで固定する案は別の試験定義が必要で、仕様を決めてから実行する。

**ESTIMATE / 仮説:** 同じalgorithmなので一方向の改善を事前には期待しない。実際のscore差・noise bandはUNKNOWN。1追加seedではnoise分布や有意差を推定できない。勝ちseed選別や自動Safe採用はせず、Safeを維持し、差を記録して止める案である。予測・decisionの文言はユーザーと合意後に新規planとしてfreezeする。

### C. PB停止判断の見直しを相談する

これは停止中の作業の自動再開ではない。TEST既知であること、guide NOT_CHECKED、STATE NOT_EVALUATED、当初gate FAILを維持して開示し、人間が変更するruleと採用根拠を別に決定する必要がある。元のsplit/selection/結果は上書きしない。再登録を当初からの事前登録と偽らない。現時点ではこの経路の実行承認はない。

## 実行前の境界と本日枠

[AGENTS.md](/home/user/vcc/AGENTS.md)の指示は「No commits/tags/pushes, full D build, render, vcc prep, STATE training, large downloads, or Safe changes without the user's explicit approval」。提出は明示承認に加えてユーザー指定messageが必要で、-mのみ・-d禁止である。今回の発言で提出を目指す調査・新規文書作成を進めたが、candidate・heavy stage・例外資源はまだ特定されていない。

- 別worktree・cache・run/outputを使い、Safeを変更しない。Safe由来artifactのreuse/copyは必要性とsource SHAを示して別途承認対象にする。
- 1GB超jobは直列、MemoryMax6G/MemorySwapMax2G。旧成功prepのnone/none・runner23G/8G・過去約35GiB swapは現行枠とは違う。旧経路の再実行には具体的な資源例外/別経路の判断が必要で、外側scopeだけの制限で別prep scopeが制限されると仮定しない。
- ESTIMATE（既存handover、旧資源条件）: clean pipeline約7–10時間、historical upload約12.5分。現在6G/2G下の所要時間・完了可否はUNKNOWNで、本日完了を保証しない。大容量増分と既に約400GBのdata保有も承認対象。
- 既存規則のUTC日単位という前提では、10/19 UTC日は10/20 09:00 JSTまで。ただしlive APIのlimit/reset/残数を今回確認していない。
- candidateと予測/decisionが決まったら、まず軽量実装・検査とreviewableなplanを準備する。必要heavyの具体的対象・資源を承認後にbuild/render/prepし、結果の検証が済んでから最終submitを行う。提出直前にidentity/limit/in-flight/duplicate/prep/hashを確認する。
- tokenのファイル・ログ・出力への保存は禁止。ユーザーからの指定messageは未提供。今日のquota照会や提出はまだ行っていない。

## この確認の作業記録

VERIFIED: 必読3文書を全文再読後、main提出履歴・memory index・Safe元prereg・source/configを読取。旧ledgerの長い出力が途中で切れたため、targeted rg/sedで再確認した。推測したproduction_sources.yaml/production_source_registry.yaml/seed_policy.pyは存在せず、rg --filesで実在するcache.py/source registryとseeds.pyを確認した。main reports/validation_leaderboardは存在せず、実際のSafe内pathを読んだ。不存在readは失敗として記録し、何も変更していない。

新規heavy/model evaluation/build/render/prep/download/commit/tag/push/submit/upload=各0、Safe変更=0、frozen file変更=0、token/auth/API利用=0。新規文書はmain reports配下だけ。優先方針を選ぶ質問をユーザーへ提示し、回答待ちの間にこの調査を行った。
