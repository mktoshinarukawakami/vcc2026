# Round 2 軽量研究の集約

2026-10-18 JST。実データの判定は **HOLD_NEEDS_DATA**。Safe `production-valcheck-v1` を保持する。6名の独立初回分析と6件の相互レビューを完了し、既存STATE smokeを再利用した。新しい研究コードは、実データの事前監査と合成データによる最小ridge・sealed評価の検証に限定した。実データのfit、held-out評価、alpha選択、candidate昇格は行っていない。

## 証拠と実行範囲

authoritative handoffと最新の対象除外指示を [approval_record.md](approval_record.md) に記録した。研究worktreeは `/home/user/vcc/worktrees/020-sprint-round2`、branchは `research/020-sprint-round2`、baseは凍結Safe SHA `2745444872fc8f68910bd55a35364b4f925f84bf`。`pulmonary_vascular_remodeling*` は対象外で、今回の継続作業では参照・変更していない。

新Evidence Pack MANIFEST SHA-256は `41b51553a9573465ef4068da9a51317566f637f08abe0e3c69ea16b6e01d008b`。42件を6名が独立に照合した。既存Round2の139件のtext/codeをimmutableな `inherited/` へコピーし、8件の大きなPB行列は原本をread-onlyで参照した。[final_preservation_review.md](final_preservation_review.md) はSafe source、Round1、pack、既存Round2の保存を確認し、検証範囲の限界も記録する。

Safe現在のHEADは凍結SHAと一致し、tracked変更はない。大きなprediction2件と.vccのhashは凍結値と一致した。[safe_current_verification.json](safe_current_verification.json) と [prepared_PB_hash_identity.json](prepared_PB_hash_identity.json) はそれぞれSafe成果物とPB原本の現時点のbyte整合性を記録する。byte整合性はデータ利用資格や漏洩ゼロの証明ではない。

## 6名の判定と意見の違い

|Role|初回判定|主な根拠|
|---|---|---|
|A1 STATE Engineer|HOLD_NEEDS_DATA|既存toy smokeは機構確認。real input/checkpoint、利用条件、training-only inner-valの証明が不足|
|A2 Linear / Tensor|HOLD_NEEDS_DATA|最小ridgeはCPUで検証しやすいが、旧outer-val選択とunits/mask契約を修正する必要|
|A3 Data / Provenance|HOLD_NEEDS_DATA|guide/cell ledger不完備、共通guide、H1 control再利用、Nadig raw license未確定|
|A4 Sealed Validation|HOLD_NEEDS_DATA|missing proofをゼロ漏洩に変換できない。outer truthから選択を切り離す必要|
|A5 Integration / Resources|HOLD_NEEDS_DATA|reference parity未証明、全NPZ展開はcapを超える。production統合は未許可|
|A6 Red Team|HOLD_NEEDS_DATA|現時点で性能の上積みを主張できず、legacy評価と新実装の証拠拘束を独立確認すべき|

初回reportを互いに読ませず作成し、その後ring形式の相互レビューを行った。hashは [initial_reports_manifest.json](initial_reports_manifest.json) と [cross_review_manifest.json](cross_review_manifest.json) に固定している。全員が同じHOLDでも、次の論点は未解消である。

- 共通guide libraryを許すtraining-label-only定義は、厳格なall-input guide-disjoint定義からの変更になる。前者は提案に留め、後者を維持した。共通guideだけでcell/response漏洩が起きたとは断定していない。
- H1 licenseは独立監査で公式CC0を確認した。旧reportのUNVERIFIEDは歴史的記録として保持し、現在のoverlayを使う。これでH1のcell/control独立性までPASSになったわけではない。
- per-gateで3/4を要求する旧ルールと、同じ3foldが全gateを通るjointルールは別の条件。jointは未採用の保守的提案として併記し、結果が食い違えばHOLD_PROTOCOLにする。閾値は緩和しない。
- primary MSE proxyは旧scale-optimal fold scalarの定義を保持し、unit/inner-fixed-scaleは別名の診断とした。評価から得たscalarをdeployment mへ返さない。

## 実データを停止した理由

8件のPB NPZにguide IDs、cell/barcode、partition/batch provenanceのledgerがない。小さなguide tableの監査ではK562_essential↔RPE1に2,171組、HCT116↔HEK293Tに19,812組の非control guide pair共有を確認した。厳格all-input guide-disjoint条件はFAILで、cell/response leakageはUNKNOWNのまま。Orion全体のraw cell ledgerは手元に残っておらず、GWPS bulkのcell/guide identityも完全ではない。

H1の3partitionには同じ38,176個のcontrol (cell,batch,guide) tupleがあり、旧PBはそれを114,528 cellsとしてpoolした。perturbation guideのpartition間共有は0だが、controlを3独立poolとして扱えない。raw Xの一致検証や旧PBの変更は行っていない。Nadig Jurkat/HepG2のraw dataset固有licenseもUNKNOWNである。[STOP_RECORD.json](STOP_RECORD.json) とA3 evidenceが各停止条件を記録する。

旧A2/A4のouter-heldout responseを使うhyperparameter/alpha選択は再利用しなかった。新prototypeはouter training contexts内のinner LOCOで固定6configと4alphaを選ぶ。outer truthはrecipe/input/proof/code/maskを固定・照合してから評価だけに開く。現PBにはadmissibility PASSがないため、その仕組みをreal fitへ接続していない。

## 実装と品質主張の境界

[implementation/PROTOCOL.md](implementation/PROTOCOL.md) に、欠落をUNKNOWNとして停止する事前監査、最小scalar/2-coefficient ridge、training-only選択、metric conventions、入力・コード・証拠の照合を記録した。合成データは最大256 targets×256 genesに制限する。新しいreferenceは `safe_analog_minimal_vote_proxy` であり、production Safeのdonor/deflation/cis/emitter/norm/calibration全体を再現していない。実装テストの指標をSafeのheld-out品質として報告しない。

全実データmetricとhard gateはNOT_EVALUATED。STATE/linearの性能winner、alpha、official Overall予測は未選択である。[candidate_scorecard.tsv](candidate_scorecard.tsv)、[sealed_benchmark.json](sealed_benchmark.json)、[state_vs_linear.md](state_vs_linear.md) が同じ状態を記録する。新実装の検証結果とRed Team修正確認は、最終 [ROUND2_REPORT.md](ROUND2_REPORT.md) と [red_team_final.md](red_team_final.md) を参照する。

## 推奨する次の作業

まずsource固有のlicenseとnamespaced guide/cell/control ledgerを整える。厳格guide条件が成立しない場合は実データfitを続けず、変更する定義とその科学的限界を事前のprotocol判断として提示する。Suitable RPE1を含めた4foldか、資格が成立する3foldかを結果を見る前に決め、accepted sealed manifestとproduction Safeに対するreference契約を固定する。

資格とsealed設計がPASSになれば、最小linearを次の軽量benchmark候補とする。これは資源と監査の容易さによる優先順位で、品質勝利ではない。STATE full training、cloud/HPC allocation、D build、render、prep、submit、Safe変更には進まない。Overall0.175/0.20へ到達する数値根拠は現在ない。今回の軽量reportで作業を止め、次の実行は別途判断する。
