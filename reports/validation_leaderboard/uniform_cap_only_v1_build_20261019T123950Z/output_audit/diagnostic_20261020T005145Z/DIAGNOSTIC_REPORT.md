# uniform-cap-only-v1 読み取り専用診断

UTC: 2026-10-20T01:27:14.458575+00:00  
JST: 2026-10-20T10:27:14.458575+09:00

**VERIFIED: 診断は完了。candidateは `STOP_ONE_VARIABLE_OUTPUT_AUDIT_FAIL`、`eligible_for_prep=false` を維持する。** Aは300/300ブロック一致し、B/Cの予定外の変更は0だった。予定した変更が出力上現れなかった対象はBで6、Cで2であり、全8 context-target組についてzero control supportで説明できる。事前登録の厳密な集合一致条件は依然FAILである。

| context | 全block | D差分から想定 | 実出力で変更 | 想定したが未変化 | 予定外の変更 | 一致block |
|---|---:|---:|---:|---:|---:|---:|
| A | 300 | 0 | 0 | 0 | 0 | 300 |
| B | 300 | 91 | 85 | 6 | 0 | 215 |
| C | 300 | 94 | 92 | 2 | 0 | 208 |
| 合計 | 900 | 185 | 177 | 8 | 0 | 723 |

Bの未変化対象: `BCL6, PRNP, SAP30L, SPATA20, TMED3, ZNF444`。C: `DHRS1, TMED3`。8組、target名としては7種類。Bの非cap対象209/209、Cの非cap対象206/206も一致した。

**VERIFIED（入力とcontrolの実測）:** 未変化の各組についてCPM Dの全18,533要素を親と再比較し、差分が下表の1座標だけであることを確認した。その遺伝子は該当contextの全18,400 control cellで総UMI=0、正値entry=0だった。controlは全値が有限・非負の整数、gene axis一致、spec SHAと一致し、読み取り中のファイル不変を確認した。

| context | target | 変更先遺伝子 | D before → after | control総UMI |
|---|---|---|---|---:|
| B | BCL6 | RTP2 | 0 → -0.12 | 0 |
| B | PRNP | PRND | -0.066774156757858097 → -0.12 | 0 |
| B | SAP30L | HAND1 | -0.046846488182067152 → -0.12 | 0 |
| B | SPATA20 | EPN3 | 0 → -0.12 | 0 |
| B | TMED3 | ANKRD34C | -0.040007428481297784 → -0.12 | 0 |
| B | ZNF444 | GALP | -0.060010676563024813 → -0.12 | 0 |
| C | DHRS1 | RIPK3 | 0 → -0.12 | 0 |
| C | TMED3 | ANKRD34C | -0.040007428481297784 → -0.12 | 0 |

**sourceに基づく因果説明:** `desired_profile` は `control_p * exp2(D)` を正規化する。control確率0の座標だけを変更しても、重み付きベクトルと正規化分母は変わらない。callerのclipは行の最大絶対値+epsilonであり、この有限値の差を切り捨てる経路でもない。固定済みの他入力・seedと合わせて、今回の未変化を説明する十分な機序である。新しいemitter実行での反実仮想比較は行っていない。主なsource箇所は候補worktreeの `scripts/dual_moment_emitter.py:294` と `scripts/build_v11_dualmoment_render.py:145`。これは新たなimplementation bugの検出、元FAILの無効化、gate緩和の許可を意味しない。

元のSHA固定監査をisolated importし、400行ずつの同じCSR走査と6,000行のsemantic定義を使用した。全900 block hashと比較明細を判定前に保存し、元のcomparatorを変更せず呼び出した結果、元と同じ `changed block target set differs from preregistered D changed-target set` を再現した。候補/親の900キーと軸・順序は整合する。Aの一致はロック済みの親block SHAとのCSR内容比較であり、親の大きなpredictionファイルの新規semantic再走査はしていない。

predictionは360,000 × 18,533、int32、stored entries=2,397,493,157、1 cellの最大総count=52,219、負値/非整数/NaN/Infはいずれも0。context別の総UMIはA=2,537,035,037、B=2,399,405,005、C=2,537,980,481で、全900 blockの総UMIが親と一致した。実現した各遺伝子別PB値の一致までは主張しない。

- prediction SHA256: `bfa81530c616ed3b1f33d9d07ffc3d1c4c8c8c3d0687e13942b9558d854522a8`（全19,202,912,128 bytesを新規読取、render記録・sidecarと一致）
- semantic SHA256: `c6cc893b960d7d997f85d98db9dc3bc13e01e6763026e4a1baca67ed0b394af0`
- plan SHA256: `68a2aa03fdda876785e36e3e66ce6c9093ed232c795279f00284e272cfa0f162`（不変）
- 診断source manifest SHA256: `7fa6d1d58f1dc9f74bca30b865ad874a6112a67602dd3c2715560635379ae98b`

資源制限は実scopeと全祖先を確認した6GiB RAM/2GiB swap。主診断の監査部分は325.851秒、wrapper全体は335.487秒。最大RSS=232,172KiB、観測したcgroup charged memory peak=3,972,087,808bytes（約3.70GiB、RSSとは別）、swap peak=0。zero-support補助走査は8.999秒、最大RSS=160,168KiB、補助走査のswap peakは未採取のためUNKNOWN。1ジョブずつ実行した。

主診断は元FAILを保持するためexit1を返した。wrapperの `STOP_AUDIT_EXECUTION_REVIEW / AUDITOR_NONZERO_RETURN` はこのexit1を表す。保存済み診断自体は `COMPLETE` であり、元candidateのoutput auditはFAILのままである。

補助読取scriptの1回目は遺伝子名をdatasetと仮定してTypeError、2回目は旧decoderがcontrolの `nullable-string-array` に未対応でAuditStopとなった。いずれもmatrix走査前で停止し、失敗を別記録に保存した。1回目の記録のcategorical形式という推測は誤りで、2回目の記録に訂正した。実際の`mask+values`構造をmetadataで確認し、maskに欠損がないことを検証する新規v3だけで補助走査が成功した。元監査、prediction、旧報告を上書きしていない。

今回の4個の所有scopeは全てinactive/emptyを確認した。AC online=1、AC時sleepは元の180秒へ復元済み。plan・旧FAIL・旧結果報告5ファイルのSHA不変、候補source18ファイル不変、main/candidate/Safeのtracked diff=0、Safeの小さな凍結reference5ファイルのSHA不変を確認した。Safeの大容量artifact全件を新規再hashしたという主張はしない。

**今回の診断でrender / prep / submit / upload / 認証・token操作 / gate変更 / production source変更 / Safe変更はいずれも0。** account/quotaはUNKNOWN。`.vcc`は未作成であり、`READY_FOR_HUMAN_AUTH_AND_SUBMIT`には昇格しない。PB routeのclosed状態とseed-only禁止も維持する。

報告後は停止する。gateを変更して先へ進む判断は人間の境界であり、この診断から自動実行しない。

証拠: [900 block比較](result_01/BLOCK_AUDIT.tsv)、[集合差分](result_01/BLOCK_COMPARISON.json)、[元gateの再現](result_01/ORIGINAL_GATE_REPLAY.json)、[control実測](control_support_03/CONTROL_SUPPORT_RESULT.json)、[8入力row再比較](MISSING_TARGET_INPUT_ROW_CHECK.json)、[診断JSON](DIAGNOSTIC_SUMMARY.json)、[host終了状態](FINAL_HOST_STATE.json)、[凍結物の保全確認](FINAL_PRESERVATION.json)、[独立結果照合](independent_review_20261020/RESULTS_REVIEW.json)。
