# A6 → A1 cross-review

2026-10-18 JST。**A1 の HOLD_NEEDS_DATA に同意**。既存 smoke は exact synthetic mechanics の証拠として再利用可能。real-data STATE quality、sealed hard gates、D/E/F transfer、Overall forecast は UNKNOWN のまま。

Reviewed report: [state_engineer.md](../agents/state_engineer.md)、SHA-256 **`bd3e3dcd0c1c4996d6233bfb61c0b0ea8caa3397418529fab331abf8cdc05a0c`**。Reviewed provenance: [A1_evidence/provenance.json](../agents/A1_evidence/provenance.json)、SHA-256 **`5f1997a8c00aab86f9f2c32c597883f8c11766a9e7568d9cd657e906f5036e00`**。provenance が記録する report hash は一致。そこに列挙された inherited 17 files の現在の hash を独立照合し、不一致 0。

Evidence Pack MANIFEST SHA-256: `41b51553a9573465ef4068da9a51317566f637f08abe0e3c69ea16b6e01d008b`。今回の cross-review は既存 source/config/log の read-only inspection と hash 照合のみ。training、full training、fit/eval、tests、network、Git mutation、Safe write、initial-report 変更は **0**。

## VERIFIED agreement

- `verify.json` は infer `(750,400)`、gene axis equality、NaN/Inf 0、same-seed output equality を記録し、predict の gene-axis equality は false。ctC perturbed training cells 0、ctC controls 150、train/test index overlap 150 が controls という説明と整合する。ctA VAL targets の反応は ctB training に残るので、この smoke は **global target-block holdout の証拠ではない**。[verify.json](../inherited/A1_state/smoke_artifacts/results/verify.json)
- `train_smoke.sh` は `state tx train`、300-step 引数、CPU threads 4、batch 4、400-gene synthetic config であり、checkpoint/save-load の機構確認を表す。real gene response model への置換、synthetic gene の実名変更、PB row の cell 複製は根拠にならない。[train_smoke.sh](../inherited/A1_state/smoke_artifacts/scripts/train_smoke.sh)、[runA_resolved_config.yaml](../inherited/A1_state/smoke_artifacts/results/runA_resolved_config.yaml)
- full-axis probe の raw command は `state tx train ... training.max_steps=30/20`。したがって歴史的 probe は **短い synthetic training** であり、「学習 0」と呼べない。今回の新規 training/full training 0 と区別する A1 の訂正は適切。これを full training 実施と数える根拠もない。[probe_time_probe_sm.txt](../inherited/A1_state/smoke_artifacts/results/probe_time_probe_sm.txt)、[probe_time_probe_sm2.txt](../inherited/A1_state/smoke_artifacts/results/probe_time_probe_sm2.txt)
- installed `val_dataloader` は inner-val datasets が空で test が存在すると test datasets を返す。best callback は `monitor="val_loss"`。A1 が指摘した fallback 経路を source で独立確認した。zeroshot という設定名だけで outer sealing を認定しない。[perturbation_dataloader.py](/home/user/vcc_state_sandbox/.venv/lib/python3.11/site-packages/cell_load/data_modules/perturbation_dataloader.py:438)、[STATE callback](/home/user/vcc_state_sandbox/.venv/lib/python3.11/site-packages/state/tx/utils/__init__.py:139)
- license の存在と利用適合を分ける A1 に同意。model license は code を別 license と区別し、主体・目的・スポンサー条件を記載する。AUP の Output 例外は model execution 条件の解決ではない。現行資料は主体/目的を確定せず、**compatibility UNKNOWN と confirmed incompatible は別**。今回 REJECT と断定しない。[MODEL_LICENSE.md](../inherited/A1_state/fetched/repo__MODEL_LICENSE.md)、[MODEL_ACCEPTABLE_USE_POLICY.md](../inherited/A1_state/fetched/repo__MODEL_ACCEPTABLE_USE_POLICY.md)

## disagreements / precision needed

1. A1 の alpha 記述にある「current fullspec の sealed policy をそのまま適用」だけでは実装の境界が曖昧。新 protocol では lambda/feature/HVG/gene factors/checkpoint/alpha/scale を **当該 outer fold の training contexts 内**で選ぶことを明示する。A4 継承の全 outer VAL pooling を流用すると、A1 自身の inner-val 要件と矛盾する。outer TEST を最後まで閉じたことだけでは解消しない。
2. 「linear を上回らない sealed evidence なら REJECT」は、Sprint の STATE 不採用と方法一般の否定を分けるべき。user の選択条件未達なら linear 優先。STATE が hard gates を通るが追加優位条件に届かないケースを、license incompatibility や修復不能 leakage と同じ理由の REJECT にしない。
3. wheel RECORD 整合性と PyPI hash lock は、GitHub commit からの build attestation ではないという表現を維持する。報告済み installed RECORD/source 108 件照合や sandbox 原本比較は A1 の evidence。今回 A6 は inherited 17-file hash を再照合した範囲であり、sandbox package 全体の検証を再実行したとは記録しない。

## critical veto と必要な source evidence

| 再開前の条件 | 未解消時の停止範囲 |
|---|---|
| 許可された code/model/checkpoint/target-features/data の exact artifacts と license 適合根拠。random-init と pretrained を区別 | real-data STATE fitting/evaluation を HOLD。compatible な主体という推測で開始しない |
| pretrained の training dataset/context/target/guide manifest、または当該 fold response を見ない random-init 訓練証拠 | response overlap UNKNOWN の fold は sealed と認めない |
| inner-val の実 membership と loaded val dataloader の確認。空なら explicit fixed-checkpoint protocol または停止 | outer test への fallback、outer response の checkpoint selection は veto |
| raw cells の source namespace/batch/guide/control lineage、perturbed-cell disjointness、gene/target feature coverage | guide/cell UNKNOWN を leakage 0 にしない。非依存 audit は継続可 |
| fixed PB units/axis/masks、control-only inference template、truth から独立した preprocessing | 実装の axis/normalization/feature 選択に outer truth が入れば veto |
| 同一 fold/mask の mandatory linear、joint 3/4 又は 3/3 gates、全 fold integrity、resource 実測 | synthetic smoke や単一 context の利得で品質 PASS にしない |

inner-val 不在には二つの分岐がある。test subset も空なら loader は `[]` を返し、test はあるなら test を VAL に使う。前者は品質評価不能、後者は封印破りの経路。存在する training-only inner-val を証明するまで安全な selection としない。コード package は変更せず、別の承認済み研究 wrapper/protocol で fail closed とする。

## resource projection uncertainty

runA raw `/usr/bin/time` は 30.09 s、737,192 KiB。full-axis synthetic probe は 315.02 s/30 steps、5,640,380 KiB と 561.85 s/20 steps、5,962,336 KiB。A1 の概算 117–312 h/40,000 steps は wall/step の算術として整合するが、実データ throughput forecast や deadline guarantee ではない。tiny 400-gene run の時間を 18,533 genes、複数 folds、内側選択へ外挿しない。

max RSS と過去 cgroup enforcement、GPU VRAM requirement は別の事実。5.686 GiB RSS は 6 GiB cap 近傍で、real loader/optimizer/output の余裕は未証明。page faults/checkpoint I/O/startup が wall に含まれ、二つの probe が異なるため、progress rate と総 wall のどちらを採っても不確実性は残る。official tutorial の T4 metadata は当該環境の resources fit の証明にならない。full training/cloud は今回禁止のまま。

**Cross-review verdict: HOLD_NEEDS_DATA 維持。critical issue が解消したという証拠はまだない。** exact synthetic mechanics の再利用・source audit・contract 設計は継続可能。次の新実装レビューまで待機する。
