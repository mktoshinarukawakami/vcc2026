# A5 → A6 クロスレビュー

2026-10-18 JST。対象: `agents/red_team_initial.md`、SHA-256 `34804ed9bc9ae24fe97f049f508f29966a3f0a79ed84cf1d296c6d4457cbb7ca`。Evidence Pack SHA-256 `41b51553a9573465ef4068da9a51317566f637f08abe0e3c69ea16b6e01d008b`。判定は **HOLD_NEEDS_DATAを支持**。実benchmark・fit・test・Git・Safe変更は実施していない。以下の相対pathは `reports/multi_agent_scoreup/round_02_020_sprint/` 配下。

## 同意した点

- 外側held-out文脈のVALを全foldで集約するmodel/alpha選択は、訓練文脈内のnested selectionと異なる。outer TEST未読だけでは解消しない。`inherited/A4_sealed/a4sealed/evaluate.py:57` はouter VALでalphaを選び、`inherited/A2_linear/DESIGN.md:134` はouter held-out VALでglobal configを選ぶ。現行根拠は `evidence_pack/USER_HANDOFF.txt:729` と worktree `AGENTS.md:11`。
- SafeAnalogは参照proxyであり、production Safeではない。primitive parityから全chain parityを推論できない。省略されたcontrol deflation/z-ramp/NTC clip/cis/render/calibrationは `inherited/A4_sealed/PROTOCOL.md:126` に明記される。oracle MSEのscaleはtruthから得る (`inherited/A4_sealed/a4sealed/metrics.py:82`) ため、20% proxy改善はofficial MSEの20%改善を証明しない。A6 `agents/red_team_initial.md:83`, `:99` の区別は妥当。
- runtime code hashの検証不足とmask schemaの不整合は静的に確認できる。freeze側はcode SHAを保存する (`inherited/A4_sealed/freeze_split.py:195`, `:259`) が、実行入口はmanifest自己hash/NPZ hashのみ照合する (`inherited/A4_sealed/a4sealed/evaluate.py:16`, `:26`)。A4の `{indices,n,sha256,rule}` は `freeze_split.py:190`、A2 dictは `path` またはheld-context/defaultを要求する (`inherited/A2_linear/linear_tensor_pb.py:203`)。**これは現状ContractErrorで停止する互換性blockerであり、黙って全geneに広がる漏洩の実証ではない**。
- compressed NPZのfull-load警告は妥当。ZIP_STORED以外はmemmapを断念し両response配列をロードする (`inherited/A4_sealed/a4sealed/data.py:54`, `:87`)。全contextを保持する入口 (`evaluate.py:26`) と組み合わせると既定6G capに適さない。

## 条件付き算術の確認

凍結Overall `0.14943430570404284` から、0.175/0.20に必要なcomponent-score合計増分はそれぞれ **0.15339416577574296 / 0.30339416577574296**。A6の丸め値は一致する (`agents/red_team_initial.md:146`; `evidence_pack/safe_frozen/BASELINE_FACTS.yaml:10`, `:18`)。

継承local MSE component slope **−1.0528**、他5component不変という仮定をそのまま使うと、raw MSEは **0.7734385271 / 0.6309613234**。仮にofficial raw MSEだけを20%減らして0.7353117379にすればOverall **0.1816899806**。A6 `:148` の算術は一致する。傾きの出典 `inherited/A6_redteam/a6_score_arithmetic.py:5`, `:8` は歴史的fit/anchorによる仮定であり、現在公式mappingの独立確認でも候補実測でもない。A5初回の約−0.19/Overall-MSEという別の経験的近似と数値が違うのは、仮定した傾きが違うため。**いずれも達成見込み・Stage 1 PASS・0.20到達の証拠には使えない**。

配列算術の **8,301,301,360 bytes＝7.73119 GiB** はlfc/dcpm payloadだけの下限。Orion2contextは **5.05434 GiB**。A5の全ZIP member展開サイズ8,319,862,676 bytesとは対象が異なり矛盾しない (`agents/red_team_initial.md:107`; `agents/A5_evidence/audit.json:275`)。これはactual peak RSSでも、OOMを実測した値でもない。copies/workspace/metricsを加えた実peakはUNKNOWNだが、継承全ロードを開始しない根拠として十分。

## 更新・異論・未支持の部分

- **H1 license UNKNOWNは現在の証拠では更新が必要。** A3最新report `agents/data_adapter.md:52` は公式Arc AtlasのVCC2025 H1 CC0 1.0とGCS partition対応を記録する。A6 `:51`, `:79`, `:161` は独立初回時点の記録として保存し、統合判断でH1をlicense不明と扱い続けない。ただしH1 control reuse・provenanceは別blockerであり、CC0だけで即使用可にならない (`data_adapter.md:44`, `:65`)。Nadig raw licenseは依然UNKNOWN (`:54`)。
- guide/cell UNKNOWNと漏洩実証を区別したA6 `:56`, `:73` を支持する。最新A3はguide pair重複、annotation差、H1 NTC membershipの三重利用を直接確認した (`data_adapter.md:39`, `:40`, `:44`)。**guide重複だけでheld-out response/cell漏洩を断定しない**。固定split上で許可境界を跨ぐintersectionを判定する必要がある。H1 X自体の同一性、Orion全cell ledger、GWPS実guide/cellはなおUNKNOWN (`:44`, `:45`)。H1全300target guide metadataは復元済みなので、旧guide sidecar不足を全H1未解決のまま扱わない (`:43`)。
- oracleからunit/inner-fixed scaleへの主MSE gate変更提案 (`A6:89`) は、結果前のprotocol修正案として審議できる。ただし**数値thresholdが同じでもmetric定義が違えば同じgateではない**。現行ユーザーgateの意味、oracle診断、production-compatible amplitudeを明示し、freeze前に決定する必要がある。今回その採用やgate変更を承認していない。
- 「同じ3foldが全gateを満たす」条件 (`A6:97`) は支持する保守的pre-registration案。継承コードはgate別3/4で、jointは記録のみ (`inherited/A4_sealed/a4sealed/gates.py:114`, `:123`)。これを既存コードの挙動や、過去に承認済みの厳密解釈として記述しない。reference側integrityも停止対象に含める必要がある (`gates.py:112`)。

## Critical veto・必要な証拠

外側truthによる選択、guide/cell欠測を0件PASSへ変換、未許諾source、runtime freeze不一致、Safe変更、全response配列の無制限ロードはdependent fit/evalを停止させる。optional guide欠損が空集合になるコードは `inherited/A4_sealed/a4sealed/data.py:260` に存在する。全sourceについて実証済みの漏洩がある、と一般化する根拠はない。

解除には、source/file単位の許諾と小さいprovenance sidecar、canonical target/atomic-guide/source namespace、固定split上の実intersection、H1 control reuseの明示、Orion/GWPS欠測範囲、inner-selection/scale/mask/joint-gate定義、runtime code/grid/reference/dependency hash照合、budget内のrepresentative resource記録が必要。proxyとproductionのfidelity限界は解除後も報告する。

## 続行可能な作業

読取専用metadata/provenance監査、source別UNKNOWNの整理、Safe readinessの既存記録照合、fail-closed研究設計と独立synthetic contractの準備は継続可能。実source fit/eval、full D/render/prep/submit、追加取得やSafe修復は開始しない。最新A3で解消した事実だけを統合reportへ反映し、初回reportは変更しない。実score改善とD/E/F転移はUNKNOWNのまま。
