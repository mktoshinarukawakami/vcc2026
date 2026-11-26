# New-source metadata track — secondary / no source selected

**VERIFIED:** 最優先はfinal readiness。閉鎖済みPBの救済ではなく、新しい科学的根拠を持つ別candidateだけが将来の研究対象である。今回、新sourceの選択・download・data取得・weight fitting・model integration・evaluation・gate設定はしていない。

ユーザーcategory A（new perturbation source）について、**次candidateのsourceはNOT_SELECTED**。従って以下はUNKNOWNのままにする。

| item | current status | 確認に必要な証拠 |
|---|---|---|
| provenance / licence | UNKNOWN | 特定した配布元、version、実license、利用条件 |
| true control | UNKNOWN | 原資料のcontrol定義とcell/guide/sample対応 |
| raw / pseudobulk availability | UNKNOWN | 特定versionのfile manifest、サイズ、hash、取得範囲 |
| target / guide / sample metadata | UNKNOWN | namespaced ledgerと重複/分離の定義 |
| final VCC coverage | UNKNOWN | 10/22の実target listsと候補sourceの確定target membership |
| source-internal split-half feasibility | UNKNOWN | 独立cell/guide/sampleを分割できる明示ledgerとdesign |
| cross-screen direction feasibility | UNKNOWN | 独立screen comparatorと同一condition/estimandの対応 |
| disk / runtime | UNKNOWN | source未選択なので新しい値を作らない |

過去Round1にはKOLF2.1Jのmetadata auditとCC BY 4.0の記録があるが、今回の新source選択やcategory Aのprovenance/control/split-half/cross-screen PASSを意味しない。既存`next_experiment_draft.yaml`はDRAFTで、10/22後のzero-download checksを扱う。新しいcandidate sourceは依然未選択である。

sourceを具体化した後、取得前に別の新`plan.yaml`を作り、結果前に適切なgateを固定する。今はsource未選択なので数値gateを作らない。reliability-weighted integrationはそのsourceが資格を通る場合だけの二次経路、context-conditioned gainはPOST_FINAL_ONLY。Safe完成前にchallenger heavy jobを開始しない。

出典: 2026-10-19のユーザー新方針（添付`73d58a30-3364-480b-80d1-470d8bfd1213/Pasted text.txt` §3/§10/§11）、[Round1 next_experiment_draft.yaml](/home/user/vcc_mock_rehearsal/reports/multi_agent/round1/next_experiment_draft.yaml)。新たなAPI・検索・外部アクセスは0。
