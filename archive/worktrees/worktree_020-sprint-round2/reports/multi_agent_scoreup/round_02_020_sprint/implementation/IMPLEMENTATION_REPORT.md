# A4 implementation completion — 2026-10-18

実装範囲は新しい `implementation/` と `implementation_checks/` のみ。**Synthetic checks PASS / real-data BLOCKED**。初回・cross-review・inherited・Safe・production source/config/cache/environmentは変更していない。Git mutation、install、STATE smoke再実行、actual model fit/evaluation、D build/render/prep/submissionは0。

## 実装した境界

- Typed registry adapterは `qc.status`, `output.npz/sha256/bytes`, role/cell-lineを明示的に検査。Metadata CLIはNPZ headersとtargets/genes/detected/n_cellsだけをdecodeし、accepted/frozen real manifestを作らない。BLOCKED draft JSON/TSVとSTOP receiptを出す。
- Rootのfresh hash/identity receiptはexact schema **AND** pinned SHAを検査し、path/device/inode/size/mtime_ns/ctime_ns/modeが現在と一致する場合にのみ `PASS_ROOT_HASH_RECEIPT_IDENTITY_REUSED`。A4による再fullhashではない。Legacy/unboundの場合はUNKNOWNかfresh opaque full hashのみ。実行ではroot receiptを再利用し、response member payload decode0。
- License/guide/cell/control proofsはUNKNOWNを0へ変換しない。Strict all-input guide disjointnessを維持。共有guideという条件違反を、同じ細胞やresponse truthの使用と混同しない。Control keyのnonempty namespace/ID、namespace対応、within/cross-context unresolved reuseを検査。
- H1はcurrent CC0 1.0をA3 official-source/hash-bound overlayとして記録。Historical registryのUNVERIFIED文言は保持。Repeated control poolでH1 admissibilityはBLOCK継続。Nadig raw license、Orion/GWPS complete provenanceも未解決。
- Scalar/2係数 ridgeの6-configとalpha4候補を、outerごとのtraining-context inner LOCO内だけで合成選択する。各fit入口はproof admissionを先に要求。Meta/Proof/n_cells、source/control arrays、prediction/reference、mask/axis、code/protocol/grid/referenceをhash-bindし、outer truth前に再検査する。
- Inherited metricsをbyte-identical copyで維持。Scale-optimal primary、centering-before-own-gene exclusion、rank/sign/quartile/tie conventionsは変更していない。Unit/fixed-scale MSE、norm correlation、cell-count confounding、actual measured mask/coverage、NaN/source countsを別diagnosticsに追加。
- Inherited per-gate3/4(3/3)とjoint-fold conservative PROPOSALは別出力。Jointをprior approvalにしない。衝突時はHOLD_PROTOCOL。Comparatorはomissionsを列挙した **minimal synthetic Safe ANALOG proxy**でありproduction Safeではない。R-E、m≤1.65、source/fallback policy変更、production wrapperはない。

## 検証・保存出力

| Evidence | 結果 | scope / resource |
|---|---|---|
| `implementation_checks/synthetic_tests_attempt_01/` | 24 passed | 初期suite、2.058s /121,620KiB peak RSS |
| `implementation_checks/hash_identity_targeted_check/` | 2 passed、23 deselected | root receipt追加後のtargeted確認 |
| `implementation_checks/final_binding_targeted_check/` | 3 passed、23 deselected | metadata freeze/recovery/outer canary追加後の確認 |
| `implementation_checks/synthetic_tests_attempt_02/` | **39 passed** | A6指摘修正後の全suite、2.303s /121,052KiB peak RSS |
| `implementation_checks/real_metadata_preflight/` | BLOCKED、exit2 | 最初のdoctor記録を保持 |
| `implementation_checks/real_metadata_preflight_after_review/` | **BLOCKED、exit2** | 最終code/protocol binding、0.225s /61,904KiB、payload decode0 |

All pytest attemptsのoriginal outputを保存。Test failures0。Child testsはRLIMIT_AS1GiB・RLIMIT_CPU600s・wall600s・BLAS threads1、plugin autoload off、isolated既存`.venv`。新しいreal-data metricsはない。`tmp/` の小さいNPZはsynthetic pytest fixturesでありtraining data/cacheではない。

A6指摘に対するcanaries: wrong receipt schema/hashではcertified reuse不可、freeze後のUNKNOWN license/shared guide/repeated controls/cell-count変更はouter truth前に拒否、malformed control namespaceとcross-context pool reuseはFAIL、direct-fit UNKNOWN proofはrow read前に拒否。Planted scalar recoveryとouter truth NaN mutation・test-label mutation・actual mask/NaN・code/grid/input tampering・per-gate/joint disagreementも確認した。

Final doctorでは8 NPZのcurrent identityがroot receiptと一致。全4 draft foldに既知のstrict all-input guide overlapsがありFAIL。Complete cell/guide lineageはUNKNOWN、`leakage_zero=null`、`admissible=false`。これを適格subsetやaccepted splitに読み替えない。

## 残る制約

このprototypeはcontrols-only production interfaceの完成やreal model性能を示さない。Synthetic originはin-memory scope declarationでありcallerを認証するsandboxではない。Primary proxy/selection recipeのreal採用、joint gate解釈、candidate LFC→production D、whole Safe parity、integration/resource enforcement、final inputs/readinessは未承認または未証明。Real fit/evaluationはSTOPを維持する。

Exact file hashes/bytesは新しい `implementation_checks/artifact_hashes.json` に記録する。これはreview snapshotでありaccepted scientific manifestではない。Runtime code/protocol bindingは最終doctorとattempt02 resultにも保存されている。
