# Supporting PB final closure facts (draft for root-owned closure record)

**VERIFIED final policy:** `closed_rejected_by_preregistered_gates`. The latest user decision preserves the preregistered FAIL as final and forbids reopening the failed PB candidate through threshold/metric/alpha/seed/subset/blend changes or leaderboard-driven retuning. No alternative candidate name changes that status.

**VERIFIED measurements:** seven stored evaluation outputs have FAIL verdicts: best, mean_of_other_contexts, zero, ridge_stack, tensor, rrr, mean. `best` is the frozen primary wrapper over per-fold family selections. zero and mean_of_other_contexts are diagnostic references; their presence in the seven FAIL outputs does not make them production challengers. The remaining frozen family outputs are diagnostics and do not replace best after observing TEST.

**VERIFIED best decision:** VAL alpha=None (none eligible); primary selected-alpha TEST metrics are NOT_APPLICABLE. Alpha=1 metrics/gates are information only and were not selected. At alpha=1, all-statistical joint passes are 0/4. Statistical gates separately require at least 3/4 folds; integrity requires every fold. Guide leakage remains NOT_CHECKED and Track A remains provisional for guide admissibility. These caveats are not a verified implementation/evaluation bug invalidating the FAIL.

**STATE is NOT_EVALUATED/HOLD**, not an eighth measured FAIL. **Seed-only validation is PROHIBITED_BY_USER_POLICY**, not a measured gate failure. Seed full render, prep, submit, leaderboard seed selection and carrying a selected seed to final are forbidden. Earlier proposals of a seed-only diagnostic submission are superseded by this user decision.

Reopening requires either (A) a specific verified implementation/evaluation bug proven to invalidate the old FAIL, or (B) genuinely new independent data/evidence establishing a different scientific hypothesis with a new preregistered plan. **Neither A nor B is currently VERIFIED.** Unknown worker-source identity, unverified fresh original-PB hashes, and guide caveats do not establish either condition. PB remains closed.

Today's decision is **NO_GO**: no preregistered, independently audited, unsubmitted ready candidate exists; leaving a slot unused is acceptable. Actual quota is UNKNOWN to this subagent and is handled by root's separately authorized read-only check. A positive quota cannot override readiness or the PB/seed prohibitions.

Next work is draft-only evidence planning for a genuinely new source (A). B remains blocked until A passes reliability. C needs new independent sign/retrieval evidence plus PDS/MSE preservation and a new basis distinct from old hard-DEG caps. D is POST_FINAL_ONLY. Numeric thresholds, split definitions, source identity, new hypothesis and approval details remain UNKNOWN/HOLD; no old PB gate is modified.

This support task read the complete latest attachment and the existing sealed results. It initiated no data use, download, implementation, evaluation, large hash, API/auth/token operation, frozen/Safe change or submission. Root owns the exact four required final record files; these are supporting new artifacts only.
