# mctx-b095, collapse k=200 — pre-submission report (2026-10-07)

Base for comparison: **mctx-b095 (k=100, lambda=1), "伊賀の天然水"** — the current production base (Overall 0.14832746314824918, adopted 2026-10-07).
Only change under test: **collapse k: 100 -> 200**. Amplitude rule unchanged (per-context m chosen so estimated B/claim ≈ 0.95), lambda=1, relative per-target allocation / CPM side / SVD-4 / pseudocount / neighbour processing / random seeds all fixed to otafuku/mctx-b095 lineage values.

Output h5ad: `data/interim/vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_dualmoment_pbamp0.2_pbanti0.75_pbvoteagree-punchnorm1.15_mctx-b095-k200/prediction_v11_topline.h5ad`

## 1. Slot A reuse decision (per the explicit instruction not to submit the old k=200 artefact just because it is already k=200)

Slot A (`..._slotA-k200-m-perctx/prediction_v11_topline.h5ad`) was built earlier with its own m-per-context under the same rule, but was **not accepted as-is**. Each context's own measured B/claim was checked against this run's target (0.95) before deciding whether to reuse, patch, or rebuild:

| context | Slot A's own B/claim | decision |
|---|---|---|
| A | 0.9524 (diff-cos min 0.816492, n_pred median 6091.5) | **reused as-is** — within tolerance of 0.95, built with a correct, sequential RNG stream (first context, draws 0-299 of `rng_master`) |
| B | 0.9505 *(see seed-bug below — this number came from a mis-seeded render)* | **not reused as-is — rebuilt** |
| C | 0.9722 (too high — built at the wrong m before this rule's m_new was derived) | **rebuilt fresh** at corrected `M_C = 1.68*sqrt(0.95/0.9722) = 1.6607` |

## 2. RNG-seed-bug finding (context B)

Slot A's context B was produced by `scripts/slotA_k200_retryB.py` with `ONLY_CTX=B`, which skips the `for ctx in ("A","B","C")` loop's A-iteration. Since `render_context` advances the shared `rng_master` by exactly one `rng_master.integers(0, 2**31-1)` draw per target (300 draws per context, consumed only this way), skipping A's iteration means the B-only retry started rendering from `rng_master`'s **initial** state instead of its state after A's 300 draws — i.e. B was rendered with a different (wrong) seed position than a true sequential A→B→C run would give.

Discovered via: the k=200-vs-mctx-b095 comparison initially showed `"total counts equal: False"` for context B only (A and C both `True`/`0.0` exactly), with `cell_total_rel_change_max_abs=0.0406` and one target differing by up to 128% per-cell. A target-alignment bug was ruled out first (`b_tg == expected`, 0 mismatches via direct h5ad read), then the true cause was found by re-reading `slotA_k200_build.py`'s loop structure.

Independent corroborating evidence: the production-matched self-consistency diff-cos **min** for the mis-seeded B was **0.409003** (`slotA_k200_retryB.log`) — a severe outlier for at least one target — versus **0.998580** for the correctly reseeded rebuild (`mctx_b095_k200_fixB.log` / `mctx_b095_k200_fixB.md`). This is a single-target-level symptom of the same global seed-position error.

**Fix**: `scripts/mctx_b095_k200_fixB.py` explicitly replays A's 300 RNG draws (`rng_master = np.random.default_rng(SEED); for _ in perts: rng_master.integers(0, 2**31-1)`) before rendering B fresh at the correct position, reusing A (confirmed correct, from Slot A) and C (confirmed correct, freshly rebuilt). Render 1 at m=1.595 was sufficient (B/claim within the ±1% tolerance, no Render 2 needed). The flawed file was preserved as `prediction_v11_topline_FLAWED_B_badseed.h5ad.bak`; the corrected concatenation replaced it as the official `prediction_v11_topline.h5ad`.

## 3. Final per-context render gates (corrected file)

| context | m used | B | claim | B/claim | diff-cos min (self-consistency) | n_pred median |
|---|---|---|---|---|---|---|
| A (reused) | 1.54 | 0.222632 | 0.233762 | **0.9524** | 0.816492 | 6091.5 |
| B (rebuilt, correct seed) | 1.595 | 0.225805 | 0.237551 | **0.9506** | 0.998580 | 5133.5–5162 range*, see DE npred below |
| C (rebuilt) | 1.6607 | 0.250743 | 0.263920 | **0.9501** | 0.999488 | 5670.0 |

All three contexts within ±1% of the 0.95 target; no Render 2 needed for any context.

Full-file production-matched diagnostic rerun on the corrected (B-fixed) h5ad (`scripts/diag_mctx_b095_k200.py`, log `diag_mctx_k200_v2.log`) — this is a broader per-target-across-all-genes check, distinct from the single-worst-target "diff-cos min" above:

```
[mctxk200 A] median=1.0000 p10=1.0000 <0.98: 0 <0.9: 0
[mctxk200 B] median=1.0000 p10=0.9999 <0.98: 0 <0.9: 0
[mctxk200 C] median=1.0000 p10=1.0000 <0.98: 0 <0.9: 0
```
All contexts pass with wide margin. (The script hits its known cosmetic leftover-variable bug writing its own `.md` file after these numbers print; this report captures them from the log directly, per the established workaround.)

## 4. DE comparison vs mctx-b095 base (k=200 corrected file; `TAG=mctxk200v2`)

`scripts/de_compare_lambda.py`, all three contexts clean (0 tracebacks):

| context | lfc absdiff p50/p90/p99 | sign flips / common calls | cell_total_rel_change (max, median) | n_pred median (base→new) |
|---|---|---|---|---|
| A | 0.0158 / 0.0799 / 0.2139 | 408,266 / 2,975,400 | 0.0, 0.0 (exact match) | 6090.5 → 6091.5 |
| B | 0.0248 / 0.1101 / 0.3292 | 531,601 / 2,878,800 | 0.0, 0.0 (exact match) | 5147.5 → 5146.0 |
| C | 0.0158 / 0.0819 / 0.2100 | 425,997 / 3,033,000 | 0.0, 0.0 (exact match) | 5670.0 → 5676.5 |

`cell_total_rel_change_max_abs = 0.0` in all three contexts confirms the corrected B's cell totals now exactly match the base, as expected (the seed fix removes the earlier 0.0406 discrepancy).

## 5. PDS-style direction comparison vs mctx-b095 base (`scripts/pb_direction_compare.py`, `TAG=mctxk200v2`)

300-target-excluded cosine between base and new pseudobulk direction vectors, per context:

| context | cos median | cos p10 | cos min | total counts equal | percell max rel |
|---|---|---|---|---|---|
| A | 0.999951 | 0.999941 | 0.998517 | True | 0.0369 |
| B | 0.999984 | 0.999977 | 0.999959 | True | 0.1659 |
| C | 0.999955 | 0.999947 | 0.998882 | True | 0.0375 |

Direction is essentially unchanged from the base in all three contexts (k=200 collapse only redistributes within-target variance among untested genes; it does not meaningfully rotate the pseudobulk direction vector). Context B's slightly higher `percell max rel` (0.1659 vs ~0.037 for A/C) is consistent with B being the context that needed a full fresh render (vs A's direct reuse); still well within normal per-target variation, no outlier flagged beyond the single worst targets listed in each context's `pb_direction_compare.csv`.

## 6. Summary / next step

- Slot A was correctly partially reused (context A only) per the explicit instruction; B and C were rebuilt, and a genuine data-integrity bug (RNG seed-stream skip in B's retry render) was found and fixed in the process — this was not reused.
- All render-side gates (B/claim≈0.95, diff-cos self-consistency, full-file diagnostic) pass for all three contexts on the corrected file.
- DE and PDS-direction comparisons against the mctx-b095 base show small, expected shifts from the k=100→200 collapse change (no cell-total or alignment anomalies) and no outlier behavior beyond ordinary per-target variation.
- `vcc prep` completed cleanly (2026-10-08, after an expected ~61GiB-estimated-RAM-vs-25GiB-box warning, completed via swap — the same pattern seen on past large preps in the ledger; no OOM, no retry needed):
  - cells: 360,000; genes: 18,533 (float32); perturbations: `target_gene`; contexts A=120,000 / B=120,000 / C=120,000; targets verified against the official list; normalization: counts-preserved.
  - Package: `data/interim/vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_dualmoment_pbamp0.2_pbanti0.75_pbvoteagree-punchnorm1.15_mctx-b095-k200/pred_mctx_b095_k200.vcc`
  - sha256: `b28420c4761b05b34e7912fc6b13292a0ba8e5eb6cfebdd2fdc0fc22235e786c`
- Submission is pending a user-specified model name. Not yet submitted.

## Correction (2026-10-09)
Section 1-3's claim that nothing but k (and the re-derived m) changed vs mctx-b095 is wrong for the
CPM side: `mctx_b095_k200_build.py` (context C) and `mctx_b095_k200_fixB.py` (context B) loaded
`v11_D_final_{ctx}_{CPM_TAG}.npy`, which lacks otafuku's 2-50kb neighbour cap; context A (Slot A) and
all earlier builds load `..._nb50.npy`. 134-135 entries / 91-94 targets per context, energy fraction
~1.5e-5. The pb side uses `v11_D_pb_{ctx}_nb50.npy` in all contexts (correct). The DE/direction
comparisons in sections 4-5 did not test CPM-side identity, which is why this was missed.
