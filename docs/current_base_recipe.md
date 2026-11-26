# Current base generation recipe (for the 10/15 reproduction rehearsal)

This doc is the canonical "how do I regenerate the current submitted base from scratch"
reference. **Update this file every time the base changes** (new section at the top, old
sections kept below for history — do not delete).

## Current base: とき315号 (mctx-b095, collapse k=200) — 2026-10-08

- Entry `PkiARQlHT5NWSSLT6x4k`. Overall 0.14863153463695933.
- Full numeric record: `reports/self_best_checksums.md` (search "とき315号").
- Pre-submission gate/DE/direction report: `reports/mctx_b095_k200_pre_submission_report.md`.
- Final package: `data/interim/vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_dualmoment_pbamp0.2_pbanti0.75_pbvoteagree-punchnorm1.15_mctx-b095-k200/pred_mctx_b095_k200.vcc`
  sha256 `b28420c4761b05b34e7912fc6b13292a0ba8e5eb6cfebdd2fdc0fc22235e786c`.

### Prerequisites (shared, upstream of all steps below)

- Env: `.venv-ce` (needed for `pdex`/`cell_eval2` DE and the collapse/vote machinery).
- `data/external/vcc_2026_controls/{gene_names.csv,pert_counts.csv}` — official gene/target axis.
- Interim CPM-side D matrices and pb-side K0 matrices for contexts A/B/C, built earlier in the
  lineage (CPM_TAG `ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom`):
  `data/interim/v11_D_pb_{A,B,C}_nb50.npy` (otafuku's post-neighbour-cap pb deltas) and the
  corresponding CPM-side arrays consumed by `build_voteagree_punchnorm_and_norm13.py`
  (module `bv`) and `renderer_pds_topline.py` (module `rpt`).
- Global constants (from `bv`, must not be changed between runs): `SEED = 111101`,
  `PB_RATIO = 0.2/0.6`, `CPM_TAG` as above.

### Step chain (in order)

1. **doctorpepper → otafuku sauce** (2-50kb neighbour cap): `scripts/neighbour_2_50_prepare.py`
   then `scripts/neighbour_build.py`. Produces the otafuku-sauce h5ad (Overall 0.1473, "current
   self-best" as of 2026-10-05 in the ledger). Post-render B/claim: A 0.951, B 0.789, C 0.796
   (these are NOT the 0.95 target — otafuku predates the B/claim≈0.95 rule).

2. **otafuku → 伊賀の天然水** (mctx-b095, k=100, per-context B/claim≈0.95 rule):
   `scripts/mctx_b095_build.py`. `K_COLLAPSE=100`, `MCTX = {"A": 1.3857, "B": 1.5210, "C":
   1.5148}` (per-context pb-amplitude multiplier chosen so each context's measured B/claim ≈
   0.95), `lambda=1` (no K562-missing-target reweighting). Everything else (CPM side, SVD-4,
   vote, pseudocount, neighbour-cap, RNG seed) inherited unchanged from otafuku. Output: Overall
   0.14832746314824918, entry `ype734zrhtdZ8LGTBp6o`.

3. **伊賀の天然水 → とき315号** (k=200 collapse, same amplitude rule): two scripts, in this
   exact order, because of the RNG-seed lesson below:

   a. `scripts/mctx_b095_k200_build.py` — `K_COLLAPSE=200`. Reuses Slot A's context A (already
      correctly seeded, B/claim 0.9524) and (at the time) Slot A's context B; rebuilds context C
      fresh at `M_C=1.6607`. **This step's B was later found broken (see lesson below) — do not
      treat its output h5ad as final.**

   b. `scripts/mctx_b095_k200_fixB.py` — re-renders context B ONLY, with `rng_master` explicitly
      advanced by A's 300 draws first (`for _ in perts: rng_master.integers(0, 2**31-1)`) before
      calling `render_and_collapse_B(M_B_START=1.595, ...)`. Checks B/claim within ±1% of 0.95
      (Render-2 logic present if not). Reuses the already-correct A (from Slot A) and C (from
      step 3a) and concatenates fresh. **This script's output is the final, correct h5ad.**

   **Known deviation (found 2026-10-09):** both 3a and 3b load the CPM-side D as
   `v11_D_final_{ctx}_{CPM_TAG}.npy` (no 2-50kb neighbour cap) instead of `..._nb50.npy`. So in the
   submitted とき315号, contexts B and C have no CPM-side neighbour cap; context A (from Slot A) does.
   To reproduce the submitted file bit-for-bit, keep this as-is. Whether production should use
   `_nb50` everywhere is an open decision for the user.

   Gate numbers for the final file: B/claim A 0.9524 / B 0.9506 / C 0.9501; diff-cos min A 0.816
   / B 0.9986 / C 0.9995.

4. **`vcc prep`**:
   ```
   TMPDIR=<repo>/data/interim/_preptmp vcc prep \
     <k200 dir>/prediction_v11_topline.h5ad \
     -g data/external/vcc_2026_controls/gene_names.csv \
     --perts data/external/vcc_2026_controls/pert_counts.csv \
     -o <k200 dir>/pred_mctx_b095_k200.vcc
   ```
   `TMPDIR` must be on the large disk, not the 13GB `/tmp` tmpfs. Expect a RAM warning
   (~61GiB estimated vs ~25GiB box on this machine) — this has reliably completed via swap on
   every large prep this session; it is not itself a failure signal.

5. **`vcc submit -m "<model name>" <path>.vcc`** — never `-d` (no description), per standing
   session rule. Model name is always user-specified at submission time, never guessed/reused.

### Lesson learned — mandatory for any future "reuse some contexts, rebuild others" step

`render_context` advances the single shared `rng_master` by **exactly one**
`rng_master.integers(0, 2**31-1)` draw per target, consumed only inside the per-context render
loop, in A→B→C order. If a script renders a later context (B or C) **without first having
executed A's (and/or B's) loop iterations in the same process**, the shared RNG stream is at the
wrong position and that context is mis-seeded relative to a true sequential run — this is NOT
caught by the ordinary per-file gates (B/claim, full-file diff-cos median can still look fine;
only a single-worst-target diff-cos min, or a direct cross-file cell-total-exact-match check,
reliably catches it).

**Rule going forward**: any script that reuses some contexts from a prior run and rebuilds others
MUST explicitly replay the skipped contexts' draws into a fresh `rng_master` before rendering the
context(s) it actually builds, e.g.:
```python
rng_master = np.random.default_rng(SEED)
for ctx in ("A", "B"):            # contexts being reused, in original order
    for _ in perts_for(ctx):
        rng_master.integers(0, 2**31-1)
# rng_master is now correctly positioned to render the next context (e.g. C)
```
And always re-verify by diffing cell totals / library sizes against the reused contexts' own
source file — `cell_total_rel_change_max_abs` should be exactly `0.0` for any context that was
meant to be an exact reuse.

---

## Previous base: 伊賀の天然水 (mctx-b095, k=100) — superseded 2026-10-08

See step 2 above for its build recipe (`scripts/mctx_b095_build.py`). Entry
`ype734zrhtdZ8LGTBp6o`, Overall 0.14832746314824918. Artefacts retained on disk; not deleted.

## Earlier base: otafuku sauce (2-50kb neighbour cap) — superseded 2026-10-07

See step 1 above (`scripts/neighbour_2_50_prepare.py` + `scripts/neighbour_build.py`). Entry
`c5b0hdrajI58ydPa0qDn`, Overall 0.1473 (ledger rounded value; unrounded status not re-fetched,
token revoked). Artefacts retained on disk.
