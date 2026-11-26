# H1 harness line — first resolved 2-1 split (2026-09-18)

## Why H1 was built

Three findings this session (SVD source deflation, REACH call-budget cut,
v4 K562-primary vote) all split Jurkat vs RPE1 in ways that a 2-line harness
cannot adjudicate: with only 2 lines, a 1-1 split is structurally
unreadable, and production averages 3 contexts (A/B/C), so a genuine
per-line disagreement needs a 3rd, independent anchor to resolve which side
(if either) generalizes. `scripts/build_h1_harness_bundle.py` adds H1
(real vcc2025 train+validation+test pooled, 300 targets, 10x Flex — the
same assay as the real submission contexts) as that 3rd line, built the
same way (`build_bundle_for_line`) as Jurkat/RPE1 so it plugs into every
existing harness script unchanged.

## First real test: SVD source deflation

Jurkat/RPE1 disagreed on `c0.5_r8` vs `off` (Jurkat: nmae/sign-acc both
worse; RPE1: both slightly better) — see
`reports/svd_deflation_sweep.md`'s "3rd-line confirmation" section for the
full numbers. H1 broke the tie: its nmae and sign_acc_modelsig moved the
same direction as Jurkat (worse), not RPE1. **This is the first case this
session where the H1 harness resolved a real 2-1 split** rather than adding
a third disagreeing data point — confirming the harness works as designed
for its intended purpose (tiebreaking, not just "more data").

Notably H1's avg_score/pds_cosine moved with RPE1's direction while its
nmae/sign-acc moved with Jurkat's — a reminder that "resolves the split"
means per-metric, not a single line uniformly siding with one of the other
two. The standing decision rule (nmae/sign-acc gate, PDS-only movement
doesn't count) is what makes the tie legible at all.

## Operational note: H1's scale forces one-process-per-config granularity

H1's real bundle is ~2x Jurkat/RPE1 by nnz (114,943 cells × 17,681 genes,
7.4GB h5ad vs their 3.5GB). Long-lived sweep processes that loop over
multiple `(config, seed)` DE calls in one process got killed by the
harness's background-memory-pressure reaper after ~2 consecutive DE calls,
even though per-process RSS looked moderate (~11GB/25GB) and swap/buff-cache
were not under real pressure at inspection time — the working theory is a
transient spike during pdex's peak parallel-DE allocation, not a genuine
leak. Root cause not fully isolated (the reaper's own trigger logic isn't
inspectable from userspace). **Workaround: run exactly one `(config, seed)`
combination per process, in the foreground, one at a time — not a chained
background driver loop.** This did NOT fully avoid further reaps (a single
isolated `v4_k562primary` seed-111101 run was killed too, 2026-09-18) — the
pattern looks like transient host-level (WSL2) memory pressure rather than
anything this job's own footprint controls, since per-process RSS stayed
moderate (~10-11GB/25GB) both times it died. Swap (48GB, mostly free),
buff/cache, and resident-process RSS were all checked and ruled out as the
proximate cause from inside the guest; root cause not fully isolated.

**Policy-type judgment split (2026-09-18 user decision), to sidestep the
full harness for policies where it isn't needed:**

- **Delta-construction policies** (vote weights, v4 K562-primary, SVD
  deflation — anything that only changes how `D_final` is built) → judge by
  **render-free sign accuracy** against the line's own real DE table
  (`scripts/h1_sign_acc_check.py`, mirrors `scripts/ridge_sign_accuracy_check.py`
  / `scripts/k562_solo_sign_acc.py`'s existing pattern for Jurkat/RPE1). No
  rendering, no cell-eval2 CLI round trip, no FID/REACH/PDS-against-bundle
  scoring — just `sign(D_final)` vs `sign(real log2fc)` on real-significant
  genes. Confirmed consistent with the full harness on SVD deflation (nmae
  and sign_acc agreed in direction on all 3 lines).
- **Call-budget policies** (REACH budget: changes how many DE calls survive,
  not how deltas are built) → **full harness required**. Sign-accuracy
  alone gives the wrong answer here — the REACH budget sweep showed
  sign-accuracy among surviving calls climbing (up to +0.08) while the net
  FID/REACH tradeoff was still a loss (`reports/reach_budget_sweep.md`).
  Judging that policy by sign_acc alone would have produced a false
  "adopt".
- **Rendering policies** (dual-moment IPF, mass-concentration emitter) →
  **full harness required**, same reasoning as call-budget (the metric of
  interest lives downstream of rendering, not in the delta matrix).

**When H1's full harness is needed again (e.g. to judge REACH budget on
H1), the memory workaround to try first: split the 300 perturbations into 3
batches of 100 before handing them to pdex, then concatenate the resulting
DE tables** — cuts pdex's peak transient allocation to ~1/3. Not
implemented yet (not needed until a full-harness H1 judgment is actually
requested); note left here so it doesn't need re-deriving.
