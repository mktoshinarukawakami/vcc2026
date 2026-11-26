# A5 — Production Integration plan (Round 2, 0.2 sprint, 2026-10-17)

Scope: where a new PB (pseudobulk) direction enters the frozen Safe pipeline, what a drop-in replacement must satisfy,
how a challenger is built for the validation contexts without touching Safe, what that costs, and what A4's
Safe-analog must reproduce. Analysis and design only. No code changed, no worktree made, no render, no commit.
Labels: **VERIFIED** (read in a file, or recomputed from files; path:line given), **UNVERIFIED** (nobody has checked
it), **ESTIMATE** (my own derivation; the basis is given). Paths are relative to the Safe worktree
`/home/user/vcc_mock_rehearsal` (git 2745444) unless they are absolute. "EP" means
`reports/multi_agent/round1/evidence_pack/production-valcheck-v1/`.

Read-only light checks I ran: I loaded Safe's three nb50 `D_pb_render.npy` / `D_cpm_render.npy` files (about 44 MB each)
to get row norms and shares, and recomputed m and claim arithmetic from EP/calibration.

---

## 0. Summary

1. **Entry point.** The PB direction enters only through nb50's `D_pb_render.npy` (one per context). That file
   reaches the render through `render_artifacts.json`. It never touches the CPM moment, the collapse or the seeds,
   except through the IPF coupling described in §1.4.
2. **m normalises amplitude away.** `claim` depends on the controls only (claim = 300·c_ctrl/(G−1), exact to 1 ulp).
   m is set so that B ≈ 0.95·claim. The final across-target PB energy is therefore pinned whatever D_pb is, and a
   challenger can only change the **shape and direction** of D_pb, not its energy.
3. **The m_cap risk is real in context F(C).** F has 2.43 % headroom in m, so B(m=1) may drop at most 4.69 % before
   `derived m > m_cap` STOPs. A D_new with more than about 6 % shared (across-target-mean) energy trips this under a
   pure row-norm rule; Safe's share is 1.5 %. I recommend rule **R-E**: one pre-registered analytic scalar per context
   that keeps m ≈ Safe m. It also keeps the self-gene PB knockdown amplitude at Safe's value.
4. **Isolation.** A new branch from 2745444, its own worktree, cache root and run id, the same mock spec (sha
   5eb3d5…), and contexts D/E/F relabelled to A/B/C as in valcheck. Because git_sha is in every key, **every stage
   re-runs**:
   - Path A (strict): about 7.5-10 h.
   - Path B: SHA-pinned read-only Safe D files, **needs a human approval**; about 2-2.5 h.
5. **Stage-1 thresholds.** Taken alone, MSE ≤ 0.80 implies only about 0.172 Overall (ESTIMATE). PROCEED (≥ 0.175)
   therefore needs MSE ≲ 0.785, or gains in other metrics.

---

## 1. Where the PB direction enters, and the drop-in contract

### 1.1 Artifact chain (all VERIFIED)

| # | step | where | what it does to the PB side |
|---|---|---|---|
| P1 | `dmat_pb` stage job | `scripts/production/run_pipeline.py` L374-404; env = `dmat.common_env` + `pb_env` (L400), `configs/production.yaml` L14-28 | runs `build_vcc_submission_v11_topline.py` with pc 3e5 and `V11_VOTE_AGREEMENT_SHRINK=0.5` |
| P2 | target-list part | `build_vcc_submission_v11_topline.py` `shared_vote_D` L270-317 | 3 sources (HCT116, HEK293T, K562-GWPS), donor SVD-4, weighted vote 3:1:1 (L376-384) + agreement shrink (`renderer_pds_topline.py` L320-370), own gene set to 0 (L305-308); NO_STRUCT |
| P3 | context part | same file, `context_D` L320-358 | ctrl-cov deflation k=20 on that context's controls (L323), ×0.6 and clip ±3 (L327-328), **z-ramp also on the PB side** (L331-344; `V11_ZRAMP` is in common_env), clip at 1.0 × NTC inter-guide bound (L346-353) → `D.npy` + `D.npy.rows.json` (L411-412) |
| P4 | `prom` | `run_pipeline.py` L412-437; `neighbors.py` L145-155 | the 47 Orion-gated ≤ 2 kb pairs are set to −1.4 / −0.7 (EP d_pb_hashes provenance `overridden: 47`) |
| P5 | `nb50` → `pb_final` | `run_pipeline.py` L455-471; `neighbors.py` L173-186 | anti_share(0.75) (`renderer_pds_topline.py` L428-477: subtract 0.75 × across-target mean, restore row L2, add a per-row constant to restore mass); per-target rescale to **1.15 × ‖anti_share(CPM prom D, 0.75)‖**; then the 2-50 kb cap (`neighbors.py` L30, L158-170; `pb_capped: 121`) → **`D_pb_render.npy`**, written next to `D_cpm_render.npy` and **one shared `rows.json`** (L464-466) |
| P6 | render artifacts | `run_pipeline.py` L474-486 | `d_pb_rows` **is the same `rows.json` as `d_cpm_rows`** (L479-480) |
| P7 | per-target render | `render_contexts.py` L97-117; `build_v11_dualmoment_render.py` L130-158 | rows selected by target name (L75-82). In the PB row, the own-gene entry is **overwritten with self_lfc** (L147-149). It is scaled by `pb_ratio·m` (pb_ratio = 0.2/0.6, L103; production.yaml L34-35) and gives `b_i = desired_profile(bulk_p_base, ·)` = pooled-control composition × 2^(·), renormalised (`dual_moment_emitter.py` L294-304; the clip is max abs + 1e-6, so effectively none) |
| P8 | dual-moment IPF | `dual_moment_emitter.py` L120-251 | cells must match the CPM moment p_i (from D_cpm, amplitude 1.0) and the bulk moment b_i together (§1.4) |
| P9 | collapse k=200 | `render_contexts.py` L122-131 | untested genes (< 5 CPM) only; the PB column sums must be unchanged (gate `collapse_pb_max_diff == 0`, L185-186) |
| P10 | B, claim, diff-cos | `render_contexts.py` L142-170 | diff-cos of the realised PB delta vs the desired one. B = across-target weighted variance of log1p(50000·P/ΣP), own gene excluded (`build_voteagree_punchnorm_and_norm13.py` L62-81). claim = Σ min(C_pred, c_ctrl)·w |
| P11 | m calibration | `render_contexts.py` L332-373; `m_policy.py` L85-95 | render at m=1, then m = sqrt(0.95 / (B/claim)). STOP if m > m_cap 1.7 (L93-94), no clamping. Final B/claim must lie in [0.94, 0.96] (L136-139). The calibration artifact binds `pb_d_sha256` (L122-126) |

### 1.2 Representation of Safe's `D_pb_render` (VERIFIED from the three nb50 files; keys in EP `d_matrices/d_pb_hashes.json`)

- **Format:** float64, shape (300, 18533), finite, dense (all entries nonzero, from the anti-share mass constant).
- **Units:** log2 fold change in "production D space". The renderer applies it as a multiplier `2**(κ·D)` on the
  **pooled** control composition, with κ = pb_ratio·m = 0.5118 / 0.5303 / 0.5532 for D / E / F.
- **Sign:** negative means down vs control.
- **Gene axis:** the spec axis = `gene_names.csv` order (list sha e7f9a3…, production.yaml L11).
- **Rows:** the spec target order of `rows.json` (sha b20ab3…, identical for D/E/F; all three share target list
  c9c4c9…).
- **Contexts:**

| context (controls) | SHA-256 | median row norm | ‖pb‖/‖cpm‖ | max abs | shared-mean energy | row cos(pb, cpm), p10 / p50 / p90 |
|---|---|---|---|---|---|---|
| D (A ctrl) | d4c890… | 24.14 | 1.155 | 2.157 | 1.49 % | 0.881 / 0.913 / 0.934 |
| E (B ctrl) | a045fd… | 24.74 | 1.155 | 2.163 | 1.45 % | 0.883 / 0.916 / 0.936 |
| F (C ctrl) | 54a4ec… | 24.55 | 1.155 | 2.159 | 1.45 % | 0.884 / 0.916 / 0.936 |

### 1.3 m calibration makes PB amplitude a non-variable (VERIFIED + ESTIMATE)

- **claim depends on the controls only.** In all three calibration artifacts, claim at m=1 equals the rendered claim at
  the final m to every digit (EP `calibration/*.json` vs `*.result.json`), and claim = 300·c_ctrl/(G−1) exactly
  (recomputed: D 0.2337617, E 0.2375513, F 0.2639200). So min(C_pred, c_ctrl) = c_ctrl for every target, and claim
  does not depend on D. (VERIFIED for Safe; UNVERIFIED that C_pred ≥ c_ctrl still holds for a challenger, ESTIMATE
  likely, since C_pred comes from the cell spread.)
- **B is close to quadratic in m.** B(m)/B(1) gives an exponent of 1.995 / 1.989 / 1.995 (D / E / F). This explains
  why the final B/claim lands at 0.9479 / 0.9451 / 0.9476 rather than 0.95 (VERIFIED).
- **Consequence (ESTIMATE, follows from the above).** After calibration the PB centered energy is pinned at
  ≈ 0.95·claim regardless of D_pb. Any global gain on D_pb is cancelled by m (A4 round-1 U-G4 confirmed in mechanism).
  A challenger competes on **direction and the distribution of energy across genes and targets only**.
- **Implication for the official MSE.** In the B < claim regime the predicted squared term is roughly cancelled by
  the correction (`docs/chatgpt_consult_2026-10-13.md` §3.3). ΔMSE is then about linear in Δ⟨P, T⟩ at fixed energy.
- **Implication for B itself.** B is a *centered* energy in log1p(CP50K) space, so at a fixed row norm it falls when
  (a) more energy sits in the across-target mean, (b) energy moves to low-expression genes (log1p compression below
  about 20 CPM), or (c) energy moves onto the own-gene column (excluded from B).

**m_cap headroom** (computed from EP calibration; the B1 thresholds are ESTIMATE, assuming claim unchanged):

| ctx | Safe m | m headroom to 1.7 | B(m=1) Safe | B(m=1) STOP below | allowed B drop |
|---|---|---|---|---|---|
| D | 1.5354 | 10.72 % | 0.094197 | 0.076842 | 18.4 % |
| E | 1.5910 | 6.85 % | 0.089151 | 0.078088 | 12.4 % |
| F | 1.6597 | **2.43 %** | 0.091024 | 0.086756 | **4.69 %** |

**Blend rule and m.**
- Under A4's rule (D_new rescaled to ‖D_safe_i‖, blend, renormalise to ‖D_safe_i‖; A4 PROTOCOL §6), row norms are
  exactly Safe's at every α. B can still move through (a)-(c).
- Example (ESTIMATE, first order): a D_new' whose centered energy fraction is f has B1 ≈ B1_safe · f / 0.985 at α=1.
  F STOPs at f < 0.939, i.e. about 6 % shared energy. A raw cross-context model that is not anti-shared can easily
  exceed this.
- Two rules (needs a Coordinator/human choice; **I recommend R-E**):
  - **R-N (row norm only):** m floats, m' ≈ m·sqrt(B̂_safe / B̂_new). Risk: a STOP in F. Hidden second variable:
    the render scales the PB own-gene entry (self_lfc) by m (P7), so the **self-gene PB knockdown amplitude changes
    by m'/m**.
  - **R-E (energy pre-match):** after blending, multiply D_pb(α) of context c by one scalar
    g_c = sqrt(B̂(S_c) / B̂(D_pb(α)_c)). Here B̂ = the analytic B at m=1, computed with the production functions
    (`desired_profile` on `bulk_p_base`, then `log1p(50000·b)`, then `across_pert_budget` with own-gene exclusion), on
    that context's control bulk, with no render.
    - Effect: m stays ≈ Safe m, so the self-gene amplitude is kept and no m_cap STOP occurs.
    - The effective non-self PB amplitude is the same as under R-N (m only ever sees the product m·g).
    - A4's sealed metrics are invariant to it: the MSE proxy is min over s ≥ 0, and the cosines are scale-free (A4
      PROTOCOL §7).
    - Pre-registered checks: |B̂(S_c)/B1_artifact,c − 1| ≤ 0.03 validates B̂ (otherwise STOP the R-E path). After
      calibration, |m_c / m_safe,c − 1| ≤ 0.03 and m_c ≤ 1.7.

### 1.4 IPF coupling: the one way a "PB-only" change can break the render (VERIFIED code; magnitude UNVERIFIED)

How `dual_moment_counts` constrains b_i:
- It clips b_i into [≈ z_min·p_i, ≈ z_max·p_i] (z = pooled template depth / mean; `dual_moment_emitter.py`
  L158-181).
- It **raises ValueError if the L1 projection error is > 0.03** (L182-184), and if the moment fit misses by > 0.001
  (L231-234).
- The per-gene log ratio b/p equals log2(bulk_p / mean_p) + κ·D_pb − D_cpm + const.
- Safe is far from these limits: diff-cos median 0.99997 in the F calibration, and the PB direction is nearly the
  CPM direction (row cos ≈ 0.91, §1.2).

Why a challenger is riskier:
- A D_new nearly orthogonal to D_cpm, or one with energy concentrated in a few genes, makes |κ·D_pb − D_cpm| large on
  highly expressed genes.
- That can exceed z_max / z_min. The render then crashes (exit 2, ValueError), or the diff-cos gate fails (median ≥ 0.98,
  ≤ 10 targets < 0.9; `configs/production.yaml` L50-54).

Remedy: a **pre-render feasibility screen** (gate G2 below).
- For each of the 900 (context, target) pairs: draw the template indices with the keyed render seed (`seeds.py`
  L53-66), take the depths, build p_i and b_i at the predicted final m, and run only the bisection projection.
- Record the projection error and the predicted diff-cos.
- Cost: seconds to minutes per context (ESTIMATE). It needs the dense int64 control matrix (18,400 × 18,533 × 8 B ≈
  2.7 GB), so ≈ 3-6 GiB RSS (ESTIMATE). Run it under the brief's `systemd-run ... MemoryMax=6G` scope, never next to
  a heavy stage.

### 1.5 Drop-in contract for a challenger D_new (what A1/A2 must deliver per context D/E/F)

| id | requirement | reason |
|---|---|---|
| DR-1 | float64 `.npy`, shape (300, 18533), all finite; `rows.json` byte-identical to Safe's (sha b20ab3…); genes = spec axis order (sha e7f9a3…) | P6 shares one rows.json; NaN/Inf crash the emitter (L130-132) |
| DR-2 | log2-fold-change units, sign "down = negative", relative to the context's **pooled** control composition | P7 |
| DR-3 | own-gene column = 0 before any rescaling (it is overwritten at render, and would otherwise distort the row norm) | P7, A4 alignment |
| DR-4 | genes absent from every source: 0, plus a recorded mask (CLAUDE.md R2); no other fill | R2 |
| DR-5 | no anti-share or extra post-processing beyond what A4 evaluated (A4 applies none to candidates) | sealed-eval fidelity |
| DR-6 | blend exactly as A4: N'_i = N_i·‖S_i‖/‖N_i‖ (zero row → N'_i = S_i, counted and reported); D_i = renorm((1−α)S_i + αN'_i, ‖S_i‖); α frozen from A4's VAL rule; one α for all contexts | A4 PROTOCOL §6, §8 |
| DR-7 | cis layer held at Safe: after the blend, set the 47 gated promoter-pair entries to S's values and apply `neighbors.apply_cap` with Safe's pairs table (a no-op on S itself) | keeps the ≤ 2 kb / 2-50 kb rule identical at every α (P4, P5) |
| DR-8 | R-E scalar g_c (if adopted) recorded with B̂ inputs and outputs | §1.3 |
| DR-9 | α = 0 must reproduce Safe `D_pb_render` byte-for-byte (implementation returns S untouched at α = 0) | flags-off no-op witness |
| DR-10 | G2 IPF screen PASS at predicted m: projection error < 0.02 everywhere (limit 0.03), predicted diff-cos median ≥ 0.98, ≤ 10 targets < 0.9 | §1.4 |
| DR-11 | predicted m ≤ 1.65 per context (≤ 1.7 is the pipeline STOP) | §1.3 |
| DR-12 | D_new SHA-256 per context + model/code SHAs in the nb50 cache key and in plan.yaml | §2.3 |

---

## 2. Producing D_new for validation contexts A/B/C without touching Safe

### 2.1 Inputs and semantics (VERIFIED facts, ESTIMATE design)

- **Context mapping.** Safe's validation run used the mock spec (adapter `mock_final_adapter`, spec sha 5eb3d5…,
  `extra.mock_only: true`, `submit_allowed: false`). Contexts D/E/F use the controls of A/B/C (`source_context_mapping
  {D: A, E: B, F: C}`). Seeds are keyed by context id (`seeds.py` L4-5). The challenger therefore **must render as
  D/E/F with the identical spec file** to draw identical cells per target (paired comparison), then relabel like
  valcheck (EP `relabel/`; `reports/validation_leaderboard/scripts/valcheck_relabel.py`).
- **Model inputs at inference.**
  - Source responses (A3 `pb/<context>.npz`) for the 300 validation targets from the allowed sources. HCT116 and
    HEK293T cover 300/300 and K562 271/300 (consult §2). The essential screens RPE1 / Jurkat / HepG2 cover 0/300
    (VERIFIED, v11 docstring L11-12).
  - The context embedding from `data/external/vcc_2026_controls/context_{A,B,C}.h5ad` (control cells only;
    SHA-256 f22e71… / 41557… / e090e7…).
  - No VCC perturbation truth, no leaderboard signal, no CD4 / VIP / KOLF.
- **Refit policy (needs a human decision).** After the sealed evaluation, refit on all allowed source contexts and all
  targets with **frozen hyperparameters** (the sealed split governs evaluation, not the production refit). The
  alternative of keeping a fold model has no defined fold for VCC contexts. Record the refit data hashes.
- **Asymmetry risk (ESTIMATE).** A = Jurkat and B = RPE-1 have same-line essential sources (no panel overlap), so the
  context embedding can lean on them. The final D/E/F lines are unknown. Validation gains may overstate final transfer.

### 2.2 Isolation (to be created later by the Coordinator)

- **Worktree and branch:**
  `git -C /home/user/vcc worktree add -b sprint020/<winner>-stage1 /home/user/vcc_sprint020_<winner> 2745444`.
  Set up `data/` exactly like Safe's: `interim`, `processed` and `raw` are symlinks to `/home/user/vcc/data/*`;
  `data/external/*` are symlinks; `gene_names.csv` is a copy. Preflight then verifies control and registry SHAs.
- **Physical sharing hazard (VERIFIED).** `data/interim` is a symlink to the main repo, so run dirs
  (`data/interim/production_runs/<run_id>`) and cache roots of **all worktrees live in the same physical tree** as
  Safe's `production_runs/mock_def_full` and `production_cache/mock_def_full`.
  - Mandatory: run id `sprint020_<winner>_s1`, cache root `data/interim/production_cache/sprint020_<winner>_s1`, both
    not existing before.
  - A pre-run assertion that neither path equals or contains Safe's.
  - Never `--cache-root` Safe's.
  - Never write registry files (`cache.py` L49-55).
- **Config:** `configs/production_sprint020_<winner>.yaml` = a byte copy of `configs/production.yaml` plus one new
  `pb_direction:` block (α, rule R-E/R-N, D_new paths + SHA-256, model/code SHA). The Safe `production.yaml` stays
  byte-identical in the branch.
- **Code, committed on the branch (the plan needs a code SHA):**
  - A new module, e.g. `src/vcc2026/production/pb_direction.py` (blend, cis layer, R-E, G2 screen).
  - Called at the end of `stage_nb50` after `pb_final`; it also writes `D_pb_safe.npy` (= S) for the α = 0 witness.
  - **Key fix needed:** add that module to `STAGE_CODE["nb50"]` (`cache.py` L41-42), and the `pb_direction` block to
    the nb50 key. Today nb50's model-config subset is `model_cfg["neighbors"]` (`preflight.py` L62-64, absent from
    production.yaml), so a changed D_new would otherwise **not** change the nb50 key.
  - The render key already binds `pb_d_sha256` (`render_contexts.py` L193-201) and the calibration artifact does too
    (`m_policy.py` L122-126) (VERIFIED).
- **Unchanged (single-variable):** spec file; CPM D chain (P1-P5 CPM side); PB P1-P5 (S is still built); emitter;
  collapse; seeds; neighbor policy `uniform_cis_cap_v1`; coverage fallback (panel-mean template); vote weights 3:1:1;
  m policy (target 0.95, window [0.94, 0.96], m_cap 1.7, calibration_m 1.0); B/claim rule; prep / relabel / watchdog
  scripts (paths re-pointed only).

### 2.3 What re-runs, and the two paths

`git_sha` is a key field of every stage (`cache.py` L27-29, L92-96; `preflight.py` L79) and the render key
(`render_contexts.py` L200). Any branch commit therefore re-keys pairs, dmat_cpm, dmat_pb, prom, nb50, calibrate and
render (VERIFIED). The source-registry SHA stays equal as long as no registry file changes. A3 npz files are not
registry files and must not become ones.

- **Path A (default, strict):** full rebuild in the challenger cache. **Equivalence gate G1:**
  - D_cpm_render per context must equal Safe's (30da5f… / 5260ee… / 5472b6…), and D_pb_safe must equal
    d4c890… / a045fd… / 54a4ec….
  - Byte equality is UNVERIFIED. `ctrl_cov_deflate` uses `svds` with `rng=None` (random ARPACK start; scipy 1.17.1
    signature checked), so a rebuild may differ at about 1e-15 (rehearsal1 saw ≤ 1.2e-14).
  - Pre-register: SHA equal → PASS; else max abs ≤ 1e-10 on every matrix → PASS-with-tolerance, recorded; else STOP.
- **Path B (needs explicit human approval; it is a read-only use of Safe artifacts):** pairs, dmat and prom are
  replaced by **SHA-pinned, read-only copies** of Safe's nb50 `D_cpm_render`, `D_pb_render`, `rows.json` and the
  pairs CSVs into the challenger's own input dir.
  - The challenger nb50 verifies each SHA against EP `d_pb_hashes.json` and writes its own nb50 artifact under its
    own key (no adoption, no shared cache dir).
  - G1 is then exact by construction. Cost: calibrate onwards.
  - Risk: it is new bypass code, and arguably "cache sharing" under the brief, hence the human ruling.
- **Not recommended:** skipping dmat_pb when α = 1. That saves 3-5 h, but loses the α = 0 witness and the cis-layer
  source.

---

## 3. Plan template and Stage-1 thresholds

`plan_template.yaml` (this directory) holds every required field, with `submit_allowed: false`, the decision table and
pre-render gates G0-G6.

**Consistency note (ESTIMATE).** Overall is the mean of 6 metrics, each scored `(u − b)/(r − b)` (consult §3.1). The
consult §3.4 slope gives ΔOverall ≈ −0.19·ΔMSE and +0.37·ΔPDS. With other metrics flat:

| MSE | Overall |
|---|---|
| 0.86 | 0.161 |
| 0.80 | 0.172 |
| 0.785 | 0.175 (the PROCEED line) |
| 0.75 | 0.182 |
| 0.837 | 0.165 (the STOP line) |

So `PROCEED ≥ 0.175 with MSE ≤ 0.80` binds on Overall unless PDS, REACH or FID also gain. PDS 0.81 costs about
−0.003 Overall.

A PB-only change also moves the DE metrics through cell arrangement: REACH ±0.015 is documented noise (consult §3.4).
That is why the FID floor of 0.49 (Safe 0.5049) has a 0.015 margin.

Precedence: the STOP conditions are checked first; then PROCEED; everything else is HUMAN_DECISION. That includes
Overall ≥ 0.175 with MSE in (0.80, 0.86], and Overall in [0.165, 0.175).

---

## 4. Cost and time, and fidelity notes for A4

### 4.1 Stage-1 validation candidate path (VERIFIED measurements, ESTIMATE totals)

| step | measured | source |
|---|---|---|
| D_new build (refit + inference, 3 contexts) | linear: ESTIMATE ≤ 1 h CPU; STATE: UNVERIFIED (cloud, A1) | — |
| pairs | 33-170 s | `reports/mock_def/rehearsal_state.json`; `reports/rehearsal1_report.md` L49-60 |
| dmat_cpm | 9,596 s clean; 12,712 s wall (6,909 s monotonic, host suspend), 18.2 GiB | same |
| dmat_pb | 11,075 s clean; 19,017 s wall (incl. host sleep), 18.4 GiB | same |
| prom + nb50 (+ blend, R-E, G2 screen) | 3 s + 47 s (+ ESTIMATE ≤ 10 min; the G2 screen ≈ 3-6 GiB RSS) | same |
| calibrate (3 contexts at m=1) | 1,253 s, 17.3 GiB | same |
| render | 1,394 s, 20.1 GiB | same |
| validate | 108 s, 11.6 GiB | same |
| relabel copy + audit | 813 s (15:58:11 → 16:11:44) | EP `relabel/context_relabel_audit.json` |
| prep dry-run + full prep, under the J attempt-3 watchdog (orchestrate.py sha 3fb2b3…, re-pointed paths only; `valcheck_prep.py` L1-31) | 420 s + 1,300-1,576 s; 24 GiB RSS + 35.5 GiB swap | EP `prep/prep_full_result.json` |
| submit (`valcheck_submit.py` pattern: O_EXCL record, one upload, `--wait`) + scoring | about 10-13 min upload + about 25 min | round-1 A4 F22, F23 |

**Totals (ESTIMATE):**
- **Path A** ≈ 7.5-10 h of machine time (one overnight; host suspend risk).
- **Path B** ≈ 2-2.5 h.
- Either path adds human approvals: prep (per-run approval as on 10/15-16, unless a standing one is granted), the
  submission, and Path B itself.
- Disk ≈ 15-20 GB (parts, prediction, relabel copy, .vcc, prep tmp; ESTIMATE from about 3.9 GB .vcc and 1.4 GiB per
  context render). data/ is already about 400 GB, over the CLAUDE.md 200 GB line, so the human must OK the space.
- Heavy stages need the **whole machine** (18-24 GiB): no concurrent agent jobs.
- One validation submission only; no second submission without a new human decision.

### 4.2 Fidelity notes for A4's Safe-analog (aligned with A4 PROTOCOL §9 table; new items first)

| # | production behaviour (VERIFIED) | A4 now | recommendation |
|---|---|---|---|
| N1 | m pins the **centered** PB energy at ≈ 0.95·claim (claim from controls only, §1.3). It is not an MSE-optimal scale | MSE proxy uses the optimal scale min_s (= 1 − cos_E², quadratic in cos) | Add an equal-energy diagnostic: both arms scaled to the same centered y-energy; under B < claim the official ΔMSE is ~linear in Δ⟨P, T⟩. Note that the 20 % gate needs cos_E² ≥ 0.2 + 0.8·cos_E,safe², i.e. about 0.45 if the analog's cos_E ≈ 0.07 (ESTIMATE) |
| N2 | Effective PB exponent κ·D with κ ≈ 0.51-0.55 on rows of norm about 24 (§1.2) | renders 2^D at unit scale on analog norms | Render 2^(κ·D) with κ chosen so the analog's median row norm × κ ≈ 12.9 (Safe median effective); otherwise the 2^x / log1p nonlinearity differs. Low-medium impact |
| N3 | PB baseline is the **pooled** control composition (`render_contexts.py` L99-102, `bulk_p_base`) | contract `ctrl_cpm` = "NTC mean CPM" (ambiguous) | A3 to state pooled-sum vs mean-of-cell CPM. PB truth and render should use pooled |
| N4 | z-ramp and the NTC-bound clip also run on the **PB** side (`configs/production.yaml` L16-23 common_env) | skipped (rows 8-9, "low on direction") | On PB they redistribute energy between genes, i.e. direction. **Analog-parity check P1** (no truth needed): run `safe_analog_v0` with production-equivalent sources on the 300 validation targets and the A/B/C control CPM; compare per-row cosine with Safe's `D_pb_render` (read-only). Pre-register median ≥ 0.90; below that the sealed deltas are vs a weaker reference than Safe |
| N5 | Own-gene PB entry overwritten at render; own gene excluded from B and from the metrics | candidates rescaled to ‖D_safe_i‖ | Zero the own-gene column **before** the rescale, in both A4 and production (DR-3) |
| N6 | Safe shared-mean energy is 1.45-1.49 % | candidates not anti-shared | Report each candidate's shared-energy fraction and the B̂ ratio per fold, so A5 can predict m / m_cap (§1.3) |
| N7 | Cis layer (rows 10-11) held at Safe values for every α (DR-7) | skipped on both arms | Consistent, no action |
| N8 | IPF feasibility (§1.4) | not representable analytically | Production G2 screen covers it |
| N9 | Stage 1 leaves the CPM moment unchanged, but DE metrics move about ±0.015 (REACH) through cell arrangement | not modelled | Plan ranges account for it |
| N10 | Rows 1-3, 5-7, 12-13 of A4's table | as A4 | Agree. Row 7 (ctrl-cov) can use held-out-context control cells if A3 supplies `ctrl_basis` |

---

## 5. Open points for the Coordinator / human

1. R-E vs R-N (§1.3). Recommendation: R-E, pre-registered with its two checks.
2. Path A vs Path B (§2.3). B is cheaper and exact on the CPM side, but needs an explicit ruling that SHA-pinned
   read-only use of Safe's nb50 files is allowed.
3. Refit policy for production inference (§2.1).
4. Prep approval mode, disk (> 200 GB line) and machine exclusivity for the heavy stages (§4.1).
5. The valcheck relabel and submit scripts hard-code Safe paths and SHAs. Copies must be re-pointed to the challenger
   work dir and expected SHAs, never edited in place.
