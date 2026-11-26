# cd4_bulk_w05 — lightweight diagnostics (before any heavy build), 2026-10-13

Parent: toki315_20261013 (semantic sha256 `00cdb4f6bfd497c5ecc1e87c243a71ca9384dfe0fd196aba4d8a91fb4e5d054d`).
Nothing was built, rendered or submitted. No parent file was touched (work is on branch
`exp/vcc-next-20261013`, worktree `/home/user/vcc_exp`).

## 0. Setup records

- git: HEAD `9a6defb` on master at start; experiment branch `exp/vcc-next-20261013`. `git status` on master: only
  untracked files (per-gene DE parquets, handover drafts, an unrelated `pulmonary_vascular_remodeling/` dir).
- `vcc version`: 0.2.0. `vcc whoami --json`: can_submit true, no blockers (identity fields not stored here).
- `vcc skill install --agent claude`: installed to `~/.claude/skills/vcc` (v0.2.0), SKILL.md readable.
- Final-entry selection (searched the CLI package, the bundled skill and the official CLI wiki):
  - `is_final` is a flag **set by the server when a submission is created** ("final-week board flag"). The CLI
    prints "FINAL WEEK MODE — this submission counts toward final scoring" when it is set. There is no CLI
    command to mark or choose a final entry.
  - The wiki does **not** say which of several final-week submissions counts (last, best, or chosen), nor how
    many are allowed. → **Unknown; not acted on.** Ask the organisers / read the announcement.
  - Final prep needs `vcc prep ... --contexts D,E,F`; `vcc prep --dry-run` exists. Daily limit renews at
    midnight UTC; one submission in flight per team; ≤ 1,000,000 counts per cell; ≤ 4.75e9 stored entries.

## 1. Files that would change (none changed yet)

New files only:
- `scripts/cd4_pseudobulk_fetch.py` — selective HTTP range read of the needed rows of
  `GWCD4i.pseudobulk_merged.h5ad` → `data/raw/marson_cd4t/pseudobulk_panel_rest.npz` (+ sha256).
- `scripts/cd4_pseudobulk_prep.py` — the same CPM + pseudocount-shrinkage prep as `gwps_bulk_shrinkage_prep.py`
  → `data/interim/marson_cd4t_pseudobulk_shrinkable.parquet`.
- Build outputs with a new tag suffix `_cd4w05` (D matrices, `v11_D_pb_{ctx}_nb50_cd4w05.npy`, a new build dir).
- `configs/datasets.yaml`: add the CD4 entry (currently missing) once the licence is verified.

Opt-in edits on the branch (default = no-op, parent unchanged):
- `scripts/build_vcc_submission_v11_topline.py`: env `V11_EXTRA_SOURCE=cd4`, `V11_EXTRA_SOURCE_WEIGHT=0.5`
  (unset → CD4 never enters the `sources` dict → the parent's code path is untouched).
- pb nb50 step: take the input tag as a parameter (today it is hard-coded to the parent's tag).

## 2. CD4 coverage (VCC 300 targets)

| source of the numbers | criterion | targets |
|---|---|---|
| DE table obs (Rest) | present | 283 |
| | on-target significant & not low_target_gex & not distal_offtarget, n_cells ≥ 20 | **240** |
| pseudobulk obs (Rest) | keep_for_DE rows, pooled n_cells ≥ 20 | 283 (median 510 cells, min ≥ 40) |
| any condition | QC pass & n_cells ≥ 20 | 265 |

Not present in Rest: 17 targets (T-cell-unexpressed, e.g. ABCD1, EEF1A2, EPHB2, KIF21B, NICN1).
Of the 29 targets K562 does not cover, CD4 covers 15 with QC pass.
33 panel targets carry the authors' `neighboring_gene_KD` flag (kept: it is real CRISPRi biology).

## 3. Gene mapping

- CD4 readout genes: 10,282 (unique Ensembl ids, 0 duplicate symbols). 10,111 (98.3%) map to an official
  symbol, all 10,111 uniquely (0 official Ensembl ids with two symbols).
- Official 18,533 genes measured by CD4: 10,111 (**54.6%**); the rest are absent (masked, never zero-filled).
- NaN / Inf in the stored delta for panel targets (measured entries): 0 / 0.
- For comparison: K562 GWPS measures 7,541 / 18,102 canonical genes (41.7%); Orion measures nearly all.

## 4. Expected effect on the pb D matrix

How the vote treats a 0.5-weight source (`combine_vote_agreement_shrink`, weights normalised to 3:1:1:0.5):
- **Sign:** K562's 3 outweighs HCT116 + HEK293T + CD4 (2.5), so **CD4 can never flip a gene where K562 has a
  value**. It decides the sign only where K562 is 0 (genes K562 does not measure, and the 29 targets it does not
  cover) **and** HCT116/HEK293T disagree (a 1-vs-1 tie that today gives 0).
- **Magnitude:** where CD4 covers a gene it enters the average if it agrees, or dilutes it (denominator) if not;
  it can also lift a gene from 1 to 2 agreeing sources, so the 0.5 agreement shrink no longer applies there.
- **Per-target norm:** restored afterwards (norm target = 1.15 × the CPM-side norm), so CD4 changes **direction
  only**, not how large each target is.
- **Direction of CD4 vs the parent's pb rows** (240 QC-pass targets, official axis, own gene excluded):
  raw cosine median 0.011, across-target-centered 0.005 in every context — CD4 is nearly orthogonal to what we
  predict now (as K562 vs Orion is, 0.002).
- **Size proxy** (CD4 rescaled to the parent row norm, mixed at its vote share — crude, ignores the sign rule,
  anti_share, ctrl-cov, z-ramp and clip): relative change median 0.128 for 3-source targets (n=225), 0.282 for the
  15 K562-missing ones; whole matrix ≈ 0.143. The real value needs the pb D build (~3 h). Because of the sign rule
  above, the real change is likely smaller than this proxy for 3-source targets.

## 5. Gates

| gate | status | evidence |
|---|---|---|
| QC pass & n_cells ≥ 20 targets ≥ 200 | **PASS** | 240 (DE-table QC) / 283 (pseudobulk keep_for_DE) |
| official 18,533 genes ≥ 95% uniquely mapped | **needs a decision** | CD4 genes → official: 98.3% unique (pass if this is the meaning). Official axis measured: 54.6% (fail if this is the meaning; K562 would fail it too, 41.7%) |
| duplicate symbols / NaN / Inf = 0 | **PASS** | 0 / 0 / 0 |
| pb D change 2–25% of parent norm | **not measurable yet** | proxy 14% overall (inside), 28% for 15 K562-missing targets (outside); real value needs the ~3 h D build |
| CPM D hash = parent | **PASS by construction** | CPM files are not regenerated; parent sha256s in the baseline inventory |
| local PDS ≥ parent | **FAIL on existing evidence** | 2026-09-27 harness, pb-only CD4 at weight 1.0: Jurkat +0.0013, **RPE1 −0.0256**. Not re-measured at 0.5 with the matched prep (needs harness renders) |
| B/claim 0.94–0.96 after retune | not applicable before render | the retune rule hits it by construction (previous builds: within 0.15%) |
| no broad degradation in source-only / LOCO | **borderline** | 2026-09-11 source sweep (equal weight, raw delta): PDS up on both lines (+0.013 / +0.010) but sign accuracy down on both, JAC down on both, overall harness score down on Jurkat, flat on RPE1 |
| stop: preprocessing differs from the other sources | **avoidable** | the DE table (log_fc/lfcSE) would need different processing → stop. The S3 pseudobulk file (counts, total_counts, n_cells, keep flags, NTC rows) allows the identical CPM + pseudocount prep; only ~0.83 GB of rows (1,075 ranges) need to be read, no 41.5 GB download |
| stop: peak RSS > 22 GB | PASS (estimate) | D builder ~13 GB measured; CD4 adds ~0.1 GB; selective read ≈ 1 GB |
| stop: parent file modified | PASS | none written |
| stop: > 1 config value changes | PASS | one weight; m retune is deterministic |
| licence | **needs verification** | dataset notes say MIT; not in `configs/datasets.yaml`; S3 README states no licence |

## 6. Proceed to the heavy steps?

**Not now.** One gate fails on the evidence we already have (local PDS: RPE1 −0.026 at weight 1.0), two need a
decision (gene-mapping reading, licence), and the decisive D-change gate can only be measured by the heavy build.

My reading of the expected value: with weights 3:1:1:0.5 CD4 cannot change any sign K562 already sets and only
re-orients genes in ties and the 15 K562-missing targets; its direction is nearly orthogonal to ours. A
+0.0024 Overall gain (the adoption line, 0.1510) is unlikely; the prediction in `plan.yaml` is 0.1478–0.1494.

If you want to continue, the cheapest next steps, in order (none is heavy):
1. Decide the gene-mapping gate's meaning and confirm the licence (then register CD4 in `configs/datasets.yaml`).
2. Fetch the 0.83 GB pseudobulk subset and run the matched prep (CPM + pc 3e5) — light, ~1–2 h network.
3. Re-measure local PDS at weight 0.5 with the matched prep on the Jurkat/RPE1 harness. If RPE1 still drops
   below the parent, stop here (per the stop rule); only if it does not, run the ~3 h pb D build and measure
   the real D change.
