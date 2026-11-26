# v9 (3-source, K562=GWPS-bulk) -- what to check once the real score lands

Set by explicit user instruction before submission, 2026-08-29. Apply these
once `vcc status` returns a terminal score for the v9 entry.

## 1. PDS raw movement vs v7 (0.542)

Harness reference points (3 seeds, both lines, same bare-backbone config):
Jurkat 0.504, RPE-1 0.505 (GWPS-bulk 3-source config). Real leaderboard v7
(whitened, z-branch, single-source orion, kappa=0.01) = **0.542**. Check how
far v9's real PDS moves from 0.542 -- the harness numbers above are NOT
guaranteed to transfer 1:1 (different panel/scale, see
`reports/backbone_ladder_and_mechanism.md`'s caveat), but the harness's OWN
2-source-vs-3-source comparison (`reports/backbone_2src_vs_3src_kappa_contribution.md`)
showed K562 contributes independently of the whitening/z-branch question, so
some positive movement is expected even though v7 and v9 aren't apples-to-apples
configs (v9 dropped whitening/z-branch, added decomposition+3-source).

## 2. NMAE raw degradation vs current production

Harness: NMAE degrades from roughly -0.25 (v7-equivalent baseline range) to
-0.398 (RPE-1) / -0.476 (Jurkat) at this operating point. Expect real NMAE to
degrade meaningfully from whatever v7's real NMAE was -- this is real, not
noise (confirmed via the decomposition-vs-raw mechanism test in
`reports/backbone_ladder_and_mechanism.md`, which roughly halves the blowup
vs no-decomposition but does not eliminate it).

## 3. Does the PDS gain outweigh the NMAE cost?

User's own weighting, set before seeing the real score: **empirical span of
each metric across this session's experiments** -- PDS ranged over ~0.46
(roughly 0.01 to 0.50 across all configs tried), NMAE ranged over ~0.60
(roughly -0.20 to -0.83 across all configs tried, magnitude). By this
span-normalized accounting, **1 raw unit of PDS is worth ~1.3x (0.60/0.46) 1
raw unit of |NMAE|** -- so a real-leaderboard PDS gain of +X should be judged
against an NMAE degradation of up to ~1.3*X before calling it a net loss.
Harness avg_score (which already weights the official metrics, not this ad
hoc span ratio) turned positive on BOTH lines at this operating point, which
is the strongest a priori signal that the real submission should net-improve
-- but avg_score itself uses cell_eval2's official weights, not the 1.3x
figure above; both are worth checking, and if they disagree, avg_score is
the more principled one (matches the actual scoring rubric) while the 1.3x
figure is the user's own quick sanity ratio from this session's empirical
ranges only.

## Where to find the harness reference numbers again

- `reports/backbone_ladder_and_mechanism.md` -- step ladder + the
  decomposition-vs-raw mechanism test (no K562).
- `reports/backbone_2src_vs_3src_kappa_contribution.md` -- 2-source vs
  3-source(essential) vs 3-source(GWPS-bulk), the table these numbers come
  from.
- `reports/vcc_submission_v9_3src_gwps_validation.md` -- the actual
  submitted file's build config and validation.
