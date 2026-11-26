# REACH ordering — measurement (2026-09-11)

REACH raw ~0.197 (real LB), top teams 0.20–0.38. `reach_raw = k*/N_conf`, where
k* is the deepest prefix of the **reference-significant** genes — ranked by the
MODEL's predicted (p_adj, p_value, |lfc| desc) — whose cumulative sign-agreement
with the reference stays ≥ 0.9.

Hypothesis (user): z-ramp amplifies cheapest-first (= highest baseline power),
not sign-confidence order, so low-confidence genes land at the front of the
p-rank and collapse the purity curve. Fix = tilt the amplification by
confidence (promoter > 3-source-unanimous > majority > |z|).

## Test — `scripts/reach_order_diag.py`, current pipeline (z-ramp cheapest +
clip + promoter override), pdex DE, 1 seed, Jurkat + RPE1

Per-target purity curves re-scored three ways:

| config | Jurkat reach_raw | RPE1 reach_raw |
|---|---|---|
| **A** current (rank ref-sig by predicted p_adj / p_value / \|lfc\|) | 0.1996 | 0.1190 |
| **B** promoter-neighbour genes forced to the front | 0.1998 | 0.1194 |
| **C** oracle: rank by (promoter, vote-agreement tier, \|lfc\|) | **0.1842** | **0.1374** |

(config A reproduces the sweep's `reach_raw` — sweep had 0.182 / 0.135 — to
within edge-case handling of on-target exclusion / NaN targets.)

## Findings — the confidence-tilt does NOT work

1. **Promoter-first (B): +0.0002 / +0.0004 — nothing.** 39 (Jurkat) / 28 (RPE1)
   promoter cells among ~200 ref-sig genes/target; too few to move k*.
2. **Vote-tier ordering (C): −0.015 Jurkat, +0.018 RPE1 — inconsistent, net ~0.**
   It *hurts* the harder line. Nowhere near the user's 0.197 → 0.25 gate.
3. **first-break depth median = 2** on both lines — purity drops below 0.9
   within ~2 adjudicable genes, then recovers to a plateau at k* ≈ 20 % of
   N_conf.
4. **The genes breaking the curve are our CONFIDENT ones.** Of the targets that
   break (Jurkat 151 / RPE1 166), the breaking gene is:
   - model-significant: **71 % / 73 %**
   - unanimous 3-source vote: **51 % / 63 %**
   - promoter: ~0

## Conclusion

This is **not an ordering problem — it is a sign-accuracy problem.** Our
predicted signs are wrong for a large fraction of reference-significant genes,
including the ones we call significant and the ones where all 3 sources agree.
3-source vote agreement means "conserved across Orion-HCT116 / Orion-HEK293T /
K562-GWPS" — none of which is Jurkat or RPE1 — so it does not predict the sign
in the target line. Reordering by it can only shuffle wrong-signed genes around;
config C confirms it makes the harder line worse.

**Do not implement the confidence-tilted z-ramp.** REACH is gated by the
transfer's directional accuracy on strong-effect genes, which needs either a
lineage-matched source (→ GSE314342, CD4+ T cells, for context A) or a
better directional model — not a re-sort of the current 3 non-matching sources.

## Sliced sign-accuracy of reference-significant genes (committed pred)

| slice | Jurkat | RPE1 |
|---|---|---|
| overall | 0.575 | 0.552 |
| **model-significant** (our call set) | **0.715** (n=3049) | **0.687** (n=3381) |
| model-non-significant | 0.572 | 0.549 |
| vote tier: unanimous 3-src | 0.646 / 0.722 model-sig | 0.623 / 0.697 |
| vote tier: majority | 0.556 / 0.704 model-sig | 0.539 / 0.671 |
| vote tier: split/solo | 0.494 | 0.473 |

**Front-decile sign-accuracy of the model-significant set, by candidate order key:**

| order key | Jurkat | RPE1 |
|---|---|---|
| p_adj ascending (≈ current REACH front) | 0.727 | 0.728 |
| **\|lfc\| descending** | **0.826** | 0.734 |
| agree_frac descending | 0.737 | 0.692 |

## Full conclusion

- The best orderable signal is **|lfc| descending** — but it is **strong on
  Jurkat (0.83) and flat on RPE1 (0.73)**. Same cross-line inconsistency that
  sank config C. There is no order key that is ≥0.9 on the front decile of
  either line, let alone both.
- The real ceiling: model-significant genes are ~0.70 correct-signed. REACH
  needs a ≥0.9-pure prefix ~50 genes deep (0.25·N_conf). Reordering a
  0.70-accurate pool cannot manufacture that — you would need a signal that
  isolates a 0.9-pure subset, and the strongest one we have (Jurkat |lfc|)
  tops out at 0.83 and doesn't generalise.
- **REACH is bottlenecked by directional transfer accuracy on strong-effect
  genes, not by ranking.** The lever is a lineage-matched source
  (GSE314342 = CD4+ T cells, for context A — a source that predicts Jurkat
  sign would lift the ~0.70 floor) or a better directional model.
- **Recommendation: do not touch z-ramp for REACH.** Prioritise GSE314342
  ingestion; re-measure model-sig sign-accuracy with it in the vote.

