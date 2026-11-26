# 3-source coverage on the OFFICIAL 300-target VCC2026 panel (`data/external/vcc_2026_controls/pert_counts.csv`)

Measured directly (symbol -> Ensembl via `load_symbol_to_ensembl_reference()`, then
membership in each source's `kd_quality in {pass,fail}` target set), 2026-08-28.

| source | targets covered / 300 |
|---|---|
| orion HCT116 | 300 / 300 |
| orion HEK293T | 300 / 300 |
| replogle K562 | **0 / 300** |
| ANY of 3 | 300 / 300 (fully covered by HCT116/HEK293T alone) |

**This does not match the memo's claimed ~267/300 (K562) with 1/300 falling back
to the panel mean.** Root cause, confirmed:

1. Our `replogle` ingestion currently holds **only the K562 *essential* screen**
   (`data/raw/replogle/k562_essential_control_de.h5ad`, 2,058 targets — see
   `docs/dataset_notes/replogle.md`). The K562 **genome-wide (GW)** portion that
   CLAUDE.md's dataset table lists (`replogle: K562 (GW + Ess)`) has not been
   downloaded/ingested. A genome-wide screen (like orion) would cover ~300/300
   trivially, the way HCT116/HEK293T do here.
2. Independent of (1), the official 300-gene panel appears to have been chosen
   from **non-essential, perturbable genes** (plausible by challenge design —
   an essential-gene knockdown panel would kill cells before the day-7 readout).
   The K562 *essential* screen targets are close to disjoint from that set by
   construction, so even a complete Ess-only ingestion would likely stay near 0.

**Conclusion: with the data currently ingested, the memo's 3-source design
cannot be reproduced on the real 300-target submission panel — K562 contributes
no coverage there at all**, contradicting the ~267/300 (or memo-4's 299/300)
figure. Per CLAUDE.md rule R2 (log missing coverage, never silently substitute)
and the "human judgment required" list (data access mismatch vs. registry),
this should be flagged rather than worked around: getting K562 GW ingested is a
separate, larger task (new download), not something to patch inside this
experiment.

## Local harness panels (Jurkat / RPE-1 proxy, NOT the official 300)

The requested harness (`data/interim/eval_bundle_v2/{Jurkat,RPE1}/real.h5ad`)
uses its own ~184/185-target panel, drawn from datasets that ARE
essential-gene-heavy (nadig Jurkat essential, replogle RPE1 essential), so K562
coverage there is much healthier and the harness experiments below are NOT
blocked by the above:

| source | Jurkat (184 targets) | RPE1 (185 targets, pending) |
|---|---|---|
| orion HCT116 | 162 | see run log |
| orion HEK293T | 162 | see run log |
| replogle K562 | 135 | see run log |
| ANY of 3 | 165 | see run log |
| fallback (no source at all) | 19 | see run log |

All harness numbers below (the step ladder and parameter sweep) are measured
on this local proxy panel, per the user's explicit instruction to validate via
the harness. They are informative about the backbone's *mechanism* but the
absolute PDS values are **not on the same scale as the real leaderboard's
0.542 -> 0.82 target** (different panel, different scoring population) — see
[[vcc2026_local_scoring_caveats]]. Only a real submission on the official panel
would be comparable to 0.542/0.82, and per above, K562 cannot currently
contribute to that panel.
