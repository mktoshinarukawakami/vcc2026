# h1_transfer_verification -- recovered results (2026-08-28, salvage pass)

`scripts/h1_transfer_verification.py` computed these (kappa sweep 0.05/0.1/0.15/0.2)
but was interrupted before writing its own `reports/h1_transfer_verification.md`
(the script's `REPORT_PATH` target was never reached -- only the raw cell-eval2
`agg_results.csv` per condition survived in
`data/interim/h1_transfer_verification/kappa_*/`). Recovered here verbatim
before that directory was deleted for disk space (see chat: disk hit 247G/247G).
100 perturbations per condition; single run each (no seed replication visible
in these files, so no std-across-seeds here -- only the per-condition
distribution stats cell-eval2 itself reports).

| kappa | pds_cosine mean | pds_cosine median | de_wilcoxon_lfc_nmae mean | fidelity_yield mean | reach mean | sig_jaccard mean |
|---|---|---|---|---|---|---|
| 0.05 | 0.5154 | 0.5455 | 1.0609 | 0.4675 | 0.1593 | 0.0313 |
| 0.10 | 0.5280 | 0.5455 | 1.1997 | 0.4724 | 0.1918 | 0.0335 |
| 0.15 | 0.5167 | 0.5657 | 1.3459 | 0.4743 | 0.1362 | 0.0347 |
| 0.20 | 0.5037 | 0.5202 | 1.4611 | 0.4733 | 0.1580 | 0.0358 |

Context (per script docstring, not re-derived here): this was an H1-line
transfer-signal verification, kappa sweep, pre-dating the no-Poisson /
z-branch / decomposition work. pds_cosine sits near coinflip (~0.50-0.53)
across all four kappa values with no clear trend; NMAE degrades monotonically
with kappa (1.06 -> 1.46) as expected for an unshrunk-magnitude sweep. Superseded
by all later kappa/shrinkage work in [[vcc2026_sign_accuracy_investigation]];
kept here only as a salvage record, not as an active reference point.
