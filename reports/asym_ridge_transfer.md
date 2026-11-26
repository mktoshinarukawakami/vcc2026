# Asymmetric K562-GWPS → Orion ridge transfer — rejected before the full harness (2026-09-11)

## Design (per user, corrected form of the rejected bidirectional Orion↔Orion ridge)

K562-GWPS as DONOR ONLY (genome-wide, deep); Orion HCT116/HEK293T as RECIPIENTS
ONLY. Fit `W(K562→HCT116)` and `W(K562→HEK293T)` (rank-128 reduced-rank ridge
in a shared k_proj=1024 PCA subspace, per `bidirectional_ridge_transfer.py`),
on the ~9,050 shared non-panel targets each. Blend each Orion line's panel row
with its K562-predicted value at weight w; K562's own panel rows untouched.
Also: `anti_share` (shared-component removal) restored to λ=0.5.

## Pre-harness diagnostic — the premise doesn't hold for this data

Before spending a full render+score cycle on the (broken) w=0.5 config, the
in-flight held-out R² came back pathological (`-2.0`), so I stopped and
diagnosed with `scripts/ridge_scale_diag` (ad hoc, not committed):

| test | held-out R² (K562→HCT116) | note |
|---|---|---|
| raw joint-SVD (current impl) | **−2.878** | lam=205 (CV-picked) |
| row-L2-normalised (fix scale mismatch) | **−3.072** | worse, not better |
| global-scale-matched | **−3.726** | worse still |
| **control: HCT116↔HEK293T** (same tech, same pipeline) | **+0.144** | row-norm ratio 1.00 |

Row-norm A(K562)=19.8 vs B(HCT116)=324.7 — a ~16× scale mismatch exists, but
**normalizing it away makes the fit worse, not better** — ruling out scale as
the cause. The control pair (Orion↔Orion, same codepath, same rank/k_proj)
gives a **positive** R², confirming the method itself is not broken.

**Same-target cosine, K562-GWPS vs Orion HCT116 (n=300 shared targets,
un-projected 18,102-dim raw delta): mean 0.0036, median 0.0041 — essentially
zero.** A gene knocked down in K562-GWPS and the SAME gene knocked down in
Orion HCT116 show no detectable linear relationship in their downstream
response vectors, at this rank or below.

## Conclusion

**This is not an implementation bug — it's an empirical negative specific to
our K562-GWPS source.** A rank-128 ridge (in any of 3 scale treatments)
generalizes *worse than predicting the training mean* when mapping our
K562-GWPS-bulk-reconstruction to Orion. The likely cause: our K562-GWPS source
is a reconstruction from a 374MB **condition-level QC summary bulk** table
(`K562_gwps_raw_bulk_01.h5ad`), not the full 65.8GB raw single-cell screen —
if the external memo's "K562 genome-wide screen" is the full-fidelity data (or
a different preprocessing), the signal that made their asymmetric-donor design
work may simply not survive our bulk-reconstruction path.

**Did not run the full render/score** — the premise (a usable K562→Orion map)
failed before that, and blending garbage predictions in at any weight can only
hurt. `anti_share=0.5` alone (w=0.0, no ridge) was measured as a side effect:
Jurkat avg 0.1717 vs the no-antishare baseline 0.1740 (−0.0023) — roughly
neutral, not adopted on its own either.

**Recommendation: do not pursue K562-GWPS-as-donor ridge transfer against our
current K562-GWPS-bulk source.** If a full-fidelity K562-GWPS single-cell
source becomes available (or GSE314342's own genome-wide K562 comparison
table, which they built specifically for cross-dataset checks, is worth a
look instead), the design is worth retrying with that data.
