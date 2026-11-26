# Mean-of-CPM call-budget gating check: N=600 (2026-09-24)

Production scale, context A DE re-scored against real official control (contexts B/C rendered only, to confirm IPF convergence).

- mean genes kept per target (top-N + promoter force-include): 600.2
- n_pred (context A, median): 7046.5 (target N=600)
- pseudobulk invariance: cosine min=0.999598 median=0.999999
- IPF convergence: contexts A/B/C all rendered without error

**DECISIVE FAIL -- n_pred did NOT drop meaningfully, abandon this line**
