# pc sweep — collapse diagnostic (measurement 1) + SE feasibility (measurement 2)

2026-09-09. Supports the decision to push slot A to pc=1e6 (and maybe 3e6).
Context: slot A (pc=3e4, "udon") Overall 0.11142; slot B (pc=1e5, "soba")
Overall 0.11196. MSE raw 2.579 -> 2.238 (production). Question: how far can
pc go before the delta collapses and PDS dies?

## Measurement 1 — mean pairwise cosine among the 300 per-target profiles

`scripts/pc_collapse_cosine.py`. If shrinkage collapses every target toward
the NTC shape, the 300 rows become parallel and cosine -> 1.

Measured on the `v11_D_final_{A,B,C}_<tag>.npy` matrices (post-z-ramp,
post-clip to the ~0.49-0.53 NTC-guide bound — the clip compresses the tails
equally at every pc, so cross-pc comparison is still valid for *structure*).

### delta space (log2FC) — the light one

| config | mean pairwise cos (ctx A / B / C) |
|---|---|
| pc=0   | 0.243 / 0.244 / 0.244 |
| pc=3e4 | 0.164 / 0.160 / 0.161 |
| pc=1e5 | 0.143 / 0.138 / 0.139 |
| pc=1e6 | *(pending build)* |
| pc=3e6 | *(pending)* |

### PDS-bulk space (ntc_bulk_cpm · 2^delta -> CP50K -> log1p) — the one top teams cite

| config | cos(profile) ctx A | cos(profile − ctrl) ctx A |
|---|---|---|
| pc=0   | 0.99782 | 0.09114 |
| pc=3e4 | 0.99855 | 0.06225 |
| pc=1e5 | 0.99872 | 0.05401 |
| pc=1e6 | *(pending)* | *(pending)* |

(B/C same pattern — see script output.)

### verdict so far

**No collapse through pc=1e5 — the opposite.** In BOTH spaces the 300
perturbation *directions* become MORE mutually distinct as pc rises
(pairwise cosine falls monotonically). Shrinkage is removing a shared
sampling-noise component that was making thin Orion pools look alike; what's
left is more target-idiosyncratic. This is consistent with the observed real
PDS gain (0.6046 -> 0.6256, pc=3e4 -> 1e5).

The collapse signal to watch is `cos(profile)` -> 1.0 (full CP50K+log1p
profile converging to control). It is creeping up — 0.99782 -> 0.99872 over
pc=0..1e5 — but slowly, still 3 decimals short of 1. Re-measure at pc=1e6
and pc=3e6: if `cos(profile)` jumps toward 0.9999 or `cos(profile − ctrl)`
reverses and climbs, that is the ceiling.

## Measurement 2 — is a standard error computable? YES.

Three independent handles on the noise:

### (a) harness render-seed SE (n=3 seeds, `reports/pseudocount_shrinkage_sweep.csv`)

Pooled median seed-SE across all config cells:

| metric | median seed-SE | max |
|---|---|---|
| pds_cosine_raw        | 0.0020 | 0.0024 |
| mse_capped_norm_raw   | 0.0001 | 0.0002 |
| nmae_raw              | 0.0005 | 0.0012 |
| fid_raw               | 0.0009 | 0.0016 |
| reach_raw             | 0.0065 | 0.0088 |  ← noisiest by far
| jac_raw               | 0.0007 | 0.0011 |

### (b) LB near-repeat spread (clip 0.85 / 0.95 / 1.0 — near-identical builds)

Overall 0.07917 / 0.07930 / 0.07949 → **sd 0.00016**, range 0.00032. Best
empirical estimate of real-LB Overall noise for an essentially-unchanged
submission.

### (c) applied to slot A vs slot B

ΔOverall = +0.00054 = **3.4× the clip-triplet sd** → the pc=1e5 gain is
probably real but marginal. Component moves, in scaled LB units:

| component | pc=3e4 → pc=1e5 | Δ | vs harness seed-SE |
|---|---|---|---|
| PDS   | +0.6046 → +0.6256 | +0.0210 | ~10× |
| FID   | −0.1266 → −0.1481 | −0.0215 | ~20× |
| NMAE  | +0.0711 → +0.0757 | +0.0046 | ~9× |
| REACH | +0.1312 → +0.1327 | +0.0015 | ~0.2× (noise) |
| JAC   | −0.0118 → −0.0141 | −0.0023 | ~3× |

PDS↑ and FID↓ are both large and real; they nearly cancel in Overall. The
pc axis is trading FID for PDS at roughly 1:1 in Overall terms right now.

### rigorous route (feasible, slightly more than "light")

cell-eval2 emits per-perturbation rows for the DE metrics. Bootstrapping over
the 300 perturbations (or over the A/B/C anchor sub-panels) from a single
submission's per-pert output gives a proper within-submission SE without
re-submitting. Worth doing once on the current self-best to get a real
confidence band on each component.

---

## Precision-shrinkage prerequisite check (2026-09-09)

Candidate: `D <- D / (1 + lam * SE^2)` where SE = the *measurement* SE of the
reference-source log2FC, `SE(g) ~= sqrt(1/(n_pert*mu_g) + 1/(n_ctrl*mu_g))`,
mu_g = mean count / control cell. NOT harness seed variance.
Script: `scripts/precision_se_feasibility.py`.

### Is the same SE already computed elsewhere? YES.

`build_vcc_submission_v4.compute_signals` (line ~106-109) already does exactly
```
mu_g = counts_c / n_ctrl
se   = np.sqrt(1.0/(n_pert*mu_g) + 1.0/(n_ctrl*mu_g))
zg   = np.where(mu_g > 0, d/se, 0.0)
```
to build its |z| stratification signal, and `transfer_hit_rate.compute_signals_ensembl`
mirrors it. Directly reusable. (Caveat: this `se` drops the delta-method
`(1/ln2)^2 ~= 2.08` factor, so it is ~1.44x smaller than a rigorously-scaled
log2FC SE. Irrelevant for lam calibration -- the constant folds into lam --
but the absolute SE numbers below carry that convention.)

### (1) Orion HCT116 / HEK293T -- fully available

- `data/processed/orion/pseudobulk.parquet`: 36,606 rows, 2 NTC rows.
- NTC HCT116/none: n_cells 165,777, ~19,383 UMI/cell.  NTC HEK293T/none:
  n_cells 218,838, ~23,797 UMI/cell.
- 34,764 perturbation rows (kd pass/fail), **every one has a matching NTC row**.
  n_pert: p10 55 / median 173 / p90 402.
- => SE computable for **all** (target, gene).

### (2) K562-GWPS bulk reconstruction -- perturbation side yes, NTC side needs one pass

- `replogle_k562_gwps_bulk_delta.parquet` AND `_shrinkable.parquet` both
  **retain `n_cells` per target** (median 178, p10 70, p90 330). `total_t` too,
  so per-target mean depth = total_t/n_cells is available.
- **NTC**: only `replogle_k562_gwps_bulk_ntc_cpm_axis.npy` (CPM) is persisted --
  no NTC n_cells, no NTC total counts. Two ways forward:
  (a) one pass over the 374 MB source (`gwps_bulk_shrinkage_prep.py` already
      builds `ntc_mask`; add `w_all[ntc_mask].sum()` and the NTC total) -- cheap;
  (b) approximate -- the `1/(n_ctrl*mu)` term is subdominant when n_ctrl is
      large (GWPS NTC pools are thousands of cells). Numbers below use (b) with
      NTC depth = median target depth (11,427 UMI/cell), n_ctrl ~ 1098.

### (3) SE distribution + implied shrink factor

The delta is ~0 off the DE-gated set, so the **DE-gated** row is the operative one.

| source | set | SE p10 | SE median | SE p90 |
|---|---|---|---|---|
| Orion | all (target,gene) | 0.048 | 0.182 | 5.17 |
| Orion | **DE-gated (ctrl CPM>5)** | **0.039** | **0.091** | **0.215** |
| K562-GWPS | all (approx) | 0.059 | 0.131 | 0.249 |

Implied `1/(1+lam*SE^2)` on the operative (gated) sets:

| | lam | p10 factor | median factor | p90 factor | frac<0.9 | frac<0.5 |
|---|---|---|---|---|---|---|
| Orion gated | 1  | 0.956 | 0.992 | 0.999 | 2.9%  | 0.2% |
| Orion gated | 3  | 0.878 | 0.976 | 0.996 | 13.2% | 0.7% |
| Orion gated | 10 | 0.684 | 0.923 | 0.985 | 41.4% | 3.4% |
| K562 gated  | 1  | 0.942 | 0.983 | 0.997 | 3.6%  | 0.1% |
| K562 gated  | 3  | 0.843 | 0.951 | 0.990 | 22.8% | 0.5% |
| K562 gated  | 10 | 0.618 | 0.854 | 0.967 | 64.6% | 4.3% |

### verdict on lam range

**lam=3 is too weak.** On the DE-gated set the median gene barely moves
(factor 0.95-0.98); only the worst-measured ~10-20% drop below 0.9, and
essentially nothing is crushed. Precision shrinkage at lam=3 would be a gentle
nudge on the noisy tail, nowhere near what clip or pc=1e5 does.

- median gated SE (Orion) = 0.091 -> to pull the MEDIAN gated gene to factor
  0.8 needs **lam ~= 30**; to 0.5 needs lam ~= 120.
- p90 gated SE (Orion) = 0.215 -> the noisy tail reaches factor 0.68 at lam=10,
  0.52 at lam=20.

So the **useful lam window is ~10-30**: selectively damps the noisiest
10-40% of gated genes (factor 0.5-0.8) while leaving the well-measured
majority almost untouched (median factor 0.85-0.92 at lam=10). That IS the
same population clip and pc-shrinkage target -- precision shrinkage just
reaches it through the per-gene measurement error instead of a global CPM
threshold. Recommend sweeping lam in {5, 10, 20, 30} if this is pursued,
not lam=3.
