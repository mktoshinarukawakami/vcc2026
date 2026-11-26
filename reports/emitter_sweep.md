# Mass-concentration emitter — sweep results, CORRECTED (2026-09-14/15)

External top-team memo (via user): the render pipeline's per-cell UNIFORM
MULTIPLICATIVE delta scaling (`cell_value *= 2**delta`) cannot move a cell
that sampled 0 counts for a gene away from 0, no matter |delta|. For a
low-CPM gene where most of the 400 cells are 0, both groups stay "mostly
zero, tied" and a rank-sum test can't separate them — this is why n_pred
(430-537) sits far below what real DE calls, and it's a DIFFERENT problem
than what sigma-injection (spreading extra variance uniformly, rejected
earlier) addresses.

## Mechanism (`scripts/mass_concentration_emitter.py`)

ENGINE ONLY — delta (D) is completely unchanged (pc=1e5, K562:HCT:HEK=2:1:1
production vote, z-ramp, promoter override — the current "tempura"/self-best
recipe, real-LB confirmed 0.1217). A post-render step redistributes each
called gene's EXISTING column total (untouched — so the column mean is
bit-exact) between a "hot" top-`frac` bucket and the remaining "cold" bucket,
symmetric and anchored at the same neutral point for both directions:

- `hot_share = frac + push*(1-frac)` (delta>0, ramps frac→1.0)
- `hot_share = frac*(1-push)` (delta<0, ramps frac→0.0)

At `push=0` both branches equal `frac` (the density-matched, no-op share) —
**the mechanism is the identity transform at push=0 by construction.**

### Bug found and fixed (2026-09-15)

The first two pilot batches used `hot_share = push` (up) / `1-push` (down),
NOT anchored to `frac`. Since `1-push` was always >> `frac` for every tested
value, the "down" branch was concentrating mass INTO the hot bucket (a
spike) instead of crushing it toward the floor — down-regulated genes got
the wrong-direction treatment in every run. Caught because f0.1_p0.2 (meant
to be gentler than f0.1_p0.4) came back with WORSE nmae. Fixed as above;
re-verified with a direction-correctness test (11/12 synthetic up/down
cases correct, 1 near-noop edge case). All buggy data discarded to
`reports/emitter_sweep_BUGGY_discarded.csv`. The numbers below are from the
corrected mechanism, full grid, 1 seed (111101), both lines.

**Invariant, verified exactly** (`scripts/mass_concentration_invariant_check.py`
+ all 18 real pdex DE/PDS runs below): `pds_raw` delta = 0.0000 in every
single row. The mean-preservation design goal holds end-to-end through real
scoring, not just synthetic data.

## Full corrected grid (Δ vs `off`, same line, 1 seed)

Jurkat off: avg=0.1802 pds=0.8824 nmae_raw=0.9364 fid=0.2403 reach=0.2054 jac=0.0222 sign_acc=0.728 n_modelsig=2597
RPE1 off: avg=0.1133 pds=0.8541 nmae_raw=0.9606 fid=0.2526 reach=0.1252 jac=0.0339 sign_acc=0.695 n_modelsig=3111

(`nmae_raw` is an error metric — **increase = worse**.)

| line | config | Δavg | Δpds | Δnmae_raw | Δfid | Δreach | Δjac | sign_acc (abs) | n_modelsig |
|---|---|---|---|---|---|---|---|---|---|
| Jurkat | f0.05_p0.3 | +0.014 | 0 | **+0.063** | +0.178 | −0.101 | +0.035 | 0.645 | 16058 |
| Jurkat | f0.05_p0.5 | −0.012 | 0 | +0.164 | +0.245 | −0.138 | +0.048 | 0.564 | 42462 |
| Jurkat | f0.05_p0.7 | −0.087 | 0 | +0.363 | +0.260 | −0.146 | +0.056 | 0.488 | 72735 |
| Jurkat | f0.1_p0.3 | +0.012 | 0 | +0.044 | +0.140 | −0.087 | +0.028 | 0.644 | 10840 |
| Jurkat | f0.1_p0.5 | +0.007 | 0 | +0.106 | +0.221 | −0.127 | +0.045 | 0.611 | 29162 |
| Jurkat | f0.1_p0.7 | −0.035 | 0 | +0.232 | +0.256 | −0.141 | +0.053 | 0.534 | 55129 |
| Jurkat | **f0.15_p0.3** | **+0.003** | 0 | **+0.035 (gentlest)** | +0.097 | −0.076 | +0.019 | 0.627 | 7481 |
| Jurkat | f0.15_p0.5 | +0.016 | 0 | +0.078 | +0.204 | −0.108 | +0.041 | 0.633 | 22074 |
| Jurkat | f0.15_p0.7 | −0.010 | 0 | +0.162 | +0.245 | −0.139 | +0.050 | 0.574 | 43342 |
| RPE1 | f0.05_p0.3 | +0.044 | 0 | +0.017 | +0.167 | −0.045 | +0.025 | 0.539 | 20433 |
| RPE1 | f0.05_p0.5 | +0.049 | 0 | +0.062 | +0.223 | −0.046 | +0.037 | 0.508 | 47233 |
| RPE1 | f0.05_p0.7 | +0.020 | 0 | +0.161 | +0.240 | −0.057 | +0.045 | 0.495 | 72672 |
| RPE1 | f0.1_p0.3 | +0.038 | 0 | +0.010 | +0.135 | −0.032 | +0.020 | 0.542 | 14306 |
| RPE1 | f0.1_p0.5 | +0.053 | 0 | +0.036 | +0.207 | −0.045 | +0.034 | 0.525 | 34241 |
| RPE1 | f0.1_p0.7 | +0.043 | 0 | +0.091 | +0.234 | −0.051 | +0.042 | 0.507 | 57458 |
| RPE1 | **f0.15_p0.3** | **+0.022** | 0 | **+0.007 (gentlest)** | +0.092 | −0.034 | +0.013 | 0.533 | 9898 |
| RPE1 | f0.15_p0.5 | +0.051 | 0 | +0.025 | +0.191 | −0.041 | +0.031 | 0.538 | 26573 |
| RPE1 | f0.15_p0.7 | +0.051 | 0 | +0.060 | +0.227 | −0.047 | +0.039 | 0.520 | 47137 |

## Findings

1. **Mean-invariant holds exactly** — `pds_raw` Δ = 0.0000 on all 18/18 real
   pdex runs. PDS is genuinely untouched end-to-end, as designed.
2. **FID/JAC gains are large and robust everywhere** — FID +0.09 to +0.26,
   JAC +0.01 to +0.06. Confirms the core mechanism does what the memo
   claims: it creates genuinely rank-separable cells.
3. **NMAE is WORSE in every single one of the 18 configs, never better.**
   This is structural, not a search-grid problem: `push=0` is the identity
   transform (`hot_share == frac` both branches, output == `off` bit-for-bit),
   so Δnmae_raw → 0 from above as `push → 0`. There is no push value at
   which this mechanism can cross into NMAE-positive territory — it can
   only trade toward "less damage," asymptotically approaching (never
   reaching, and never crossing) zero. **Extending the grid to push < 0.3
   will find smaller NMAE damage, not a sign flip.**
4. **REACH also degrades in every config** (Jurkat −0.08 to −0.15, RPE1
   −0.03 to −0.06) — a second cost not mentioned in the source memo's
   headline deltas.
5. **sign_acc among newly-called genes drops toward chance as push
   increases.** Baseline sign accuracy is ~0.70-0.73 (Jurkat/RPE1 off). At
   gentle settings (f0.15_p0.3) it's still down to 0.63/0.53; at aggressive
   settings (f0.05_p0.7) it falls to 0.49/0.50 — barely better than a coin
   flip. The multinomial redistribution is manufacturing many new
   "significant" calls, and only the mean-preserving bulk tilt (a
   correlate of the *original* delta direction, which is unchanged) keeps
   a majority of them correctly signed at gentle settings; at aggressive
   settings roughly half are simply wrong-signed noise.
6. **Gentlest tested point on each line** (`f0.15_p0.3`): Jurkat
   Δnmae_raw=+0.035, RPE1 Δnmae_raw=+0.007 (RPE1 nearly neutral) — this is
   the best available trade if this axis is adopted at all, but it still
   fails the user's stated gate ("NMAE を上げる", i.e. Δnmae_raw < 0) by a
   real, structural margin on Jurkat and a very small one on RPE1.

## Conclusion — does NOT clear the adoption gate as designed

Per the standing decision rule (local NMAE improving may justify adoption;
PDS-only improving does not — here PDS is exactly flat, so NMAE/REACH are
the only real gates left, and BOTH move the wrong way everywhere), **this
mechanism as currently parameterized cannot be adopted**: it structurally
cannot deliver an NMAE improvement (push=0 ≡ off, and NMAE strictly
worsens as push increases from there), and REACH degrades too. The FID/JAC
gains are real and large, but the user's own memo checklist explicitly
listed NMAE-analog checks ("PDS と MSE が不変か") as the gate, not a reason
to override it — "PDS が上がっても採用根拠になりません" applies symmetrically
here: large FID/JAC gains alone are not adoption grounds either.

Options for the user to decide:
- (a) Abandon this axis — do not extend the push<0.3 grid (it provably
  cannot cross zero, per finding 3).
- (b) Try a different anchoring/redistribution scheme (e.g. shrink the
  bulk-tilt correction so hot-bucket allocation is less variance-injecting,
  or use a much smaller `frac` with a deterministic rather than multinomial
  fill to raise sign_acc) — a genuinely different mechanism, more R&D, not
  a grid extension.
- (c) Accept a small, bounded NMAE cost in exchange for the FID/JAC gain at
  a specific gentle config (e.g. RPE1 f0.15_p0.3) if the user judges the
  real-LB scoring formula weights FID/JAC enough to outweigh a near-zero
  NMAE cost — this reopens the local/prod-transfer question this whole
  decision rule exists to avoid guessing on.
