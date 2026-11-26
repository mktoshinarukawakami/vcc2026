# Bidirectional ridge-transfer blend -- full harness sweep (pdex)

pc=1e5, shrink 0.6, clip x1.0, k_proj 512, rank 128. Blend:
`delta_line <- (1-w)*delta_line + w * map_{other->line}(delta_other)`, panel
targets excluded from the map fit. Scored with **pdex** against pdex-rebuilt
bundles (NOT comparable to older scanpy sweeps). 3 seeds, mean shown.
Substrate: pc=1e5 pipeline WITHOUT z-ramp (`D_final = clip(D, +-lfc_bound)`);
avg_score here is the from_replicate scaled aggregate on the essential-gene
harness panel.

## Jurkat (rank 128, 162 panel targets blended)

| w | avg_score | PDS | FID_raw | NMAE (scaled) |
|---|---|---|---|---|
| 0.0  | **0.1568** | 0.829 | 0.213 | -0.057 |
| 0.25 | 0.1535     | 0.836 | 0.196 | -0.067 |
| 0.5  | 0.1437     | 0.838 | 0.176 | -0.081 |
| 0.75 | 0.1294     | 0.842 | 0.097 | -0.095 |

## RPE1 (rank 128, 156 panel targets blended)  -- 3-seed means

| w | avg_score | PDS | FID_raw | NMAE |
|---|---|---|---|---|
| 0.0  | **0.0984** | 0.861 | 0.207 | -0.154 |
| 0.25 | 0.0890     | 0.854 | 0.184 | -0.160 |
| 0.5  | 0.0776     | 0.864 | 0.138 | -0.166 |
| 0.75 | 0.0627     | 0.841 | 0.079 | -0.172 |

## Verdict: REJECT

**avg_score falls monotonically with w on BOTH lines. No interior optimum.**

- **Jurkat**: avg -0.027 by w=0.75. PDS +0.013 total but it PLATEAUS by
  w~0.25 -- the discrimination gain the blend is meant to deliver is small and
  caps early. FID collapses 0.213->0.097. NMAE monotone worse.
- **RPE1**: avg -0.036 by w=0.75 (monotone: .098/.089/.078/.063). **PDS flat
  to slightly negative** (.861/.854/.864/.841) -- no discrimination gain at all
  on this line. FID collapses 0.207->0.079. NMAE monotone worse.

The external memo's +0.0059-0.0080 avg_score gain does NOT reproduce. The
PDS-proxy cosine drop (`ridge_pds_cosine_check.md`, 0.056->0.045 at w=0.5) was
real, but it reflects the blend AVERAGING AWAY per-gene DE-magnitude
information (which FID/REACH/NMAE read) rather than removing useful noise. Our
pipeline already carries two denoisers doing the ridge map's job -- donor-SVD-4
per source, and absolute pc=1e5 reference shrinkage -- so the marginal noise
reduction is ~redundant on the PDS side while the magnitude-blurring cost lands
fully on FID/NMAE. The memo's pipeline presumably lacked those, so their PDS
gain was larger and uncosted.

**Not adopted.** `scripts/bidirectional_ridge_transfer.py` kept for reference;
not wired into any submission path. rank 64/256 not swept (cannot rescue a
monotone-losing w -- the R^2 was already flat across rank: 0.23/0.34).

## Byproduct kept: pdex harness scoring

`.venv-ce/` (isolated cell-eval2 + pdex + numpy 2.4). ~8 targets/s vs scanpy's
~0.15. Both eval bundles rebuilt with pdex; scanpy originals at
`bundle_scanpy/`. Wired via `CELLEVAL2_CMD` env override in
`build_evaluation_bundle.run_cli`. Future harness sweeps should use it.
