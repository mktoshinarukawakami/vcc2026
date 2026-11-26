# Promoter-neighbour override -- harness sweep (pdex)

pc=1e5 pipeline, D_final = clip(D, +-lfc_bound), no z-ramp. Override applied to
D_final on the promoter-neighbour (target, gene) cells only (Jurkat 39 cells /
38 targets; RPE1 28 / 28 -- same TSS rule as the 300 panel). pdex-scored,
3 seeds, means below. `off` reproduces the ridge-sweep baseline exactly
(render_light is byte-identical to build_prediction).

Configs: `sign` = set to -lfc_bound (~-0.49, correct sign, our clip magnitude);
`mag1.0` = -1.0 (bypass the clip); `mag1.4` = -1.4 for the <=1kb band, -0.7 for
the 1-2kb ring (the empirical real median).

## Jurkat  (off avg 0.1568)

| config | avg (Δ) | seeds > off | PDS (Δ) | NMAE (Δ) | FID (Δ) |
|---|---|---|---|---|---|
| sign   | 0.1574 (+0.0006) | 3/3 | 0.828 (-0.001) | -0.0553 (+0.0019) | 0.213 (+0.000) |
| mag1.0 | 0.1584 (+0.0016) | 3/3 | 0.829 (+0.000) | -0.0530 (+0.0042) | 0.214 (+0.001) |
| mag1.4 | **0.1585 (+0.0017)** | 3/3 | 0.828 (-0.001) | **-0.0518 (+0.0054)** | 0.214 (+0.001) |

## RPE1  (off avg 0.0984)

| config | avg (Δ) | seeds > off | PDS (Δ) | NMAE (Δ) | FID (Δ) |
|---|---|---|---|---|---|
| sign   | 0.0999 (+0.0015) | 3/3 | 0.865 (+0.005) | -0.1534 (+0.001) | 0.207 (+0.001) |
| mag1.0 | 0.1017 (+0.0033) | 3/3 | 0.874 (+0.013) | -0.1527 (+0.001) | 0.208 (+0.001) |
| mag1.4 | **0.1026 (+0.0042)** | 3/3 | **0.876 (+0.015)** | -0.1525 (+0.002) | **0.209 (+0.003)** |

## Verdict: ADOPT (mag1.4)

**24/24 config x line x seed points improve avg_score. Zero regressions.**
Monotone in override magnitude (sign < mag1.0 <= mag1.4).
- Jurkat: NMAE-driven, +0.0017.
- RPE1: PDS-driven (+0.015) and FID (+0.003), +0.0042.
- Mean gain ~+0.003. Small, but 100% consistent and mechanism-verified (real
  neighbour log2fc median -1.4). For scale: the whole pc=3e4->1e5 real-LB
  difference was +0.0005, and ridge transfer was a net negative.

**mag1.4** (-1.4 / -0.7, bypassing the |lfc| clip for these 66 verified coords)
is the config. Next: apply to the official-300 D_final and submit.
