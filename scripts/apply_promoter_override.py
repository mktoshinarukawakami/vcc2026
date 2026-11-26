"""Apply the promoter-neighbour override (mag1.4) to a kept set of v11_D_final
D-matrices and save them under a `_prom`-suffixed tag, ready for
build_v11_resume_render.py. Previously done as an ad hoc inline script for the
"masamichi no memos" submission (2026-09-10) -- this is that step, committed.

66 (target, gene) cells on the official 300 panel: TSS within 1kb of the
target's TSS -> delta = -1.4; within 1-2kb -> -0.7 (bypasses the |lfc| clip
for these verified coordinates -- CRISPRi co-represses shared/bidirectional
promoters, confirmed in real Jurkat/RPE1 DE and the harness; see
reports/promoter_neighbour_override.md, reports/promoter_override_harness.md).

CLI:
  V11_TAG_IN=ratio_r2-1-1_nostruct_shrink0.6_zramp_clip1_pc100000 \
    uv run --no-sync python scripts/apply_promoter_override.py
  -> writes v11_D_final_{A,B,C}_<V11_TAG_IN>_prom.npy
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
INTERIM = REPO / "data" / "interim"
PAIRS_CSV = REPO / "reports" / "promoter_neighbour_pairs.csv"

TAG_IN = os.environ["V11_TAG_IN"]
TAG_OUT = f"{TAG_IN}_prom"


def main() -> None:
    perts = pd.read_csv(REPO / "data" / "external" / "vcc_2026_controls" / "pert_counts.csv")["target_gene"].tolist()
    t_pos = {t: i for i, t in enumerate(perts)}
    pairs = pd.read_csv(PAIRS_CSV)
    print(f"{len(pairs)} promoter-neighbour pairs loaded from {PAIRS_CSV.name}", flush=True)

    # 2026-09-15: gate on real Orion HCT116+HEK293T sign (both < 0), not TSS
    # distance alone -- 19/66 pairs are TSS-distance-only false positives
    # (real Orion sign disagrees), confirmed against an independent K562-GWPS
    # check (gate-pass pairs K562-negative 60% vs gate-fail 35%). See
    # reports/promoter_override_realsign_gate.md. Falls back to applying all
    # pairs unfiltered if the CSV predates the gate column.
    if "orion_gate_pass" in pairs.columns:
        n_before = len(pairs)
        pairs = pairs[pairs["orion_gate_pass"]]
        print(f"orion_gate_pass filter: {len(pairs)}/{n_before} pairs kept "
              f"({n_before - len(pairs)} dropped, real Orion HCT116/HEK293T sign disagreement)", flush=True)

    for ctx in ("A", "B", "C"):
        src = INTERIM / f"v11_D_final_{ctx}_{TAG_IN}.npy"
        D = np.load(src)
        n_ov = 0
        for r in pairs.itertuples(index=False):
            ti = t_pos.get(r.target)
            if ti is None:
                continue
            D[ti, r.gene_idx] = -1.4 if r.dist <= 1000 else -0.7
            n_ov += 1
        dst = INTERIM / f"v11_D_final_{ctx}_{TAG_OUT}.npy"
        np.save(dst, D)
        print(f"[{ctx}] {src.name} -> {dst.name}  ({n_ov} cells overridden, |D| p99={np.percentile(np.abs(D), 99):.4f})",
              flush=True)

    print(f"\nV11_TAG={TAG_OUT}", flush=True)


if __name__ == "__main__":
    main()
