"""Donor-SVD-4 removal pre-build report (2026-10-04 user spec, frame B).

Uses the SAME source matrices the production pipeline builds
(build_vcc_submission_v9_3src_gwps.build_3source_deltas, pseudo_count=3e5 as in
fire-oneday-black's D_final), then production's donor_svd(sources, perts, 4) per source.

Reports, per source: the matrix donor_svd acts on (targets x 18533 symbol axis), per-target cosine
between SVD-on and SVD-off deltas (median, p10), and share of Frobenius energy removed by the 4
components. Source-level proxy: the full pb delta also passes through combine_vote/anti_share, so a
D-level number needs a no-SVD D rebuild (production hard-codes DONOR_SVD_K=4, no env switch).
CLI: uv run --no-sync python scripts/donor_svd_removal_report.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference, resolve_active_axis  # noqa: E402
import renderer_pds_topline as rpt  # noqa: E402
from build_vcc_submission_v9_3src_gwps import build_3source_deltas  # noqa: E402

PSEUDO_COUNT = 3e5
import os
K = int(os.environ.get("KSVD", "4"))
CONTROLS_DIR = REPO / "data" / "external" / "vcc_2026_controls"


def main() -> None:
    genes = pd.read_csv(CONTROLS_DIR / "gene_names.csv")["gene_name"].tolist()
    perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()
    sym2ens = load_symbol_to_ensembl_reference()
    axis = resolve_active_axis()
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}
    sources = build_3source_deltas(perts, genes, sym2ens, axis_pos, pseudo_count=PSEUDO_COUNT)
    off = {s: dict(d) for s, d in sources.items()}
    on = rpt.donor_svd({s: dict(d) for s, d in sources.items()}, perts, K)

    lines = ["# Donor SVD-4 removal: source-level pre-build report (2026-10-04)\n",
             "\nProduction (build_vcc_submission_v11_topline.py line 348): "
             "`donor_svd({s: dict(d)}, perts, DONOR_SVD_K=4)` -- per source, on the matrix of that "
             "source's own covered rows among the 300 official perturbations, columns = 18533 official "
             "symbol axis, NOT centered, top-4 right singular vectors projected out.\n"]
    for s in sources:
        tg = [t for t in perts if t in off[s]]
        M = np.stack([off[s][t] for t in tg])
        Mc = np.stack([on[s][t] for t in tg])
        cos = np.array([np.dot(M[i], Mc[i]) / (np.linalg.norm(M[i]) * np.linalg.norm(Mc[i]) + 1e-30)
                        for i in range(len(tg))])
        energy_removed = float(((M - Mc) ** 2).sum() / max((M ** 2).sum(), 1e-30))
        lines.append(f"\n## {s}\n- matrix donor_svd acts on: {len(tg)} targets x {M.shape[1]} genes\n"
                     f"- per-target cosine SVD-on vs SVD-off: median {np.median(cos):.6f}, "
                     f"p10 {np.percentile(cos, 10):.6f}, min {cos.min():.6f}\n"
                     f"- share of Frobenius energy removed by the 4 components: {energy_removed * 100:.2f}%\n")
        print(lines[-1], flush=True)
    out = REPO / "reports" / "donor_svd_removal_report.md"
    out.write_text("\n".join(lines))
    print(f"written {out}", flush=True)


if __name__ == "__main__":
    main()
