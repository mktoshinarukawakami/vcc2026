"""Standalone re-run of part (c) only (the KeyError fix: 'orion_HCT116' not
'HCT116'), reusing the already-saved GWPS delta parquet instead of redoing
part (a)/(b)'s work. Appends its output to reports/gwps_raw_audit_and_replicate_check.md.

CLI: uv run --no-sync python scripts/gwps_part_c_only.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
from vcc2026.harmonize.genes import resolve_active_axis  # noqa: E402
import renderer_pds_topline as rpt  # noqa: E402
from gwps_raw_audit_and_replicate_check import (  # noqa: E402
    GWPS_DELTA_PARQUET, OUT_MD, centered_cosine, raw_cosine, quartile_report,
)


def main() -> None:
    lines = []
    axis = resolve_active_axis()
    gene_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}
    genes = axis.ensembl_ids
    delta_df = pd.read_parquet(GWPS_DELTA_PARQUET).set_index("target_gene")

    def log(s):
        print(s, flush=True)
        lines.append(s)

    log("\n## (c) Orion concordance, centered + quartiled (extends the 2026-09-11 ~0.0036 finding)\n")
    all_gwps_targets = list(delta_df.index)
    srcs = rpt.load_sources(["orion_HCT116"], all_gwps_targets, genes, gene_pos, pseudo_count=1e5)
    hct_by_t = srcs["orion_HCT116"]
    shared = sorted(set(hct_by_t) & set(delta_df.index))
    log(f"Shared targets (GWPS-bulk AND Orion HCT116, dataset-wide): {len(shared)}")

    gwps_mat = np.stack([np.asarray(delta_df.loc[t, "delta"], dtype=np.float64) for t in shared])
    hct_mat = np.stack([hct_by_t[t] for t in shared])

    mean_gwps = gwps_mat.mean(axis=0)
    mean_hct = hct_mat.mean(axis=0)
    raw_cos = np.array([raw_cosine(gwps_mat[i], hct_mat[i]) for i in range(len(shared))])
    cen_cos = np.array([centered_cosine(gwps_mat[i], hct_mat[i], mean_gwps, mean_hct) for i in range(len(shared))])
    gwps_norm = np.linalg.norm(gwps_mat, axis=1)
    hct_norm = np.linalg.norm(hct_mat, axis=1)

    log(f"\nOverall (n={len(shared)}): raw cosine median={np.median(raw_cos):.4f} "
        f"(sanity check vs the 2026-09-11 finding of ~0.0036 on a similar/larger shared set), "
        f"centered cosine median={np.median(cen_cos):.4f}")
    quartile_report(lines, "GWPS vs Orion HCT116, quartiled by GWPS-side delta norm", gwps_norm, raw_cos, cen_cos)
    quartile_report(lines, "GWPS vs Orion HCT116, quartiled by Orion-side delta norm", hct_norm, raw_cos, cen_cos)

    both_strong = (gwps_norm >= np.percentile(gwps_norm, 75)) & (hct_norm >= np.percentile(hct_norm, 75))
    med_raw = np.median(raw_cos[both_strong]) if both_strong.any() else float("nan")
    med_cen = np.median(cen_cos[both_strong]) if both_strong.any() else float("nan")
    verdict = ('>=0.3: the 0.0036 finding was mostly weak-target noise dilution' if both_strong.any() and med_cen >= 0.3
               else 'near 0 even here: the near-zero concordance looks like a real SOURCE problem, not noise dilution')
    log(f"\n**Both-strong subset (top quartile on BOTH sides simultaneously), n={int(both_strong.sum())}: "
        f"raw cosine median={med_raw:.4f}, centered cosine median={med_cen:.4f} -- {verdict}**")

    with open(OUT_MD, "a") as f:
        f.write("\n" + "\n".join(lines) + "\n")
    print(f"\nappended to {OUT_MD}", flush=True)


if __name__ == "__main__":
    main()
