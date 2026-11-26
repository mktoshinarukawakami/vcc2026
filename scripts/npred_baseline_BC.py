"""fire-oneday-black n_pred baseline, contexts B and C, 60-target sample (2026-10-04)."""
from __future__ import annotations
import sys
from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
from pair_swap_full_build_and_breakdown import run_de, npred_stats, CONTEXT_ROWS  # noqa: E402
CONTROLS = REPO / "data" / "external" / "vcc_2026_controls"
H5AD = (REPO / "data" / "interim" /
        "vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_dualmoment_pbamp0.2_pbanti0.75_pbvoteagree-punchnorm1.15" /
        "prediction_v11_topline.h5ad")
SEED = 20261004
N = 60
genes = pd.read_csv(CONTROLS / "gene_names.csv")["gene_name"].tolist()
perts_all = pd.read_csv(CONTROLS / "pert_counts.csv")["target_gene"].tolist()
rng = np.random.default_rng(SEED)
idx = sorted(rng.choice(300, size=N, replace=False).tolist())
a = ad.read_h5ad(H5AD, backed="r")
out = {}
for ctx in ("B", "C"):
    r0 = CONTEXT_ROWS[ctx][0]
    rows = []
    for i in idx:
        rows.append(a.X[r0 + i * 400: r0 + (i + 1) * 400].tocsr())
    X = sp.vstack(rows, format="csr")
    perts = [perts_all[i] for i in idx]
    ctrl = ad.read_h5ad(CONTROLS / f"context_{ctx}.h5ad").X.tocsr()
    df = run_de(ctrl, X, perts, genes)
    s, stats = npred_stats(df, perts)
    out[ctx] = stats
    print(f"[{ctx}] n_pred (60 targets): {stats}", flush=True)
a.file.close()
(REPO / "reports" / "npred_baseline_BC.md").write_text(
    "# fire-oneday-black n_pred baseline, 60-target sample (B, C)\n\n" +
    "\n".join(f"- {c}: {out[c]}" for c in out) + "\n")
print("=== ALL DONE ===", flush=True)
