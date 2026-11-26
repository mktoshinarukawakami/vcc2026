"""Audit (2026-10-07): synthetic-bulk transform sanity check for the K562-GWPS source.
Simulates a target with the SAME expected composition as control (no real effect), varying only
the number of cells pooled, through the EXACT real formula from gwps_bulk_shrinkage_prep.py +
pseudocount_shrinkage.py: X = per-cell MEAN raw counts (not sum), cpm = X/UMI_mean*1e6, shrink
toward NTC by an absolute pseudocount, log2 ratio. Checks whether a target with truly zero effect
gets a spuriously large delta norm purely from sampling noise at low cell counts. This is a
transform-consistency check only -- passing it does not prove the real K562 n_cells correlation is
pure noise rather than biology; it only shows whether the pipeline ITSELF manufactures a fake
signal at low n under a true-null input.
"""
from __future__ import annotations
import sys
from pathlib import Path
import numpy as np
REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
from pseudocount_shrinkage import shrink_cpm_toward_control

ntc_cpm_axis = np.load(REPO / "data/interim/replogle_k562_gwps_bulk_ntc_cpm_axis.npy")
nz = ntc_cpm_axis > 0
p = ntc_cpm_axis[nz] / ntc_cpm_axis[nz].sum()  # true per-gene probability (proportional to real NTC composition)
G = p.size
print(f"using real NTC composition over {G} nonzero-CPM genes (of {ntc_cpm_axis.size})", flush=True)

UMI_PER_CELL = 15000.0  # plausible per-cell depth; result is reported, not tuned to a target outcome
N_CELLS_LIST = [13, 30, 74, 150, 290, 1000]
N_REPS = 30
PCS = [1e5, 3e5]

rng = np.random.default_rng(20261007)
for pc in PCS:
    print(f"\n--- pseudo_count = {pc:g} ---", flush=True)
    for n_cells in N_CELLS_LIST:
        norms = []
        gated = []
        for rep in range(N_REPS):
            # each cell's counts: multinomial draw of UMI_PER_CELL reads across G genes at the
            # TRUE control composition p (so the simulated target has NO real effect by construction)
            counts_per_cell = rng.multinomial(int(UMI_PER_CELL), p, size=n_cells)  # (n_cells, G)
            X_mean = counts_per_cell.mean(axis=0)  # per-cell MEAN raw counts, matching the real X semantics
            umi_mean = counts_per_cell.sum(axis=1).mean()
            cpm = X_mean / max(umi_mean, 1.0) * 1e6
            total_t = umi_mean * n_cells  # matches gwps_bulk_shrinkage_prep.py's total_t formula
            ntc_cpm_sub = np.zeros(ntc_cpm_axis.size)
            ntc_cpm_sub[nz] = ntc_cpm_axis[nz]
            cpm_full = np.zeros(ntc_cpm_axis.size)
            cpm_full[nz] = cpm
            cpm_shrunk = shrink_cpm_toward_control(cpm_full, total_t, ntc_cpm_sub, pc)
            delta = np.log2((cpm_shrunk + 1e-9) / (ntc_cpm_sub + 1e-9))
            gate = ntc_cpm_sub >= 5.0
            norms.append(float(np.linalg.norm(delta[gate])))
        print(f"  n_cells={n_cells:5d}: delta-norm (gated) median={np.median(norms):7.3f} "
              f"p10={np.percentile(norms,10):7.3f} p90={np.percentile(norms,90):7.3f} "
              f"(true effect = 0 by construction)", flush=True)
print("\n=== DONE ===", flush=True)
