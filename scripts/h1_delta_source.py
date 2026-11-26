"""H1 (vcc2025) delta-source loader (2026-09-15, external repo review item 1).

kaipengm2's public repo (LB #82, 0.1546) uses H1_2025 (VCC2025's own H1 hESC
10x Flex data) as a 4th vote source, weighted equal to K562-GWPS
(K562:HCT:HEK:H1 = 2:1:1:2). We already have this dataset ingested
(`data/processed/vcc2025/pseudobulk.parquet`, 150 real targets + NTC, counts
already on the canonical 18102-gene Ensembl axis -- same axis as Orion/K562)
but have never used it as a vote source. Notably it's the only source built
on the SAME assay (10x Flex, Arc's own pipeline) as the actual VCC2026
contexts A/B/C -- Orion and K562-GWPS are both 3' scRNA-seq.

Mirrors `bidirectional_ridge_transfer.load_orion_delta_arrays` exactly (same
pc=1e5 shrink_cpm_toward_control recipe) so it drops into the existing
donor_svd/combine_vote pipeline unchanged.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))


def load_h1_delta_array(pseudo_count: float = 0.0) -> tuple[list[str], np.ndarray]:
    """(ids, D float32 (n,18102)) -- same recipe as load_orion_delta_arrays."""
    import pyarrow.compute as pc
    import pyarrow.parquet as pq
    from pseudocount_shrinkage import shrink_cpm_toward_control

    tb = pq.read_table(REPO / "data" / "processed" / "vcc2025" / "pseudobulk.parquet",
                       columns=["target_gene", "total_umi", "kd_quality", "counts"])
    tg = tb.column("target_gene").to_numpy(zero_copy_only=False)
    umi = tb.column("total_umi").to_numpy(zero_copy_only=False).astype(np.float64)
    kq = tb.column("kd_quality").to_numpy(zero_copy_only=False)
    n = tb.num_rows
    flat = pc.cast(pc.list_flatten(tb.column("counts")), "int32")
    del tb
    counts = flat.to_numpy(zero_copy_only=False).reshape(n, -1)
    del flat
    g = counts.shape[1]

    ntc_i = np.flatnonzero(tg == "non-targeting")[0]
    ntc_cpm = counts[ntc_i].astype(np.float64) / max(umi[ntc_i], 1) * 1e6
    sel = np.flatnonzero((tg != "non-targeting") & np.isin(kq, ("pass", "fail")))
    ids = [str(tg[i]) for i in sel]
    mat = np.empty((len(sel), g), dtype=np.float32)
    for j, i in enumerate(sel):
        cpm_t = counts[i].astype(np.float64) / max(umi[i], 1) * 1e6
        cpm_t = shrink_cpm_toward_control(cpm_t, umi[i], ntc_cpm, pseudo_count)
        mat[j] = np.log2((cpm_t + 1e-9) / (ntc_cpm + 1e-9))
    return (ids, mat)


if __name__ == "__main__":
    import pandas as pd
    ids, D = load_h1_delta_array(pseudo_count=1e5)
    print(f"H1 (vcc2025): {len(ids)} targets, D shape {D.shape}")

    official = pd.read_csv(REPO / "data" / "external" / "vcc_2026_controls" / "pert_counts.csv")["target_gene"].tolist()
    sys.path.insert(0, str(REPO / "src"))
    from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference
    sym2ens = load_symbol_to_ensembl_reference()
    official_ens = {sym2ens.get(t) for t in official} - {None}
    covered = official_ens & set(ids)
    print(f"official 300-panel coverage: {len(covered)}/300")
    missing = [t for t in official if sym2ens.get(t) not in set(ids)]
    print(f"missing ({len(missing)}): {missing[:40]}{' ...' if len(missing) > 40 else ''}")
