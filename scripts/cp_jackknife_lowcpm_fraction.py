"""Item 3 redux (2026-10-03): what fraction of Ĉ_p's jackknife SUM (not gene
COUNT) is contributed by genes under 5 CPM in control, for fire-oneday-
black's context A, a 30-target sample.

Per-gene jackknife term c_p,g (NOT summed over g) via cell_eval2's own
`_loo_bulk` building block (same P/lib/tot construction `jackknife_correction`
itself uses internally -- read directly from
.venv-ce/lib/python3.11/site-packages/cell_eval2/moments.py, not re-derived):
  c_p,g = (n-1)/n * (s2_g - s1_g^2/n),  s1=sum_i V_ig, s2=sum_i V_ig^2
Sum over g reproduces jackknife_correction's own scalar exactly (sanity-
checked below).

Reads ONLY the 30 sampled targets' 400-cell row blocks from the h5ad (backed
mode, R5) -- never loads the full 19.4GB file.

CLI: uv run --no-sync python scripts/cp_jackknife_lowcpm_fraction.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import anndata as ad

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / ".venv-ce" / "lib" / "python3.11" / "site-packages"))
from cell_eval2.moments import _loo_bulk, jackknife_correction  # noqa: E402

TS = 5e4
SEED = 20261003
N_SAMPLE = 30
H5AD = (REPO / "data" / "interim" /
        "vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_dualmoment_pbamp0.2_pbanti0.75_pbvoteagree-punchnorm1.15" /
        "prediction_v11_topline.h5ad")
CONTROLS = REPO / "data" / "external" / "vcc_2026_controls"


def main() -> None:
    print("loading context A real control cells for the <5CPM gene gate...", flush=True)
    ctrl = ad.read_h5ad(CONTROLS / "context_A.h5ad")
    ctrl_gene_sum = np.asarray(ctrl.X.sum(axis=0)).ravel()
    ctrl_cpm = ctrl_gene_sum / ctrl_gene_sum.sum() * 1e6
    low_cpm_mask = ctrl_cpm < 5.0
    print(f"  {low_cpm_mask.sum()}/{len(low_cpm_mask)} genes <5 CPM in context A control", flush=True)
    del ctrl

    rng = np.random.default_rng(SEED)
    sample_targets = sorted(rng.choice(300, size=N_SAMPLE, replace=False).tolist())
    print(f"sampled target indices (context A, 0-299): {sample_targets}", flush=True)

    print(f"opening {H5AD} in backed mode...", flush=True)
    a = ad.read_h5ad(H5AD, backed="r")

    fracs = []
    for ti in sample_targets:
        r0, r1 = ti * 400, (ti + 1) * 400
        Xp = a.X[r0:r1].tocsr().astype(np.float64)
        P = np.asarray(Xp.sum(axis=0)).ravel()
        lib = np.asarray(Xp.sum(axis=1)).ravel()
        tot = float(P.sum())
        if tot <= 0:
            continue
        V = _loo_bulk(P, Xp.toarray(), tot - lib, TS)
        s1 = V.sum(axis=0)
        s2 = np.einsum("ij,ij->j", V, V)
        n = 400
        c_pg = np.maximum(((n - 1) / n) * (s2 - s1 ** 2 / n), 0.0)
        c_p_total = float(c_pg.sum())

        # sanity check vs the library's own scalar
        codes = np.zeros(400, dtype=np.intp)
        c_p_lib = float(jackknife_correction(Xp, codes, 1, TS)[0])
        rel_err = abs(c_p_total - c_p_lib) / max(c_p_lib, 1e-12)

        low_sum = float(c_pg[low_cpm_mask].sum())
        frac_low = low_sum / c_p_total if c_p_total > 0 else float("nan")
        fracs.append(frac_low)
        target_name = a.obs["target_gene"][r0]
        print(f"  target_idx={ti} ({target_name}): C_p={c_p_total:.4f} (lib-check rel_err={rel_err:.2e}) "
              f"low-CPM-gene-share-of-sum={frac_low:.4f}", flush=True)

    fracs = np.array(fracs)
    report = [
        "# Item 3 redux: fraction of C_p's jackknife SUM from <5CPM genes (fire-oneday-black, context A)\n",
        f"\n30 sampled targets (context A row-blocks, backed-mode read only).\n",
        f"\n{low_cpm_mask.sum()}/{len(low_cpm_mask)} genes are <5 CPM in context A's real control cells "
        f"({low_cpm_mask.mean()*100:.1f}% of the axis, by GENE COUNT).\n",
        f"\nBut by JACKKNIFE-SUM SHARE (what actually drives C_p): "
        f"median={np.median(fracs)*100:.1f}%, mean={fracs.mean()*100:.1f}%, "
        f"p10={np.percentile(fracs,10)*100:.1f}%, p90={np.percentile(fracs,90)*100:.1f}% "
        f"across the 30 sampled targets.\n",
    ]
    out = REPO / "reports" / "cp_jackknife_lowcpm_fraction.md"
    out.write_text("\n".join(report))
    print(f"\nwritten {out}", flush=True)
    print(f"\nSUMMARY: low-CPM gene share of C_p's jackknife sum -- "
          f"median={np.median(fracs)*100:.1f}% mean={fracs.mean()*100:.1f}% "
          f"(vs {low_cpm_mask.mean()*100:.1f}% by raw gene count)", flush=True)
    print("=== ALL DONE ===", flush=True)


if __name__ == "__main__":
    main()
