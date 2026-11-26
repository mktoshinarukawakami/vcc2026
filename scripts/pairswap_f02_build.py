"""2026-10-02 user spec: f=0.2 full 3-context build (K=500, fire oneday
black base) -- user's override of the sweep script's own auto-selected
f=0.05, per their own cost/benefit judgment (see reports/instructions_log.md).
Pairswap/scatter line CLOSED after this submission regardless of result.

Reuses pair_swap_f from pairswap_f_sweep.py and build_touch_mask/run_de
from pair_swap_full_build_and_breakdown.py, context-at-a-time (proven
memory-safe pattern).

CLI (needs .venv-ce for pdex):
  .venv-ce/bin/python3 scripts/pairswap_f02_build.py
"""
from __future__ import annotations

import gc
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import polars as pl
import scipy.sparse as sp

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
from pair_swap_full_build_and_breakdown import build_touch_mask, run_de, GATE_CPM_MIN, CONTEXT_ROWS  # noqa: E402
from pairswap_f_sweep import pair_swap_f  # noqa: E402

CONTROLS_DIR = REPO / "data" / "external" / "vcc_2026_controls"
FIRE_H5AD = REPO / "data" / "interim" / \
    "vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_dualmoment_pbamp0.2_pbanti0.75_pbvoteagree-punchnorm1.15" / \
    "prediction_v11_topline.h5ad"
K = 500
F = 0.2
SEED_BASE = 20261002200


def main() -> None:
    genes = pd.read_csv(CONTROLS_DIR / "gene_names.csv")["gene_name"].tolist()
    perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()
    gene_pos = {g: i for i, g in enumerate(genes)}
    var = pd.DataFrame(index=genes)
    tgt_col_300 = [p for p in perts for _ in range(400)]

    out_dir = REPO / "data" / "interim" / \
        "vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_dualmoment_pbamp0.2_pbanti0.75_pbvoteagree-punchnorm1.15_pairswapK500f0.2"
    out_dir.mkdir(parents=True, exist_ok=True)
    parts = []
    report = ["# pairswap K=500, f=0.2 full build (2026-10-02)\n"]
    out_md = REPO / "reports" / "pairswap_f02_build.md"
    out_md.write_text("\n".join(report))

    pred = ad.read_h5ad(FIRE_H5AD, backed="r")

    for ctx in ("A", "B", "C"):
        print(f"\n===== context {ctx} =====", flush=True)
        D_cpm = np.load(REPO / "data" / "interim" / f"v11_D_final_{ctx}_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom.npy")
        ctrl = ad.read_h5ad(CONTROLS_DIR / f"context_{ctx}.h5ad")
        ctrl_X = ctrl.X.tocsr()
        del ctrl
        ntc_sum = np.asarray(ctrl_X.sum(axis=0)).ravel().astype(np.float64)
        ntc_cpm = ntc_sum / max(ntc_sum.sum(), 1.0) * 1e6
        base_gate = ntc_cpm >= GATE_CPM_MIN
        r0, r1 = CONTEXT_ROWS[ctx]
        X_before = pred.X[r0:r1].tocsr()

        rng = np.random.default_rng(SEED_BASE + hash(ctx) % 1000)
        pieces = []
        max_pb_diff = 0.0
        for i, t in enumerate(perts):
            gi = gene_pos.get(t)
            gate = base_gate.copy()
            if gi is not None:
                gate[gi] = False
            touch_mask = build_touch_mask(D_cpm[i], gate, K)
            block = np.asarray(X_before[i * 400:(i + 1) * 400].todense(), dtype=np.int64)
            block_after = pair_swap_f(block, touch_mask, rng, F)
            if touch_mask.any():
                d = float(np.max(np.abs(block[:, touch_mask].sum(axis=0) - block_after[:, touch_mask].sum(axis=0))))
                max_pb_diff = max(max_pb_diff, d)
            pieces.append(sp.csr_matrix(block_after.astype(np.int32)))
            if (i + 1) % 100 == 0:
                print(f"  pair-swap {i + 1}/300", flush=True)

        X_after = sp.vstack(pieces, format="csr")
        del pieces
        gc.collect()

        cos_list = []
        for i in range(300):
            pb_b = np.asarray(X_before[i * 400:(i + 1) * 400].sum(axis=0)).ravel().astype(np.float64)
            pb_a = np.asarray(X_after[i * 400:(i + 1) * 400].sum(axis=0)).ravel().astype(np.float64)
            pb_b = pb_b / max(pb_b.sum(), 1.0)
            pb_a = pb_a / max(pb_a.sum(), 1.0)
            cos_list.append(float(np.dot(pb_b, pb_a) / (np.linalg.norm(pb_b) * np.linalg.norm(pb_a) + 1e-30)))
        cos = np.array(cos_list)
        print(f"  max_pb_diff={max_pb_diff:.6e}  cosine min={cos.min():.8f} median={np.median(cos):.8f}", flush=True)

        print("  running DE...", flush=True)
        df = run_de(ctrl_X, X_after, perts, genes)
        sig = df.filter(pl.col("p_adj") < 0.05).group_by("target").len().rename({"len": "n"})
        all_t = pl.DataFrame({"target": perts})
        sig = all_t.join(sig, on="target", how="left").fill_null(0)
        s = sig["n"].to_pandas().to_numpy()
        stats = dict(p10=float(np.percentile(s, 10)), p50=float(np.percentile(s, 50)),
                    p90=float(np.percentile(s, 90)), min=float(s.min()), max=float(s.max()))
        print(f"  n_pred: {stats}", flush=True)
        report.append(f"\n## context {ctx}\n\nmax_pb_diff={max_pb_diff:.6e}, cosine min={cos.min():.8f} "
                     f"median={np.median(cos):.8f}\n\nn_pred: {stats}\n")
        out_md.write_text("\n".join(report))

        obs = pd.DataFrame({"target_gene": tgt_col_300, "context": ctx},
                           index=[f"{ctx}_{j}" for j in range(X_after.shape[0])])
        pp = out_dir / f"_part_{ctx}.h5ad"
        ad.AnnData(X=X_after, obs=obs, var=var).write_h5ad(pp)
        parts.append(pp)
        del X_before, X_after, df, sig, ctrl_X, D_cpm
        gc.collect()

    out_path = out_dir / "prediction_v11_topline.h5ad"
    print(f"\nconcat_on_disk -> {out_path.name} ...", flush=True)
    from anndata.experimental import concat_on_disk
    concat_on_disk([str(p) for p in parts], str(out_path), axis=0)
    for p in parts:
        p.unlink()
    print(f"written {out_path} ({out_path.stat().st_size / 1e9:.1f}GB)", flush=True)
    report.append(f"\nBuild written: `{out_path.relative_to(REPO)}`\n")
    out_md.write_text("\n".join(report))
    print("\n=== ALL DONE ===", flush=True)


if __name__ == "__main__":
    main()
