"""PDS proxy for the bidirectional ridge-transfer blend (2026-09-09 user).

The blend is meant to cancel line-specific NOISE by mutual prediction -- its
payoff should show in PDS (perturbation discrimination), not sign accuracy.
Noise cancellation => the 300 target profiles become LESS mutually similar =>
mean pairwise cosine DROPS.

Same measure as scripts/pc_collapse_cosine.py (delta space, post-vote), which
gave pc=0 -> 0.243, pc=1e5 -> 0.143 on the official 300 panel. Here: fix
pc=1e5, sweep the blend weight w in {0, 0.25, 0.5, 0.75} at rank 128 (the
config already fit for the sign check), and measure mean pairwise cosine of the
post-vote D and the post-(ctrl-cov-deflate + clip) D on context A.

Decision (user): clear drop below the w=0 value -> full harness. Flat or up ->
reject the ridge line.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

os.environ.setdefault("PDS_TOPLINE_SOURCE3", "1")
os.environ.setdefault("RENDERER_CTRLCOV_SOLVER", "svds")

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import anndata as ad  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
import bidirectional_ridge_transfer as brt  # noqa: E402
from renderer_pds_topline import combine_vote, ctrl_cov_deflate, donor_svd  # noqa: E402
from renderer_transfer_backbone_gwps import load_gwps_bulk_k562  # noqa: E402
from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference, resolve_active_axis  # noqa: E402

PC = 1e5
RANK = 128
K_PROJ = 512
WS = [0.0, 0.25, 0.5, 0.75]
CTRL_COV_K = 20
DONOR_SVD_K = 4
CLIP = (-3.0, 3.0)
CONTROLS = REPO / "data" / "external" / "vcc_2026_controls"
OUT = REPO / "reports" / "ridge_pds_cosine_check.md"


def mean_pairwise_cos(M: np.ndarray) -> float:
    n = np.linalg.norm(M, axis=1)
    keep = n > 0
    U = M[keep] / n[keep, None]
    G = U @ U.T
    iu = np.triu_indices(U.shape[0], k=1)
    return float(G[iu].mean())


def main() -> None:
    genes = pd.read_csv(CONTROLS / "gene_names.csv")["gene_name"].tolist()
    perts = pd.read_csv(CONTROLS / "pert_counts.csv")["target_gene"].tolist()
    gene_pos = {g: i for i, g in enumerate(genes)}
    sym2ens = load_symbol_to_ensembl_reference()
    axis = resolve_active_axis()
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}
    canon_ids = list(axis.ensembl_ids)
    canon_identity = {g: i for i, g in enumerate(canon_ids)}

    # canonical -> 18533-symbol remap (mirrors build_3source_deltas.remap)
    local_to_axis = np.array([axis_pos.get(sym2ens.get(g), -1) if sym2ens.get(g) else -1 for g in genes])
    valid = local_to_axis >= 0

    def remap(canon_vec: np.ndarray, self_sym: str | None) -> np.ndarray:
        out = np.zeros(len(genes))
        out[valid] = canon_vec[local_to_axis[valid]]
        if self_sym is not None and self_sym in gene_pos:
            out[gene_pos[self_sym]] = 0.0
        return out

    panel_ens = [sym2ens.get(p) for p in perts]
    panel_ens_set = {e for e in panel_ens if e}

    # --- Orion canonical deltas + bidirectional maps (panel held out of fit) ---
    arrs = brt.load_orion_delta_arrays(pseudo_count=PC)
    idh, Dh = arrs["HCT116"]; idk, Dk = arrs["HEK293T"]
    posh = {t: i for i, t in enumerate(idh)}; posk = {t: i for i, t in enumerate(idk)}
    fit_ids = [t for t in idh if t in posk and t not in panel_ens_set]
    both_panel = [e for e in panel_ens if e and e in posh and e in posk]
    raw_hct = {e: Dh[posh[e]].astype(np.float64) for e in both_panel}
    raw_hek = {e: Dk[posk[e]].astype(np.float64) for e in both_panel}
    Rh = np.stack([raw_hct[e] for e in both_panel])
    Rk = np.stack([raw_hek[e] for e in both_panel])
    Dh_fit = np.ascontiguousarray(Dh[[posh[t] for t in fit_ids]], dtype=np.float32)
    Dk_fit = np.ascontiguousarray(Dk[[posk[t] for t in fit_ids]], dtype=np.float32)
    import gc
    del arrs, Dh, Dk
    gc.collect()
    Vk, Ah, Bk = brt.project(Dh_fit, Dk_fit, k_proj=K_PROJ, seed=0)
    del Dh_fit, Dk_fit
    gc.collect()
    maps = brt.rrr_from_projection(Vk, Ah, Bk, rank=RANK, n_common=len(fit_ids), seed=0)
    print(f"panel {len(perts)}  in-both {len(both_panel)}  fit {len(fit_ids)}  "
          f"map R2 h2k {maps.r2_h2k:.3f} k2h {maps.r2_k2h:.3f}", flush=True)

    # K562-GWPS canonical -> symbol (fixed, w-independent)
    want_ens = [e for e in panel_ens if e]
    gwps_by_ens = load_gwps_bulk_k562(want_ens, canon_ids, canon_identity, pseudo_count=PC)
    k562_sym = {}
    for p, e in zip(perts, panel_ens):
        if e and e in gwps_by_ens:
            k562_sym[p] = remap(gwps_by_ens[e], p)

    # per-context control cells for ctrl-cov-deflate
    ctx_X = {}
    for c in ("A", "B", "C"):
        a = ad.read_h5ad(CONTROLS / f"context_{c}.h5ad")
        ctx_X[c] = np.asarray(a.X.todense() if hasattr(a.X, "todense") else a.X, dtype=np.float64)
        del a
    gc.collect()

    lines = ["# Ridge-transfer blend -- PDS proxy (mean pairwise cosine of the 300 target deltas)\n",
             f"pc={PC:g}, rank={RANK}, k_proj={K_PROJ}. Reference: pc_collapse_cosine.py gave "
             f"pc=0 -> 0.243, pc=1e5 -> 0.143 (post-vote, this same panel).\n",
             "| w | cos(post-vote) | cos(ctrl-cov+clip, ctx A) | cos(ctx B) | cos(ctx C) |",
             "|---|---|---|---|---|"]
    bi = {e: i for i, e in enumerate(both_panel)}
    base_pv = None
    for w in WS:
        hct_sym, hek_sym = {}, {}
        hfk = brt.predict(Rk, maps.Vk, maps.W_k2h) if w else None
        kfh = brt.predict(Rh, maps.Vk, maps.W_h2k) if w else None
        for p, e in zip(perts, panel_ens):
            if not e:
                continue
            ch, ck = raw_hct.get(e), raw_hek.get(e)      # canonical raw deltas (None if line lacks target)
            if w and e in bi:
                i = bi[e]
                ch = (1 - w) * Rh[i] + w * hfk[i]
                ck = (1 - w) * Rk[i] + w * kfh[i]
            if ch is not None:
                hct_sym[p] = remap(ch, p)
            if ck is not None:
                hek_sym[p] = remap(ck, p)
        sources = {"HCT116": hct_sym, "HEK293T": hek_sym, "K562": k562_sym}
        sources = donor_svd({s: dict(d) for s, d in sources.items()}, perts, DONOR_SVD_K)
        D, covered = combine_vote(perts, sources, len(genes), {"HCT116": 1.0, "HEK293T": 1.0, "K562": 1.0})
        for i, t in enumerate(perts):
            if t in gene_pos:
                D[i, gene_pos[t]] = 0.0
        pv = mean_pairwise_cos(D[covered])
        if w == 0.0:
            base_pv = pv
        cc = {}
        for c in ("A", "B", "C"):
            Dc = np.clip(ctrl_cov_deflate(D.copy(), ctx_X[c], CTRL_COV_K), *CLIP)
            cc[c] = mean_pairwise_cos(Dc[covered])
        print(f"  w={w}: post-vote {pv:.4f}  ctxA {cc['A']:.4f}  ctxB {cc['B']:.4f}  ctxC {cc['C']:.4f}", flush=True)
        lines.append(f"| {w} | {pv:.4f} | {cc['A']:.4f} | {cc['B']:.4f} | {cc['C']:.4f} |")

    lines.append(f"\nw=0 post-vote cosine = {base_pv:.4f} (the reference). "
                 "Clear drop as w rises -> noise cancellation, PDS may benefit -> full harness. "
                 "Flat/up -> reject the ridge line.")
    OUT.write_text("\n".join(lines) + "\n")
    print(f"\nwritten {OUT}", flush=True)


if __name__ == "__main__":
    main()
