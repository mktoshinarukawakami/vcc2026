"""Lightweight validation of the bidirectional ridge-transfer blend
(2026-09-09) -- WITHOUT rendering / cell-eval2 (both OOM-race this box and
scanpy scoring is ~20min/run).

For each held-out line (Jurkat, RPE1) the harness bundle already ships the
line's OWN real DE table (`de.parquet`: per (target, gene) log2fc + p_adj).
That is the ground truth the blend is meant to get closer to. So we can test
the interior-optimum claim directly at the delta level:

  build D_final (donor-SVD -> 3-source vote -> ctrl-cov deflate -> clip) for
  w in {0, 0.25, 0.5, 0.75} at rank 128, then measure the SIGN AGREEMENT of
  D_final with the real significant genes (p_adj < 0.05).

If sign accuracy peaks at w=0.5 (> w=0, > w=0.25, > w=0.75) that reproduces
the external memo's interior optimum and is evidence the map/blend is right.
Also reports (2*acc-1) * coverage and rank {64,256} at the best w.

CLI: uv run --no-sync python scripts/ridge_sign_accuracy_check.py
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

os.environ.setdefault("PDS_TOPLINE_SOURCE3", "1")
os.environ.setdefault("PDS_TOPLINE_WEIGHTS", "equal")
os.environ.setdefault("PDS_TOPLINE_SHRINK", "0.6")
os.environ.setdefault("RENDERER_CTRLCOV_SOLVER", "svds")

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import anndata as ad  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
import renderer_pds_topline as rpt  # noqa: E402
import bidirectional_ridge_transfer as brt  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis, load_symbol_to_ensembl_reference  # noqa: E402

PC = 1e5
SHRINK = 0.6
CLIP_MULT = 1.0
K_PROJ = 512
FIT_SEED = 0
WS = [0.0, 0.25, 0.5, 0.75]
RANKS_AT_BEST = [64, 256]
LINES = ["Jurkat", "RPE1"]
OUT = REPO / "reports" / "ridge_sign_accuracy_check.md"


def real_signs(line: str, sym2ens: dict) -> dict[str, dict[str, float]]:
    d = pd.read_parquet(REPO / "data" / "interim" / "eval_bundle_v2" / line / "de.parquet")
    sig = d[d["p_adj"] < 0.05]
    out: dict[str, dict[str, float]] = {}
    for t_sym, g in sig.groupby("target"):
        ens_t = sym2ens.get(t_sym, t_sym)
        out[ens_t] = dict(zip(g["feature"], np.sign(g["log2_fold_change"])))
    return out


def sign_acc(D: np.ndarray, targets: list[str], genes: list[str], truth: dict) -> tuple[float, float, int]:
    gpos = {gn: i for i, gn in enumerate(genes)}
    hit = tot = cov_genes = 0
    n_eval_t = 0
    for i, t in enumerate(targets):
        tr = truth.get(t)
        if not tr:
            continue
        n_eval_t += 1
        row = D[i]
        for gn, s in tr.items():
            j = gpos.get(gn)
            if j is None:
                continue
            tot += 1
            pj = np.sign(row[j])
            if pj == 0:
                continue
            cov_genes += 1
            if pj == s:
                hit += 1
    acc = hit / max(cov_genes, 1)
    coverage = cov_genes / max(tot, 1)
    return acc, coverage, n_eval_t


def main() -> None:
    axis = resolve_active_axis()
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}
    sym2ens = load_symbol_to_ensembl_reference()
    cfg = rpt.parse_cfg("pc:vote:4:20:0:none")
    weights = {s: 1.0 for s in rpt.SOURCE3}
    rpt.SHRINKAGE = SHRINK

    lines_out = ["# Bidirectional ridge-transfer blend -- sign-accuracy validation (no render)\n",
                 f"pc={PC:g}, shrink={SHRINK}, clip x{CLIP_MULT}, k_proj={K_PROJ}, rank sweep at best w.",
                 "Truth = each held-out line's own real DE (`de.parquet`), p_adj<0.05 genes.\n"]

    for LINE in LINES:
        REAL_PATH = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "real.h5ad"
        real = ad.read_h5ad(REAL_PATH)
        genes = list(real.var_names)
        gene_pos = {g: i for i, g in enumerate(genes)}
        targets = [t for t in real.obs["target_gene"].unique() if t != "non-targeting"]
        ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
        ctrl_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask],
                            dtype=np.float64)
        del real
        import gc
        gc.collect()

        truth = real_signs(LINE, sym2ens)
        k562 = rpt.load_sources(["replogle_K562gwps"], targets, genes, axis_pos, pseudo_count=PC)["replogle_K562gwps"]
        arrs = brt.load_orion_delta_arrays(pseudo_count=PC)
        idh, Dh = arrs["HCT116"]; idk, Dk = arrs["HEK293T"]
        posh = {t: i for i, t in enumerate(idh)}; posk = {t: i for i, t in enumerate(idk)}
        held = set(targets)
        fit_ids = [t for t in idh if t in posk and t not in held]
        both_panel = [t for t in targets if t in posh and t in posk]
        raw_hct = {t: Dh[posh[t]].astype(np.float64) for t in both_panel}
        raw_hek = {t: Dk[posk[t]].astype(np.float64) for t in both_panel}
        Rh = np.stack([raw_hct[t] for t in both_panel]) if both_panel else np.zeros((0, len(genes)))
        Rk = np.stack([raw_hek[t] for t in both_panel]) if both_panel else np.zeros((0, len(genes)))
        Dh_fit = np.ascontiguousarray(Dh[[posh[t] for t in fit_ids]], dtype=np.float32)
        Dk_fit = np.ascontiguousarray(Dk[[posk[t] for t in fit_ids]], dtype=np.float32)
        del arrs, Dh, Dk
        gc.collect()

        Vk, Ah, Bk = brt.project(Dh_fit, Dk_fit, k_proj=K_PROJ, seed=FIT_SEED)
        del Dh_fit, Dk_fit
        gc.collect()

        clip_val = CLIP_MULT * _lfc_bound(ctrl_X)
        n_truth = sum(1 for t in both_panel if t in truth)
        print(f"[{LINE}] {len(targets)} targets, {len(both_panel)} panel-in-both, {n_truth} with real DE, "
              f"fit {len(fit_ids)}", flush=True)
        lines_out.append(f"\n## {LINE}  ({n_truth} panel targets have real DE; fit on {len(fit_ids)} shared)\n")
        lines_out.append("| rank | w | sign acc | coverage | (2·acc−1)·cov |")
        lines_out.append("|---|---|---|---|---|")

        cache_maps: dict[int, brt.RidgeMaps] = {}

        def run(rank: int, w: float) -> tuple[float, float, float]:
            if rank not in cache_maps:
                cache_maps[rank] = brt.rrr_from_projection(Vk, Ah, Bk, rank=rank, n_common=len(fit_ids), seed=FIT_SEED)
            m = cache_maps[rank]
            hct_c = dict(raw_hct); hek_c = dict(raw_hek)
            if w != 0.0 and both_panel:
                hfk = brt.predict(Rk, m.Vk, m.W_k2h); kfh = brt.predict(Rh, m.Vk, m.W_h2k)
                for i, t in enumerate(both_panel):
                    hct_c[t] = (1 - w) * Rh[i] + w * hfk[i]
                    hek_c[t] = (1 - w) * Rk[i] + w * kfh[i]
            sources = {"orion_HCT116": rpt.remap_to_local(hct_c, targets, genes, axis_pos),
                       "orion_HEK293T": rpt.remap_to_local(hek_c, targets, genes, axis_pos),
                       "replogle_K562gwps": k562}
            D, _cov, _draw, _ = rpt.build_delta_matrix(cfg, targets, sources, genes, gene_pos, ctrl_X, weights)
            D = np.clip(D, -clip_val, clip_val)
            acc, cov, _n = sign_acc(D, targets, genes, truth)
            return acc, cov, (2 * acc - 1) * cov

        base = None
        for w in WS:
            acc, cov, yld = run(128, w)
            if w == 0.0:
                base = (acc, cov, yld)
            print(f"  rank128 w={w}: acc={acc:.4f} cov={cov:.4f} yield={yld:.4f}", flush=True)
            lines_out.append(f"| 128 | {w} | {acc:.4f} | {cov:.4f} | {yld:.4f} |")
        # best w by yield among w>0
        best_w = max(WS[1:], key=lambda w: run(128, w)[2])
        for rank in RANKS_AT_BEST:
            acc, cov, yld = run(rank, best_w)
            print(f"  rank{rank} w={best_w}: acc={acc:.4f} cov={cov:.4f} yield={yld:.4f}", flush=True)
            lines_out.append(f"| {rank} | {best_w} | {acc:.4f} | {cov:.4f} | {yld:.4f} |")

        del ctrl_X, Vk, Ah, Bk, k562, cache_maps, raw_hct, raw_hek, Rh, Rk
        gc.collect()

    OUT.write_text("\n".join(lines_out) + "\n")
    print(f"\nwritten {OUT}", flush=True)


def _lfc_bound(ctrl_X: np.ndarray) -> float:
    import zramp_inflation as zr
    gate = (ctrl_X.sum(0) / max(ctrl_X.sum(), 1.0) * 1e6) >= zr.GATE_CPM_MIN
    return float(zr.ntc_interguide_lfc_bound(ctrl_X, gate, np.random.default_rng(rpt.ZRAMP_SEED + 99)))


if __name__ == "__main__":
    main()
