"""Production render step: per-context independent RNG, B/claim≈0.95 amplitude rule, fail-stop gates.

RNG: SeedSequence(base_seed).spawn(n_contexts) gives one child per context (in config order); each
child spawns (render, collapse). A context's random stream therefore never depends on whether other
contexts were rendered in the same process -- re-rendering one context alone gives the identical
result. (Root fix for the 2026-10-07 incident where a B-only retry started from A's RNG position.)

Amplitude rule (same as 伊賀の天然水 / とき315号): Render 1 at m_initial[ctx]; measure B/claim; if
|B/claim - target|/target > tolerance, Render 2 at m * sqrt(target / ratio) (capped), from the SAME
child seed. At most max_renders renders.

Gates (fail -> exit code 2, the context's part file is not written):
  - B/claim <= b_over_claim_max
  - diff-space cosine (self-gene included): median >= diffcos_median_min,
    count < diffcos_low <= diffcos_low_max
  - collapse preserves pb column sums exactly; every target has cells_per_pert cells; no negative counts

Usage (normally called by run_pipeline.py):
  python render_contexts.py --root R --config C --run-dir D [--only-ctx B] [--concat]
"""
from __future__ import annotations

import argparse
import gc
import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
import yaml


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def context_seeds(base_seed: int, contexts: list[str]) -> dict:
    children = np.random.SeedSequence(base_seed).spawn(len(contexts))
    out = {}
    for ctx, child in zip(contexts, children):
        render_ss, collapse_ss = child.spawn(2)
        out[ctx] = (render_ss, collapse_ss)
    return out


class GateFailure(RuntimeError):
    pass


def render_one(ctx, m, cfg, root, mods, shared, seeds):
    """Render + collapse one context at amplitude m. Returns (X2, metrics)."""
    bv, render_context, collapse_untested = mods["bv"], mods["render_context"], mods["collapse_untested"]
    ad = mods["ad"]
    genes, perts, gene_pos, self_log2fc = shared["genes"], shared["perts"], shared["gene_pos"], shared["self_log2fc"]
    rcfg = cfg["render"]
    interim = root / "data" / "interim"
    cpm_tag = cfg["dmat"]["cpm_tag"] + "_prom"
    d_cpm = np.load(interim / f"v11_D_final_{ctx}_{cpm_tag}{rcfg['cpm_d_suffix'][ctx]}.npy")
    D_pb = np.load(interim / f"v11_D_pb_{ctx}_nb50.npy")
    ctrl = ad.read_h5ad(root / cfg["controls_dir"] / f"context_{ctx}.h5ad")
    ctrl_X = ctrl.X.tocsr()
    ntc_sum = np.asarray(ctrl_X.sum(axis=0)).ravel().astype(np.float64)
    ntc_cpm = ntc_sum / max(ntc_sum.sum(), 1.0) * 1e6
    untested = ntc_cpm < rcfg["untested_cpm_below"]
    bulk_p_base = ntc_sum / ntc_sum.sum()

    render_ss, collapse_ss = seeds[ctx]
    rng_render = np.random.default_rng(render_ss)
    rng_collapse = np.random.default_rng(collapse_ss)
    t0 = time.time()
    X, reuse = render_context(ctx, ctrl_X, d_cpm, perts, genes, gene_pos, self_log2fc, rng_render,
                              cpm_amplitude=1.0, pseudobulk_amplitude=bv.PB_RATIO * m, D_pseudobulk=D_pb)
    t_render = time.time() - t0

    cpp = cfg["cells_per_pert"]
    pieces, pb_max, neg = [], 0.0, 0
    for i, t in enumerate(perts):
        block = np.asarray(X[i * cpp:(i + 1) * cpp].todense(), dtype=np.int64)
        if block.shape[0] != cpp:
            raise GateFailure(f"{ctx}: target {t} has {block.shape[0]} cells, expected {cpp}")
        mask = untested.copy()
        gi = gene_pos.get(t)
        if gi is not None:
            mask[gi] = False
        new = collapse_untested(block, mask, rcfg["k_collapse"], rng_collapse)
        pb_max = max(pb_max, float(np.abs(new.sum(axis=0) - block.sum(axis=0)).max()))
        neg += int((new < 0).sum())
        pieces.append(sp.csr_matrix(new.astype(np.int32)))
    X2 = sp.vstack(pieces, format="csr")
    del pieces, X
    gc.collect()

    cos = np.zeros(len(perts))
    for i, t in enumerate(perts):
        realized = np.asarray(X2[i * cpp:(i + 1) * cpp].sum(axis=0)).ravel().astype(np.float64)
        realized /= max(realized.sum(), 1.0)
        gi = gene_pos.get(t)
        d_row = D_pb[i].copy()
        if gi is not None:
            d_row[gi] = self_log2fc.get(t, 0.0)
        d_pb = bv.PB_RATIO * m * d_row
        clip_pb = float(np.max(np.abs(d_pb))) + 1e-6 if np.any(d_pb != 0) else 1.0
        Bt = bv.desired_profile(bulk_p_base, d_pb, clip=clip_pb)
        av, bvv = realized - bulk_p_base, Bt - bulk_p_base
        cos[i] = float(np.dot(av, bvv) / (np.linalg.norm(av) * np.linalg.norm(bvv) + 1e-30))

    from cell_eval2 import moments as ce_moments
    n_genes = len(genes)
    n_p = len(perts)
    codes = np.repeat(np.arange(n_p), cpp)
    C_pred = ce_moments.jackknife_correction(X2, codes, n_p, bv.TS)
    mu = np.zeros((n_p, n_genes))
    for i in range(n_p):
        mu[i] = bv.bulk_lognorm_means_sparse(X2[i * cpp:(i + 1) * cpp])
    B_m = float(bv.across_pert_budget(mu, shared["excl_col"], shared["wts"]))
    claim_m = float((np.minimum(C_pred, shared["c_ctrl"][ctx]) * shared["wts"]).sum())
    ratio = B_m / claim_m if claim_m > 0 else float("nan")
    metrics = dict(m=m, B=B_m, claim=claim_m, b_over_claim=ratio,
                   diffcos_median=float(np.median(cos)), diffcos_p10=float(np.percentile(cos, 10)),
                   diffcos_min=float(cos.min()), diffcos_n_low=int((cos < cfg["gates"]["diffcos_low"]).sum()),
                   collapse_pb_max_diff=pb_max, negative_counts=neg, reuse=str(reuse),
                   render_seconds=round(t_render, 1), seconds=round(time.time() - t0, 1))
    if rcfg.get("report_npred"):
        df = mods["run_de"](ctrl_X, X2, perts, genes)
        _s, stats = mods["npred_stats"](df, perts)
        metrics["npred"] = stats
    return X2, metrics


def check_gates(ctx, met, gates):
    fails = []
    if not met["b_over_claim"] <= gates["b_over_claim_max"]:
        fails.append(f"B/claim {met['b_over_claim']:.4f} > {gates['b_over_claim_max']}")
    if not met["diffcos_median"] >= gates["diffcos_median_min"]:
        fails.append(f"diff-cos median {met['diffcos_median']:.4f} < {gates['diffcos_median_min']}")
    if met["diffcos_n_low"] > gates["diffcos_low_max"]:
        fails.append(f"{met['diffcos_n_low']} targets diff-cos < {gates['diffcos_low']} (max {gates['diffcos_low_max']})")
    if met["collapse_pb_max_diff"] != 0:
        fails.append(f"collapse changed pb column sums (max diff {met['collapse_pb_max_diff']})")
    if met["negative_counts"]:
        fails.append(f"{met['negative_counts']} negative counts")
    if fails:
        raise GateFailure(f"context {ctx}: " + "; ".join(fails))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True, type=Path)
    ap.add_argument("--config", required=True, type=Path)
    ap.add_argument("--run-dir", required=True, type=Path)
    ap.add_argument("--only-ctx", default=None)
    ap.add_argument("--concat", action="store_true", help="only concatenate existing parts")
    args = ap.parse_args()
    root = args.root.resolve()
    cfg = yaml.safe_load(args.config.read_text())
    run_dir = args.run_dir.resolve()
    run_dir.mkdir(parents=True, exist_ok=True)
    contexts = cfg["contexts"]

    sys.path.insert(0, str(root / "scripts"))
    sys.path.insert(0, str(root / "src"))
    import anndata as ad
    import build_voteagree_punchnorm_and_norm13 as bv
    import build_vcc_submission_v4 as v4
    from build_v11_dualmoment_render import render_context
    from collapse_test_contextA import collapse_untested
    from pair_swap_full_build_and_breakdown import run_de, npred_stats
    mods = dict(ad=ad, bv=bv, render_context=render_context, collapse_untested=collapse_untested,
                run_de=run_de, npred_stats=npred_stats)

    controls = root / cfg["controls_dir"]
    genes = pd.read_csv(controls / "gene_names.csv")["gene_name"].tolist()
    perts = pd.read_csv(controls / "pert_counts.csv")["target_gene"].tolist()
    var = pd.DataFrame(index=genes)
    cpp = cfg["cells_per_pert"]

    if not args.concat:
        todo = [args.only_ctx] if args.only_ctx else contexts
        gene_pos = {g: i for i, g in enumerate(genes)}
        n_genes = len(genes)
        excl_col = np.array([gene_pos.get(p, -1) for p in perts], dtype=np.intp)
        wts = np.where(excl_col >= 0, 1.0 / (n_genes - 1), 1.0 / n_genes)
        self_log2fc, _d, _z = v4.compute_signals(genes, perts)
        shared = dict(genes=genes, perts=perts, gene_pos=gene_pos, self_log2fc=self_log2fc,
                      excl_col=excl_col, wts=wts, c_ctrl=bv.compute_c_ctrl())
        seeds = context_seeds(int(cfg["base_seed"]), contexts)
        rule = cfg["render"]["m_rule"]
        for ctx in todo:
            m = float(cfg["render"]["m_initial"][ctx])
            history = []
            for attempt in range(1, int(rule["max_renders"]) + 1):
                print(f"[{ctx}] render {attempt} at m={m:.4f}", flush=True)
                X2, met = render_one(ctx, m, cfg, root, mods, shared, seeds)
                history.append(met)
                print(f"[{ctx}] {json.dumps(met)}", flush=True)
                ratio = met["b_over_claim"]
                if abs(ratio - rule["target"]) / rule["target"] <= rule["tolerance"] or attempt == rule["max_renders"]:
                    break
                m = min(float(rule["m_cap"]), m * float(np.sqrt(rule["target"] / ratio)))
                del X2
                gc.collect()
            met = history[-1]
            met["within_tolerance"] = abs(met["b_over_claim"] - rule["target"]) / rule["target"] <= rule["tolerance"]
            (run_dir / f"part_{ctx}.metrics.json").write_text(json.dumps(dict(final=met, history=history), indent=1))
            check_gates(ctx, met, cfg["gates"])  # raises -> nothing written for this context
            obs = pd.DataFrame({"target_gene": [p for p in perts for _ in range(cpp)], "context": ctx},
                               index=[f"{ctx}_{j}" for j in range(X2.shape[0])])
            part = run_dir / f"part_{ctx}.h5ad"
            ad.AnnData(X=X2, obs=obs, var=var).write_h5ad(part)
            (run_dir / f"part_{ctx}.sha256").write_text(sha256_file(part) + "\n")
            print(f"[{ctx}] PASS, wrote {part.name}", flush=True)
            del X2
            gc.collect()

    parts = [run_dir / f"part_{c}.h5ad" for c in contexts]
    if all(p.exists() for p in parts):
        from anndata.experimental import concat_on_disk
        out = run_dir / "prediction.h5ad"
        if out.exists():
            out.unlink()
        concat_on_disk([str(p) for p in parts], str(out), axis=0)
        chk = ad.read_h5ad(out, backed="r")
        n_exp = len(contexts) * len(perts) * cpp
        if chk.shape != (n_exp, len(genes)):
            raise GateFailure(f"concat shape {chk.shape} != {(n_exp, len(genes))}")
        chk.file.close()
        digest = sha256_file(out)
        (run_dir / "prediction.sha256").write_text(digest + "\n")
        print(f"wrote {out} sha256 {digest}", flush=True)
    else:
        print("not all context parts present; skipping concat", flush=True)


if __name__ == "__main__":
    try:
        main()
    except GateFailure as e:
        print(f"GATE FAILED: {e}", flush=True)
        raise SystemExit(2)
