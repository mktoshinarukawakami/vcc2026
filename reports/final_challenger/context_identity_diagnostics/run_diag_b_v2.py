"""Diagnostic B (ccle_context_gain_pb_v1), exactly as frozen in PLAN.json / PLAN_DRAFT.md sec. 1, 2, 4 with the
pre-run corrections in PLAN_CORRECTION_01.json. Leave-one-cell-line-out over the three source lines; no validation
or final truth, no leaderboard score. Writes RESULT.json (create-only). Usage: python run_diag_b.py
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

F = Path("/home/user/vcc_final_official")
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(F / "src"), str(F / "scripts")]
from build_vcc_submission_v9_3src_gwps import build_3source_deltas  # noqa: E402
from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference, resolve_active_axis  # noqa: E402

W_SAFE = {"K562": 0.6, "HCT116": 0.2, "HEK293T": 0.2}
DEPMAP_ID = {"K562": "ACH-000551", "HCT116": "ACH-000971", "HEK293T": "ACH-000049"}   # HEK293T -> HEK TE proxy
TAU, N_VAR = 0.1, 3000
PSEUDO_COUNT = 300000
DEPMAP = Path("/home/user/vcc/data/external/depmap_24q4")


def ccle_similarity():
    import re
    expr = pd.read_csv(DEPMAP / "OmicsExpressionProteinCodingGenesTPMLogp1.csv", index_col=0)
    expr = expr.select_dtypes("number")
    expr.columns = [re.sub(r"\s*\(\d+\)$", "", c) for c in expr.columns]
    expr = expr.loc[:, ~expr.columns.duplicated()]
    genes = expr.var().sort_values(ascending=False).index[:N_VAR]
    c = expr[genes] - expr[genes].mean()
    prof = {s: c.loc[mid] for s, mid in DEPMAP_ID.items()}
    return {(a, b): float(np.corrcoef(prof[a], prof[b])[0, 1]) for a in prof for b in prof if a != b}


def centred(X):
    return X - X.mean(axis=0, keepdims=True)


def metrics(pred, truth):
    mse = float(np.mean((pred - truth) ** 2))
    pc, tc = centred(pred), centred(truth)
    num = np.sum(pc * tc, axis=1)
    den = np.linalg.norm(pc, axis=1) * np.linalg.norm(tc, axis=1)
    cos = np.where(den > 0, num / np.where(den > 0, den, 1), 0.0)
    strength = np.linalg.norm(truth, axis=1)
    strong = strength >= np.quantile(strength, 0.75)
    pn, tn = np.sum(pc ** 2, axis=1), np.sum(tc ** 2, axis=1)
    d2 = pn[:, None] + tn[None, :] - 2.0 * (pc @ tc.T)
    rank = 1 + np.sum(d2 < np.diag(d2)[:, None], axis=1)
    n = len(truth)
    pds = float(np.mean(1.0 - (rank - 1) / (n - 1)))
    return dict(mse=mse, centred_cosine=float(cos.mean()), strong_quartile_cosine=float(cos[strong].mean()),
                pds_like=pds, n_targets=int(n), n_strong=int(strong.sum()))


def main():
    out = HERE / "RESULT_B.json"   # v2 writes the same single result file
    if out.exists():
        raise SystemExit("RESULT_B.json exists; no rerun")
    t0 = time.time()
    genes = pd.read_csv(F / "data/external/vcc_2026_controls_final/gene_names.csv")["gene_name"].astype(str).tolist()
    sym2ens = load_symbol_to_ensembl_reference()
    axis = resolve_active_axis()
    axis_pos = {e: i for i, e in enumerate(axis.ensembl_ids)} if hasattr(axis, "ensembl_ids") else {e: i for i, e in enumerate(axis)}
    # v2 (2026-10-28, after v1 was OOM-killed while loading all 18,533 symbols; no metric had been computed):
    # T is found first from the same coverage definition the pipeline preflight uses (its 300-target coverage matched
    # the D builder log), then the unchanged builder loader is called for T only.
    import pyarrow.parquet as pq
    pb = pq.read_table(F / "data/processed/orion/pseudobulk.parquet",
                       columns=["cell_line", "context", "target_gene", "kd_quality"]).to_pandas()
    pb = pb[(pb.context == "none") & (pb.target_gene != "non-targeting") & pb.kd_quality.isin(["pass", "fail"])]
    orion = {cl: set(g.target_gene) for cl, g in pb.groupby("cell_line")}
    del pb
    gw = set(pq.read_table(F / "data/interim/replogle_k562_gwps_bulk_shrinkable.parquet", columns=["target_gene"]).column(0).to_pylist())
    ens_ok = orion["HCT116"] & orion["HEK293T"] & gw
    cand = [g for g in genes if sym2ens.get(g) in ens_ok]
    src = build_3source_deltas(cand, genes, sym2ens, axis_pos, pseudo_count=PSEUDO_COUNT)
    src = {("K562" if k == "K562" else k): v for k, v in src.items()}
    T = sorted(set.intersection(*(set(v) for v in src.values())))
    gmask = np.array([axis_pos.get(sym2ens.get(g), -1) >= 0 if sym2ens.get(g) else False for g in genes])
    M = {}
    for s in W_SAFE:
        M[s] = np.stack([src[s][t] for t in T])[:, gmask]
        del src[s]
    finite_inputs = all(np.isfinite(m).all() for m in M.values())
    sim = ccle_similarity()
    folds, nonfinite = {}, 0
    for L in ("K562", "HCT116", "HEK293T"):
        train = [s for s in W_SAFE if s != L]
        wb = np.array([W_SAFE[s] for s in train]); wb = wb / wb.sum()
        wc = np.array([W_SAFE[s] * np.exp(sim[(L, s)] / TAU) for s in train]); wc = wc / wc.sum()
        base = sum(w * M[s] for w, s in zip(wb, train))
        chal = sum(w * M[s] for w, s in zip(wc, train))
        nonfinite += int((~np.isfinite(base)).sum() + (~np.isfinite(chal)).sum())
        mb, mc = metrics(base, M[L]), metrics(chal, M[L])
        folds[L] = dict(train=train, w_base=dict(zip(train, wb.round(6).tolist())), w_challenger=dict(zip(train, wc.round(6).tolist())),
                        sim={s: sim[(L, s)] for s in train}, base=mb, challenger=mc,
                        d_centred_cosine=mc["centred_cosine"] - mb["centred_cosine"],
                        d_strong_quartile=mc["strong_quartile_cosine"] - mb["strong_quartile_cosine"],
                        mse_reduction=1.0 - mc["mse"] / mb["mse"], pds_degradation=mb["pds_like"] - mc["pds_like"])
        print(L, json.dumps({k: folds[L][k] for k in ("w_challenger", "d_centred_cosine", "d_strong_quartile", "mse_reduction", "pds_degradation")}), flush=True)
    f = list(folds.values())
    crit = dict(
        centred_cosine_improved_3of3=all(x["d_centred_cosine"] > 0 for x in f),
        median_centred_cosine_improvement_ge_0_05=float(np.median([x["d_centred_cosine"] for x in f])) >= 0.05,
        strong_quartile_improvement_ge_0_10=float(np.median([x["d_strong_quartile"] for x in f])) >= 0.10,
        mse_proxy_reduction_ge_10pct=float(np.median([x["mse_reduction"] for x in f])) >= 0.10,
        no_fold_centred_cosine_worse_than_0_02=all(x["d_centred_cosine"] >= -0.02 for x in f),
        pds_like_degradation_le_0_01=all(x["pds_degradation"] <= 0.01 for x in f),
        nan_inf_zero=nonfinite == 0 and finite_inputs)
    res = dict(diagnostic="ccle_context_gain_pb_v1", plan=str(HERE / "PLAN.json"), corrections=str(HERE / "PLAN_CORRECTION_01.json"),
               n_targets=len(T), n_genes=int(gmask.sum()), tau=TAU, w_safe=W_SAFE, depmap_ids=DEPMAP_ID, folds=folds,
               criteria=crit, verdict="PASS" if all(crit.values()) else "FAIL", seconds=round(time.time() - t0, 1),
               note="strong-quartile criterion evaluated on the median over folds; HEK293T expression via HEK TE proxy")
    with out.open("x") as h:
        json.dump(res, h, indent=1)
    out.chmod(0o444)
    print(json.dumps(dict(verdict=res["verdict"], criteria=crit, n_targets=len(T))), flush=True)


if __name__ == "__main__":
    main()
