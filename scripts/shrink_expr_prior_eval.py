"""Expression-binned prior vs the current K562 delta, on the SAME fixed design as shrink_partial_eval.py
(2026-10-10 user spec, second look at the eval split -- see the eval-usage history in the report).

Only the prior's stratification variable changes: SE quintile -> quintile of the RESPONSE gene's K562 control
CPM (NTC pseudobulk of the same GWPS experiment, data/interim/replogle_k562_gwps_bulk_ntc_cpm_axis.npy).
Unchanged: prior population (all GW perturbations except eval targets, Nadig beta with its own SE), estimator
(tau2_b = max(0, mean(beta^2 - SE^2)) per bin), alpha levels {0.25, 0.5, 1}, dev/eval split, target set F,
gene set G, valid mask (own gene excluded), centering (within split), identification-rank gene axis (own genes of
EVERY target in the comparison set removed at once).

Pre-fixed rules (written before running):
  bins       5 quantile bins of K562 control CPM over the genes in G (one value per gene); genes with CPM 0 go
             to the lowest bin
  selection  for each prior (SE-bin, expr-bin) pick alpha on DEV only: lowest dev aggregate RSE after norm
             matching to unshrunk Nadig; ties -> smaller alpha
  verdict    the expr-bin candidate "beats current" only if, on EVAL, its paired mean difference vs ours (pc=1e5)
             is better in BOTH norm-matched RSE and centered identification rank over all targets; if only one is
             better it is reported as a trade-off; otherwise the prior-design search stops here
Paired differences (candidate - ours) per target, on the identical target set (no target is dropped for zeros):
  all / GW-Q4 / non-Q4; norm-matched RSE (one scalar per split, total squared norm = unshrunk Nadig's) and
  centered + raw identification rank (0 best, 0.5 chance; LFC-space proxy, not production PDS).

CLI: .venv-ce/bin/python3 scripts/shrink_expr_prior_eval.py
"""
from __future__ import annotations

import hashlib
import sys
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
from nadig_k562gw_extract import read_matrix  # noqa: E402

RAW = REPO / "data" / "raw" / "nadig_de"
INT = REPO / "data" / "interim" / "nadig_de"
NTC_CPM = REPO / "data" / "interim" / "replogle_k562_gwps_bulk_ntc_cpm_axis.npy"
REPORT = REPO / "reports" / "shrink_expr_prior_eval.md"
ALPHAS = [0.25, 0.5, 1.0]


def split_of(sym):
    return "dev" if int(hashlib.sha256(sym.encode()).hexdigest(), 16) % 2 == 0 else "eval"


def rowcos(A, B):
    return (A * B).sum(1) / (np.linalg.norm(A, axis=1) * np.linalg.norm(B, axis=1) + 1e-300)


def main():
    from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference, resolve_active_axis
    from renderer_transfer_backbone_gwps import load_gwps_bulk_k562
    s2e = load_symbol_to_ensembl_reference()
    canon = list(resolve_active_axis().ensembl_ids)
    cpos = {g: i for i, g in enumerate(canon)}
    ntc_cpm_axis = np.load(NTC_CPM)

    gl_tb = pq.read_table(INT / "k562gw_lfc.parquet")
    gs_tb = pq.read_table(INT / "k562gw_se.parquet")
    gw_rows = gl_tb.column("gene_ens").to_pylist()
    gw_cols = gl_tb.column_names[1:]
    es_l_tb = read_matrix(RAW / "K562Essential_Log2FoldChange.csv.gz")
    es_rows = es_l_tb.column("gene_ens").to_pylist()
    es_cols = es_l_tb.column_names[1:]

    es_set = set(es_rows)
    genes = [g for g in gw_rows if g in es_set and g in cpos]
    gpos = {g: i for i, g in enumerate(genes)}
    rpos = {r: i for i, r in enumerate(gw_rows)}
    rg = np.array([rpos[g] for g in genes])
    epos = {r: i for i, r in enumerate(es_rows)}
    re_ = np.array([epos[g] for g in genes])
    gene_cpm = ntc_cpm_axis[[cpos[g] for g in genes]]

    cand_targets = [t for t in gw_cols if t in set(es_cols) and s2e.get(t)]
    ours = load_gwps_bulk_k562([s2e[t] for t in cand_targets], canon, cpos, pseudo_count=1e5)

    def col(tb, c, idx):
        return tb.column(c).to_numpy(zero_copy_only=False).astype(np.float64)[idx]

    F, BETA, SE, ESS, OURS = [], [], [], [], []
    for t in cand_targets:
        e = s2e[t]
        if e not in ours:
            continue
        b = col(gl_tb, t, rg)
        if not np.isfinite(b).any():
            continue
        F.append(t)
        BETA.append(b)
        SE.append(col(gs_tb, t, rg))
        ESS.append(col(es_l_tb, t, re_))
        OURS.append(np.asarray(ours[e])[[cpos[g] for g in genes]])
    del es_l_tb, ours
    BETA, SE, ESS, OURS = map(np.array, (BETA, SE, ESS, OURS))
    valid = np.isfinite(BETA) & np.isfinite(SE) & np.isfinite(ESS) & (SE > 0)
    for k, t in enumerate(F):
        j = gpos.get(s2e[t])
        if j is not None:
            valid[k, j] = False
    split = np.array([split_of(t) for t in F])
    eval_set = set(np.array(F)[split == "eval"])

    # expression bins: 5 quantile bins over genes in G (fixed before running)
    e_edges = np.quantile(gene_cpm, [0, .2, .4, .6, .8, 1.0])
    gene_ebin = np.clip(np.searchsorted(e_edges, gene_cpm, side="right") - 1, 0, 4)

    # prior population: all GW perturbations except eval targets (same as before)
    se_pool, b_pool, eb_pool = [], [], []
    for c in gw_cols:
        if c in eval_set:
            continue
        b, s = col(gl_tb, c, rg), col(gs_tb, c, rg)
        m = np.isfinite(b) & np.isfinite(s) & (s > 0)
        j = gpos.get(s2e.get(c, ""))
        if j is not None:
            m[j] = False
        se_pool.append(s[m].astype(np.float32))
        b_pool.append(b[m].astype(np.float32))
        eb_pool.append(gene_ebin[m].astype(np.int8))
    se_pool, b_pool, eb_pool = map(np.concatenate, (se_pool, b_pool, eb_pool))
    s_edges = np.quantile(se_pool, [0, .2, .4, .6, .8, 1.0])
    sb_pool = np.clip(np.searchsorted(s_edges, se_pool, side="right") - 1, 0, 4)
    b2 = b_pool.astype(np.float64) ** 2 - se_pool.astype(np.float64) ** 2
    tau2_se = np.array([max(float(b2[sb_pool == k].mean()), 0.0) for k in range(5)])
    tau2_ex = np.array([max(float(b2[eb_pool == k].mean()), 0.0) for k in range(5)])
    n_pool = len(b2)
    del se_pool, b_pool, eb_pool, sb_pool, b2

    B0 = np.where(valid, BETA, 0.0)
    E = np.where(valid, ESS, 0.0)
    O = np.where(valid, OURS, 0.0)
    se_ok = np.where(np.isfinite(SE), SE, 1.0)
    Tse = tau2_se[np.clip(np.searchsorted(s_edges, se_ok, side="right") - 1, 0, 4)]
    Tex = np.broadcast_to(tau2_ex[gene_ebin][None, :], B0.shape)
    Bsh_se = np.where(valid, BETA * Tse / (Tse + se_ok ** 2), 0.0)
    Bsh_ex = np.where(valid, BETA * Tex / (Tex + se_ok ** 2), 0.0)
    dev = split == "dev"

    def agg_rse_nm(P, idx, ref_norm2):
        n2 = (P[idx] ** 2).sum()
        k = np.sqrt(ref_norm2 / n2) if n2 > 0 else 0.0
        return ((k * P[idx] - E[idx]) ** 2).sum() / (E[idx] ** 2).sum()

    def pick_alpha(Bsh):
        ref = (B0[dev] ** 2).sum()
        scores = {a: agg_rse_nm((1 - a) * B0 + a * Bsh, dev, ref) for a in ALPHAS}
        best = min(ALPHAS, key=lambda a: (round(scores[a], 6), a))
        return best, scores

    a_se, sc_se = pick_alpha(Bsh_se)
    a_ex, sc_ex = pick_alpha(Bsh_ex)
    c_unif = float((B0[dev] * E[dev]).sum() / (B0[dev] ** 2).sum())
    cands = {"ours (pc=1e5)": O, "nadig (unshrunk)": B0, f"uniform c={c_unif:.3f}": c_unif * B0,
             f"SE-bin a={a_se}": (1 - a_se) * B0 + a_se * Bsh_se}
    for a in ALPHAS:
        cands[f"expr-bin a={a}"] = (1 - a) * B0 + a * Bsh_ex
    sel_name = f"expr-bin a={a_ex}"

    zq = np.sqrt(np.where(valid, (BETA / se_ok) ** 2, 0).sum(1) / valid.sum(1))
    q4 = zq >= np.quantile(zq, 0.75)

    def per_target(P, sidx):
        """norm-matched per-target RSE and identification ranks for every target of the split."""
        Ps, Es = P[sidx], E[sidx]
        ref = (B0[sidx] ** 2).sum()
        n2 = (Ps ** 2).sum()
        k = np.sqrt(ref / n2) if n2 > 0 else 0.0
        rse = ((k * Ps - Es) ** 2).sum(1) / ((Es ** 2).sum(1) + 1e-300)
        drop = np.zeros(len(genes), bool)
        for t in np.array(F)[sidx]:
            j = gpos.get(s2e[t])
            if j is not None:
                drop[j] = True
        keep = ~drop
        out = {"rse": rse, "zeroed": int((np.linalg.norm(Ps, axis=1) == 0).sum())}
        for lab, X, Y in [("rank_raw", Ps, Es), ("rank_cen", Ps - Ps.mean(0), Es - Es.mean(0))]:
            Xn = X[:, keep] / (np.linalg.norm(X[:, keep], axis=1, keepdims=True) + 1e-300)
            Yn = Y[:, keep] / (np.linalg.norm(Y[:, keep], axis=1, keepdims=True) + 1e-300)
            S = Xn @ Yn.T
            true = np.diag(S)
            out[lab] = (S > true[:, None]).sum(1) / (S.shape[1] - 1)
        return out

    L = ["# Expression-binned prior vs current K562 delta (fixed design; second eval look)\n",
         "## Eval-usage history (this split is a development check, not an untouched test)",
         "- Before the split existed, Essential was viewed in aggregate (reports/nadig_replicate_check.md, 10/10).",
         "- Eval look 1 (10/10): reports/shrink_partial_eval.md -- SE-bin partial shrinkage; outcome: SE-bin dropped "
         "as a production candidate.",
         "- Eval look 2 (this report): expression-binned prior. Rules for bins, alpha selection and verdict were "
         "fixed in the script docstring before running.\n",
         "## Design (unchanged from look 1 except the prior's strata)",
         f"- Targets F {len(F)} (dev {dev.sum()}, eval {(~dev).sum()}); genes G {len(genes)}; own gene excluded; "
         "identification rank removes the own genes of ALL targets in the comparison set (the whole split) at once "
         "-- this was already the case in look 1 (shrink_partial_eval.py, `drop`/`keep_g`).",
         f"- Prior population: {n_pool:,} GW entries (all GW perturbations except eval targets).",
         f"- SE-bin tau2 {np.round(tau2_se, 4).tolist()} (edges {np.round(s_edges, 3).tolist()}).",
         f"- Expr-bin tau2 {np.round(tau2_ex, 4).tolist()} (K562 control CPM edges {np.round(e_edges, 2).tolist()}).",
         f"- Dev alpha choice (norm-matched aggregate RSE): SE-bin {dict((a, round(v, 4)) for a, v in sc_se.items())} "
         f"-> {a_se}; expr-bin {dict((a, round(v, 4)) for a, v in sc_ex.items())} -> {a_ex}. Uniform c (dev) {c_unif:.4f}.\n"]

    for part in ["dev", "eval"]:
        sidx = split == part
        res = {n: per_target(P, sidx) for n, P in cands.items()}
        qs = q4[sidx]
        base = res["ours (pc=1e5)"]
        L.append(f"## {part}: paired differences vs ours (pc=1e5), per target, identical target set "
                 f"(n all {sidx.sum()}, GW-Q4 {qs.sum()}, non-Q4 {(~qs).sum()})\n")
        L.append("| candidate | zeroed | subset | norm-matched RSE: ours / cand / mean diff (improved %) | "
                 "centered ident. rank: ours / cand / mean diff (improved %) | raw ident. rank mean diff |")
        L.append("|---|---|---|---|---|---|")
        for n, r in res.items():
            if n == "ours (pc=1e5)":
                continue
            for sub, m in [("all", np.ones(len(qs), bool)), ("GW-Q4", qs), ("non-Q4", ~qs)]:
                d_rse = r["rse"][m] - base["rse"][m]
                d_rc = r["rank_cen"][m] - base["rank_cen"][m]
                d_rr = r["rank_raw"][m] - base["rank_raw"][m]
                L.append(f"| {n}{' (dev-selected)' if n == sel_name else ''} | {r['zeroed']} | {sub} | "
                         f"{base['rse'][m].mean():.3f} / {r['rse'][m].mean():.3f} / {d_rse.mean():+.4f} "
                         f"({(d_rse < 0).mean():.0%}) | {base['rank_cen'][m].mean():.4f} / {r['rank_cen'][m].mean():.4f} / "
                         f"{d_rc.mean():+.4f} ({(d_rc < 0).mean():.0%}) | {d_rr.mean():+.4f} |")
        if part == "eval":
            r = res[sel_name]
            better_rse = (r["rse"] - base["rse"]).mean() < 0
            better_rank = (r["rank_cen"] - base["rank_cen"]).mean() < 0
            verdict = ("BEATS current on both" if better_rse and better_rank else
                       "TRADE-OFF (only one of RSE / rank better)" if better_rse or better_rank else
                       "does NOT beat current")
            L.append(f"\n**Pre-registered verdict for {sel_name} on eval (all targets): {verdict}** "
                     f"(RSE better: {better_rse}; centered rank better: {better_rank}).\n")
    L.append("Notes: lower is better for both RSE and rank; 'improved %' = share of targets where the candidate is "
             "lower than ours. Norm matching = one scalar per split to unshrunk Nadig's total squared norm "
             "(diagnostic, separate from production B matching); ranks are scale-invariant.")
    REPORT.write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
