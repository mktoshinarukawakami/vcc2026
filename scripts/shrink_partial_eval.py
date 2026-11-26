"""Partial SE-shrinkage of the Nadig K562-GW estimate, judged against the K562-Essential screen
(2026-10-10 user spec). Lightweight: no rendering, single process, streams GW columns.

Candidates (all on ONE fixed target set, gene mask, centering and aggregation):
  zero       predict 0
  ours       current production K562 delta (GWPS-bulk reconstruction, pc=1e5)
  nadig      Nadig GW LFC, unshrunk (= alpha 0)
  a0.25/a0.5/a1   beta_a = (1-a) beta_Nadig + a beta_shrunk, beta_shrunk = beta * tau2_b/(tau2_b + SE^2) with
             tau2_b = max(0, mean(beta^2 - SE^2)) pooled per GW-SE quintile (Nadig beta with ITS OWN SE only)
  uniform    c * beta_Nadig, c fitted in closed form on the DEV split only
Diagnostic (not a candidate): every candidate rescaled by one scalar per split so its total squared norm equals
unshrunk Nadig's ("norm-matched"); separate from production B matching.

Fixed design:
  targets F   = in Nadig GW AND Nadig Essential AND our K562 table, GW column not all-NA
  genes G     = measured in GW AND Essential AND on our canonical axis
  valid[t,g]  = GW beta, GW SE, Essential beta finite, SE > 0, g != target t's own gene (own-gene KD = QC only)
  split       = sha256(target symbol) even -> dev, odd -> eval; FIXED. Prior bins/tau2 are estimated from GW
                only, on all GW perturbations EXCEPT eval targets. alpha choice and the uniform c use dev only.
  centering   = subtract the across-target mean within the split, each side separately, valid entries only
  GW-Q4       = top quartile of GW-side RMS z per target over F (GW information only)
Metrics per split x {all, GW-Q4}:
  relative squared error  sum_g (p-e)^2 / sum_g e^2 per target (median) and aggregated over targets
  cosine raw / centered   per target; paired difference vs Nadig on targets where both are computable
  identification rank     within the split, compare pred_t to every target's Essential profile (cosine, raw and
                          centered); all comparison-set target genes removed from the gene axis; normalized rank
                          0 = true target ranked first, 0.5 = chance. LFC-space proxy, NOT the production PDS.

CLI: .venv-ce/bin/python3 scripts/shrink_partial_eval.py
"""
from __future__ import annotations

import hashlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
from nadig_k562gw_extract import read_matrix  # noqa: E402

RAW = REPO / "data" / "raw" / "nadig_de"
INT = REPO / "data" / "interim" / "nadig_de"
REPORT = REPO / "reports" / "shrink_partial_eval.md"
ALPHAS = [0.25, 0.5, 1.0]


def split_of(sym: str) -> str:
    return "dev" if int(hashlib.sha256(sym.encode()).hexdigest(), 16) % 2 == 0 else "eval"


def rowcos(A, B):
    return (A * B).sum(1) / (np.linalg.norm(A, axis=1) * np.linalg.norm(B, axis=1) + 1e-300)


def main():
    from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference, resolve_active_axis
    from renderer_transfer_backbone_gwps import load_gwps_bulk_k562
    s2e = load_symbol_to_ensembl_reference()
    canon = list(resolve_active_axis().ensembl_ids)
    cpos = {g: i for i, g in enumerate(canon)}

    gl_tb = pq.read_table(INT / "k562gw_lfc.parquet")
    gs_tb = pq.read_table(INT / "k562gw_se.parquet")
    gw_rows = gl_tb.column("gene_ens").to_pylist()
    gw_cols = gl_tb.column_names[1:]
    es_l_tb = read_matrix(RAW / "K562Essential_Log2FoldChange.csv.gz")
    es_s_tb = read_matrix(RAW / "K562Essential_lfcSE.csv.gz")
    es_rows = es_l_tb.column("gene_ens").to_pylist()
    es_cols = es_l_tb.column_names[1:]

    genes = [g for g in gw_rows if g in set(es_rows) and g in cpos]
    gpos = {g: i for i, g in enumerate(genes)}
    rg = np.array([gw_rows.index(g) for g in genes]) if len(genes) < 50 else \
        np.array([{r: i for i, r in enumerate(gw_rows)}[g] for g in genes])
    epos = {r: i for i, r in enumerate(es_rows)}
    re_ = np.array([epos[g] for g in genes])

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
    BETA, SE, ESS, OURS = map(np.array, (BETA, SE, ESS, OURS))
    valid = np.isfinite(BETA) & np.isfinite(SE) & np.isfinite(ESS) & (SE > 0)
    for k, t in enumerate(F):
        j = gpos.get(s2e[t])
        if j is not None:
            valid[k, j] = False
    split = np.array([split_of(t) for t in F])
    eval_set = set(np.array(F)[split == "eval"])

    # ---- prior: SE-quintile pooled tau2 from GW only, all GW perturbations except eval targets ----
    se_pool, b_pool = [], []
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
    se_pool = np.concatenate(se_pool)
    b_pool = np.concatenate(b_pool)
    edges = np.quantile(se_pool, [0, .2, .4, .6, .8, 1.0])
    pb = np.clip(np.searchsorted(edges, se_pool, side="right") - 1, 0, 4)
    tau2 = np.array([max(float(np.mean(b_pool[pb == k].astype(np.float64) ** 2 - se_pool[pb == k].astype(np.float64) ** 2)), 0.0)
                     for k in range(5)])
    n_pool = len(se_pool)
    del se_pool, b_pool, pb
    bins = np.clip(np.searchsorted(edges, np.where(np.isfinite(SE), SE, 0), side="right") - 1, 0, 4)
    T = tau2[bins]
    B0 = np.where(valid, BETA, 0.0)
    Bsh = np.where(valid, BETA * T / (T + SE ** 2), 0.0)
    E = np.where(valid, ESS, 0.0)
    O = np.where(valid, OURS, 0.0)

    dev = split == "dev"
    c_unif = float((B0[dev] * E[dev]).sum() / (B0[dev] ** 2).sum())
    cands = {"zero": np.zeros_like(B0), "ours (pc=1e5)": O, "nadig (a=0)": B0}
    for a in ALPHAS:
        cands[f"a={a}"] = (1 - a) * B0 + a * Bsh
    cands[f"uniform c={c_unif:.3f}"] = c_unif * B0

    zq = np.sqrt(np.where(valid, (BETA / SE) ** 2, 0).sum(1) / valid.sum(1))
    q4 = zq >= np.quantile(zq, 0.75)

    # own-gene KD QC (not part of accuracy)
    kd = []
    for k, t in enumerate(F):
        j = gpos.get(s2e[t])
        if j is not None and np.isfinite(BETA[k, j]):
            kd.append(BETA[k, j])
    kd = np.array(kd)

    def metrics(P, idx):
        Pm, Em = P[idx], E[idx]
        rse_t = ((Pm - Em) ** 2).sum(1) / ((Em ** 2).sum(1) + 1e-300)
        rse_agg = ((Pm - Em) ** 2).sum() / (Em ** 2).sum()
        return rse_t, rse_agg

    lines = ["# Partial SE-shrinkage vs held-out K562-Essential (dev/eval split fixed)\n",
             f"Targets F = {len(F)} (dev {dev.sum()}, eval {(~dev).sum()}); genes G = {len(genes)}; valid entries "
             f"{valid.mean():.1%} (own gene excluded). GW-Q4 = top quartile of GW RMS z (n={q4.sum()}).",
             f"Prior: SE-quintile edges {np.round(edges, 3).tolist()}, tau2 = {np.round(tau2, 4).tolist()} "
             f"(from {n_pool:,} GW entries of all GW perturbations except eval targets; Essential not used).",
             f"Uniform c fitted on dev: {c_unif:.4f}. Own-gene KD QC over F: median {np.median(kd):.2f}, "
             f"<0 for {(kd < 0).mean():.1%} (QC only, excluded from accuracy).\n",
             "## Why the earlier baseline cosines differed (0.172 vs 0.166)\n",
             "0.172 = Nadig GW vs Essential over 2,053 shared targets and 8,202 shared genes; 0.166 = the same "
             "estimate over the 1,993 targets that also have our K562 delta and only genes on our canonical axis. "
             "Different target sets, gene masks, and (because centering subtracts the across-target mean) different "
             "centering means. Below, everything uses one F, one G and one centering rule.\n"]

    for part in ["dev", "eval"]:
        for sub in ["all", "GW-Q4"]:
            idx = (split == part) & (q4 if sub == "GW-Q4" else True)
            sidx = split == part  # comparison / centering set = whole split
            lines.append(f"\n## {part} / {sub} (n={idx.sum()})\n")
            lines.append("| candidate | zeroed targets | RSE median | RSE aggregate | RSE agg, norm-matched | "
                         "raw cos median | paired d raw cos vs nadig (n) | centered cos median | "
                         "paired d centered cos vs nadig (n) | ident. rank raw (top1) | ident. rank centered (top1) |")
            lines.append("|---|---|---|---|---|---|---|---|---|---|---|")
            Es = E[sidx]
            Ec = Es - Es.mean(0)
            # gene axis for ranking: drop every comparison-set target's own gene
            drop = np.zeros(len(genes), bool)
            for t in np.array(F)[sidx]:
                j = gpos.get(s2e[t])
                if j is not None:
                    drop[j] = True
            keep_g = ~drop
            sub_in_split = np.flatnonzero(idx[sidx])
            n0 = np.linalg.norm(B0[sidx]) ** 2
            base_raw = rowcos(B0[idx], E[idx])
            base_cen = rowcos((B0[sidx] - B0[sidx].mean(0))[sub_in_split], Ec[sub_in_split])
            for name, P in cands.items():
                Ps = P[sidx]
                zeroed = int((np.linalg.norm(P[idx], axis=1) == 0).sum())
                rse_t, rse_agg = metrics(P, idx)
                k = np.sqrt(n0 / (np.linalg.norm(Ps) ** 2)) if np.linalg.norm(Ps) > 0 else np.nan
                rse_nm = metrics(P * k, idx)[1] if np.isfinite(k) else np.nan
                if name == "zero":
                    lines.append(f"| {name} | {zeroed} | {np.median(rse_t):.3f} | {rse_agg:.3f} | n/a | n/a | n/a | "
                                 f"n/a | n/a | 0.500 (chance) | 0.500 (chance) |")
                    continue
                raw = rowcos(P[idx], E[idx])
                Pc = Ps - Ps.mean(0)
                cen = rowcos(Pc[sub_in_split], Ec[sub_in_split])
                ok = (np.linalg.norm(P[idx], axis=1) > 0) & (np.linalg.norm(B0[idx], axis=1) > 0)
                d_raw = np.median(raw[ok] - base_raw[ok])
                d_cen = np.median(cen[ok] - base_cen[ok])
                ranks = {}
                for lab, X, Y in [("raw", Ps, Es), ("cen", Pc, Ec)]:
                    Xn = X[:, keep_g] / (np.linalg.norm(X[:, keep_g], axis=1, keepdims=True) + 1e-300)
                    Yn = Y[:, keep_g] / (np.linalg.norm(Y[:, keep_g], axis=1, keepdims=True) + 1e-300)
                    S = Xn[sub_in_split] @ Yn.T
                    true = S[np.arange(len(sub_in_split)), sub_in_split]
                    r = (S > true[:, None]).sum(1) / (S.shape[1] - 1)
                    ranks[lab] = (r.mean(), (r == 0).mean())
                lines.append(f"| {name} | {zeroed} | {np.median(rse_t):.3f} | {rse_agg:.3f} | {rse_nm:.3f} | "
                             f"{np.median(raw):.3f} | {d_raw:+.4f} ({ok.sum()}) | {np.median(cen):.3f} | "
                             f"{d_cen:+.4f} ({ok.sum()}) | {ranks['raw'][0]:.3f} ({ranks['raw'][1]:.1%}) | "
                             f"{ranks['cen'][0]:.3f} ({ranks['cen'][1]:.1%}) |")
    lines += ["\nNotes: RSE 1.0 = as good as predicting zero. Norm-matched = one scalar per split so the candidate's "
              "total squared norm equals unshrunk Nadig's (diagnostic; cosine and ranks are scale-invariant so only "
              "RSE changes). Identification rank: mean normalized rank of the true target among all targets of the "
              "split, 0 best, 0.5 chance; an LFC-space proxy, not the production PDS. Eval rows were not used for "
              "any choice (prior, alpha, c)."]
    REPORT.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
