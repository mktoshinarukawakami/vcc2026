"""Same-estimator replicate check: Nadig K562-GenomeWide vs K562-Essential (both DESeq2 pseudobulk, figshare
29498366), on perturbations present in both screens.

Questions:
  1. How well do the two screens' LFC vectors agree per target (raw and across-target-centered cosine,
     target's own gene excluded), by effect-strength quartile? Compare with our GWPS-bulk reconstruction's
     2026-10-01 replicate result (centered cosine Q4 0.072).
  2. Are the SEs calibrated? z_diff = (LFC_gw - LFC_ess) / sqrt(SE_gw^2 + SE_ess^2). If both estimate the same
     effect with correct SEs, sd(z_diff) ~ 1. The screens differ (timepoint, library, batches), so sd > 1 is
     expected; this measures how much extra spread there is, by expression/SE bin.
  3. Does SE-based shrinkage of the GW estimate move it toward the held-out Essential estimate?
     Per target p: beta_shrunk[g] = LFC[g] * tau2 / (tau2 + SE[g]^2), tau2 = max(0, mean(LFC^2 - SE^2)) over that
     target's genes (method-of-moments normal prior). Compare cosine(GW, Ess) before/after shrinking GW only.
     Essential is held out (never used to fit anything).
Also: our current production K562 delta (GWPS-bulk reconstruction, pc=1e5) vs Nadig Essential on the same
targets, as the baseline the shrinkage has to beat.

CLI: .venv-ce/bin/python3 scripts/nadig_replicate_check.py
"""
from __future__ import annotations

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
REPORT = REPO / "reports" / "nadig_replicate_check.md"


def load_pair(lfc_tb, se_tb):
    rows = [r.split(".")[0] for r in lfc_tb.column("gene_ens").to_pylist()]
    cols = lfc_tb.column_names[1:]
    L = np.column_stack([lfc_tb.column(c).to_numpy(zero_copy_only=False) for c in cols]).astype(np.float64)
    S = np.column_stack([se_tb.column(c).to_numpy(zero_copy_only=False) for c in cols]).astype(np.float64)
    return rows, cols, L, S


def cosines(A, B):
    num = (A * B).sum(axis=1)
    den = np.linalg.norm(A, axis=1) * np.linalg.norm(B, axis=1) + 1e-30
    return num / den


def main():
    gw_rows, gw_cols, GL, GS = load_pair(pq.read_table(INT / "k562gw_lfc.parquet"), pq.read_table(INT / "k562gw_se.parquet"))
    es_rows, es_cols, EL, ES = load_pair(read_matrix(RAW / "K562Essential_Log2FoldChange.csv.gz"),
                                         read_matrix(RAW / "K562Essential_lfcSE.csv.gz"))
    genes = sorted(set(gw_rows) & set(es_rows))
    targets = sorted(set(gw_cols) & set(es_cols))
    gi = {g: i for i, g in enumerate(gw_rows)}
    ei = {g: i for i, g in enumerate(es_rows)}
    gc = {c: j for j, c in enumerate(gw_cols)}
    ec = {c: j for j, c in enumerate(es_cols)}
    rg = np.array([gi[g] for g in genes]); re_ = np.array([ei[g] for g in genes])
    cg = np.array([gc[t] for t in targets]); ce = np.array([ec[t] for t in targets])
    gl, gs = GL[np.ix_(rg, cg)].T, GS[np.ix_(rg, cg)].T  # targets x genes
    el, es = EL[np.ix_(re_, ce)].T, ES[np.ix_(re_, ce)].T
    del GL, GS, EL, ES

    from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference
    sym2ens = load_symbol_to_ensembl_reference()
    gpos = {g: i for i, g in enumerate(genes)}
    valid = np.isfinite(gl) & np.isfinite(gs) & np.isfinite(el) & np.isfinite(es) & (gs > 0) & (es > 0)
    for k, t in enumerate(targets):  # own gene out
        j = gpos.get(sym2ens.get(t, ""), None)
        if j is not None:
            valid[k, j] = False
    A = np.where(valid, gl, 0.0)
    B = np.where(valid, el, 0.0)
    strength = np.sqrt(((np.where(valid, el / es, 0.0)) ** 2).mean(axis=1))  # Essential-side RMS z
    q = pd.qcut(strength, 4, labels=["Q1", "Q2", "Q3", "Q4"])

    def table(Ax, Bx, label, qq=None):
        qq = q if qq is None else qq
        raw = cosines(Ax, Bx)
        cen = cosines(Ax - Ax.mean(axis=0), Bx - Bx.mean(axis=0))
        nz = np.linalg.norm(Ax, axis=1) > 0
        # relative squared error against the held-out screen (magnitude-sensitive; cosine is not)
        rse = ((Ax - Bx) ** 2).sum(axis=1) / ((Bx ** 2).sum(axis=1) + 1e-30)
        out = []
        for lv in ["all", "Q1", "Q2", "Q3", "Q4"]:
            m = np.ones(len(raw), bool) if lv == "all" else np.asarray(qq == lv)
            mz = m & nz
            out.append(f"| {label} | {lv} | {np.median(raw[m]):.3f} | {np.median(cen[m]):.3f} | "
                       f"{np.median(raw[mz]) if mz.any() else float('nan'):.3f} ({mz.sum()}/{m.sum()}) | "
                       f"{np.median(rse[m]):.3f} |")
        return out, raw, cen

    L = ["# Same-estimator replicate check: Nadig K562-GenomeWide vs K562-Essential\n",
         f"Shared perturbations: {len(targets)}; shared measured genes: {len(genes)}; valid (both LFC and SE finite, "
         f"own gene excluded) entries: {valid.mean():.1%}. Strength quartiles = Essential-side RMS z per target "
         "(the held-out side), so GW noise does not choose the bins.\n",
         "## 1. Per-target agreement (cosine, median)\n",
         "| GW estimate | quartile | raw cosine | centered cosine | raw cosine, non-zero targets only (n) | "
         "relative squared error vs Essential, median |", "|---|---|---|---|---|---|"]
    t1, raw0, cen0 = table(A, B, "Nadig GW LFC (unshrunk)")
    L += t1

    # 3. shrinkage toward 0 with a per-target normal prior (GW side only)
    lfc2 = np.where(valid, gl ** 2, np.nan)
    se2 = np.where(valid, gs ** 2, np.nan)
    tau2 = np.clip(np.nanmean(lfc2 - se2, axis=1), 0, None)
    w = tau2[:, None] / (tau2[:, None] + np.where(valid, gs ** 2, 1.0))
    As = np.where(valid, gl * w, 0.0)
    t2, raw1, cen1 = table(As, B, "Nadig GW, SE-shrunk (per-target tau2)")
    L += t2
    # variant B: prior variance pooled across targets within SE quintiles (per-target MoM collapses to 0 when
    # SEs are slightly conservative at low expression -- see reports/nadig_k562gw_qc.md follow-up)
    se_v = gs[valid]
    edges = np.quantile(se_v, [0, .2, .4, .6, .8, 1.0])
    bins = np.clip(np.searchsorted(edges, gs, side="right") - 1, 0, 4)
    tau2_bin = np.zeros(5)
    for b in range(5):
        m = valid & (bins == b)
        tau2_bin[b] = max(np.mean(gl[m] ** 2 - gs[m] ** 2), 0.0)
    tb = tau2_bin[bins]
    wb = np.where(valid, tb / (tb + gs ** 2 + 1e-30), 0.0)
    Ab = np.where(valid, gl * wb, 0.0)
    t3, raw2, cen2 = table(Ab, B, "Nadig GW, SE-shrunk (tau2 per SE quintile, pooled)")
    L += t3
    L += [f"\nPooled tau2 by SE quintile (Q1 = most precise): " + ", ".join(f"{t:.4f}" for t in tau2_bin)
          + f"; median shrink factor {np.median(wb[valid]):.3f}. Paired centered-cosine change vs unshrunk: "
          f"median {np.median(cen2 - cen0):+.3f}, improved for {(cen2 > cen0).mean():.1%} of targets."]
    L += ["\nPer-target-tau2 variant: beta * tau2/(tau2+SE^2), tau2 per target by method of moments on that target's own GW "
          f"genes (Essential never used). tau2 median {np.median(tau2):.4f}; median shrink factor over valid "
          f"entries {np.median(w[valid]):.3f}; targets with tau2=0 (shrunk to 0 entirely): {(tau2 == 0).sum()}.",
          f"Paired change in centered cosine (shrunk - unshrunk): median {np.median(cen1 - cen0):+.3f}, improved "
          f"for {(cen1 > cen0).mean():.1%} of targets.\n"]

    # our production K562 delta vs Essential
    try:
        from renderer_transfer_backbone_gwps import load_gwps_bulk_k562
        from vcc2026.harmonize.genes import resolve_active_axis
        canon = list(resolve_active_axis().ensembl_ids)
        cpos = {g: i for i, g in enumerate(canon)}
        ens = {t: sym2ens.get(t) for t in targets}
        ours = load_gwps_bulk_k562([e for e in ens.values() if e], canon, {g: i for i, g in enumerate(canon)},
                                   pseudo_count=1e5)
        keep = [k for k, t in enumerate(targets) if ens[t] in ours]
        gcan = np.array([cpos.get(g, -1) for g in genes])
        O = np.zeros((len(keep), len(genes)))
        for r, k in enumerate(keep):
            v = ours[ens[targets[k]]]
            O[r] = np.where(gcan >= 0, v[np.clip(gcan, 0, None)], 0.0)
        vk = valid[keep] & (gcan >= 0)[None, :]
        Ok, Bk, Ak = np.where(vk, O, 0.0), np.where(vk, B[keep], 0.0), np.where(vk, A[keep], 0.0)
        qk = q[keep]
        L += ["\n### Same 1993 targets: our production K562 delta vs Nadig GW, both against Nadig Essential\n",
              "| estimate | quartile | raw cosine | centered cosine | raw cosine, non-zero (n) | relative squared error |",
              "|---|---|---|---|---|---|"]
        for lab, X in [("ours (GWPS-bulk recon, pc=1e5)", Ok), ("Nadig GW LFC", Ak)]:
            L += table(X, Bk, lab, qk)[0]
    except Exception as ex:  # report, don't hide
        L.append(f"\n(our-delta comparison failed: {ex!r})")

    # 2. SE calibration
    zd = np.where(valid, (gl - el) / np.sqrt(gs ** 2 + es ** 2), np.nan)
    sebin = pd.qcut(np.sqrt(gs ** 2 + es ** 2)[valid], 5, labels=False)
    L += ["\n## 2. SE calibration across screens\n",
          f"z_diff = (LFC_gw - LFC_ess)/sqrt(SE_gw^2+SE_ess^2) over valid entries: sd {np.nanstd(zd):.3f}, "
          f"robust sd (1.4826*MAD) {1.4826 * np.nanmedian(np.abs(zd - np.nanmedian(zd))):.3f}, "
          f"|z_diff|>3 {np.nanmean(np.abs(zd) > 3):.4f} (N(0,1): 0.0027).",
          "Robust sd by combined-SE quintile (Q1 = most precise): " + ", ".join(
              f"Q{b + 1} {1.4826 * np.median(np.abs(zd[valid][sebin == b] - np.median(zd[valid][sebin == b]))):.2f}"
              for b in range(5)),
          "sd > 1 mixes real between-screen differences (different experiment/timepoint) with SE "
          "miscalibration; it is an upper bound on miscalibration, not a measurement of it.\n"]
    REPORT.write_text("\n".join(L))
    print("\n".join(L))


if __name__ == "__main__":
    main()
