"""Task 2 follow-up (2026-09-08): which control-derived distance from the
transcription source (Orion HCT116+HEK293T) predicts the transfer-vs-
co-expression regime?

Observed regime (this session's coexpr_accuracy_coverage_curve.md, matching
the user's numbers):
    Jurkat : coexpr 0.673 > transfer 0.634   -> "co-expression wins"
    RPE1   : transfer 0.598 > coexpr 0.557   -> "transfer wins"
so sign(coexpr_acc - transfer_acc): Jurkat +0.040, RPE1 -0.041.

The plain NTC log-CPM Pearson distance (Jurkat 1-r=0.318, RPE1 0.349) gets
the ORDER wrong (calls Jurkat closer). This tries several control-only
distances to see if any recovers the regime order, so a D/E/F context can
be placed without ground truth.

Distances tried, all between the hold-out line's own NTC profile/structure
and Orion's pooled NTC, on the shared axis:
  d1  1 - pearson r of log1p(CPM), all shared genes > 0.1 CPM   (the failing one)
  d2  1 - spearman r of the same
  d3  1 - pearson r restricted to the top-2000 most-variable genes
      (variable = highest CV across Orion's per-(cell_line,context) NTC pseudobulks)
  d4  1 - pearson r restricted to TF / chromatin-factor genes (the panel type)
  d5  mean |log2( holdout_CPM / orion_CPM )| over expressed genes  (fold-scale)
  d6  1 - cosine of the two NTC *detection-rate* vectors (frac cells with count>0)
      -- needs single cell; uses the hold-out real.h5ad NTC and, for Orion,
      is skipped (no orion single-cell here) -> reported only for the holdout
      vs its own... (dropped; kept d1..d5)

CLI: uv run --no-sync python scripts/transcription_source_distance.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
import anndata as ad  # noqa: E402
from scipy.stats import spearmanr  # noqa: E402
from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference, resolve_active_axis  # noqa: E402

REPORT = REPO / "reports" / "transcription_source_distance.md"
LINES = [
    ("Jurkat", REPO / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "real.h5ad", 0.040),
    ("RPE1", REPO / "data" / "interim" / "eval_bundle_v2" / "RPE1" / "real.h5ad", -0.041),
]


def orion_ntc_pseudobulks(axis_ids):
    pb = pd.read_parquet(REPO / "data" / "processed" / "orion" / "pseudobulk.parquet")
    ntc = pb[pb["target_gene"] == "non-targeting"]
    mats = []
    for r in ntc.itertuples(index=False):
        c = np.asarray(r.counts, dtype=np.float64)
        if c.shape[0] == len(axis_ids):
            mats.append(c / max(c.sum(), 1.0) * 1e6)
    M = np.vstack(mats)  # (n_pseudobulk, G) CPM
    return M, M.mean(0)


def tf_gene_mask(axis_ids):
    """TF / chromatin-factor genes among the axis (dorothea + tf_lists)."""
    sym2ens = load_symbol_to_ensembl_reference()
    tf_syms = set()
    for p in [REPO / "data" / "external" / "tf_lists", REPO / "data" / "external" / "dorothea"]:
        if not p.exists():
            continue
        for f in p.rglob("*"):
            if f.suffix in (".txt", ".csv", ".tsv"):
                try:
                    txt = f.read_text().splitlines()
                    for line in txt[:20000]:
                        tok = line.replace(",", " ").replace("\t", " ").split()
                        if tok:
                            tf_syms.add(tok[0])
                except Exception:
                    pass
    tf_ens = {sym2ens.get(s) for s in tf_syms} - {None}
    return np.array([g in tf_ens for g in axis_ids]), len(tf_ens)


def holdout_ntc_cpm(real_path, axis_ids, gene_pos_axis):
    real = ad.read_h5ad(real_path)
    genes = list(real.var_names)
    m = (real.obs["target_gene"] == "non-targeting").to_numpy()
    X = np.asarray(real.X[m].todense() if hasattr(real.X, "todense") else real.X[m], dtype=np.float64)
    bulk = X.sum(0)
    cpm = np.zeros(len(axis_ids))
    for g, li in ((g, i) for i, g in enumerate(genes)):
        ai = gene_pos_axis.get(g)
        if ai is not None:
            cpm[ai] = bulk[li]
    return cpm / max(cpm.sum(), 1.0) * 1e6


def dist_set(h_cpm, o_cpm, o_mat, tf_mask):
    keep = (h_cpm > 0.1) & (o_cpm > 0.1)
    lh, lo = np.log1p(h_cpm[keep]), np.log1p(o_cpm[keep])
    d1 = 1 - float(np.corrcoef(lh, lo)[0, 1])
    d2 = 1 - float(spearmanr(lh, lo).statistic)
    # top-2000 most variable across orion NTC pseudobulks
    with np.errstate(divide="ignore", invalid="ignore"):
        cv = o_mat.std(0) / np.maximum(o_mat.mean(0), 1e-9)
    var_mask = np.zeros(len(h_cpm), dtype=bool)
    var_mask[np.argsort(cv)[-2000:]] = True
    vk = keep & var_mask
    d3 = 1 - float(np.corrcoef(np.log1p(h_cpm[vk]), np.log1p(o_cpm[vk]))[0, 1]) if vk.sum() > 10 else np.nan
    tk = keep & tf_mask
    d4 = 1 - float(np.corrcoef(np.log1p(h_cpm[tk]), np.log1p(o_cpm[tk]))[0, 1]) if tk.sum() > 10 else np.nan
    d5 = float(np.mean(np.abs(np.log2((h_cpm[keep] + 1e-9) / (o_cpm[keep] + 1e-9)))))
    return {"n_shared": int(keep.sum()), "d1_1-pearson_all": d1, "d2_1-spearman_all": d2,
            "d3_1-pearson_var2k": d3, "d4_1-pearson_TF": d4, "d5_mean_abs_log2ratio": d5}


def main():
    axis = resolve_active_axis()
    axis_ids = axis.ensembl_ids
    gpa = {g: i for i, g in enumerate(axis_ids)}
    o_mat, o_cpm = orion_ntc_pseudobulks(axis_ids)
    tf_mask, n_tf = tf_gene_mask(axis_ids)
    print(f"orion NTC pseudobulks: {o_mat.shape}; TF genes on axis: {int(tf_mask.sum())} (of {n_tf} resolved)")

    rows = []
    for label, real_path, regime in LINES:
        h_cpm = holdout_ntc_cpm(real_path, axis_ids, gpa)
        d = dist_set(h_cpm, o_cpm, o_mat, tf_mask)
        d["line"] = label
        d["coexpr_minus_transfer_acc"] = regime
        rows.append(d)
        print(label, {k: round(v, 4) if isinstance(v, float) else v for k, v in d.items()})

    df = pd.DataFrame(rows)[["line", "coexpr_minus_transfer_acc", "n_shared",
                             "d1_1-pearson_all", "d2_1-spearman_all", "d3_1-pearson_var2k",
                             "d4_1-pearson_TF", "d5_mean_abs_log2ratio"]]
    out = ["# Which control-only distance predicts the transfer-vs-coexpr regime?\n",
           "Regime signal = coexpr_acc - transfer_acc (positive -> lean co-expression, "
           "the hold-out is 'far' from Orion). Jurkat +0.040, RPE1 -0.041.\n",
           "A distance metric 'works' if it ranks Jurkat > RPE1 (Jurkat farther).\n"]
    out.append("| " + " | ".join(df.columns) + " |")
    out.append("|" + "|".join(["---"] * len(df.columns)) + "|")
    for _, r in df.iterrows():
        out.append("| " + " | ".join(f"{r[c]:.4f}" if isinstance(r[c], (float, np.floating)) else str(r[c])
                                     for c in df.columns) + " |")
    out.append("")
    for c in ["d1_1-pearson_all", "d2_1-spearman_all", "d3_1-pearson_var2k",
              "d4_1-pearson_TF", "d5_mean_abs_log2ratio"]:
        jv, rv = df[df.line == "Jurkat"][c].iloc[0], df[df.line == "RPE1"][c].iloc[0]
        verdict = "PREDICTS regime (Jurkat farther)" if jv > rv else "wrong order"
        out.append(f"- **{c}**: Jurkat {jv:.4f} vs RPE1 {rv:.4f} -> {verdict}")
    REPORT.write_text("\n".join(out))
    df.to_csv(REPO / "reports" / "transcription_source_distance.csv", index=False)
    print(f"\nwritten {REPORT}")


if __name__ == "__main__":
    main()
