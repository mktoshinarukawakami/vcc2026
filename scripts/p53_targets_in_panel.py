"""Redesigned p53 verification (2026-08-27), replacing the RPL*/RPS*-based
p53_gating_experiment.py design after discovering RPL*/RPS* genes are absent
from BOTH the VCC2026 18,533-gene scored panel and the 300 official targets
(orion marks every RPL*/RPS* target row kd_quality="gene_not_on_axis" --
confirmed a real data-panel property, not a resolution bug). The 12 p53
target genes ARE in the scored panel, so p53-status-aware gating remains
relevant -- it just needs to be tested against whichever of the ACTUAL 300
official targets induce a p53 response, not against ribosomal genes that
can never be a VCC2026 target.

For each of the 300 official targets: mean log2fc across the 12 p53 target
genes in orion HCT116 (p53 WT) and HEK293T (p53 attenuated, not fully null --
Task 1 measured +0.06 to +0.90 residual induction on RPL/RPS knockdown,
so the gate here is continuous, not binary).
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))
from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference, resolve_active_axis  # noqa: E402

REPORT_PATH = REPO_ROOT / "reports" / "p53_targets_in_panel.md"

P53_TARGETS = ["CDKN1A", "MDM2", "GADD45A", "SESN1", "SESN2", "ZMAT3", "RRM2B",
               "BTG2", "PHLDA3", "TP53I3", "AEN", "TNFRSF10B"]
WATCH_CATEGORIES = {
    "spliceosome": ["SF3B1", "SNRPD1", "PRPF8", "EFTUD2"],
    "proteasome": None,  # matched by PSM* prefix below
    "DNA replication/repair": ["POLA1", "ATR", "CHEK1"],  # MCM* matched by prefix
    "MDM2 itself": ["MDM2"],
}


def per_target_p53_lfc(cell_line: str, targets_ens: list[str], p53_ens: dict[str, str]) -> pd.Series:
    pb = pd.read_parquet(REPO_ROOT / "data" / "processed" / "orion" / "pseudobulk.parquet")
    sub = pb[pb["cell_line"] == cell_line]
    ntc = sub[sub["target_gene"] == "non-targeting"].iloc[0]
    ntc_counts = np.asarray(ntc.counts, dtype=np.float64)
    ntc_cpm = ntc_counts / max(ntc.total_umi, 1) * 1e6

    axis = resolve_active_axis()
    pos = {e: i for i, e in enumerate(axis.ensembl_ids)}
    p53_pos = [pos[e] for e in p53_ens.values() if e in pos]

    rows = sub[(sub["target_gene"].isin(targets_ens)) & (sub["kd_quality"].isin(["pass", "fail"]))]
    out = {}
    for r in rows.itertuples(index=False):
        counts = np.asarray(r.counts, dtype=np.float64)
        mask = np.asarray(r.detected_mask, dtype=bool)
        cpm = counts / max(r.total_umi, 1) * 1e6
        vals = []
        for p in p53_pos:
            if mask[p] and ntc_cpm[p] > 0:
                vals.append(float(np.log2((cpm[p] + 1e-9) / (ntc_cpm[p] + 1e-9))))
        if vals:
            out[r.target_gene] = float(np.mean(vals))
    return pd.Series(out)


def main() -> None:
    sym2ens = load_symbol_to_ensembl_reference()
    ens2sym = {v: k for k, v in sym2ens.items()}
    p53_ens = {g: sym2ens[g] for g in P53_TARGETS if g in sym2ens}
    print(f"p53 target genes resolved: {len(p53_ens)}/{len(P53_TARGETS)}")

    perts = pd.read_csv(REPO_ROOT / "data" / "external" / "vcc_2026_controls" / "pert_counts.csv")["target_gene"].tolist()
    perts_ens = [sym2ens[p] for p in perts if p in sym2ens]
    print(f"{len(perts_ens)}/{len(perts)} official targets resolved to Ensembl")

    print("computing per-target p53-module mean lfc in HCT116 and HEK293T...")
    hct116 = per_target_p53_lfc("HCT116", perts_ens, p53_ens)
    hek293t = per_target_p53_lfc("HEK293T", perts_ens, p53_ens)

    df = pd.DataFrame({"hct116_p53_lfc": hct116, "hek293t_p53_lfc": hek293t}).dropna(how="all")
    df["symbol"] = [ens2sym.get(e, e) for e in df.index]
    df["hct116_p53_lfc"] = df["hct116_p53_lfc"].fillna(0.0)
    df["hek293t_p53_lfc"] = df["hek293t_p53_lfc"].fillna(0.0)

    # Continuous p53-dependency: how much of HCT116's induction is NOT
    # reproduced in HEK293T's (partially leaky) response. Clipped to [0,1] --
    # only meaningful when HCT116 itself shows positive induction.
    with np.errstate(divide="ignore", invalid="ignore"):
        dependency = np.where(
            df["hct116_p53_lfc"] > 0,
            np.clip(1.0 - (df["hek293t_p53_lfc"] / df["hct116_p53_lfc"]), 0.0, 1.0),
            0.0,
        )
    df["p53_dependency"] = dependency
    df = df.sort_values("hct116_p53_lfc", ascending=False)

    n_covered = len(df)
    # "shows a p53-dependent response": HCT116 induction is meaningfully positive
    # AND dependency (fraction not reproduced in HEK293T) is meaningfully high.
    # Thresholds are illustrative, not fitted -- the continuous columns are the
    # actual deliverable for gating; this count is just a headline number.
    dependent = df[(df["hct116_p53_lfc"] > 0.2) & (df["p53_dependency"] > 0.5)]

    lines = ["# p53-dependent response among the 300 official VCC2026 targets\n"]
    lines.append(f"{n_covered}/{len(perts)} official targets had usable orion HCT116 and/or HEK293T pseudobulk "
                 "(pass/fail kd_quality) to compute a p53-module score. Gate is continuous "
                 "(`p53_dependency` column, [0,1]), not binary -- HEK293T shows partial residual p53 activity "
                 "(Task 1: +0.06 to +0.90 on RPL/RPS knockdown), so it is never treated as a clean zero.\n")
    lines.append(f"**{len(dependent)}/{n_covered} targets show a p53-dependent response** "
                 "(illustrative screen: HCT116 p53-module mean log2fc > 0.2 AND p53_dependency > 0.5). "
                 "This count sets the ceiling on how much p53 gating can matter for this submission -- "
                 "if it were 0, gating would have nothing to act on; if it's a sizeable fraction, gating is "
                 "worth the implementation cost.\n")

    lines.append("## Top 20 by HCT116 p53-module induction\n")
    lines.append(df.head(20)[["symbol", "hct116_p53_lfc", "hek293t_p53_lfc", "p53_dependency"]].to_string())
    lines.append("")

    lines.append("## Watch categories: do known stress-response classes rank highly?\n")
    for cat, genes in WATCH_CATEGORIES.items():
        if cat == "proteasome":
            mask = df["symbol"].str.startswith("PSM", na=False)
        elif cat == "DNA replication/repair":
            mask = df["symbol"].isin(genes) | df["symbol"].str.startswith("MCM", na=False)
        else:
            mask = df["symbol"].isin(genes)
        sub = df[mask]
        if len(sub):
            sub_ranked = sub.copy()
            sub_ranked["rank"] = [df.index.get_loc(i) + 1 for i in sub_ranked.index]
            lines.append(f"### {cat} (n={len(sub)} in panel)\n")
            lines.append(sub_ranked[["symbol", "hct116_p53_lfc", "hek293t_p53_lfc", "p53_dependency", "rank"]]
                         .sort_values("rank").to_string(index=False))
            lines.append(f"(out of {n_covered} ranked targets)\n")
        else:
            lines.append(f"### {cat}: none of these genes are among the 300 official targets\n")
    lines.append("")

    df.to_csv(REPO_ROOT / "reports" / "p53_targets_in_panel_full.csv")
    lines.append(f"Full table (all {n_covered} targets): reports/p53_targets_in_panel_full.csv\n")

    REPORT_PATH.write_text("\n".join(lines))
    print(f"written {REPORT_PATH}")
    print(f"\n{len(dependent)}/{n_covered} targets show p53-dependent response")


if __name__ == "__main__":
    main()
