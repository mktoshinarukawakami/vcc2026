"""Panel characterization (2026-08-27): what do the 300 official VCC2026
targets actually look like? Feeds Layer 3's "how many genes to call per
perturbation" calibration directly -- a panel dominated by weak perturbations
needs conservative n_pred; targets with near-zero baseline expression in a
given context should get n_pred~0 there regardless of any transferred delta
(CRISPRi cannot suppress what isn't expressed).

1. Response strength from orion HCT116/HEK293T: ||delta|| per target (CPM>=5
   gate, pseudobulk-ratio, same method used throughout this session) plus an
   n_real ESTIMATE via the linear fit already established from Jurkat/RPE-1
   real Wilcoxon DE (amplitude -> n_real, r=0.88).
2. DepMap common-essential overlap (real download, verified figshare API,
   24Q4 release -- not guessed).
3. Functional category enrichment via Enrichr (GO Biological Process 2023,
   Reactome 2022) -- a real API call, not a fabricated category breakdown.
4. Baseline expression of the 300 targets in contexts A/B/C's real control
   profiles -- how many are already <5 CPM (CRISPRi has nothing to
   suppress).
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(REPO_ROOT / "src"))
from identify_context import load_axis_and_sym2ens, query_pseudobulk_cpm  # noqa: E402

REPORT_PATH = REPO_ROOT / "reports" / "panel_characterization.md"
CONTROLS_DIR = REPO_ROOT / "data" / "external" / "vcc_2026_controls"
DEPMAP_ESSENTIALS = REPO_ROOT / "data" / "external" / "depmap" / "CRISPRInferredCommonEssentials.csv"

# Linear fit from build_evaluation_bundle_v2.py's real Jurkat+RPE-1 Wilcoxon DE
# (pooled n=369 targets, r=0.88): n_real = 101.8 * amplitude - 1709.7
N_REAL_FIT_SLOPE = 101.8
N_REAL_FIT_INTERCEPT = -1709.7


def orion_target_amplitude(cell_line: str, targets_ens: list[str]) -> pd.Series:
    pb = pd.read_parquet(REPO_ROOT / "data" / "processed" / "orion" / "pseudobulk.parquet")
    sub = pb[pb["cell_line"] == cell_line]
    ntc = sub[sub["target_gene"] == "non-targeting"].iloc[0]
    ntc_counts = np.asarray(ntc.counts, dtype=np.float64)
    ntc_cpm = ntc_counts / max(ntc.total_umi, 1) * 1e6

    rows = sub[(sub["target_gene"].isin(targets_ens)) & (sub["kd_quality"].isin(["pass", "fail"]))]
    out = {}
    for r in rows.itertuples(index=False):
        counts = np.asarray(r.counts, dtype=np.float64)
        mask = np.asarray(r.detected_mask, dtype=bool)
        cpm = counts / max(r.total_umi, 1) * 1e6
        gate = mask & (ntc_cpm >= 5.0)
        if gate.sum() < 10:
            continue
        lfc = np.log2((cpm[gate] + 1e-9) / (ntc_cpm[gate] + 1e-9))
        out[r.target_gene] = float(np.sqrt((lfc**2).sum()))
    return pd.Series(out)


def depmap_common_essential_symbols() -> set[str]:
    df = pd.read_csv(DEPMAP_ESSENTIALS)
    col = df.columns[0]
    return {v.split(" (")[0] for v in df[col].astype(str)}


def enrichr_enrichment(genes: list[str], library: str) -> pd.DataFrame:
    gene_list = "\n".join(genes)
    resp = requests.post("https://maayanlab.cloud/Enrichr/addList",
                          files={"list": (None, gene_list)}, data={"description": "vcc2026_300_targets"}, timeout=30)
    resp.raise_for_status()
    user_list_id = resp.json()["userListId"]
    time.sleep(1)
    resp2 = requests.get("https://maayanlab.cloud/Enrichr/enrich",
                          params={"userListId": user_list_id, "backgroundType": library}, timeout=30)
    resp2.raise_for_status()
    data = resp2.json()[library]
    cols = ["rank", "term", "p_value", "z_score", "combined_score", "genes", "adj_p_value", "old_p", "old_adj_p"]
    df = pd.DataFrame(data, columns=cols[:len(data[0])] if data else cols)
    return df


def main() -> None:
    axis, sym2ens = load_axis_and_sym2ens()
    ens2sym = {v: k for k, v in sym2ens.items()}
    perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()
    perts_ens = {p: sym2ens[p] for p in perts if p in sym2ens}
    print(f"{len(perts_ens)}/{len(perts)} targets resolved to Ensembl")

    lines = ["# VCC2026 300-target panel characterization\n"]
    lines.append("Feeds Layer 3's per-perturbation n_pred calibration directly (see reports/layer3_*.md).\n")

    print("1. orion response strength (HCT116 / HEK293T)...")
    hct_amp = orion_target_amplitude("HCT116", list(perts_ens.values()))
    hek_amp = orion_target_amplitude("HEK293T", list(perts_ens.values()))
    amp_df = pd.DataFrame({"hct116_amplitude": hct_amp, "hek293t_amplitude": hek_amp})
    amp_df["symbol"] = [ens2sym.get(e, e) for e in amp_df.index]
    amp_df["mean_amplitude"] = amp_df[["hct116_amplitude", "hek293t_amplitude"]].mean(axis=1, skipna=True)
    amp_df["n_real_est"] = np.clip(N_REAL_FIT_SLOPE * amp_df["mean_amplitude"] + N_REAL_FIT_INTERCEPT, 0, None).round().astype(int)

    lines.append("## 1. Response strength (orion HCT116/HEK293T pseudobulk-ratio, no significance test)\n")
    lines.append(f"{len(amp_df)}/{len(perts)} targets had usable orion data.\n")
    lines.append("||delta|| quantiles (mean of HCT116/HEK293T):\n")
    lines.append(amp_df["mean_amplitude"].quantile([0, .1, .25, .5, .75, .9, 1.0]).to_string())
    lines.append("\nEstimated n_real (via the real Jurkat/RPE-1 Wilcoxon fit, n_real=101.8*||delta||-1709.7, clipped >=0) quantiles:\n")
    lines.append(amp_df["n_real_est"].quantile([0, .1, .25, .5, .75, .9, 1.0]).to_string())
    n_weak = int((amp_df["n_real_est"] <= 5).sum())
    n_strong = int((amp_df["n_real_est"] >= 100).sum())
    lines.append(f"\n**n_real_est <= 5 (effectively no call): {n_weak}/{len(amp_df)}**")
    lines.append(f"**n_real_est >= 100 (strong): {n_strong}/{len(amp_df)}**\n")

    print("2. DepMap common essential overlap...")
    essentials = depmap_common_essential_symbols()
    n_essential = sum(1 for p in perts if p in essentials)
    lines.append("## 2. DepMap common essential overlap\n")
    lines.append(f"DepMap 24Q4 CRISPRInferredCommonEssentials.csv ({len(essentials)} genes). "
                 f"**{n_essential}/{len(perts)} official targets are DepMap common-essential.**\n")

    print("3. Enrichr functional enrichment...")
    try:
        go_bp = enrichr_enrichment(perts, "GO_Biological_Process_2023")
        reactome = enrichr_enrichment(perts, "Reactome_2022")
        lines.append("## 3. Functional category enrichment (Enrichr)\n")
        lines.append("### Top 15 GO Biological Process 2023\n")
        lines.append(go_bp.head(15)[["term", "p_value", "adj_p_value", "genes"]].to_string(index=False))
        lines.append("\n### Top 15 Reactome 2022\n")
        lines.append(reactome.head(15)[["term", "p_value", "adj_p_value", "genes"]].to_string(index=False))
        lines.append("")
    except Exception as e:
        lines.append(f"## 3. Functional category enrichment: FAILED ({e})\n")

    print("4. Baseline expression in A/B/C...")
    lines.append("## 4. Baseline expression of the 300 targets in contexts A/B/C\n")
    ctx_cpm = {}
    for ctx in ["A", "B", "C"]:
        cpm, mask, n_cells = query_pseudobulk_cpm(CONTROLS_DIR / f"context_{ctx}.h5ad", axis, sym2ens)
        ctx_cpm[ctx] = (cpm, mask)
    ens2pos = {e: i for i, e in enumerate(axis.ensembl_ids)}
    target_cpm = {}
    for ctx, (cpm, mask) in ctx_cpm.items():
        vals = {}
        for p, ens in perts_ens.items():
            pos = ens2pos.get(ens)
            if pos is not None and mask[pos]:
                vals[p] = float(cpm[pos])
        target_cpm[ctx] = pd.Series(vals)
    cpm_df = pd.DataFrame(target_cpm)
    lines.append(cpm_df.quantile([0, .1, .25, .5, .75, .9, 1.0]).to_string())
    lines.append("")
    for ctx in ["A", "B", "C"]:
        n_low = int((cpm_df[ctx] < 5.0).sum())
        lines.append(f"- Context {ctx}: {n_low}/{len(cpm_df)} targets have baseline CPM < 5 "
                     "(CRISPRi has nothing to suppress there)")
    lines.append("")
    n_low_all3 = int(((cpm_df < 5.0).sum(axis=1) == 3).sum())
    lines.append(f"**{n_low_all3}/{len(cpm_df)} targets are <5 CPM in ALL THREE contexts** "
                 "-- these should get n_pred~0 regardless of any transferred delta magnitude.\n")

    cpm_df.to_csv(REPO_ROOT / "reports" / "panel_characterization_baseline_cpm.csv")
    amp_df.to_csv(REPO_ROOT / "reports" / "panel_characterization_amplitude.csv")

    REPORT_PATH.write_text("\n".join(lines))
    print(f"written {REPORT_PATH}")


if __name__ == "__main__":
    main()
