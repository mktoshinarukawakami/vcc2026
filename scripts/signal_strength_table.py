"""Audit (2026-10-06) item 2: per-target signal-strength table. Read-only; no render, no DE.
Sources (production, pc=3e5 as in the vote): HCT116, HEK293T (orion pseudobulk + NTC noise model),
K562 (bulk-reconstruction delta table). Effect space: log1p(CP50K) difference (scoring space),
self gene excluded, control CPM<5 gene gate. z uses an NTC-based approximate SE (delta method,
var_cpm/n_cells); NOT independent replicates. K562 has no SE -> z-based strength NA.
"""
from __future__ import annotations
import sys
from pathlib import Path
import numpy as np, pandas as pd, polars as pl, anndata as ad
from scipy.stats import spearmanr
REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts")); sys.path.insert(0, str(REPO / "src"))
from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference
from pseudocount_shrinkage import shrink_cpm_toward_control
CONTROLS = REPO / "data/external/vcc_2026_controls"
TS = 5e4; PC = 3e5; GATE = 5.0
genes = pd.read_csv(CONTROLS / "gene_names.csv")["gene_name"].tolist()
gpos = {g: i for i, g in enumerate(genes)}
perts = pd.read_csv(CONTROLS / "pert_counts.csv")["target_gene"].tolist()
sym2ens = load_symbol_to_ensembl_reference()
ntc = {}
for ctx in "ABC":
    s = np.asarray(ad.read_h5ad(CONTROLS / f"context_{ctx}.h5ad").X.sum(axis=0)).ravel().astype(float)
    ntc[ctx] = s / s.sum() * 1e6
gate = ntc["A"] >= GATE  # production DE gate uses control CPM; contexts differ slightly, see report
nm = pl.read_parquet(REPO / "data/processed/orion/noise_model.parquet").filter(
    (pl.col("cell_line") == "HCT116") & (pl.col("context") == "none"))
var_by = dict(zip(nm["gene"].to_list(), nm["var_cpm"].to_list()))
from vcc2026.harmonize.genes import resolve_active_axis
CAN = resolve_active_axis().ensembl_ids; cpos = {g: i for i, g in enumerate(CAN)}
pb = pl.read_parquet(REPO / "data/processed/orion/pseudobulk.parquet")
out = {}
for cl in ("HCT116", "HEK293T"):
    sub = pb.filter((pl.col("cell_line") == cl) & (pl.col("context") == "none"))
    ntc_row = sub.filter(pl.col("target_gene") == "non-targeting")
    nc = np.array(ntc_row["counts"][0], float); ntc_cpm = nc / nc.sum() * 1e6
    rows = {}
    for r in sub.filter(pl.col("target_gene") != "non-targeting").to_dicts():
        rows[r["target_gene"]] = r
    out[cl] = (rows, ntc_cpm)
kr = pd.read_parquet(REPO / "data/interim/replogle_k562_gwps_bulk_delta.parquet")
kmap = {r.target_gene: (r.n_cells, r.delta) for r in kr.itertuples(index=False)}
rec = []
for p in perts:
    ens = sym2ens.get(p); gi = gpos.get(p)
    row = dict(target=p, ens=ens)
    for ctx in "ABC":
        row[f"ntc_cpm_{ctx}"] = float(ntc[ctx][gi]) if gi is not None else np.nan
    row["ntc_cpm_orion_A"] = np.nan
    contrib = []
    for cl in ("HCT116", "HEK293T"):
        rows, ntc_cpm = out[cl]
        r = rows.get(ens) if ens else None
        if r is None:
            row[f"{cl}_covered"] = False; row[f"{cl}_ncells"] = np.nan; row[f"{cl}_strength"] = np.nan
            continue
        cnt = np.array(r["counts"], float); cpm = cnt / max(cnt.sum(), 1) * 1e6
        cpm_s = shrink_cpm_toward_control(cpm, r["total_umi"], ntc_cpm, PC)
        eff = np.log1p(TS * cpm_s / 1e6) - np.log1p(TS * ntc_cpm / 1e6)
        n = max(r["n_cells"], 1)
        vv = np.array([var_by.get(g, np.nan) for g in CAN], float)
        se = np.sqrt(np.maximum(vv, 1e-6) / n) / (np.maximum(ntc_cpm, 1e-6) * np.log(2))
        se = np.nan_to_num(se, nan=np.inf)
        ok = (ntc_cpm >= GATE) & np.isfinite(se)
        if ens in cpos: ok[cpos[ens]] = False
        zsq = (eff[ok] / se[ok]) ** 2
        net = float(max(zsq.sum() - ok.sum(), 0.0))
        strength = float(np.sqrt(net / max(ok.sum(), 1)))
        row[f"{cl}_covered"] = True; row[f"{cl}_ncells"] = int(r["n_cells"]); row[f"{cl}_strength"] = strength
        contrib.append(strength)
    if ens and ens in kmap:
        n_k, d = kmap[ens]
        row["K562_covered"] = True; row["K562_ncells"] = int(n_k)
        gate_can = out["HCT116"][1] >= GATE
        row["K562_lfc_norm_gated"] = float(np.linalg.norm(np.asarray(d)[gate_can]))
    else:
        row["K562_covered"] = False; row["K562_ncells"] = np.nan; row["K562_lfc_norm_gated"] = np.nan
    row["sources"] = int(row["HCT116_covered"]) + int(row["HEK293T_covered"]) + int(row["K562_covered"])
    row["signal_mean_orion"] = float(np.mean(contrib)) if contrib else np.nan
    rec.append(row)
df = pd.DataFrame(rec)
# current pb norms and stages (saved D files; NA where not saved)
for tag, path in [("pb_final_A", "v11_D_pb_A_nb50.npy"), ("pb_final_B", "v11_D_pb_B_nb50.npy"), ("pb_final_C", "v11_D_pb_C_nb50.npy")]:
    D = np.load(REPO / "data/interim" / path); df[tag] = np.linalg.norm(D, axis=1)
df.to_csv(REPO / "reports/signal_strength_table.csv", index=False)
print("rows", len(df), "sources counts", df["sources"].value_counts().to_dict())
valid = df.dropna(subset=["signal_mean_orion", "pb_final_A"])
rho, p = spearmanr(valid["signal_mean_orion"], valid["pb_final_A"])
rho, p = float(rho), float(p)
print(f"Spearman(orion signal strength, pb norm A) = {rho:.3f} (p={p:.2g}, n={len(valid)})")
for k in ("HCT116_ncells", "K562_ncells"):
    v = df.dropna(subset=[k, "pb_final_A"]); print(k, round(float(spearmanr(v[k], v["pb_final_A"])[0]), 3))
print("ntc_cpm_A quantiles", df["ntc_cpm_A"].quantile([.1, .5, .9]).round(2).tolist())
print("pb_final_A quantiles", df["pb_final_A"].quantile([.1, .5, .9, .99]).round(4).tolist(), "max/median", round(df["pb_final_A"].max()/df["pb_final_A"].median(), 3))
print("signal quantiles (orion mean)", df["signal_mean_orion"].quantile([.1, .5, .9, .99]).round(3).tolist())
top = df.nlargest(10, "pb_final_A")["target"].tolist(); print("top-10 pb norm targets:", top)
