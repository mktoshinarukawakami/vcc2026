"""Ingest GSE314342 (marson2025) genome-wide CRISPRi Perturb-seq in primary
human CD4+ T cells as a 4th transfer-delta SOURCE (2026-09-11 user instruction).

Input: data/raw/marson_cd4t/GWCD4i.DE_stats.h5ad -- pre-computed DE,
  obs = (target x culture_condition) pairs, var = readout genes,
  layers include a log2FC and an SE table (exact names discovered at runtime).

We do NOT reprocess raw counts. For a chosen condition (default "Rest") we take
the pre-computed log2FC per (target, readout gene) directly, map the readout
axis onto the canonical 18102-gene Ensembl axis BY ENSEMBL ID (the K562
"essential-only -> 0/300" failure was a symbol/subset mismatch -- here we match
on ENSG), and write a delta table shaped exactly like the K562-GWPS one so the
renderer's source machinery can consume it.

R2: genes absent from the 10,282-gene readout set are recorded with
detected=False (the source ABSTAINS -- combine_vote's sign(0)=0 excludes them),
NOT silently zero-filled as a real "no effect".

R3 sanity (printed): on-target log2FC must be strongly negative (CRISPRi KD);
RP-gene KD -> CDKN1A/MDM2 up in these p53-WT primary cells.

Output:
  data/interim/marson_cd4t_{cond}_delta.parquet   (target_gene, delta[18102],
                                                    se[18102], detected[18102])
  data/interim/marson_cd4t_{cond}_meta.json

CLI: uv run --no-sync python scripts/marson_cd4t_de_prep.py [Rest|Stim8hr|Stim48hr]
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
from vcc2026.harmonize.genes import resolve_active_axis  # noqa: E402
from vcc2026.io.h5ad_utils import resolve_column  # noqa: E402

H5AD = REPO / "data" / "raw" / "marson_cd4t" / "GWCD4i.DE_stats.h5ad"
COND = sys.argv[1] if len(sys.argv) > 1 else "Rest"
OUT_PARQUET = REPO / "data" / "interim" / f"marson_cd4t_{COND.lower()}_delta.parquet"
OUT_META = REPO / "data" / "interim" / f"marson_cd4t_{COND.lower()}_meta.json"

LFC_HINTS = ("log2fc", "log2_fold_change", "log_fc", "lfc", "logfoldchange", "log_fold_change", "logfc")
SE_HINTS = ("lfcse", "se", "std", "stderr", "standard_error", "sem")


def _pick(keys, hints):
    kl = {k.lower().replace("-", "_"): k for k in keys}
    for h in hints:
        for norm, orig in kl.items():
            if norm == h:
                return orig
    for h in hints:
        for norm, orig in kl.items():
            if h in norm:
                return orig
    return None


def main() -> None:
    assert H5AD.exists(), f"missing {H5AD} -- download first"
    axis = resolve_active_axis()
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}
    n_axis = len(axis.ensembl_ids)

    with h5py.File(H5AD, "r") as h:
        layer_keys = list(h["layers"].keys()) if "layers" in h else []
        print(f"layers: {layer_keys}")
        var_keys = list(h["var"].keys())
        obs_keys = list(h["obs"].keys())
        print(f"var keys: {var_keys}\nobs keys: {obs_keys}")

        # --- var: readout gene Ensembl IDs ---
        var_ens_key = _pick(var_keys, ("gene_id", "ensembl_id", "ensembl", "gene_ids", "feature_id"))
        var_names = resolve_column(h["var"], "_index") if "_index" in h["var"] else None
        if var_ens_key is not None:
            gene_ids = np.asarray(resolve_column(h["var"], var_ens_key)).astype(str)
        else:
            gene_ids = np.asarray(var_names).astype(str)
        gene_ids = np.array([g.split(".")[0] for g in gene_ids])
        looks_ens = np.mean([g.startswith("ENSG") for g in gene_ids[:50]]) > 0.5
        print(f"readout genes: {len(gene_ids)}  ensembl-like={looks_ens}  sample={gene_ids[:3].tolist()}")
        assert looks_ens, f"readout var is not Ensembl ({gene_ids[:3]}) -- need a symbol->ens map"

        local_to_axis = np.array([axis_pos.get(g, -1) for g in gene_ids])
        valid = local_to_axis >= 0
        print(f"readout->canonical-axis mapping: {int(valid.sum())}/{len(gene_ids)} "
              f"({100*valid.mean():.1f}%)")

        # --- obs: target (Ensembl) + condition ---
        tgt_key = _pick(obs_keys, ("target_contrast", "target", "target_gene", "perturbation", "gene"))
        cond_key = _pick(obs_keys, ("culture_condition", "condition", "stim", "context"))
        targ = np.asarray(resolve_column(h["obs"], tgt_key)).astype(str)
        targ = np.array([t.split(".")[0] for t in targ])
        cond = np.asarray(resolve_column(h["obs"], cond_key)).astype(str)
        print(f"obs target key={tgt_key!r} cond key={cond_key!r}  conditions={sorted(set(cond))}")

        sel = np.where(cond == COND)[0]
        assert sel.size, f"no obs rows for condition {COND!r}"
        print(f"condition {COND}: {sel.size} (target) rows")

        # --- layers ---
        lfc_key = _pick(layer_keys, LFC_HINTS)
        se_key = _pick(layer_keys, SE_HINTS)
        # X fallback for lfc
        if lfc_key is None:
            print("no lfc layer matched; using X")
        print(f"lfc layer={lfc_key!r}  se layer={se_key!r}")

        def _read_rows(dsname, rows):
            d = h["layers"][dsname] if dsname is not None else h["X"]
            # h5py fancy-index rows must be sorted & unique
            order = np.argsort(rows)
            out = np.asarray(d[np.array(rows)[order], :], dtype=np.float64)
            inv = np.argsort(order)
            return out[inv]

        lfc = _read_rows(lfc_key, sel)                       # (n_sel, n_readout)
        se = _read_rows(se_key, sel) if se_key is not None else None
        lfc = np.nan_to_num(lfc, nan=0.0, posinf=0.0, neginf=0.0)
        if se is not None:
            se = np.nan_to_num(se, nan=np.nan)               # keep NaN -> handled at load

    tsel = targ[sel]
    # collapse duplicate target rows within a condition (shouldn't happen) by mean
    uniq, inv = np.unique(tsel, return_inverse=True)
    rows_out = []
    detected_axis = np.zeros(n_axis, dtype=bool)
    detected_axis[local_to_axis[valid]] = True
    det_list = detected_axis.tolist()
    for j, t in enumerate(uniq):
        m = inv == j
        lfc_t = lfc[m].mean(0)
        d_axis = np.zeros(n_axis)
        d_axis[local_to_axis[valid]] = lfc_t[valid]
        row = dict(target_gene=str(t), n_rows=int(m.sum()),
                   delta=d_axis.tolist(), detected=det_list)
        if se is not None:
            se_t = np.nanmean(se[m], axis=0)
            s_axis = np.full(n_axis, np.nan)
            s_axis[local_to_axis[valid]] = se_t[valid]
            row["se"] = s_axis.tolist()
        rows_out.append(row)

    df = pd.DataFrame(rows_out)
    OUT_PARQUET.parent.mkdir(parents=True, exist_ok=True)
    df.to_parquet(OUT_PARQUET)

    # --- R3 sanity + coverage report ---
    panel = pd.read_csv(REPO / "data" / "external" / "vcc_2026_controls" / "pert_counts.csv")["target_gene"].tolist()
    from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference
    s2e = load_symbol_to_ensembl_reference()
    panel_ens = {s2e[p] for p in panel if p in s2e}
    covered = [t for t in uniq if t in panel_ens]
    # on-target KD sign
    on_lfc = []
    for r in rows_out:
        gi = axis_pos.get(r["target_gene"])
        if gi is not None and detected_axis[gi]:
            on_lfc.append(r["delta"][gi])
    on_lfc = np.array(on_lfc)
    meta = dict(condition=COND, n_targets=int(len(uniq)),
                n_readout=int(len(gene_ids)), n_readout_on_axis=int(valid.sum()),
                readout_axis_frac=float(valid.mean()),
                panel_coverage=int(len(covered)),
                lfc_layer=lfc_key, se_layer=se_key, has_se=se is not None,
                ontarget_lfc_median=float(np.median(on_lfc)) if on_lfc.size else None,
                ontarget_lfc_frac_neg=float(np.mean(on_lfc < 0)) if on_lfc.size else None,
                ontarget_lfc_n=int(on_lfc.size))
    OUT_META.write_text(json.dumps(meta, indent=2))
    print(json.dumps(meta, indent=2))
    print(f"\nwrote {OUT_PARQUET}  ({len(df)} targets)")
    print(f"R3 KD-sign: on-target log2FC median={meta['ontarget_lfc_median']}, "
          f"frac negative={meta['ontarget_lfc_frac_neg']} (want << 0 and ~1.0)")
    print(f"panel coverage: {meta['panel_coverage']}/300")


if __name__ == "__main__":
    main()
