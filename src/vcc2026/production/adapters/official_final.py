"""official_final_adapter: the final-phase release (`vcc datasets download controls-final`, unzipped) ->
sealed NormalizedSubmissionSpec. Implemented 2026-10-22 from the actual release files.

The release directory is read strictly; nothing is guessed or silently ignored:
  - manifest.json: exactly the known keys (MANIFEST_KEYS / PER_CONTEXT_KEYS); any unknown or missing key STOPs.
  - the two CSVs are identified by their single header column (GENE_COL for the gene axis, manifest pert_col for
    the perturbation list), the context files by the one value of obs[context_col] each .h5ad carries; any other
    file (the downloaded .zip archive excepted, which is hashed only) STOPs.
  - every context gets the official perturbation list in release order (the release ships one list, so each
    context's own list is that list; the manifest per-context count must match it), output_cells = manifest
    cells_per_pert for every target.
  - control integrity per context: n_obs = control_cells, obs columns exactly {pert_col, context_col, NTC_COL},
    every pert label = control_label, the NTC-id count = n_ntc_ids, var order = the gene axis, raw counts
    (non-negative integers on a sample of rows), ground_truth_cells = perturbations x cells + controls.
  - `expect` (configs/official_final_release.yaml) pins the released contexts / sizes / partition, and lists
    validation control SHA-256s that must never appear (no A/B/C carry-over).
Profile = mock_final.FINAL_PROFILE (keyed_v1 seeds; neighbor policy uniform_cis_cap_v1; m from calibration).
A profile with any other neighbor policy, or carrying explicit m values, STOPs before the release is read.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from ..neighbor_policy import check_profile
from ..spec import list_sha256, sha256_file
from .mock_final import FINAL_PROFILE, mock_final_spec

ADAPTER = dict(name="official_final_adapter", version="1")
MANIFEST_KEYS = {"season", "partition", "panel_id", "contexts", "pert_col", "context_col", "control_label",
                 "n_genes", "n_constructs", "cells_per_pert", "per_context"}
PER_CONTEXT_KEYS = {"n_perturbations", "control_cells", "n_ntc_ids", "ground_truth_cells"}
GENE_COL = "gene_name"
NTC_COL = "ntc_id"
SAMPLE_ROWS = 2000


class ReleaseStop(ValueError):
    """The release does not match what this adapter can map without guessing."""


def _require(ok, msg):
    if not ok:
        raise ReleaseStop("STOP: " + msg)


def _csv_column(path: Path) -> tuple[str, list[str]]:
    import pandas as pd
    df = pd.read_csv(path, dtype=str, keep_default_na=False)
    _require(df.shape[1] == 1, f"{path.name} has {df.shape[1]} columns (expected one)")
    col = str(df.columns[0])
    vals = df[col].astype(str).tolist()
    _require(all(v.strip() == v and v for v in vals), f"{path.name} has empty or padded entries")
    _require(len(set(vals)) == len(vals), f"{path.name} has duplicate entries")
    return col, vals


def _check_control(path: Path, cid: str, man: dict, genes: list[str]) -> dict:
    import anndata as ad
    a = ad.read_h5ad(path, backed="r")
    try:
        pc, cc, label = man["pert_col"], man["context_col"], man["control_label"]
        per = man["per_context"][cid]
        _require(set(a.obs.columns) == {pc, cc, NTC_COL}, f"{path.name} obs columns {sorted(a.obs.columns)}")
        _require(a.n_obs == int(per["control_cells"]), f"{path.name} has {a.n_obs} cells, manifest {per['control_cells']}")
        _require(set(a.obs[pc].astype(str)) == {label}, f"{path.name} contains non-control {pc} labels")
        _require(set(a.obs[cc].astype(str)) == {cid}, f"{path.name} {cc} values are not exactly {cid!r}")
        ntc = a.obs[NTC_COL].astype(str)
        _require(ntc.nunique() == int(per["n_ntc_ids"]), f"{path.name} has {ntc.nunique()} NTC ids, manifest {per['n_ntc_ids']}")
        _require(all(v.startswith(label) for v in ntc.unique()), f"{path.name} NTC ids not prefixed {label!r}")
        _require(list(map(str, a.var_names)) == genes, f"{path.name} var order differs from the gene axis")
        _require(a.obs_names.is_unique, f"{path.name} duplicate cell ids")
        x = a.X[: min(SAMPLE_ROWS, a.n_obs)]
        data = x.data if hasattr(x, "data") else np.asarray(x).ravel()
        _require(np.all(np.isfinite(data)) and np.all(data >= 0) and np.all(data == np.round(data)),
                 f"{path.name} is not raw non-negative integer counts")
        totals = np.asarray(x.sum(axis=1)).ravel()
        _require(np.all(totals > 0), f"{path.name} has empty cells in the first {len(totals)} rows")
        return dict(n_obs=int(a.n_obs), n_vars=int(a.n_vars), n_ntc_ids=int(ntc.nunique()),
                    sampled_rows=int(len(totals)), sampled_median_umi=float(np.median(totals)))
    finally:
        a.file.close()


def official_final_spec(root: Path, release_dir: str, profile: dict | None = None, expect: dict | None = None):
    from ..m_policy import MPolicyStop
    prof = dict(profile or FINAL_PROFILE)
    check_profile(prof, ADAPTER["name"])
    if prof.get("m_initial"):
        raise MPolicyStop(f"STOP: {ADAPTER['name']} must not carry explicit m values ({prof['m_initial']})")
    root = Path(root)
    rdir = Path(release_dir) if Path(release_dir).is_absolute() else root / release_dir
    _require(rdir.is_dir(), f"release dir {rdir} not found")
    expect = dict(expect or {})

    man_path = rdir / "manifest.json"
    _require(man_path.is_file(), f"no manifest.json in {rdir}")
    man = json.loads(man_path.read_text())
    _require(set(man) == MANIFEST_KEYS, f"manifest keys differ: unknown {sorted(set(man) - MANIFEST_KEYS)}, "
                                        f"missing {sorted(MANIFEST_KEYS - set(man))}")
    ctx_ids = [str(c) for c in man["contexts"]]
    _require(len(ctx_ids) == len(set(ctx_ids)) and ctx_ids, "manifest contexts empty or duplicated")
    _require(set(man["per_context"]) == set(ctx_ids), "manifest per_context keys differ from contexts")
    for cid in ctx_ids:
        _require(set(man["per_context"][cid]) == PER_CONTEXT_KEYS, f"manifest per_context[{cid}] keys differ")

    hashes, csvs, h5ads = {}, {}, {}
    for p in sorted(rdir.iterdir()):
        if p.name.startswith("."):
            continue
        _require(p.is_file(), f"unexpected entry {p.name} in the release dir")
        rel = str(p.relative_to(root)) if p.is_relative_to(root) else str(p)
        hashes[rel] = sha256_file(p)
        if p.suffix == ".csv":
            col, vals = _csv_column(p)
            _require(col not in csvs, f"two CSVs with header {col!r}")
            csvs[col] = (p, vals)
        elif p.suffix == ".h5ad":
            import anndata as ad
            a = ad.read_h5ad(p, backed="r")
            vals = sorted(set(a.obs[man["context_col"]].astype(str))) if man["context_col"] in a.obs else []
            a.file.close()
            _require(len(vals) == 1, f"{p.name} does not carry exactly one {man['context_col']} value")
            _require(vals[0] not in h5ads, f"two .h5ad files for context {vals[0]}")
            h5ads[vals[0]] = p
        elif p.name != man_path.name and p.suffix != ".zip":
            raise ReleaseStop(f"STOP: unknown file {p.name} in the release dir")
    _require(set(csvs) == {GENE_COL, man["pert_col"]}, f"CSV headers {sorted(csvs)}")
    _require(set(h5ads) == set(ctx_ids), f"context files {sorted(h5ads)} vs manifest contexts {ctx_ids}")

    genes = csvs[GENE_COL][1]
    targets = csvs[man["pert_col"]][1]
    cells = int(man["cells_per_pert"])
    _require(len(genes) == int(man["n_genes"]), f"{len(genes)} genes vs manifest n_genes {man['n_genes']}")
    _require(len(targets) == int(man["n_constructs"]), f"{len(targets)} perturbations vs n_constructs {man['n_constructs']}")
    _require(man["control_label"] not in targets, "the control label is listed as a perturbation")
    for cid in ctx_ids:
        per = man["per_context"][cid]
        _require(int(per["n_perturbations"]) == len(targets), f"context {cid}: n_perturbations {per['n_perturbations']}")
        _require(int(per["ground_truth_cells"]) == len(targets) * cells + int(per["control_cells"]),
                 f"context {cid}: ground_truth_cells inconsistent")

    for key in ("season", "partition", "panel_id", "control_label", "pert_col", "context_col"):
        if key in expect:
            _require(str(man[key]) == str(expect[key]), f"manifest {key}={man[key]!r}, expected {expect[key]!r}")
    if "contexts" in expect:
        _require(ctx_ids == [str(c) for c in expect["contexts"]], f"contexts {ctx_ids}, expected {expect['contexts']}")
    for key, have in (("n_perturbations", len(targets)), ("cells_per_pert", cells), ("n_genes", len(genes))):
        if key in expect:
            _require(have == int(expect[key]), f"{key}={have}, expected {expect[key]}")
    forbidden = set(expect.get("forbid_control_sha256", []))
    _require(not (forbidden & set(hashes.values())), "a validation control file is present in the release dir")

    integrity, contexts = {}, []
    for cid in ctx_ids:
        p = h5ads[cid]
        integrity[cid] = _check_control(p, cid, man, genes)
        rel = str(p.relative_to(root)) if p.is_relative_to(root) else str(p)
        contexts.append(dict(context_id=cid, control_file=rel, targets=list(targets), output_cells=cells))
    spec = mock_final_spec(root, genes, contexts, profile=prof)
    spec.adapter = dict(ADAPTER, source=str(release_dir), panel_id=man["panel_id"], partition=man["partition"],
                        season=man["season"])
    spec.source_input_hashes = dict(hashes, **spec.source_input_hashes)
    spec.extra = dict(release_manifest=man, control_integrity=integrity, target_list_sha256=list_sha256(targets),
                      gene_axis_sha256=list_sha256(genes))
    return spec.seal()
