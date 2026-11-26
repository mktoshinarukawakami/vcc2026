"""Generic per-(dataset, cell_line, context) transfer-delta loader (2026-08-28),
factored out of transfer_hit_rate.compute_signals_ensembl so the multi-source
sign-accuracy checks (verification 1/2 in the sign-accuracy investigation) can
reuse the exact same recipe against orion/replogle/jiang/vcc2025 pseudobulk
tables uniformly. All datasets' `counts` vectors are already on the shared
canonical gene axis (CLAUDE.md schema contract), so no per-dataset gene-id
remapping is needed here -- straight positional alignment.

log2FC recipe matches transfer_hit_rate.compute_signals_ensembl exactly:
    d = log2((cpm_target + 1e-9) / (cpm_ntc + 1e-9))
kd_quality restricted to {"pass", "fail"} (excludes "control"/"gene_not_on_axis").
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(REPO_ROOT / "src"))
from pseudocount_shrinkage import shrink_cpm_toward_control  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis  # noqa: E402

_PB_CACHE: dict[str, pd.DataFrame] = {}


def _load_pb(dataset_id: str) -> pd.DataFrame:
    if dataset_id not in _PB_CACHE:
        _PB_CACHE[dataset_id] = pd.read_parquet(REPO_ROOT / "data" / "processed" / dataset_id / "pseudobulk.parquet")
    return _PB_CACHE[dataset_id]


def load_source_delta(dataset_id: str, cell_line: str, context: str,
                       pseudo_count: float = 0.0) -> dict[str, np.ndarray]:
    """{target_gene: delta_array_on_canonical_axis}. Only targets actually
    present (kd_quality pass/fail) with a matching NTC row for this exact
    (dataset, cell_line, context) are included -- absence from the dict means
    "no data", never a claimed zero effect (R2).

    `pseudo_count` (2026-09-06, absolute reference shrinkage -- see
    pseudocount_shrinkage.py): blends each target's CPM toward the NTC's own
    CPM shape by this many ABSOLUTE pseudo-counts before the log2 ratio is
    taken, using `r.total_umi` as the target pool's own raw-count-scale
    depth. 0.0 (default) is an exact no-op -- every existing caller is
    unaffected."""
    pb = _load_pb(dataset_id)
    sub = pb[(pb["cell_line"] == cell_line) & (pb["context"] == context)]
    ntc_rows = sub[sub["target_gene"] == "non-targeting"]
    if ntc_rows.empty:
        return {}
    ntc = ntc_rows.iloc[0]
    ntc_counts = np.asarray(ntc.counts, dtype=np.float64)
    ntc_cpm = ntc_counts / max(ntc.total_umi, 1) * 1e6

    out: dict[str, np.ndarray] = {}
    rows = sub[(sub["target_gene"] != "non-targeting") & (sub["kd_quality"].isin(["pass", "fail"]))]
    for r in rows.itertuples(index=False):
        counts_t = np.asarray(r.counts, dtype=np.float64)
        cpm_t = counts_t / max(r.total_umi, 1) * 1e6
        cpm_t = shrink_cpm_toward_control(cpm_t, r.total_umi, ntc_cpm, pseudo_count)
        out[r.target_gene] = np.log2((cpm_t + 1e-9) / (ntc_cpm + 1e-9))
    return out


def load_source_delta_z(dataset_id: str, cell_line: str, context: str):
    """Like load_source_delta but also returns the SE-based per-gene z score
    (identical formula to transfer_hit_rate.compute_signals_ensembl):
    mu_g = ntc_count/n_ctrl; se = sqrt(1/(n_pert*mu_g) + 1/(n_ctrl*mu_g));
    z = d/se where mu_g>0 else 0. Returns (delta_dict, z_dict)."""
    pb = _load_pb(dataset_id)
    sub = pb[(pb["cell_line"] == cell_line) & (pb["context"] == context)]
    ntc_rows = sub[sub["target_gene"] == "non-targeting"]
    if ntc_rows.empty:
        return {}, {}
    ntc = ntc_rows.iloc[0]
    ntc_counts = np.asarray(ntc.counts, dtype=np.float64)
    n_ctrl = ntc.n_cells
    ntc_cpm = ntc_counts / max(ntc.total_umi, 1) * 1e6
    mu_g = ntc_counts / max(n_ctrl, 1)

    delta_out: dict[str, np.ndarray] = {}
    z_out: dict[str, np.ndarray] = {}
    rows = sub[(sub["target_gene"] != "non-targeting") & (sub["kd_quality"].isin(["pass", "fail"]))]
    for r in rows.itertuples(index=False):
        counts_t = np.asarray(r.counts, dtype=np.float64)
        cpm_t = counts_t / max(r.total_umi, 1) * 1e6
        d = np.log2((cpm_t + 1e-9) / (ntc_cpm + 1e-9))
        n_pert = r.n_cells
        with np.errstate(divide="ignore", invalid="ignore"):
            se = np.sqrt(1.0 / (n_pert * mu_g) + 1.0 / (n_ctrl * mu_g))
        zg = np.where(mu_g > 0, d / se, 0.0)
        delta_out[r.target_gene] = d
        z_out[r.target_gene] = zg
    return delta_out, z_out


def pooled_delta(dicts: list[dict[str, np.ndarray]]) -> dict[str, np.ndarray]:
    """Mean-pool multiple {target: delta} dicts over whichever dicts actually
    have that target (matches compute_signals_ensembl's current orion
    HCT116+HEK293T pooling behavior: mean over available rows, not a fixed
    denominator)."""
    targets = set()
    for d in dicts:
        targets |= d.keys()
    out: dict[str, np.ndarray] = {}
    for t in targets:
        vecs = [d[t] for d in dicts if t in d]
        if vecs:
            out[t] = np.mean(vecs, axis=0)
    return out


def jiang_line_delta(cell_line: str, contexts: list[str] | None = None) -> dict[str, np.ndarray]:
    """jiang has no unstimulated 'none' context (only IFNB/IFNG/INS/TGFB1/TNFA)
    -- average the per-context deltas for a given line into one line-level
    signal, on the working assumption that a CRISPRi knockdown's downstream
    regulatory *direction* is largely stimulation-invariant even where
    magnitude is not. Averages over whichever contexts actually have that
    target for this line (not a fixed 5)."""
    if contexts is None:
        contexts = ["IFNB", "IFNG", "INS", "TGFB1", "TNFA"]
    per_context = [load_source_delta("jiang", cell_line, ctx) for ctx in contexts]
    return pooled_delta(per_context)


def build_all_sources() -> dict[str, dict[str, np.ndarray]]:
    """The 9-source registry used by the multi-source verification: orion
    (pooled, current production convention) + orion per-line (for
    verification 2) + replogle K562 + 6 jiang lines + vcc2025 H1. nadig
    Jurkat / replogle RPE1 are deliberately excluded -- those ARE the datasets
    the Jurkat/RPE-1 ground-truth real DE bundles are built from
    (build_evaluation_bundle_v2.py), so including them as "sources" would be
    circular, not a transfer test."""
    orion_hct116 = load_source_delta("orion", "HCT116", "none")
    orion_hek293t = load_source_delta("orion", "HEK293T", "none")
    sources = {
        "orion_pooled": pooled_delta([orion_hct116, orion_hek293t]),
        "orion_HCT116": orion_hct116,
        "orion_HEK293T": orion_hek293t,
        "replogle_K562": load_source_delta("replogle", "K562", "none"),
        "vcc2025_H1": load_source_delta("vcc2025", "H1", "none"),
    }
    for line in ["A549", "MCF7", "HT29", "HAP1", "BxPC3", "K562"]:
        sources[f"jiang_{line}"] = jiang_line_delta(line)
    return sources


if __name__ == "__main__":
    axis = resolve_active_axis()
    sources = build_all_sources()
    for name, d in sources.items():
        print(f"{name}: {len(d)} targets covered")
