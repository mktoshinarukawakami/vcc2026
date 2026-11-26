"""Bare transfer backbone (2026-08-28b), per explicit user instruction to
reproduce a leaderboard-published design with NO added tricks:

  refs = Orion(HCT116, HEK293T) + Replogle(K562)   [3 sources]
  decomposition: template = mean(delta) over the panel's targets,
                 specific_p = delta_p - template
                 reconstructed = template_weight * template + specific_p
  conservation_g = agreement across the 3 ORIGINAL per-source signs
  delta_final = reconstructed * conservation_g ** conserved_alpha
  shrinkage: delta_final *= shrinkage   (1.0 = no damping)
  denoiser: NONE (no neighbor averaging / smoothing)

Explicitly REMOVED vs all prior renderers in this repo (per user instruction
-- this is the bare backbone, no accumulated tricks):
  - Gram whitening (targets the same "common structure" problem as template
    removal; user wants them tested separately, not stacked)
  - z-branch alpha-compression toward the group mean (|z|>=2 blending)
  - |r| co-expression tiering / tiered kappa
Kept (per user instruction, "別の問題への対処"):
  - Poisson-free rendering: bootstrap w/o replacement + stochastic rounding
    (no per-cell Poisson resampling)
  - self-target log2FC injection (the target gene's own KD magnitude --
    orthogonal to the "downstream transfer magnitude" question this script
    is about; still sourced from orion, unchanged from all prior designs)

Two conservation_g candidate definitions (user: "定義を複数試してPDSが最も
上がるものを選ぶ"):
  agree_speak : n_agree / n_speak   (n_speak = sources with nonzero delta for
                this (target,gene); n_agree = majority-sign count among
                those speaking)
  abs_sum_n   : |sum(sign(delta_s))| / N_SOURCES   (N_SOURCES fixed at 3,
                so a target/gene with only 2/3 sources speaking and
                agreeing scores 2/3, not 1.0 like agree_speak)

Multiple (line, config) runs share ONE process: axis/real-data/source-delta
loading happens once, only the D-matrix construction + render + cell-eval2
scoring repeat per config. Each config is named "name:n_sources:tw:alpha:
shrink:def" e.g. "step2:3:1.0:0.0:0.01:agree_speak".

Disk-space guard (added 2026-08-28 after an unattended sweep filled the disk
to 0 bytes free mid-write and killed two runs -- CLAUDE.md R6): checked before
every seed's render+score. WARN_FREE_GB prints a warning; STOP_FREE_GB raises
before the h5ad write that would otherwise fail with ENOSPC. cell-eval2's
per-seed `run_sXX/` intermediate directory (results.csv etc, can be ~1-3GB) is
deleted immediately after its score is extracted -- only the small scored CSV
survives, matching the "keep score, drop intermediates" ask.
"""

from __future__ import annotations

import shutil
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

WARN_FREE_GB = 30.0
# (N_SOURCES_FIXED note, 2026-08-29: abs_sum_n's denominator is now cfg["n_sources"]
# itself, not a hardcoded 3 -- a 2-source run's conservation is computed over the 2
# sources actually in play, matching what a real 2-source submission would use, not
# artificially capped by a 3rd source that was never active.)
STOP_FREE_GB = 20.0


def check_disk(context: str) -> None:
    free_gb = shutil.disk_usage("/").free / 1e9
    if free_gb < STOP_FREE_GB:
        raise RuntimeError(
            f"[DISK GUARD] only {free_gb:.1f}GB free (<{STOP_FREE_GB}GB stop threshold) "
            f"before {context} -- stopping per CLAUDE.md R6. Free space or raise the threshold "
            f"deliberately before rerunning."
        )
    if free_gb < WARN_FREE_GB:
        print(f"[DISK GUARD WARNING] {free_gb:.1f}GB free (<{WARN_FREE_GB}GB) before {context}")

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(REPO_ROOT / "src"))
import build_vcc_submission_v4 as v4  # noqa: E402
from build_evaluation_bundle import score_against_bundle  # noqa: E402
from renderer_no_poisson import stochastic_round  # noqa: E402
from source_delta import load_source_delta  # noqa: E402
from transfer_hit_rate import compute_signals_ensembl  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis  # noqa: E402

CLIP = (-3.0, 3.0)

# LINE/SEEDS/CONFIG_ARGS/OUT_ROOT/REAL_PATH/BUNDLE_DIR are set inside main() from
# sys.argv, guarded by __main__ (2026-08-29 fix: this module is now also imported
# as a library, e.g. by build_vcc_submission_v8_2src.py, for combine_and_decompose
# et al. -- reading sys.argv[1] at import time crashed those callers).
SCORE_METRICS = ["de_wilcoxon_lfc_nmae", "expr_mse_unbiased_capped_norm",
                  "de_wilcoxon_direction_fidelity_yield_raw", "de_wilcoxon_direction_reach_raw",
                  "de_wilcoxon_sig_jaccard", "pds_cosine", "avg_score"]


def parse_config(s: str) -> dict:
    name, n_src, tw, alpha, shrink, cdef = s.split(":")
    return dict(name=name, n_sources=int(n_src), template_weight=float(tw),
                conserved_alpha=float(alpha), shrinkage=float(shrink), cons_def=cdef)


def read_raw_mse(run_dir: Path) -> dict:
    """2026-08-29: score_against_bundle's final 'scored' CSV only surfaces cell-eval2's
    scored=True metrics -- expr_mse_unbiased_capped_norm arrives there ALREADY clamped
    to [0,1] (0=best, 1=no-skill, and it silently floors at 0 once the raw ratio exceeds
    ~1, which is exactly what was happening in every run this session without us
    noticing). agg_results.csv (written by the `run` step, deleted by our own cleanup
    right after) has the raw pre-clamp values -- this reads them before that deletion.
    Row order is fixed (count, null_count, mean, std, min, max, median); 'mean' is index 2.
    expr_mse_unbiased_capped_norm is a ratio-of-sums (not a real per-row mean), so it only
    has a value in that row; the other two are genuine per-perturbation means."""
    agg_path = run_dir / "agg_results.csv"
    if not agg_path.exists():
        return {}
    df = pd.read_csv(agg_path)
    mean_row = df[df["statistic"] == "mean"]
    if mean_row.empty:
        return {}
    out = {}
    for col in ("expr_mse_unbiased", "expr_mse_unbiased_capped", "expr_mse_unbiased_capped_norm",
                "expr_distance_unbiased"):
        if col in mean_row.columns:
            out[f"{col}_raw"] = float(mean_row[col].iloc[0])
    return out


def build_three_source_deltas(targets: list[str], local_genes: list[str], axis_pos: dict):
    local_to_axis = np.array([axis_pos.get(g, -1) for g in local_genes])
    valid = local_to_axis >= 0

    def remap(delta_full: dict[str, np.ndarray]) -> dict[str, np.ndarray]:
        out = {}
        for t in targets:
            arr = delta_full.get(t)
            if arr is None:
                continue
            local_arr = np.zeros(len(local_genes))
            local_arr[valid] = arr[local_to_axis[valid]]
            out[t] = local_arr
        return out

    hct116 = remap(load_source_delta("orion", "HCT116", "none"))
    hek293t = remap(load_source_delta("orion", "HEK293T", "none"))
    k562 = remap(load_source_delta("replogle", "K562", "none"))
    return {"HCT116": hct116, "HEK293T": hek293t, "K562": k562}


def report_coverage(targets: list[str], sources: dict) -> dict:
    n = len(targets)
    cov = {}
    for s, d in sources.items():
        cov[s] = sum(1 for t in targets if t in d)
    n_any = sum(1 for t in targets if any(t in sources[s] for s in sources))
    n_fallback = n - n_any
    cov["ANY_of_3"] = n_any
    cov["fallback_to_panel_mean"] = n_fallback
    cov["n_targets"] = n
    return cov


def compute_conservation_score(targets: list[str], sources: dict, n_genes: int, n_sources: int,
                                cons_def: str):
    """(combined, conserved_score, covered) -- factored out of combine_and_decompose
    (2026-08-29d) so `conserved_score` (the actual per-(target,gene) dispersion-
    compression weight our pipeline applies, i.e. `weighted = reconstructed *
    conserved_score**conserved_alpha`) is separately available to callers that
    need to know WHICH genes our own pipeline is compressing/trusting -- e.g.
    sparsity_release.py's called-set definition, which the user explicitly
    asked to align with this criterion rather than an independent magnitude
    threshold. combine_and_decompose below calls this internally; behavior
    is unchanged for every existing caller."""
    combined = np.zeros((len(targets), n_genes))
    conserved_score = np.zeros((len(targets), n_genes))
    covered = np.zeros(len(targets), dtype=bool)  # False = no source speaks at all -> panel-mean fallback (R2)
    active_source_names = list(sources.keys()) if n_sources == 3 else ["HCT116", "HEK293T"]

    for i, t in enumerate(targets):
        vecs = [sources[s][t] for s in active_source_names if t in sources[s]]
        if not vecs:
            continue
        covered[i] = True
        stacked = np.stack(vecs, axis=0)
        combined[i] = stacked.mean(axis=0)
        signs = np.sign(stacked)
        n_speak = (signs != 0).sum(axis=0)
        n_pos = (signs == 1).sum(axis=0)
        n_neg = (signs == -1).sum(axis=0)
        if cons_def == "agree_speak":
            n_agree = np.maximum(n_pos, n_neg)
            with np.errstate(divide="ignore", invalid="ignore"):
                cs = np.where(n_speak > 0, n_agree / np.maximum(n_speak, 1), 0.0)
        elif cons_def == "abs_sum_n":
            cs = np.abs(n_pos - n_neg) / len(active_source_names)
        else:
            raise ValueError(cons_def)
        conserved_score[i] = cs
    return combined, conserved_score, covered


def combine_and_decompose(targets: list[str], sources: dict, n_genes: int, n_sources: int,
                           template_weight: float, conserved_alpha: float, shrinkage: float,
                           cons_def: str):
    combined, conserved_score, covered = compute_conservation_score(
        targets, sources, n_genes, n_sources, cons_def)

    # template = mean over COVERED targets only (uncovered rows are exactly zero and
    # would dilute the panel-common component); R2: uncovered targets never silently
    # get a zero-effect claim, they get the explicit panel-mean fallback below.
    template = combined[covered].mean(axis=0) if covered.any() else np.zeros(n_genes)
    specific = combined - template[None, :]
    reconstructed = template_weight * template[None, :] + specific
    weighted = reconstructed * (conserved_score ** conserved_alpha)
    final = weighted.copy()
    final[~covered] = template  # R2 fallback: panel average, decomposition/conservation not applicable (no source speaks)
    final = np.clip(final * shrinkage, *CLIP)
    return final, covered


def build_prediction(real: ad.AnnData, targets: list[str], genes: list[str], gene_pos: dict,
                      D: np.ndarray, self_log2fc: dict, seed: int) -> ad.AnnData:
    ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
    ntc_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask], dtype=np.float64)
    n_ctrl = ntc_X.shape[0]

    rng_master = np.random.default_rng(seed)
    rows, target_col = [ntc_X.astype(np.int64)], ["non-targeting"] * n_ctrl

    for i, pert in enumerate(targets):
        n = int((real.obs["target_gene"] == pert).sum())
        rng = np.random.default_rng(rng_master.integers(0, 2**31 - 1))
        idx = rng.integers(0, n_ctrl, size=n)
        base = ntc_X[idx].copy()
        gi = gene_pos.get(pert)
        non_self_mask = np.ones(len(genes), dtype=bool)
        if gi is not None:
            non_self_mask[gi] = False

        downstream = D[i]
        modified = base.astype(np.float64).copy()
        modified[:, non_self_mask] *= 2.0 ** downstream[non_self_mask][None, :]

        if gi is not None:
            per_cell_log2fc = self_log2fc[pert] + rng.normal(0.0, v4.SELF_PER_CELL_SD, size=n)
            per_cell_log2fc = np.clip(per_cell_log2fc, *v4.SELF_LOG2FC_CLIP)
            modified[:, gi] = base[:, gi] * (2.0 ** per_cell_log2fc)

        original_total = base.sum(axis=1)
        new_total = modified.sum(axis=1)
        restore_factor = np.where(new_total > 0, original_total / np.maximum(new_total, 1e-12), 1.0)
        modified *= restore_factor[:, None]

        final = stochastic_round(modified, rng)
        rows.append(final)
        target_col += [pert] * n

    X = np.vstack(rows).astype(np.int64)
    obs = pd.DataFrame({"target_gene": target_col})
    return ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes))


def main() -> None:
    LINE = sys.argv[1]
    SEEDS = [int(s) for s in sys.argv[2].split(",")]
    CONFIG_ARGS = sys.argv[3:]  # each "name:n_sources:template_weight:conserved_alpha:shrinkage:def"
    OUT_ROOT = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "backbone"
    REAL_PATH = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "real.h5ad"
    BUNDLE_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "bundle"

    axis = resolve_active_axis()
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}
    real = ad.read_h5ad(REAL_PATH)
    genes = list(real.var_names)
    gene_pos = {g: i for i, g in enumerate(genes)}
    targets = [t for t in real.obs["target_gene"].unique() if t != "non-targeting"]
    _, _z_unused, self_log2fc = compute_signals_ensembl(genes, targets)  # self-target KD only; z unused (no z-branch)

    print(f"[{LINE}] building 3-source deltas (HCT116, HEK293T, K562-replogle) for {len(targets)} targets...")
    sources = build_three_source_deltas(targets, genes, axis_pos)
    cov = report_coverage(targets, sources)
    print(f"[{LINE}] coverage: {cov}")
    cov_path = REPO_ROOT / "reports" / f"backbone_coverage_{LINE}.md"
    cov_path.write_text(
        f"# 3-source coverage on the {LINE} harness panel ({cov['n_targets']} targets)\n\n"
        f"| source | targets covered |\n|---|---|\n"
        + "\n".join(f"| {k} | {v} |" for k, v in cov.items() if k not in ("n_targets",))
        + f"\n\nn_targets = {cov['n_targets']}\n"
    )

    all_rows = []
    for cfg_str in CONFIG_ARGS:
        cfg = parse_config(cfg_str)
        out_dir = OUT_ROOT / cfg["name"]
        out_dir.mkdir(parents=True, exist_ok=True)
        print(f"[{LINE}/{cfg['name']}] {cfg}")
        D, covered = combine_and_decompose(targets, sources, len(genes), cfg["n_sources"],
                                            cfg["template_weight"], cfg["conserved_alpha"],
                                            cfg["shrinkage"], cfg["cons_def"])
        print(f"  {int((~covered).sum())}/{len(targets)} targets fell back to panel-mean "
              f"(no source among the active {cfg['n_sources']} speaks)")
        for seed in SEEDS:
            check_disk(f"{LINE}/{cfg['name']}/seed{seed}")
            pred = build_prediction(real, targets, genes, gene_pos, D, self_log2fc, seed)
            pred_path = out_dir / f"pred_s{seed}.h5ad"
            pred.write_h5ad(pred_path)
            scored = score_against_bundle(f"s{seed}", pred_path, REAL_PATH, BUNDLE_DIR, out_dir)
            pred_path.unlink()
            run_dir = out_dir / f"run_s{seed}"
            raw_mse = read_raw_mse(run_dir)  # MUST run before the rmtree below deletes agg_results.csv
            if run_dir.exists():
                shutil.rmtree(run_dir)  # keep only scored_s{seed}.csv, drop the multi-GB cell-eval2 intermediates
            row = {"line": LINE, "config": cfg["name"], "seed": seed, **cfg, **raw_mse}
            for m in SCORE_METRICS:
                sub = scored[scored["metric"] == m]
                if len(sub):
                    row[m] = float(sub["from_replicate"].iloc[0])
            all_rows.append(row)
            print(f"  seed={seed} avg={row.get('avg_score'):.4f} pds={row.get('pds_cosine'):.4f} "
                  f"nmae={row.get('de_wilcoxon_lfc_nmae'):.4f} fid={row.get('de_wilcoxon_direction_fidelity_yield_raw'):.4f} "
                  f"mse_capped_norm_raw={row.get('expr_mse_unbiased_capped_norm_raw'):.4f}",
                  flush=True)

    df = pd.DataFrame(all_rows)
    joined_names = "_".join(c.split(":")[0] for c in CONFIG_ARGS)
    tag = joined_names if len(joined_names) <= 120 else f"{len(CONFIG_ARGS)}configs_{abs(hash(joined_names)) % 10**8}"
    out_csv = REPO_ROOT / "reports" / f"backbone_{LINE}_{tag}.csv"
    df.to_csv(out_csv, index=False)
    print(f"written {out_csv}")


if __name__ == "__main__":
    main()
