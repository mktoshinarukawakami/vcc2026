"""Transfer hit-rate (2026-08-27): the single most direct measurement of
whether orion's transferred delta is a usable DE-calling signal, as opposed
to merely moving pds_cosine (a rank-based metric that does not require
individual-gene calling accuracy). For each of Jurkat's 184 real
perturbations (own real Wilcoxon DE already computed), rank orion's RAW
(unshrunk, unscaled -- v4.compute_signals' own delta[pert], before any
z-shrinkage or kappa damping) transferred delta by |value|, and check:

  - precision@k: of the top-k transferred genes, what fraction are ALSO
    real-significant (p_adj<0.05) in Jurkat's own measured DE for that same
    perturbation?
  - direction match@k: of the top-k genes that ARE real-significant, what
    fraction have the same sign as the real log2fc (bears directly on
    de_wilcoxon_direction_fidelity/reach)?

k in {10, 30, 100, 300, 1000}.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(REPO_ROOT / "src"))
from vcc2026.harmonize.genes import resolve_active_axis  # noqa: E402

REPORT_PATH = REPO_ROOT / "reports" / "transfer_hit_rate.md"
K_GRID = [10, 30, 100, 300, 1000]


def compute_signals_ensembl(genes: list[str], perts_ens: list[str]):
    """Ensembl-native twin of build_vcc_submission_v4.compute_signals.

    v4's version does `sym2ens.get(pert)` -- it expects `perts` as gene
    SYMBOLS (matches the official 300-target pert_counts.csv use case).
    Jurkat/RPE-1's own real DE tables key targets by Ensembl ID directly, so
    that lookup silently returned None for all 184/185 of them, making EVERY
    target fall into the "no orion row" fallback (confirmed: v4's own
    diagnostic print reported 184/184 excluded on the first run of this
    script). This version skips the symbol step entirely -- perts_ens are
    already the orion pseudobulk's own target_gene identity.
    """
    import pandas as pd
    pb = pd.read_parquet(REPO_ROOT / "data" / "processed" / "orion" / "pseudobulk.parquet")
    axis = resolve_active_axis()
    gene_pos_axis = {g: i for i, g in enumerate(axis.ensembl_ids)}

    panel_to_orion = np.full(len(genes), -1, dtype=np.int64)
    for i, g in enumerate(genes):
        if g in gene_pos_axis:
            panel_to_orion[i] = gene_pos_axis[g]
    resolved_mask_ = panel_to_orion >= 0
    resolved_idx = panel_to_orion[resolved_mask_]

    ntc_rows = {(r.cell_line, r.context): r for r in pb[pb["target_gene"] == "non-targeting"].itertuples(index=False)}
    delta: dict[str, np.ndarray] = {}
    z: dict[str, np.ndarray] = {}
    self_log2fc: dict[str, float] = {}
    gene_pos = {g: i for i, g in enumerate(genes)}

    n_no_orion = 0
    for pert in perts_ens:
        rows = pb[(pb["target_gene"] == pert) & (pb["kd_quality"].isin(["pass", "fail"]))]
        if rows.empty:
            n_no_orion += 1
            delta[pert] = np.zeros(len(genes))
            z[pert] = np.zeros(len(genes))
            self_log2fc[pert] = float(np.mean(list(self_log2fc.values()))) if self_log2fc else -1.0
            continue
        per_delta, per_z, per_self = [], [], []
        for r in rows.itertuples(index=False):
            ntc = ntc_rows.get((r.cell_line, r.context))
            if ntc is None:
                continue
            counts_t = np.asarray(r.counts, dtype=np.float64)
            counts_c = np.asarray(ntc.counts, dtype=np.float64)
            n_pert, n_ctrl = r.n_cells, ntc.n_cells
            cpm_t = counts_t / max(r.total_umi, 1) * 1e6
            cpm_c = counts_c / max(ntc.total_umi, 1) * 1e6
            d = np.log2((cpm_t + 1e-9) / (cpm_c + 1e-9))
            mu_g = counts_c / n_ctrl
            with np.errstate(divide="ignore", invalid="ignore"):
                se = np.sqrt(1.0 / (n_pert * mu_g) + 1.0 / (n_ctrl * mu_g))
            zg = np.where(mu_g > 0, d / se, 0.0)
            per_delta.append(d[resolved_idx])
            per_z.append(zg[resolved_idx])
            per_self.append(float(np.clip(r.self_log2fc, -5.0, 2.0)))
        d_out = np.zeros(len(genes))
        z_out = np.zeros(len(genes))
        d_out[resolved_mask_] = np.mean(per_delta, axis=0)
        z_out[resolved_mask_] = np.mean(per_z, axis=0)
        gi = gene_pos.get(pert)
        if gi is not None:
            d_out[gi] = 0.0
            z_out[gi] = 0.0
        delta[pert] = d_out
        z[pert] = z_out
        self_log2fc[pert] = float(np.mean(per_self)) if per_self else -1.0

    print(f"{n_no_orion}/{len(perts_ens)} targets had no orion pseudobulk row (Ensembl-native lookup)")
    return delta, z, self_log2fc


def main() -> None:
    axis = resolve_active_axis()
    gene_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}
    # resolved_mask_for expects SYMBOL input (does sym2ens.get(g) internally) --
    # same bug class as compute_signals above. Here `genes` IS the orion axis
    # itself (Ensembl IDs), so every position trivially resolves to itself;
    # no panel->axis remapping needed.
    resolved = np.ones(len(axis.ensembl_ids), dtype=bool)

    results = {}
    for label, de_path in [
        ("Jurkat", REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "de.parquet"),
        ("RPE1", REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "RPE1" / "de.parquet"),
    ]:
        print(f"=== {label} ===")
        de = pd.read_parquet(de_path)
        targets = de["target"].unique().tolist()
        print(f"computing orion RAW transfer delta for {len(targets)} targets...")
        delta, z, _self_log2fc = compute_signals_ensembl(axis.ensembl_ids, targets)

        # exclude targets with no orion coverage at all (compute_signals' fallback
        # leaves delta[t] exactly all-zero, which would rank arbitrarily/by index
        # rather than by any real signal -- would contaminate precision with noise)
        targets_covered = [t for t in targets if np.any(delta[t] != 0.0)]
        n_excluded = len(targets) - len(targets_covered)
        print(f"{n_excluded}/{len(targets)} targets excluded (no orion coverage, all-zero delta fallback)")
        targets = targets_covered

        rows = []
        for t in targets:
            sub = de[de["target"] == t]
            real_padj = np.full(len(axis.ensembl_ids), np.nan)
            real_lfc = np.zeros(len(axis.ensembl_ids))
            tested = np.zeros(len(axis.ensembl_ids), dtype=bool)
            for r in sub.itertuples(index=False):
                pos = gene_pos.get(r.feature)
                if pos is not None:
                    real_padj[pos] = r.p_adj
                    real_lfc[pos] = r.log2_fold_change
                    tested[pos] = True

            d = delta[t].copy()
            gi = gene_pos.get(t)
            non_self = np.ones(len(axis.ensembl_ids), dtype=bool)
            if gi is not None:
                non_self[gi] = False
            candidate_mask = resolved & non_self
            candidate_idx = np.flatnonzero(candidate_mask)
            order = candidate_idx[np.argsort(-np.abs(d[candidate_idx]))]

            row = {"target": t, "n_tested_real": int(tested.sum())}
            for k in K_GRID:
                top_k = order[:k]
                top_k_tested = top_k[tested[top_k]]
                n_avail = len(top_k_tested)
                if n_avail == 0:
                    row[f"precision@{k}"] = np.nan
                    row[f"direction_match@{k}"] = np.nan
                    continue
                sig_mask = real_padj[top_k_tested] < 0.05
                precision = float(sig_mask.mean())
                row[f"precision@{k}"] = precision
                if sig_mask.sum() > 0:
                    sig_idx = top_k_tested[sig_mask]
                    match = np.sign(d[sig_idx]) == np.sign(real_lfc[sig_idx])
                    row[f"direction_match@{k}"] = float(match.mean())
                else:
                    row[f"direction_match@{k}"] = np.nan
            rows.append(row)

        results[label] = pd.DataFrame(rows)
        print(results[label][[f"precision@{k}" for k in K_GRID]].mean())

    lines = ["# Transfer hit-rate: orion RAW delta vs real Jurkat/RPE-1 DE\n"]
    lines.append("For each real perturbation, orion's RAW (unshrunk, unscaled) transferred delta is ranked by "
                 "|value|; precision@k = fraction of the top-k transferred genes that are ALSO real-significant "
                 "(p_adj<0.05) in that SAME perturbation's own measured DE. direction_match@k is restricted to "
                 "those real-significant hits: does the transferred sign agree with the real sign?\n")

    for label, df in results.items():
        lines.append(f"## {label} (n={len(df)} perturbations)\n")
        lines.append("| k | mean precision@k | mean direction_match@k | n perturbations with >=1 real-sig hit in top-k |")
        lines.append("|---|---|---|---|")
        for k in K_GRID:
            prec = df[f"precision@{k}"].mean()
            dm = df[f"direction_match@{k}"].mean()
            n_hit = int((df[f"precision@{k}"] > 0).sum())
            lines.append(f"| {k} | {prec:.4f} | {dm:.4f} | {n_hit}/{len(df)} |")
        lines.append("")
        df.to_csv(REPO_ROOT / "reports" / f"transfer_hit_rate_{label}.csv", index=False)

    REPORT_PATH.write_text("\n".join(lines))
    print(f"written {REPORT_PATH}")


if __name__ == "__main__":
    main()
