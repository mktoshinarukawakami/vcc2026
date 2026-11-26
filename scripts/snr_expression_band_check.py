"""SNR by expression band (2026-08-28), per explicit user instruction --
priority, short-time verification before implementing any noise-reduction
fix. Hypothesis: quantization error from independent per-cell stochastic
rounding dominates at low control-CPM genes (e.g. CPM=20 at 20,000 UMI/cell
-> expected count 0.4; kappa=0.01's injected effect (~0.003 counts) is
completely swallowed by rounding noise), and since most of the 18,533 genes
are low-expression, this drags down the OVERALL SNR measured in
delta_transfer_snr_check.py (0.12-0.17).

Reuses the exact same full-render (locked config: no-Poisson, z-branch
lo=1/hi=2/alpha=0.7, kappa=0.01) recovered-vs-injected machinery as
delta_transfer_snr_check.py, but computes SNR/cosine PER CONTROL-CPM BAND
instead of on a single CPM>5-gated pool, across ALL genes (no gate) so the
low-expression bands are actually represented.

Bands (control CPM): <10, 10-50, 50-200, 200-1000, >1000.
"""

from __future__ import annotations

import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(REPO_ROOT / "src"))
from delta_transfer_snr_check import render_and_recover  # noqa: E402
from transfer_hit_rate import compute_signals_ensembl  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis  # noqa: E402

REPORT_PATH = REPO_ROOT / "reports" / "snr_expression_band_check.md"
KAPPA, CLIP = 0.01, (-3.0, 3.0)
SEED = 909091
BANDS = [(0, 10), (10, 50), (50, 200), (200, 1000), (1000, np.inf)]
BAND_LABELS = ["<10", "10-50", "50-200", "200-1000", ">1000"]


def main() -> None:
    lines_report = ["# SNR by control-CPM expression band\n"]
    lines_report.append("Full-render (locked config, kappa=0.01), recovered-vs-injected per "
                        "control-CPM band, ALL genes (no CPM>5 gate this time -- the low bands "
                        "are exactly what's being tested).\n")

    for label, real_path in [
        ("Jurkat", REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "real.h5ad"),
        ("RPE1", REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "RPE1" / "real.h5ad"),
    ]:
        print(f"=== {label} ===")
        real = ad.read_h5ad(real_path)
        genes = list(real.var_names)
        targets = [t for t in real.obs["target_gene"].unique() if t != "non-targeting"]
        delta, z, self_log2fc = compute_signals_ensembl(genes, targets)

        ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
        ntc_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask], dtype=np.float64)
        ctrl_total = ntc_X.sum(axis=1).mean()
        ctrl_cpm = ntc_X.mean(axis=0) / max(ctrl_total, 1.0) * 1e6

        all_gate = np.ones(len(genes), dtype=bool)  # no gate -- all genes
        print("  rendering (full config, all genes)...")
        rec_full = render_and_recover(real, targets, genes, delta, z, self_log2fc,
                                       apply_delta=True, apply_self=True, apply_zbranch=True,
                                       gate=all_gate, seed=SEED)
        injected = np.zeros((len(targets), len(genes)))
        for i, t in enumerate(targets):
            injected[i] = np.clip(delta[t] * KAPPA, *CLIP)

        lines_report.append(f"## {label}\n")
        lines_report.append("| CPM band | n_genes | SNR mean | SNR median | cosine mean | cosine median |")
        lines_report.append("|---|---|---|---|---|---|")
        for (lo, hi), blabel in zip(BANDS, BAND_LABELS):
            band_mask = (ctrl_cpm >= lo) & (ctrl_cpm < hi)
            band_idx = np.flatnonzero(band_mask)
            if len(band_idx) == 0:
                continue
            snrs, coss = [], []
            for i in range(len(targets)):
                inj = injected[i, band_idx]
                rec = rec_full[i, band_idx]
                n_inj, n_rec = np.linalg.norm(inj), np.linalg.norm(rec)
                noise = rec - inj
                n_noise = np.linalg.norm(noise)
                if n_noise > 0:
                    snrs.append(n_inj / n_noise)
                if n_inj > 0 and n_rec > 0:
                    coss.append(float(np.dot(inj, rec) / (n_inj * n_rec)))
            snrs, coss = np.array(snrs), np.array(coss)
            print(f"  {blabel}: n_genes={len(band_idx)}, SNR mean={snrs.mean():.4f} "
                  f"median={np.median(snrs):.4f}, cosine mean={coss.mean():.4f}")
            lines_report.append(f"| {blabel} | {len(band_idx)} | {snrs.mean():.4f} | "
                                f"{np.median(snrs):.4f} | {coss.mean():.4f} | {np.median(coss):.4f} |")
        lines_report.append("")

    text = "\n".join(lines_report)
    REPORT_PATH.write_text(text)
    print(f"\nwritten {REPORT_PATH}")
    print(text)


if __name__ == "__main__":
    main()
