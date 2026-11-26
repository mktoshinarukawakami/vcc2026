"""|z| band vs REAL responsiveness (2026-08-28), per explicit user
instruction -- tests whether orion's own |z| (a confidence statistic about
ORION's OWN measurement) is also predictive of whether the TARGET line
(Jurkat/RPE-1) actually responds at that gene, or whether it's an orion-
internal-only statistic with no bearing on the recipient's biology.

Uses the FULL real DE table (all tested (target,gene) pairs, not just
significant ones -- 1,495,000 rows for Jurkat) banded by orion's |z|
(<1, 1-2, 2-3, >3):
  1. fraction real-significant (p_adj<0.05) in that band
  2. median / p90 of real |log2fc| in that band (ALL tested pairs, not just
     significant -- shows whether the band moves at all in real data)
  3. count of real-significant genes in that band (= the NMAE-gate
     population contributed by this band)
  4. sign accuracy (restated from the z-confidence breakdown already done)

If |z|<1 shows a LOW significant-fraction and small real |lfc|, orion's z
correctly predicts "this gene won't move in the recipient either" and
copying is the right call. If |z|<1 shows real, substantial movement in the
recipient, orion's z is not predictive of recipient responsiveness and a
different signal (recipient-side info, e.g. control-profile-based) is
needed to decide what to copy vs transfer.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(REPO_ROOT / "src"))
from transfer_hit_rate import compute_signals_ensembl  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis  # noqa: E402

REPORT_PATH = REPO_ROOT / "reports" / "zband_real_responsiveness.md"
Z_BINS = [(0, 1), (1, 2), (2, 3), (3, np.inf)]
Z_LABELS = ["<1", "1-2", "2-3", ">3"]


def main() -> None:
    axis = resolve_active_axis()
    gene_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}

    lines = ["# |z| band vs REAL responsiveness (Jurkat/RPE-1 full DE table)\n"]
    lines.append("Full real DE table (all tested pairs, not just significant), banded by "
                 "orion's own |z|. Tests whether orion's z predicts RECIPIENT responsiveness, "
                 "not just orion's own measurement confidence.\n")

    combined_rows = []
    for label, de_path in [
        ("Jurkat", REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "de.parquet"),
        ("RPE1", REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "RPE1" / "de.parquet"),
    ]:
        print(f"=== {label} ===")
        de = pd.read_parquet(de_path)
        de = de[de["target"] != de["feature"]]
        targets = de["target"].unique().tolist()
        delta, z, _ = compute_signals_ensembl(axis.ensembl_ids, targets)

        abs_z_col = np.full(len(de), np.nan)
        sign_col = np.full(len(de), np.nan)
        targets_arr = de["target"].to_numpy()
        genes_arr = de["feature"].to_numpy()
        for i, (t, g) in enumerate(zip(targets_arr, genes_arr)):
            zarr = z.get(t)
            darr = delta.get(t)
            if zarr is None:
                continue
            gi = gene_pos.get(g)
            if gi is None:
                continue
            abs_z_col[i] = abs(zarr[gi])
            sign_col[i] = darr[gi]
        de = de.assign(abs_z=abs_z_col, orion_delta=sign_col)
        de_covered = de[de["abs_z"].notna() & (de["orion_delta"] != 0.0)]
        print(f"  {len(de)} total tested pairs, {len(de_covered)} with orion coverage")

        lines.append(f"## {label} ({len(de_covered)}/{len(de)} pairs with orion coverage)\n")
        lines.append("| |z| band | n_pairs | frac real-significant | real \\|lfc\\| median | "
                     "real \\|lfc\\| p90 | n real-significant (NMAE-gate contribution) | "
                     "sign accuracy (of real-sig subset) |")
        lines.append("|---|---|---|---|---|---|---|")
        for (lo, hi), blabel in zip(Z_BINS, Z_LABELS):
            band = de_covered[(de_covered["abs_z"] >= lo) & (de_covered["abs_z"] < hi)]
            if len(band) == 0:
                continue
            frac_sig = (band["p_adj"] < 0.05).mean()
            lfc_med = band["abs_log2_fold_change"].median()
            lfc_p90 = band["abs_log2_fold_change"].quantile(0.9)
            n_sig = int((band["p_adj"] < 0.05).sum())
            sig_band = band[band["p_adj"] < 0.05]
            if len(sig_band) > 0:
                sign_acc = float((np.sign(sig_band["orion_delta"]) == np.sign(sig_band["log2_fold_change"])).mean())
            else:
                sign_acc = float("nan")
            print(f"    {blabel}: n={len(band)}, frac_sig={frac_sig:.4f}, lfc_med={lfc_med:.4f}, "
                 f"lfc_p90={lfc_p90:.4f}, n_sig={n_sig}, sign_acc={sign_acc:.4f}")
            lines.append(f"| {blabel} | {len(band)} | {frac_sig:.4f} | {lfc_med:.4f} | "
                        f"{lfc_p90:.4f} | {n_sig} | {sign_acc:.4f} |")
            combined_rows.append({"line": label, "band": blabel, "band_lo": lo, "band_hi": hi,
                                  "n_pairs": len(band), "n_sig": n_sig,
                                  "frac_sig": frac_sig, "lfc_med": lfc_med, "lfc_p90": lfc_p90,
                                  "sign_acc": sign_acc})
        lines.append("")

    cdf = pd.DataFrame(combined_rows)
    cdf.to_csv(REPO_ROOT / "reports" / "zband_real_responsiveness.csv", index=False)

    lines.append("## Combined interpretation\n")
    for blabel in Z_LABELS:
        sub = cdf[cdf["band"] == blabel]
        total_n = sub["n_pairs"].sum()
        total_sig = sub["n_sig"].sum()
        frac = total_sig / total_n if total_n else float("nan")
        lines.append(f"- **{blabel}**: {total_sig}/{total_n} ({frac:.1%}) real-significant "
                     f"across both lines combined")
    lines.append("")

    text = "\n".join(lines)
    REPORT_PATH.write_text(text)
    print(f"\nwritten {REPORT_PATH}")
    print(text)


if __name__ == "__main__":
    main()
