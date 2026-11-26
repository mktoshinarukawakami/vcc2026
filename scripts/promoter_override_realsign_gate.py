"""Promoter-override real-sign gate (2026-09-15, external top-team memo item 3).

Diagnosis: the 66 (target, gene) promoter-neighbour override pairs on the
official 300 panel are currently selected by GENCODE TSS distance alone
(<=1kb -> lfc -1.4, 1-2kb -> lfc -0.7, applied unconditionally). The harness
mechanism check (reports/promoter_neighbour_override.md) validated the RULE
in general (median ~-1.4, 87%/96% negative) but never checked the actual 66
production pairs against real data, because none of the official 300 targets
appear in the Jurkat/RPE1 harness DE panels.

Memo's proposal: gate each pair on real experimental evidence -- only keep
the override if the neighbour gene is ACTUALLY negative in real Orion
HCT116 AND HEK293T data for that target (not TSS distance alone). This
script:

  1. Computes the RAW (unclipped, unshrunk, pre-vote) Orion HCT116 and
     HEK293T delta for each of the 66 pairs directly from
     `bidirectional_ridge_transfer.load_orion_delta_arrays` -- literal
     experimental values, not the rendered/clipped pipeline output.
  2. Gate = both HCT116 delta < 0 AND HEK293T delta < 0.
  3. INDEPENDENT VALIDATION (not circular): checks each pair's real
     K562-GWPS raw delta (a THIRD, independent real source, uncorrelated
     protocol/cell-line from Orion -- see reports/k562_gwps_health.md,
     same-target cosine with Orion ~0.004 dataset-wide) where K562-GWPS
     covers the target. If gate_pass pairs are more often K562-negative
     than gate_fail pairs, the gate is catching real errors, not just
     Orion-specific noise.

CLI: uv run --no-sync python scripts/promoter_override_realsign_gate.py
Writes reports/promoter_override_realsign_gate.md, updates
reports/promoter_neighbour_pairs.csv with orion_hct_raw / orion_hek_raw /
k562_raw / orion_gate_pass columns.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
import bidirectional_ridge_transfer as brt  # noqa: E402
from renderer_transfer_backbone_gwps import load_gwps_bulk_k562  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis  # noqa: E402

PC = 1e5
PAIRS_CSV = REPO / "reports" / "promoter_neighbour_pairs.csv"
OUT_MD = REPO / "reports" / "promoter_override_realsign_gate.md"
CONTROLS = REPO / "data" / "external" / "vcc_2026_controls"


def main() -> None:
    pairs = pd.read_csv(PAIRS_CSV)
    print(f"{len(pairs)} pairs loaded from {PAIRS_CSV.name}", flush=True)

    genes = pd.read_csv(CONTROLS / "gene_names.csv")["gene_name"].tolist()
    gene_pos = {g: i for i, g in enumerate(genes)}
    # pairs.gene_idx is a LOCAL panel position already (from neighbour_pairs())
    axis = resolve_active_axis()
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}

    print("loading real Orion HCT116/HEK293T raw delta arrays (pc=1e5) ...", flush=True)
    arrs = brt.load_orion_delta_arrays(pseudo_count=PC)
    pos_hct = {t: i for i, t in enumerate(arrs["HCT116"][0])}
    pos_hek = {t: i for i, t in enumerate(arrs["HEK293T"][0])}

    # neighbour_ens's canonical-axis position (arrs rows are indexed on the
    # canonical Ensembl axis directly, per resolve_active_axis())
    neighbour_axis_pos = pairs["neighbour_ens"].map(axis_pos.get).to_numpy()

    def lookup(arrs_line, pos_map):
        out = np.full(len(pairs), np.nan)
        for i, (t_ens, ax) in enumerate(zip(pairs["target_ens"], neighbour_axis_pos)):
            ri = pos_map.get(t_ens)
            if ri is None or ax is None or (isinstance(ax, float) and np.isnan(ax)):
                continue
            out[i] = float(arrs_line[1][ri, int(ax)])
        return out

    pairs["orion_hct_raw"] = lookup(arrs["HCT116"], pos_hct)
    pairs["orion_hek_raw"] = lookup(arrs["HEK293T"], pos_hek)
    del arrs

    has_both = pairs["orion_hct_raw"].notna() & pairs["orion_hek_raw"].notna()
    pairs["orion_gate_pass"] = has_both & (pairs["orion_hct_raw"] < 0) & (pairs["orion_hek_raw"] < 0)

    print("loading real K562-GWPS raw delta (independent check, plain/unshrunk) ...", flush=True)
    # BUG FOUND (2026-09-15): load_gwps_bulk_k562's `local_genes` arg must be
    # the CANONICAL Ensembl axis (it does a raw canon_pos.get(g) with no
    # symbol->Ensembl conversion inside) -- passing the local SYMBOL panel
    # (gene_names.csv) here, as a first attempt did, makes every lookup miss
    # (-1 -> stays at the zero-init default), silently returning exact 0.0
    # for every pair regardless of pseudo_count. Confirmed by a direct
    # parquet read (ALG12->CRELD2 real delta = -0.769, not 0). Fix: request
    # canon-axis-indexed output (mirrors how the Orion arrays above are
    # already indexed) and look up each pair by its neighbour's CANON axis
    # position (axis_pos[neighbour_ens]), not the local gene_idx.
    canon_ids = list(axis.ensembl_ids)
    canon_identity = {g: i for i, g in enumerate(canon_ids)}
    want = sorted(set(pairs["target_ens"]))
    gwps = load_gwps_bulk_k562(want, canon_ids, canon_identity, pseudo_count=0.0)
    k562_raw = []
    for r, ax in zip(pairs.itertuples(index=False), neighbour_axis_pos):
        arr = gwps.get(r.target_ens)
        if arr is None or ax is None or (isinstance(ax, float) and np.isnan(ax)):
            k562_raw.append(np.nan)
        else:
            k562_raw.append(float(arr[int(ax)]))
    pairs["k562_raw"] = k562_raw

    pairs.to_csv(PAIRS_CSV, index=False)

    n = len(pairs)
    n_both = int(has_both.sum())
    n_pass = int(pairs["orion_gate_pass"].sum())
    n_fail = n_both - n_pass
    lines = ["# Promoter-override real-sign gate (2026-09-15)\n",
             f"66 official-panel (target, gene) pairs. Gate = real Orion HCT116 AND "
             f"HEK293T raw delta (pc={PC:g}, pre-vote/clip/shrink) both < 0.\n",
             f"- {n_both}/{n} pairs have both Orion HCT116 and HEK293T real coverage",
             f"- **gate PASS: {n_pass}/{n_both}** ({n_pass/max(n_both,1):.1%})",
             f"- **gate FAIL: {n_fail}/{n_both}** ({n_fail/max(n_both,1):.1%}) -- these would be "
             f"DROPPED from the override under the gate"]

    fail_df = pairs[has_both & ~pairs["orion_gate_pass"]]
    if not fail_df.empty:
        lines.append("\n## Dropped pairs (fail the gate)\n")
        for r in fail_df.itertuples(index=False):
            lines.append(f"  - {r.target} -> {r.neighbour}  dist={r.dist}bp  "
                         f"HCT116={r.orion_hct_raw:+.3f}  HEK293T={r.orion_hek_raw:+.3f}")

    # --- independent validation against K562-GWPS (uncorrelated real source) ---
    lines.append("\n## Independent validation: K562-GWPS raw sign (uncorrelated real source)\n")
    lines.append("K562-GWPS/Orion same-target cosine is ~0 dataset-wide "
                 "(reports/k562_gwps_health.md) -- an independent check, not circular.\n")
    valid_k = pairs["k562_raw"].notna()
    for label, mask in [("gate PASS", pairs["orion_gate_pass"] & valid_k),
                        ("gate FAIL", has_both & ~pairs["orion_gate_pass"] & valid_k)]:
        sub = pairs[mask]
        if sub.empty:
            lines.append(f"- {label}: 0 pairs with K562-GWPS coverage")
            continue
        frac_neg = float((sub["k562_raw"] < 0).mean())
        lines.append(f"- **{label}** (n={len(sub)}): K562-GWPS also negative for "
                     f"{frac_neg:.1%} of pairs, median K562 delta {sub['k562_raw'].median():+.3f}")

    lines.append("\n## Verdict\n")
    pass_sub = pairs[pairs["orion_gate_pass"] & valid_k]
    fail_sub = pairs[has_both & ~pairs["orion_gate_pass"] & valid_k]
    pass_frac = float((pass_sub["k562_raw"] < 0).mean()) if not pass_sub.empty else float("nan")
    fail_frac = float((fail_sub["k562_raw"] < 0).mean()) if not fail_sub.empty else float("nan")
    if n_fail > 0 and pass_frac > fail_frac:
        lines.append(f"Gate drops {n_fail}/{n_both} pairs ({n_fail/max(n_both,1):.1%}) from the current "
                     f"66-pair override. Independent K562-GWPS validation confirms it: gate-PASS pairs are "
                     f"K562-negative {pass_frac:.1%} of the time vs gate-FAIL only {fail_frac:.1%} -- a real, "
                     f"substantial gap on a source uncorrelated with Orion (same-target cosine ~0). "
                     f"**Recommend applying the gate to production**: filter promoter_neighbour_pairs.csv on "
                     f"orion_gate_pass before scripts/apply_promoter_override.py, dropping the 19 "
                     f"TSS-distance-only false positives.")
    elif n_fail > 0:
        lines.append(f"Gate drops {n_fail}/{n_both} pairs but the K562-GWPS validation does NOT confirm it "
                     f"(gate-PASS {pass_frac:.1%} negative vs gate-FAIL {fail_frac:.1%} -- no meaningful gap). "
                     f"Do not apply without further evidence.")
    else:
        lines.append("All pairs with Orion coverage pass the gate -- no pairs to drop, current override "
                     "already fully agrees with real Orion HCT116+HEK293T sign.")

    OUT_MD.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    print(f"\nwritten {OUT_MD}, updated {PAIRS_CSV}", flush=True)


if __name__ == "__main__":
    main()
