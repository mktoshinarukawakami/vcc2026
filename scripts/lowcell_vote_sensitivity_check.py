"""Low-cell-count production-vote sensitivity check (user request, 2026-10-02).

For a handful of named worst-case official-300-panel targets (very low cell
count in orion_HCT116/orion_HEK293T and/or replogle_K562gwps), compare the
PRODUCTION combine_vote output at pseudo_count=1e5 (production's actual
setting) vs pseudo_count=1e7 (near-full noise suppression) to see whether
the low-cell-count pseudocount inflation ever flips the WINNING SIGN of the
vote, or only distorts magnitude. Reuses the exact pattern already validated
once (inline, not saved) for C5orf22: sign-flip count = 0/18,102,
cosine(pc=1e5, pc=1e7) = 0.6107. Extends to IL10RB and MAN2A1.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(REPO_ROOT / "src"))

import renderer_pds_topline as rpt  # noqa: E402
from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference, resolve_active_axis  # noqa: E402

TARGETS_SYM = ["C5orf22", "IL10RB", "MAN2A1"]
SOURCES = ["orion_HCT116", "orion_HEK293T", "replogle_K562gwps"]
WEIGHTS = {"orion_HCT116": 0.2, "orion_HEK293T": 0.2, "replogle_K562gwps": 0.6}

sym2ens = load_symbol_to_ensembl_reference()
targets_ens = [sym2ens.get(t) for t in TARGETS_SYM]
for sym, ens in zip(TARGETS_SYM, targets_ens):
    print(f"{sym} -> {ens}")
assert all(targets_ens), f"unresolved symbols: {[s for s, e in zip(TARGETS_SYM, targets_ens) if not e]}"

canon_axis = resolve_active_axis()
local_genes = canon_axis.ensembl_ids
axis_pos = {g: i for i, g in enumerate(local_genes)}
n_genes = len(local_genes)
print(f"canonical axis: {n_genes} genes")

results = {}
for pc in (1e5, 1e7):
    srcs = rpt.load_sources(SOURCES, targets_ens, local_genes, axis_pos, pseudo_count=pc)
    print(f"\npc={pc:.0e}:")
    for sym, t in zip(TARGETS_SYM, targets_ens):
        covering = [s for s in SOURCES if t in srcs[s]]
        print(f"  {sym} ({t}): sources covering = {covering}")
        for s in covering:
            print(f"    {s}: |delta| norm={np.linalg.norm(srcs[s][t]):.3f}")
    vote, covered = rpt.combine_vote(targets_ens, srcs, n_genes, WEIGHTS)
    results[pc] = vote

print("\n=== sensitivity summary (pc=1e5 vs pc=1e7 vote output) ===")
for i, (sym, t) in enumerate(zip(TARGETS_SYM, targets_ens)):
    v5 = results[1e5][i]
    v7 = results[1e7][i]
    n_flip = int(((np.sign(v5) != np.sign(v7)) & (v5 != 0) & (v7 != 0)).sum())
    n_lost = int(((v5 != 0) & (v7 == 0)).sum())
    denom = (np.linalg.norm(v5) * np.linalg.norm(v7))
    cos = float(np.dot(v5, v7) / denom) if denom > 0 else float("nan")
    print(f"{sym}: sign flips={n_flip}/{n_genes}, pc5-nonzero-pc7-zero={n_lost}/{n_genes}, "
          f"cosine={cos:.4f}, norm(pc5)={np.linalg.norm(v5):.3f}, norm(pc7)={np.linalg.norm(v7):.3f}")

print("\n=== DONE ===")
