"""Promoter-neighbour override (2026-09-09 user instruction).

Mechanism: CRISPRi puts dCas9-KRAB at the target's TSS; genes whose OWN
promoter sits within ~1-2kb (bidirectional promoters, tandem TSSs, readthrough)
get co-repressed. This is a pure genome-coordinate effect -- no transfer/
prediction needed.

Rule (external memo: "±1kb window centred on GENCODE gene start ... plus the
1-2kb gene-start ring", ~35 coordinates):
  neighbour panel gene G of target T, same chromosome, G != T:
    |TSS(G) - TSS(T)| <= 1000   -> override delta[T, G] = -2.0
    1000 < |...| <= 2000        -> override delta[T, G] = -1.0
TSS = gene start (+ strand) or gene end (- strand), from Ensembl 110 GTF.

Outputs / verification asked for:
  1. number of (target, gene) override pairs (both bands)
  2. of those, how many currently have delta >= 0 in our pc=1e5 pipeline
     (post-vote D, and final D) -- a sign flip is the big win
  3. MECHANISM check on the harness: for the Jurkat/RPE1 DE targets that have
     promoter-neighbours by the same rule, are those neighbours actually
     negative in the real DE (`de.parquet`) vs a random-panel-gene baseline?
     (No official-300 target appears in the harness DE, so the 300-panel
     overrides themselves cannot be directly verified -- the mechanism is
     validated generally instead.)

CLI: uv run --no-sync python scripts/promoter_neighbour_override.py
Writes reports/promoter_neighbour_override.md + .../promoter_neighbour_pairs.csv
"""
from __future__ import annotations

import gzip
import os
import sys
from pathlib import Path

os.environ.setdefault("PDS_TOPLINE_SOURCE3", "1")
os.environ.setdefault("RENDERER_CTRLCOV_SOLVER", "svds")

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference  # noqa: E402

GTF = REPO / "data" / "external" / "ensembl_gtf" / "Homo_sapiens.GRCh38.110.gtf.gz"
CONTROLS = REPO / "data" / "external" / "vcc_2026_controls"
PC = 1e5
BAND1, BAND2 = 1000, 2000
LFC1, LFC2 = -2.0, -1.0
OUT_MD = REPO / "reports" / "promoter_neighbour_override.md"
OUT_CSV = REPO / "reports" / "promoter_neighbour_pairs.csv"


def parse_gtf_genes(path: Path) -> dict[str, tuple]:
    """{ensembl_id: (chrom, start, end, strand, tss)} from `gene` feature lines."""
    out = {}
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "gene":
                continue
            chrom, start, end, strand, attr = f[0], int(f[3]), int(f[4]), f[6], f[8]
            gid = None
            for kv in attr.split(";"):
                kv = kv.strip()
                if kv.startswith("gene_id "):
                    gid = kv.split('"')[1].split(".")[0]
                    break
            if gid:
                tss = start if strand == "+" else end
                out[gid] = (chrom, start, end, strand, tss)
    return out


def neighbour_pairs(targets_ens: dict[str, str], panel: list[tuple], gtf: dict,
                    mode: str = "tss") -> pd.DataFrame:
    """targets_ens: {symbol: ensembl}. panel: list of (symbol, ensembl, gene_idx).
    mode 'tss' -> distance between strand-aware TSSs.
    mode 'anyend' -> min pairwise distance over {start,end} x {start,end} (strand-free)."""
    by_chrom: dict[str, list] = {}
    for sym, ens, gi in panel:
        g = gtf.get(ens)
        if g is None:
            continue
        by_chrom.setdefault(g[0], []).append((sym, ens, gi, g))
    rows = []
    for tsym, tens in targets_ens.items():
        tg = gtf.get(tens)
        if tg is None:
            continue
        tchrom, ts, te, tstr, ttss = tg
        for sym, ens, gi, (chrom, s, e, strand, tss) in by_chrom.get(tchrom, []):
            if ens == tens:
                continue
            if mode == "tss":
                d = abs(tss - ttss)
            else:
                d = min(abs(a - b) for a in (ts, te) for b in (s, e))
            if d <= BAND2:
                rows.append(dict(target=tsym, target_ens=tens, neighbour=sym, neighbour_ens=ens,
                                 gene_idx=gi, chrom=chrom, target_tss=ttss, neighbour_tss=tss,
                                 target_strand=tstr, neighbour_strand=strand, dist=int(d),
                                 override_lfc=LFC1 if d <= BAND1 else LFC2))
    return pd.DataFrame(rows)


def build_postvote_D(perts, genes, sym2ens):
    """pc=1e5 post-(donor-SVD + 3-source vote) delta matrix -- where the override lands."""
    import renderer_pds_topline as rpt
    from renderer_transfer_backbone_gwps import load_gwps_bulk_k562
    from vcc2026.harmonize.genes import resolve_active_axis
    import bidirectional_ridge_transfer as brt  # only for the fast Orion loader

    axis = resolve_active_axis()
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}
    canon_ids = list(axis.ensembl_ids)
    canon_identity = {g: i for i, g in enumerate(canon_ids)}
    local_to_axis = np.array([axis_pos.get(sym2ens.get(g), -1) if sym2ens.get(g) else -1 for g in genes])
    valid = local_to_axis >= 0
    gene_pos = {g: i for i, g in enumerate(genes)}

    def remap(canon_by_ens):
        out = {}
        for p in perts:
            e = sym2ens.get(p)
            arr = canon_by_ens.get(e) if e else None
            if arr is None:
                continue
            v = np.zeros(len(genes)); v[valid] = arr[local_to_axis[valid]]
            gi = gene_pos.get(p)
            if gi is not None:
                v[gi] = 0.0
            out[p] = v
        return out

    arrs = brt.load_orion_delta_arrays(pseudo_count=PC)
    hct = remap({e: arrs["HCT116"][1][i].astype(np.float64)
                 for i, e in enumerate(arrs["HCT116"][0])})
    hek = remap({e: arrs["HEK293T"][1][i].astype(np.float64)
                 for i, e in enumerate(arrs["HEK293T"][0])})
    want = [e for e in (sym2ens.get(p) for p in perts) if e]
    gwps = load_gwps_bulk_k562(want, canon_ids, canon_identity, pseudo_count=PC)
    k562 = remap(gwps)
    sources = rpt.donor_svd({"HCT116": hct, "HEK293T": hek, "K562": k562}, perts, 4)
    D, covered = rpt.combine_vote(perts, sources, len(genes),
                                  {"HCT116": 1.0, "HEK293T": 1.0, "K562": 1.0})
    for i, p in enumerate(perts):
        gi = gene_pos.get(p)
        if gi is not None:
            D[i, gi] = 0.0
    return D


def real_de_lookup(line: str):
    d = pd.read_parquet(REPO / "data" / "interim" / "eval_bundle_v2" / line / "de.parquet")
    return {(r.target, r.feature): (r.log2_fold_change, r.p_adj) for r in d.itertuples(index=False)}


def main() -> None:
    genes = pd.read_csv(CONTROLS / "gene_names.csv")["gene_name"].tolist()
    perts = pd.read_csv(CONTROLS / "pert_counts.csv")["target_gene"].tolist()
    sym2ens = load_symbol_to_ensembl_reference()
    gene_pos = {g: i for i, g in enumerate(genes)}
    print(f"parsing {GTF.name} ...", flush=True)
    gtf = parse_gtf_genes(GTF)
    print(f"  {len(gtf)} gene records", flush=True)

    panel = [(g, sym2ens.get(g), i) for i, g in enumerate(genes) if sym2ens.get(g) in gtf]
    print(f"panel genes with a GTF coord: {len(panel)}/{len(genes)}", flush=True)
    targ_ens = {p: sym2ens[p] for p in perts if sym2ens.get(p) in gtf}
    print(f"official targets with a GTF coord: {len(targ_ens)}/300", flush=True)

    pairs_tss = neighbour_pairs(targ_ens, panel, gtf, "tss")
    pairs_any = neighbour_pairs(targ_ens, panel, gtf, "anyend")

    lines = ["# Promoter-neighbour override -- coverage + verification\n",
             f"Ensembl 110 GTF. TSS-aware rule: |TSS(neighbour) - TSS(target)| <= {BAND1}bp -> lfc {LFC1}; "
             f"<= {BAND2}bp -> lfc {LFC2}. Own-gene excluded.\n"]

    for name, pr in [("TSS-aware (strand from GTF)", pairs_tss), ("strand-free (min gene-boundary dist)", pairs_any)]:
        lines.append(f"\n## Pair count -- {name}\n")
        if pr.empty:
            lines.append("- 0 pairs\n")
            continue
        n1 = int((pr.override_lfc == LFC1).sum())
        n2 = int((pr.override_lfc == LFC2).sum())
        nt = pr.target.nunique()
        lines.append(f"- **{len(pr)} (target, gene) pairs** across {nt} targets  "
                     f"({n1} in the <=1kb band [lfc {LFC1}], {n2} in the 1-2kb ring [lfc {LFC2}])")
        lines.append(f"- distance: min {pr.dist.min()}, median {int(pr.dist.median())}, max {pr.dist.max()}")
        lines.append(f"- example pairs:\n")
        for r in pr.sort_values("dist").head(12).itertuples(index=False):
            lines.append(f"  - {r.target} -> {r.neighbour}  chr{r.chrom} d={r.dist}bp  lfc {r.override_lfc} "
                         f"(strands {r.target_strand}/{r.neighbour_strand})")

    pairs = pairs_tss if not pairs_tss.empty else pairs_any
    pairs.to_csv(OUT_CSV, index=False)

    # --- current delta sign on the override pairs ---
    if not pairs.empty:
        print("\nbuilding pc=1e5 post-vote D ...", flush=True)
        D = build_postvote_D(perts, genes, sym2ens)
        pi = {p: i for i, p in enumerate(perts)}
        cur = np.array([D[pi[r.target], r.gene_idx] for r in pairs.itertuples(index=False)])
        lines.append("\n## Current delta on these pairs (pc=1e5 post-vote D)\n")
        lines.append(f"- current delta: <0 for {(cur < 0).sum()}/{len(cur)}, ==0 for {(cur == 0).sum()}, "
                     f">0 for {(cur > 0).sum()}")
        lines.append(f"- of the pairs the override sets to {LFC1}/{LFC2}, the ones currently >=0 are the "
                     f"sign-flip wins: **{(cur >= 0).sum()} pairs**")
        lines.append(f"- current delta stats: min {cur.min():.3f}, median {np.median(cur):.3f}, max {cur.max():.3f}")
        pairs = pairs.assign(cur_delta_postvote=cur)
        pairs.to_csv(OUT_CSV, index=False)

    # --- mechanism validation on the harness ---
    lines.append("\n## Mechanism check on the harness DE (Jurkat / RPE1)\n")
    lines.append("No official-300 target is in the harness DE panels, so the 300 overrides can't be "
                 "checked directly. Instead: for every harness DE target that HAS a promoter-neighbour "
                 "(same rule), is that neighbour negative in the real DE?\n")
    rng = np.random.default_rng(0)
    for line in ("Jurkat", "RPE1"):
        real = pd.read_parquet(REPO / "data" / "interim" / "eval_bundle_v2" / line / "de.parquet")
        h_targets = {t: sym2ens.get(t) for t in real["target"].unique() if sym2ens.get(t) in gtf}
        hp = neighbour_pairs(h_targets, panel, gtf, "tss")
        lut = {(r.target, r.feature): (r.log2_fold_change, r.p_adj) for r in real.itertuples(index=False)}
        got, base = [], []
        for r in hp.itertuples(index=False):
            v = lut.get((r.target, r.neighbour_ens))
            if v is None:
                continue
            got.append(v)
            # baseline: same target, 20 random panel genes present in its DE
            pool = [f for (t, f) in lut if t == r.target]
            for f in rng.choice(pool, size=min(20, len(pool)), replace=False):
                base.append(lut[(r.target, f)])
        if not got:
            lines.append(f"- **{line}**: 0 promoter-neighbour pairs had a DE row.")
            continue
        g = np.array([x[0] for x in got]); gp = np.array([x[1] for x in got])
        b = np.array([x[0] for x in base])
        lines.append(f"- **{line}**: {len(got)} promoter-neighbour pairs with a DE row "
                     f"(across {hp.target.nunique()} targets)")
        lines.append(f"  - neighbour log2fc: median {np.median(g):+.3f}, frac<0 {np.mean(g < 0):.1%}, "
                     f"frac(sig & <0) {np.mean((g < 0) & (gp < 0.05)):.1%}")
        lines.append(f"  - random-panel baseline (same targets): median {np.median(b):+.3f}, frac<0 {np.mean(b < 0):.1%}")
        lines.append(f"  - => neighbours are {'MORE' if np.median(g) < np.median(b) else 'NOT more'} "
                     f"repressed than random (Δmedian {np.median(g) - np.median(b):+.3f})")

    OUT_MD.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    print(f"\nwritten {OUT_MD} + {OUT_CSV}", flush=True)


if __name__ == "__main__":
    main()
