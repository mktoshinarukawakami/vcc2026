"""Source-agreement filter on the pseudobulk delta, harness-free
validation (2026-09-29 user spec, top priority candidate).

Top-team memo: "genes with >=2 sources agreeing with the consensus sign
keep full weight, others shrunk; adaptive, energy-matched per target".

Implementation: among the 3 sources (K562-GWPS, Orion HCT116, Orion
HEK293T), for each (target, gene): count how many sources' SIGN matches
the vote's own consensus sign (same consensus `combine_vote` already
computes). Genes with >=2 agreeing sources are left untouched; genes with
<=1 are shrunk by a fixed multiplicative rate (0.3/0.5/0.7 tested). After
shrinking, each target's row is rescaled by a single per-target constant
so its OWN pre-shrink L2 norm is restored exactly ("energy-matched",
same row-norm-restore convention as anti_share/tikhonov_whiten). Applied
ONLY to the pseudobulk-target construction (mugi-cha's pc=3e5, ratio
3:1:1 recipe) -- mean-of-CPM is untouched by this investigation entirely.

Validated with NO rendering and NO full harness (cell-eval2) -- delta
-matrix comparison only, on Jurkat, RPE1 (own local gene axis, real
delta from the already-scored de.parquet) and H1 (canonical axis, real
delta from pseudobulk.parquet) -- three independent real references.
Per the 2026-09-29 standing rule
([[centered-delta-transform-evaluation]]), ALL evaluation is on
across-target CENTERED cosine / sign-agreement / discrimination. No
train/test split needed: the shrink threshold and rate are fixed
hyperparameters (not fit from data) and the norm-restore uses only the
prediction's own pre-shrink norm, so there is no leakage to guard
against -- evaluated on each line's FULL target set directly.

CLI: uv run --no-sync python scripts/source_agreement_shrink_check.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import anndata as ad

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
import renderer_pds_topline as rpt  # noqa: E402
import bidirectional_ridge_transfer as brt  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis, load_symbol_to_ensembl_reference  # noqa: E402
from h1_assay_transform_check import load_real_h1_delta  # noqa: E402

PC = 3e5
SHRINK_RATES = [0.3, 0.5, 0.7]
DONOR_SVD_K = 4
ALPHA_SIG = 0.05


def load_sources_on_axis(targets, target_ens, genes, gene_pos, axis_pos):
    """Mirrors vote_weight_sweep.build_D_variant's source-loading half
    (K562-GWPS + Orion HCT116/HEK293T at pc=PC, remapped onto the given
    LOCAL gene axis), stopping BEFORE donor_svd/combine_vote so the
    per-source dicts stay separately addressable."""
    k562 = rpt.load_sources(["replogle_K562gwps"], target_ens, genes, axis_pos,
                            pseudo_count=PC)["replogle_K562gwps"]
    e2i_k = {e: i for i, e in enumerate(target_ens)}
    k562 = {targets[e2i_k[e]]: v for e, v in k562.items() if e in e2i_k}

    arrs = brt.load_orion_delta_arrays(pseudo_count=PC)
    posh = {t: i for i, t in enumerate(arrs["HCT116"][0])}
    posk = {t: i for i, t in enumerate(arrs["HEK293T"][0])}
    hct = {e: arrs["HCT116"][1][posh[e]].astype(np.float64) for e in target_ens if e in posh}
    hek = {e: arrs["HEK293T"][1][posk[e]].astype(np.float64) for e in target_ens if e in posk}
    loc2ax = np.array([axis_pos.get(g, -1) for g in genes])
    ok = loc2ax >= 0

    def _remap(canon):
        out = {}
        for e, arr in canon.items():
            v = np.zeros(len(genes))
            v[ok] = arr[loc2ax[ok]]
            out[targets[e2i_k.get(e, -1)] if e in e2i_k else None] = v
        return {k: v for k, v in out.items() if k is not None}

    hct_r, hek_r = _remap(hct), _remap(hek)
    return {"orion_HCT116": hct_r, "orion_HEK293T": hek_r, "replogle_K562gwps": k562}


WEIGHTS = {"orion_HCT116": 1.0, "orion_HEK293T": 1.0, "replogle_K562gwps": 3.0}


def combine_vote_agreement_shrink(targets, sources, n_genes, weights, shrink_rate):
    """Same consensus-sign machinery as rpt.combine_vote, plus: count how
    many of the COVERING sources' own signs match the consensus; genes
    with <2 agreeing sources are shrunk by `shrink_rate`, then each row's
    pre-shrink L2 norm is restored exactly (energy-matched)."""
    active = list(sources.keys())
    w_all = np.array([float(weights.get(s, 1.0)) for s in active])
    w_all = w_all / w_all.sum()
    T = len(targets)
    final = np.zeros((T, n_genes))
    shrunk = np.zeros((T, n_genes))
    covered = np.zeros(T, dtype=bool)
    for i, t in enumerate(targets):
        idx = [j for j, s in enumerate(active) if t in sources[s]]
        if not idx:
            continue
        covered[i] = True
        st = np.stack([sources[active[j]][t] for j in idx], axis=0)
        wi = w_all[idx][:, None]
        wsum = wi.sum()
        sg = np.sign(st)
        win = np.sign((wi * sg).sum(axis=0))
        agree = (sg == win[None, :]) & (win[None, :] != 0)
        mag = (agree * wi * np.abs(st)).sum(axis=0) / wsum
        row = win * mag
        final[i] = row
        n_agree = agree.sum(axis=0)
        mult = np.where(n_agree >= 2, 1.0, shrink_rate)
        row_shrunk = row * mult
        n0 = np.linalg.norm(row)
        n1 = np.linalg.norm(row_shrunk)
        scale = n0 / n1 if n1 > 1e-12 else 1.0
        shrunk[i] = row_shrunk * scale
    template = final[covered].mean(axis=0) if covered.any() else np.zeros(n_genes)
    final[~covered] = template
    shrunk[~covered] = template
    return final, shrunk, covered


def center(M):
    return M - M.mean(axis=0, keepdims=True)


def median_cosine(A, B):
    num = (A * B).sum(1)
    den = np.linalg.norm(A, axis=1) * np.linalg.norm(B, axis=1) + 1e-30
    return num / den


def discrimination_acc(X_c, Y_c):
    n = X_c.shape[0]
    Xn = X_c / (np.linalg.norm(X_c, axis=1, keepdims=True) + 1e-30)
    Yn = Y_c / (np.linalg.norm(Y_c, axis=1, keepdims=True) + 1e-30)
    sim = Yn @ Xn.T
    return float((sim.argmax(axis=1) == np.arange(n)).mean())


def eval_line_h1():
    targets, Y = load_real_h1_delta()
    axis = resolve_active_axis()
    genes = list(axis.ensembl_ids)
    gene_pos = {g: i for i, g in enumerate(genes)}
    axis_pos = gene_pos
    sources = load_sources_on_axis(targets, targets, genes, gene_pos, axis_pos)
    sv = rpt.donor_svd({s: dict(d) for s, d in sources.items()}, targets, DONOR_SVD_K)

    de_df = pd.read_parquet(REPO / "data" / "processed" / "de_tables" / "vcc2025_H1_none_n50_d20000_s0.parquet")
    de_sig = de_df[de_df["is_significant"]]
    return dict(name="H1", targets=targets, sv=sv, n_genes=len(genes), gene_pos=gene_pos, Y=Y,
               de_sig=de_sig, target_col="target_gene", gene_col="gene", lfc_col="log2fc")


def eval_line_harness(line):
    real = ad.read_h5ad(REPO / "data" / "interim" / "eval_bundle_v2" / line / "real.h5ad")
    genes = list(real.var_names)
    gene_pos = {g: i for i, g in enumerate(genes)}
    targets = [t for t in real.obs["target_gene"].unique() if t != "non-targeting"]
    sym2ens = load_symbol_to_ensembl_reference()

    def to_ens(t):
        return t.split(".")[0] if str(t).startswith("ENSG") else sym2ens.get(t)

    target_ens = [to_ens(t) for t in targets]
    axis = resolve_active_axis()
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}
    sources = load_sources_on_axis(targets, target_ens, genes, gene_pos, axis_pos)
    sv = rpt.donor_svd({s: dict(d) for s, d in sources.items()}, targets, DONOR_SVD_K)

    ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
    ntc_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask],
                       dtype=np.float64)
    ctrl_cpm = ntc_X.sum(0) / max(ntc_X.sum(), 1.0) * 1e6
    Y = np.zeros((len(targets), len(genes)))
    for i, t in enumerate(targets):
        mask = (real.obs["target_gene"] == t).to_numpy()
        tx = np.asarray(real.X[mask].todense() if hasattr(real.X, "todense") else real.X[mask], dtype=np.float64)
        cpm = tx.sum(0) / max(tx.sum(), 1.0) * 1e6
        Y[i] = np.log2((cpm + 1.0) / (ctrl_cpm + 1.0))

    de_df = pd.read_parquet(REPO / "data" / "interim" / "eval_bundle_v2" / line / "de.parquet")
    de_df["is_significant"] = de_df["p_adj"] < ALPHA_SIG
    de_sig = de_df[de_df["is_significant"]]
    return dict(name=line, targets=targets, sv=sv, n_genes=len(genes), gene_pos=gene_pos, Y=Y,
               de_sig=de_sig, target_col="target", gene_col="feature", lfc_col="log2_fold_change")


def sign_agreement_centered(X_c, Y_c, targets, de_sig, gene_pos, target_col, gene_col):
    idx_by_target = {t: i for i, t in enumerate(targets)}
    total, agree = 0, 0
    for t, rows in de_sig.groupby(target_col):
        i = idx_by_target.get(t)
        if i is None:
            continue
        for _, r in rows.iterrows():
            gi = gene_pos.get(r[gene_col])
            if gi is None:
                continue
            total += 1
            if np.sign(X_c[i, gi]) == np.sign(Y_c[i, gi]):
                agree += 1
    return agree / total if total else float("nan")


def main() -> None:
    lines = [eval_line_h1(), eval_line_harness("Jurkat"), eval_line_harness("RPE1")]
    results = []
    for L in lines:
        targets, sv, n_genes, gene_pos, Y = L["targets"], L["sv"], L["n_genes"], L["gene_pos"], L["Y"]
        Y_c = center(Y)
        X_base, _, covered = combine_vote_agreement_shrink(targets, sv, n_genes, WEIGHTS, shrink_rate=1.0)
        X_base_c = center(X_base)
        base_cos = np.median(median_cosine(X_base_c, Y_c))
        base_sign = sign_agreement_centered(X_base_c, Y_c, targets, L["de_sig"], gene_pos,
                                            L["target_col"], L["gene_col"])
        base_disc = discrimination_acc(X_base_c, Y_c)
        print(f"\n=== {L['name']} (n_targets={len(targets)}, covered={int(covered.sum())}) ===", flush=True)
        print(f"  BASELINE (unshrunk vote): cos={base_cos:.4f} sign_agree={base_sign:.4f} disc={base_disc:.4f}",
              flush=True)
        results.append(dict(line=L["name"], shrink_rate=None, method="baseline",
                            cos_median=base_cos, sign_agree=base_sign, disc_acc=base_disc))

        for rate in SHRINK_RATES:
            _, X_shrunk, _ = combine_vote_agreement_shrink(targets, sv, n_genes, WEIGHTS, shrink_rate=rate)
            X_shrunk_c = center(X_shrunk)
            cos = np.median(median_cosine(X_shrunk_c, Y_c))
            sign = sign_agreement_centered(X_shrunk_c, Y_c, targets, L["de_sig"], gene_pos,
                                           L["target_col"], L["gene_col"])
            disc = discrimination_acc(X_shrunk_c, Y_c)
            print(f"  [shrink={rate}] cos={cos:.4f} sign_agree={sign:.4f} disc={disc:.4f}", flush=True)
            results.append(dict(line=L["name"], shrink_rate=rate, method="agreement_shrink",
                                cos_median=cos, sign_agree=sign, disc_acc=disc))

    df = pd.DataFrame(results)
    out = REPO / "reports" / "source_agreement_shrink_check.csv"
    df.to_csv(out, index=False)
    print(f"\nwritten {out}", flush=True)
    print(df.to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
