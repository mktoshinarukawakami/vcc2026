"""Promoter-neighbour override -- harness sweep (2026-09-09).

Mechanism confirmed in reports/promoter_neighbour_override.md: genes whose TSS
sits within ~2kb of a knocked-down gene's TSS are co-repressed ~-1.4 log2fc
(~90% negative) in the real Jurkat/RPE1 DE. No official-300 target is in the
harness, so we validate the OVERRIDE ITSELF here by applying the same
coordinate rule to the harness targets (which have ~45 neighbour pairs each,
verified real) and scoring.

Baseline = pc=1e5 pipeline, no z-ramp, D_final = clip(D, +-lfc_bound).
Override configs (applied to D_final on the promoter-neighbour cells only):
  off        -- baseline
  sign       -- D[T,G] = -lfc_bound   (correct sign, magnitude at our clip)
  mag1.0     -- D[T,G] = -1.0          (bypass the clip for these verified coords)
  mag1.4     -- D[T,G] = -1.4 for <=1kb band, -0.7 for the 1-2kb ring
3 seeds x {Jurkat, RPE1}, pdex-scored.

CLI: uv run --no-sync python scripts/promoter_override_sweep.py
"""
from __future__ import annotations

import os
import shutil
import sys
from pathlib import Path

os.environ.setdefault("PDS_TOPLINE_SOURCE3", "1")
os.environ.setdefault("PDS_TOPLINE_WEIGHTS", "equal")
os.environ.setdefault("PDS_TOPLINE_SHRINK", "0.6")
os.environ.setdefault("RENDERER_CTRLCOV_SOLVER", "svds")

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import anndata as ad  # noqa: E402
import scipy.sparse as sp  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
import renderer_pds_topline as rpt  # noqa: E402
import renderer_transfer_backbone as rtb  # noqa: E402
import zramp_inflation as zr  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis, load_symbol_to_ensembl_reference  # noqa: E402
from promoter_neighbour_override import parse_gtf_genes, GTF, BAND1, BAND2  # noqa: E402

PC = 1e5
SHRINK = 0.6
CLIP_MULT = 1.0
SEEDS = [int(s) for s in os.environ.get("PROM_SWEEP_SEEDS", "111101,222202,333303").split(",")]
LINES = os.environ.get("PROM_SWEEP_LINES", "Jurkat,RPE1").split(",")
CONFIGS = ["off", "sign", "mag1.0", "mag1.4"]
OUT_CSV = REPO / "reports" / "promoter_override_sweep.csv"


def to_ens(t: str, sym2ens: dict) -> str | None:
    t = str(t)
    return t.split(".")[0] if t.startswith("ENSG") else sym2ens.get(t)


def promoter_pairs(target_ens_list, genes, gtf, sym2ens):
    """-> list of (target_idx, gene_idx, band)  band in {1,2}. TSS-aware."""
    gene_ens = [to_ens(g, sym2ens) for g in genes]
    by_chrom: dict[str, list] = {}
    for gi, e in enumerate(gene_ens):
        g = gtf.get(e)
        if g:
            by_chrom.setdefault(g[0], []).append((gi, e, g[4]))  # (idx, ens, tss)
    out = []
    for ti, te in enumerate(target_ens_list):
        tg = gtf.get(te)
        if tg is None:
            continue
        for gi, e, tss in by_chrom.get(tg[0], []):
            if e == te:
                continue
            d = abs(tss - tg[4])
            if d <= BAND1:
                out.append((ti, gi, 1))
            elif d <= BAND2:
                out.append((ti, gi, 2))
    return out


def render_light(real, targets, genes, gene_pos, D, self_log2fc, seed):
    """Byte-identical to renderer_pds_topline.build_prediction (analytic_match=True,
    resample_frac=0) but accumulates X as int32 CSR -- peak RSS ~2GB instead of
    ~9GB for the dense int64 vstack. RNG consumed in the same order."""
    from renderer_no_poisson import stochastic_round
    import build_vcc_submission_v4 as v4
    ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
    ntc_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask],
                       dtype=np.float64)
    n_ctrl = ntc_X.shape[0]
    ntc_bulk_cpm = ntc_X.sum(0) / max(ntc_X.sum(), 1.0) * 1e6
    rng_master = np.random.default_rng(seed)
    blocks = [sp.csr_matrix(ntc_X.astype(np.int32))]
    tcol = ["non-targeting"] * n_ctrl
    for i, pert in enumerate(targets):
        n = int((real.obs["target_gene"] == pert).sum())
        rng = np.random.default_rng(rng_master.integers(0, 2**31 - 1))
        idx = rng.integers(0, n_ctrl, size=n)
        base = ntc_X[idx].copy()
        gi = gene_pos.get(pert)
        non_self = np.ones(len(genes), dtype=bool)
        if gi is not None:
            non_self[gi] = False
        downstream = D[i]
        modified = base.astype(np.float64).copy()
        modified[:, non_self] *= 2.0 ** downstream[non_self][None, :]
        if gi is not None:
            pcl = np.clip(self_log2fc[pert] + rng.normal(0.0, v4.SELF_PER_CELL_SD, size=n), *v4.SELF_LOG2FC_CLIP)
            modified[:, gi] = base[:, gi] * (2.0 ** pcl)
        ot, nt = base.sum(1), modified.sum(1)
        modified *= np.where(nt > 0, ot / np.maximum(nt, 1e-12), 1.0)[:, None]
        final = stochastic_round(modified, rng)
        if n > 0:
            realized_cpm = final.sum(0).astype(np.float64) / max(final.sum(), 1.0) * 1e6
            tgt_cpm = ntc_bulk_cpm.copy()
            tgt_cpm[non_self] *= 2.0 ** downstream[non_self]
            tgt_cpm = tgt_cpm / tgt_cpm.sum() * 1e6
            corr = np.clip(np.where(realized_cpm > 1e-9, tgt_cpm / realized_cpm, 1.0), 0.2, 5.0)
            if gi is not None:
                corr[gi] = 1.0
            m2 = final.astype(np.float64) * corr[None, :]
            o2, n2 = final.sum(1), m2.sum(1)
            m2 *= np.where(n2 > 0, o2 / np.maximum(n2, 1e-12), 1.0)[:, None]
            final = stochastic_round(m2, rng)
        blocks.append(sp.csr_matrix(final.astype(np.int32)))
        tcol += [pert] * n
    X = sp.vstack(blocks, format="csr")
    return ad.AnnData(X=X, obs=pd.DataFrame({"target_gene": tcol}), var=pd.DataFrame(index=genes))


def apply_override(D_final: np.ndarray, pairs, clip_val: float, mode: str) -> int:
    for ti, gi, band in pairs:
        if mode == "sign":
            D_final[ti, gi] = -clip_val
        elif mode == "mag1.0":
            D_final[ti, gi] = -1.0
        elif mode == "mag1.4":
            D_final[ti, gi] = -1.4 if band == 1 else -0.7
    return len(pairs)


def main() -> None:
    axis = resolve_active_axis()
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}
    sym2ens = load_symbol_to_ensembl_reference()
    gtf = parse_gtf_genes(GTF)
    cfg = rpt.parse_cfg("pc:vote:4:20:0:none")
    weights = {s: 1.0 for s in rpt.SOURCE3}
    rpt.SHRINKAGE = SHRINK

    rows: list[dict] = []
    done: set = set()
    if OUT_CSV.exists():
        rows = pd.read_csv(OUT_CSV).to_dict("records")
        done = {(r["line"], r["config"], int(r["seed"])) for r in rows}
        print(f"resuming: {len(done)} done", flush=True)

    for LINE in LINES:
        if all((LINE, c, s) in done for c in CONFIGS for s in SEEDS):
            continue
        REAL = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "real.h5ad"
        BUNDLE = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "bundle"
        OUT_ROOT = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "prom_sweep"

        real = ad.read_h5ad(REAL)
        genes = list(real.var_names)
        gene_pos = {g: i for i, g in enumerate(genes)}
        targets = [t for t in real.obs["target_gene"].unique() if t != "non-targeting"]
        from bidirectional_ridge_transfer import load_orion_self_log2fc
        self_log2fc = load_orion_self_log2fc(targets)
        ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
        ctrl_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask],
                            dtype=np.float64)
        lfc_bound = zr.ntc_interguide_lfc_bound(
            ctrl_X, (ctrl_X.sum(0) / max(ctrl_X.sum(), 1.0) * 1e6) >= zr.GATE_CPM_MIN,
            np.random.default_rng(rpt.ZRAMP_SEED + 99))
        clip_val = CLIP_MULT * lfc_bound

        target_ens = [to_ens(t, sym2ens) for t in targets]
        pairs = promoter_pairs(target_ens, genes, gtf, sym2ens)
        n_tt = len({ti for ti, _, _ in pairs})
        print(f"[{LINE}] {len(targets)} targets, |lfc| bound {lfc_bound:.4f}, "
              f"{len(pairs)} promoter-neighbour cells across {n_tt} targets", flush=True)

        # build sources with the LIGHT Orion loader (pyarrow ~2.6GB) instead of
        # rpt.load_sources' pandas full-pseudobulk read (~10GB, cached for the run)
        import bidirectional_ridge_transfer as brt
        import gc
        k562 = rpt.load_sources(["replogle_K562gwps"], targets, genes, axis_pos,
                                pseudo_count=PC)["replogle_K562gwps"]
        arrs = brt.load_orion_delta_arrays(pseudo_count=PC)
        posh = {t: i for i, t in enumerate(arrs["HCT116"][0])}
        posk = {t: i for i, t in enumerate(arrs["HEK293T"][0])}
        hct_canon = {e: arrs["HCT116"][1][posh[e]].astype(np.float64) for e in target_ens if e in posh}
        hek_canon = {e: arrs["HEK293T"][1][posk[e]].astype(np.float64) for e in target_ens if e in posk}
        del arrs
        gc.collect()
        e2i = {e: i for i, e in enumerate(target_ens)}          # ensembl -> local target index
        def _remap(canon_by_ens):                                 # {tgt_string: local delta}
            loc2ax = np.array([axis_pos.get(g, -1) for g in genes]); ok = loc2ax >= 0
            out = {}
            for e, arr in canon_by_ens.items():
                v = np.zeros(len(genes)); v[ok] = arr[loc2ax[ok]]
                out[targets[e2i[e]]] = v
            return out
        sources = {"orion_HCT116": _remap(hct_canon), "orion_HEK293T": _remap(hek_canon),
                   "replogle_K562gwps": k562}
        D, covered, D_raw, _ = rpt.build_delta_matrix(cfg, targets, sources, genes, gene_pos, ctrl_X, weights)
        D_base = np.clip(D, -clip_val, clip_val)
        del sources, k562, hct_canon, hek_canon
        try:
            import source_delta
            source_delta._PB_CACHE.clear()
        except Exception:
            pass
        gc.collect()

        for c in CONFIGS:
            if all((LINE, c, s) in done for s in SEEDS):
                continue
            D_final = D_base.copy()
            n_ov = 0 if c == "off" else apply_override(D_final, pairs, clip_val, c)
            p99 = float(np.percentile(np.abs(D_final[D_final != 0]), 99))
            out_dir = OUT_ROOT / c
            out_dir.mkdir(parents=True, exist_ok=True)
            for seed in SEEDS:
                if (LINE, c, seed) in done:
                    continue
                pred = render_light(real, targets, genes, gene_pos, D_final, self_log2fc, seed)
                pp = out_dir / f"pred_s{seed}.h5ad"
                pred.write_h5ad(pp)
                del pred
                gc.collect()
                try:
                    import ctypes
                    ctypes.CDLL("libc.so.6").malloc_trim(0)
                except Exception:
                    pass
                scored = rpt.score_against_bundle(f"s{seed}", pp, REAL, BUNDLE, out_dir)
                run_dir = out_dir / f"run_s{seed}"
                raw = rtb.read_raw_mse(run_dir)
                raw.update(rpt.read_raw_extra(run_dir))
                pp.unlink()
                if run_dir.exists():
                    shutil.rmtree(run_dir)

                def sv(m):
                    s = scored[scored["metric"] == m]
                    return float(s["from_replicate"].iloc[0]) if len(s) else np.nan

                row = dict(line=LINE, config=c, seed=seed, n_override=n_ov, lfc_p99=p99, lfc_bound=lfc_bound,
                           avg_score=sv("avg_score"), pds_cosine=sv("pds_cosine"),
                           nmae=sv("de_wilcoxon_lfc_nmae"), mse_capped_norm=sv("expr_mse_unbiased_capped_norm"),
                           fid_raw=raw.get("de_wilcoxon_direction_fidelity_yield_raw_rawagg"),
                           reach_raw=raw.get("de_wilcoxon_direction_reach_raw_rawagg"),
                           nmae_raw=raw.get("de_wilcoxon_lfc_nmae_rawagg"),
                           jac_raw=raw.get("de_wilcoxon_sig_jaccard_rawagg"))
                rows.append(row)
                pd.DataFrame(rows).to_csv(OUT_CSV, index=False)
                print(f"  [{LINE}] {c} s{seed}: avg={row['avg_score']:.4f} pds={row['pds_cosine']:.4f} "
                      f"nmae={row['nmae']:.4f} fid={row['fid_raw']:.4f} reach={row['reach_raw']:.4f} "
                      f"(n_ov={n_ov})", flush=True)
        del real, D_base, D, D_raw
        gc.collect()

    df = pd.DataFrame(rows)
    print("\n=== mean over seeds ===", flush=True)
    for LINE in LINES:
        d = df[df.line == LINE]
        if d.empty:
            continue
        base = d[d.config == "off"][["avg_score", "pds_cosine", "fid_raw", "reach_raw", "nmae"]].mean()
        print(f"\n[{LINE}] baseline avg={base.avg_score:.4f} pds={base.pds_cosine:.4f} fid={base.fid_raw:.4f}")
        for c in CONFIGS:
            g = d[d.config == c][["avg_score", "pds_cosine", "fid_raw", "reach_raw", "nmae"]].mean()
            print(f"  {c:8s}: avg {g.avg_score:.4f} ({g.avg_score-base.avg_score:+.4f})  "
                  f"pds {g.pds_cosine:.4f}  fid {g.fid_raw:.4f} ({g.fid_raw-base.fid_raw:+.4f})  "
                  f"reach {g.reach_raw:.4f}  nmae {g.nmae:.4f}")
    print(f"\nwritten {OUT_CSV}", flush=True)


if __name__ == "__main__":
    main()
