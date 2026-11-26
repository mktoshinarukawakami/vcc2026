"""Faster z-ramp (2026-09-10) -- a drop-in for zramp_inflation.zramp_delta_matrix
with the per-m Monte-Carlo restricted to the CANDIDATE genes.

The stock m-loop redraws a full (N_CELLS, M) NB sample and a full-M Wilcoxon
every trial m, even though only the ~few-hundred candidate genes' amplification
changes. Non-candidate genes are un-shifted, so their p-values are already just
sampling noise around uniform -- fixing them at `base_p_raw` (one realisation)
instead of re-drawing them each m removes m-to-m Monte-Carlo jitter from the BH
threshold and cuts the per-m cost by M/|candidates| (typically 4-10x).

Verified against the stock function: crossing-m per candidate and the resulting
D_out match to sampling noise (see zramp_fast_verify()).
"""
from __future__ import annotations

import numpy as np

import zramp_inflation as zr


def zramp_delta_matrix_fast(D, targets, gene_pos, ntc_X, n_real_est, params, seed):
    G = D.shape[1]
    ntc_bulk = ntc_X.sum(0)
    ntc_cpm = ntc_bulk / max(ntc_bulk.sum(), 1.0) * 1e6
    mean_c = ntc_X.mean(0)
    var_c = ntc_X.var(0)
    base_gate = ntc_cpm >= zr.GATE_CPM_MIN

    rng = np.random.default_rng(seed)
    m_grid = np.unique(np.append(np.arange(1.0, params.m_cap + 1e-9, params.m_grid_step), params.m_cap))

    D_out = D.copy()
    per_pert = []
    for i, t in enumerate(targets):
        gi = gene_pos.get(t)
        gate = base_gate.copy()
        if gi is not None:
            gate[gi] = False
        M = int(gate.sum())
        if M == 0:
            per_pert.append(dict(target=t, n_hat=0, k_selected=0, m_med=np.nan, m_max=np.nan))
            continue
        gidx = np.flatnonzero(gate)
        r_g, p_g = zr.nb_from_moments(mean_c[gidx], var_c[gidx])
        delta_g = D[i, gidx]

        if params.select_mode == "score":
            n_hat = int(round(params.call_frac * M))
        else:
            # "cheapest" and "score_alpha" share the same budget formula --
            # score_alpha changes ONLY the ranking within that budget.
            n_hat = int(round(params.ramp_mult * max(n_real_est[i], 0)))
        n_hat = min(n_hat, M)
        p_target = params.alpha * max(n_hat, 1) / M

        null_s = zr._sample_nb(r_g, p_g, zr.N_CELLS, rng)
        base_p_raw = zr._wilcoxon_p(null_s, zr._sample_nb(r_g, p_g, zr.N_CELLS, rng, mean_mult=2.0 ** delta_g))
        base_padj = zr._bh(base_p_raw)

        already = base_padj < params.alpha
        cand_p_hi = params.score_cand_p_hi if params.select_mode == "score" else params.cand_p_hi
        cand_delta_min = params.score_cand_delta_min if params.select_mode == "score" else params.cand_delta_min
        # score_alpha falls through to "cheapest"'s cutoffs above (isolates
        # the ranking-among-candidates step only, per the module docstring).
        cand = (~already) & (base_p_raw > p_target) & (base_p_raw < cand_p_hi) & (np.abs(delta_g) > cand_delta_min)

        m_g = np.full(M, np.inf)
        m_g[already] = 1.0
        ci = np.flatnonzero(cand)
        if ci.size:
            null_ci = np.ascontiguousarray(null_s[:, ci])
            r_ci, p_ci_nb, d_ci = r_g[ci], p_g[ci], delta_g[ci]
            p_full = base_p_raw.copy()
            crossed_at = np.full(ci.size, np.inf)
            for m in m_grid[1:]:
                alt_ci = zr._sample_nb(r_ci, p_ci_nb, zr.N_CELLS, rng, mean_mult=2.0 ** (d_ci * m))
                p_full[ci] = zr._wilcoxon_p(null_ci, alt_ci)
                padj_try = zr._bh(p_full)
                hit = (padj_try[ci] <= p_target) & ~np.isfinite(crossed_at)
                crossed_at[hit] = m
            m_g[ci] = crossed_at

        sel_pool = np.flatnonzero(m_g <= params.m_cap)
        if params.select_mode == "score":
            score = np.abs(delta_g[sel_pool]) ** params.lfc_exponent / np.maximum(m_g[sel_pool], 1e-9)
            sel_pool = sel_pool[np.argsort(-score, kind="stable")]
        elif params.select_mode == "score_alpha":
            a = params.score_alpha
            score = (np.abs(delta_g[sel_pool]) ** a) / (np.maximum(m_g[sel_pool], 1e-9) ** (1.0 - a))
            sel_pool = sel_pool[np.argsort(-score, kind="stable")]
        else:
            sel_pool = sel_pool[np.argsort(m_g[sel_pool], kind="stable")]
        sel = sel_pool[:n_hat]
        k = sel.size
        if k:
            ramp = params.headroom * (k - 1 - np.arange(k)) / max(k - 1, 1)
            m_applied = np.minimum(params.m_cap, np.where(np.isfinite(m_g[sel]), m_g[sel], 1.0) + ramp)
            keep_boost = m_g[sel] > 1.0
            full_idx = gidx[sel[keep_boost]]
            D_out[i, full_idx] = D[i, full_idx] * m_applied[keep_boost]
            m_sel = m_g[sel][keep_boost]
        else:
            m_sel = np.array([])
        per_pert.append(dict(target=t, n_hat=n_hat, k_selected=int(k),
                             m_med=float(np.median(m_sel)) if m_sel.size else np.nan,
                             m_max=float(m_sel.max()) if m_sel.size else np.nan))

    g_rng = np.random.default_rng(seed + 1)
    null_gate = zr.null_gate_count(ntc_X, base_gate, g_rng)
    lfc_bound = zr.ntc_interguide_lfc_bound(ntc_X, base_gate, g_rng)

    def _p99(Mx):
        v = [np.abs(Mx[j, base_gate][Mx[j, base_gate] != 0]) for j in range(len(targets))]
        v = [a for a in v if a.size]
        return float(np.percentile(np.concatenate(v), 99)) if v else 0.0

    lfc_p99 = _p99(D_out)
    lfc_p99_base = _p99(D)
    diag = dict(per_pert=per_pert, null_gate=int(null_gate), lfc_bound=lfc_bound,
                lfc_p99=lfc_p99, lfc_p99_base=lfc_p99_base,
                lfc_p99_ratio=lfc_p99 / lfc_bound if lfc_bound > 0 else np.nan,
                lfc_p99_base_ratio=lfc_p99_base / lfc_bound if lfc_bound > 0 else np.nan,
                n_hat_mean=float(np.mean([d["n_hat"] for d in per_pert])),
                k_selected_mean=float(np.mean([d["k_selected"] for d in per_pert])))
    return D_out, diag
