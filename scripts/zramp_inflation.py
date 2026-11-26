"""z-ramp inflation (2026-08-31, user spec) -- restore n_pred after amplitude
shrink, WITHOUT the flat-floor variance-compression mechanism.

Context: shrink 0.6 is the real-LB Overall peak (0.01857) but FID degrades
monotonically as amplitude drops (-0.017 -> -0.080 -> -0.186 at shrink
1.0/0.6/0.4) because fewer genes clear the BH line, so n_pred < n_real.

The prior flat-floor "Layer 3" mechanism (compress within-group variance on a
called set) was tried in production and made FID WORSE (-0.034 -> -0.108) --
memo 3's point: shrinking the spread of near-zero columns does not move ranks.
This module does something categorically different: it LIFTS THE EXPRESSION
MEAN of a targeted subset of genes just enough to cross significance, with a
z-dependent monotone ramp so the p-value ordering (hence REACH's confidence
ranking) is preserved.

Core, per perturbation p, per recipient context:
  1. gate = control mean CPM >= 5  &  non-self          (M genes)
  2. NB(r, pnb) per gated gene from the real control cells at native depth
  3. for a grid of amplification factors m in [1, M_CAP], simulate a
     400-vs-400 normal-approx Wilcoxon of  control  vs  control * 2**(m*delta_g)
     and BH-correct across the gate; m_g = smallest m with p_adj <= the BH line
     at rank n_hat  (n_hat = RAMP_MULT * predicted n_real)
  4. cheapest-first: sort candidates by m_g, keep those with m_g <= M_CAP,
     take the first n_hat
  5. z-ramp: applied factor  m_applied(j) = min(M_CAP, m_g(j) + HEADROOM *
     (k-1-j)/(k-1))  for the j-th cheapest of k selected -- cheapest genes get
     pushed furthest past the line, the marginal one only just crosses, so
     post-amp significance is strictly monotone in m_g (no flat floor)
  6. delta_zramp[g] = delta[g] * m_applied[g]   (selected genes only)

Guardrails (measured, returned in the diag dict):
  - null_gate: random 200/200 split of the control cells, same Wilcoxon+BH,
    count significant -- must be ~0
  - lfc_p99 vs the NTC inter-guide spread bound (random 400-cell control
    splits, p99 |log2FC|) -- ratio must stay < ~0.97 or NMAE breaks
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import stats

GATE_CPM_MIN = 5.0
N_CELLS = 400


@dataclass
class ZRampParams:
    m_cap: float = 2.5
    headroom: float = 0.35
    ramp_mult: float = 1.75          # n_hat = ramp_mult * predicted n_real (select_mode="cheapest")
    m_grid_step: float = 0.2
    cand_p_hi: float = 0.60          # only bisect genes whose baseline raw p is in (p_target, cand_p_hi)
    cand_delta_min: float = 0.02     # ... and |delta_g| above this
    alpha: float = 0.05
    # 2026-09-02 competitor-memo selection redesign: the DE call set is
    # driven by EXPRESSION (need, i.e. how little amplification a gene needs
    # to cross the BH line), not by |lfc| alone -- cross-line consensus only
    # predicts DIRECTION (~0.566 vs 0.5 chance), not WHICH genes get called
    # (oracle-N jaccard 0.214 vs cross-line-consensus jaccard 0.141, ~chance
    # 0.139). select_mode="score": rank candidates by score = |delta_g|^
    # lfc_exponent / m_g (need) descending, instead of m_g ascending
    # ("cheapest-first"); n_hat = round(call_frac * M) instead of
    # ramp_mult * n_real_est. select_mode="cheapest" (default) is the
    # original, unchanged behaviour.
    select_mode: str = "cheapest"    # "cheapest" | "score" | "score_alpha"
    lfc_exponent: float = 0.30       # score mode only
    call_frac: float = 0.557         # score mode only: n_hat = call_frac * M
    # 2026-09-18 user spec: our "cheapest-first" ranks candidates by need
    # (m_g) ascending alone -- equivalent to score = |delta|^0 / need^1, i.e.
    # ALL weight on need (~control expression), none on predicted effect
    # size. That weighting was never itself swept; it was a free choice, per
    # the same external-memo framing that motivated "score" above (which
    # instead fixes need's own exponent at 1 and only tunes lfc_exponent --
    # NOT a normalized interpolation). select_mode="score_alpha": score =
    # |delta_g|^score_alpha / need^(1-score_alpha), descending. score_alpha=0
    # reproduces "cheapest" exactly (same ranking, same n_hat formula --
    # ramp_mult * n_real_est, unlike "score"'s call_frac*M -- this mode
    # changes ONLY the ranking, not the budget, and reuses "cheapest"'s
    # candidate-pool cutoffs for the same reason); score_alpha=1 ranks by
    # |delta| alone, ignoring need entirely.
    score_alpha: float = 0.5
    # score mode widens the candidate pool (cheapest mode's cand_p_hi/
    # cand_delta_min are tuned for a small n_hat -- score mode needs m_g
    # computed for most of the gate to have enough candidates to rank).
    score_cand_p_hi: float = 0.98
    score_cand_delta_min: float = 0.0


def nb_from_moments(mean_count: np.ndarray, var_count: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Method-of-moments NB (r, p) for scipy.stats.nbinom, mean = r(1-p)/p.
    Falls back to near-Poisson (large r) where var <= mean."""
    with np.errstate(divide="ignore", invalid="ignore"):
        r = np.where(var_count > mean_count,
                     mean_count ** 2 / np.maximum(var_count - mean_count, 1e-12), 1e6)
    r = np.clip(r, 1e-3, 1e6)
    p = r / (r + np.maximum(mean_count, 1e-12))
    p = np.clip(p, 1e-9, 1.0 - 1e-9)
    return r, p


def _wilcoxon_p(null_s: np.ndarray, alt_s: np.ndarray) -> np.ndarray:
    """(n1,G) vs (n2,G) -> per-gene two-sided normal-approx rank-sum p.
    No tie correction (conservative: understates significance slightly)."""
    n1, n2 = null_s.shape[0], alt_s.shape[0]
    combined = np.concatenate([null_s, alt_s], axis=0)
    ranks = stats.rankdata(combined, axis=0)
    R1 = ranks[:n1].sum(axis=0)
    mu = n1 * (n1 + n2 + 1) / 2.0
    sigma = np.sqrt(n1 * n2 * (n1 + n2 + 1) / 12.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        z = (R1 - mu) / sigma
    return np.nan_to_num(2 * stats.norm.sf(np.abs(z)), nan=1.0)


def _bh(p: np.ndarray) -> np.ndarray:
    m = len(p)
    order = np.argsort(p)
    ranked = p[order] * m / (np.arange(m) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    padj = np.empty(m)
    padj[order] = np.clip(ranked, 0, 1)
    return padj


def _sample_nb(r: np.ndarray, p: np.ndarray, n: int, rng: np.random.Generator,
               mean_mult: np.ndarray | None = None) -> np.ndarray:
    """Draw (n, G) NB counts; mean_mult scales the mean via p (shape r fixed)."""
    if mean_mult is None:
        pp = p
    else:
        mean = r * (1 - p) / p * mean_mult
        pp = np.clip(r / (r + np.maximum(mean, 1e-12)), 1e-9, 1 - 1e-9)
    return rng.negative_binomial(r[None, :].repeat(n, 0), pp[None, :].repeat(n, 0)).astype(np.float64)


def simulate_padj(delta_gate: np.ndarray, r: np.ndarray, p: np.ndarray,
                  rng: np.random.Generator) -> np.ndarray:
    """BH-adjusted p per gated gene for a mean-only shift of 2**delta_gate."""
    null_s = _sample_nb(r, p, N_CELLS, rng)
    alt_s = _sample_nb(r, p, N_CELLS, rng, mean_mult=2.0 ** delta_gate)
    return _bh(_wilcoxon_p(null_s, alt_s))


def predicted_n_real(delta_row: np.ndarray, ntc_cpm: np.ndarray, r_g: np.ndarray,
                     p_g: np.ndarray, gate: np.ndarray, rng: np.random.Generator) -> int:
    if gate.sum() == 0:
        return 0
    padj = simulate_padj(delta_row[gate], r_g, p_g, rng)
    return int((padj < 0.05).sum())


def n_pred_per_target(D: np.ndarray, targets: list[str], gene_pos: dict,
                      ntc_X: np.ndarray, seed: int, rng_for_target=None) -> np.ndarray:
    """Simulated n_real (padj<0.05 count) per target for delta rows D.

    rng_for_target: optional callable(i, target) -> Generator giving each target its own stream (production
    keyed seed policy). None (default) keeps the original single stream default_rng(seed) consumed in target
    order -- byte-for-byte the previous behavior."""
    mean_c = ntc_X.mean(0)
    var_c = ntc_X.var(0)
    ntc_bulk = ntc_X.sum(0)
    ntc_cpm = ntc_bulk / max(ntc_bulk.sum(), 1.0) * 1e6
    base_gate = ntc_cpm >= GATE_CPM_MIN
    rng = np.random.default_rng(seed)
    out = np.zeros(len(targets))
    for i, t in enumerate(targets):
        gi = gene_pos.get(t)
        g = base_gate.copy()
        if gi is not None:
            g[gi] = False
        gidx = np.flatnonzero(g)
        if gidx.size == 0:
            continue
        r_g, p_g = nb_from_moments(mean_c[gidx], var_c[gidx])
        r_i = rng if rng_for_target is None else rng_for_target(i, t)
        out[i] = int((simulate_padj(D[i, gidx], r_g, p_g, r_i) < 0.05).sum())
    return out


def null_gate_count(ntc_X: np.ndarray, gate: np.ndarray, rng: np.random.Generator,
                    n_split: int = N_CELLS) -> int:
    """Random 200/200 (n_split//2) control split, same Wilcoxon+BH, count sig."""
    n = ntc_X.shape[0]
    h = min(n_split // 2, n // 2)
    idx = rng.permutation(n)
    a = ntc_X[idx[:h]][:, gate]
    b = ntc_X[idx[h:2 * h]][:, gate]
    return int((_bh(_wilcoxon_p(a, b)) < 0.05).sum())


def ntc_interguide_lfc_bound(ntc_X: np.ndarray, gate: np.ndarray, rng: np.random.Generator,
                             n_pairs: int = 8, pct: float = 99.0) -> float:
    """Upper bound on |log2FC| explainable by control-only sampling: p99 over
    random 400-vs-400 control group comparisons."""
    n = ntc_X.shape[0]
    h = min(N_CELLS, n // 2)
    vals = []
    for _ in range(n_pairs):
        idx = rng.permutation(n)
        a = ntc_X[idx[:h]][:, gate].mean(0)
        b = ntc_X[idx[h:2 * h]][:, gate].mean(0)
        a = a / a.sum() * 1e6
        b = b / b.sum() * 1e6
        keep = (a > 1) & (b > 1)
        vals.append(np.abs(np.log2((a[keep] + 1e-9) / (b[keep] + 1e-9))))
    return float(np.percentile(np.concatenate(vals), pct))


def zramp_delta_matrix(D: np.ndarray, targets: list[str], gene_pos: dict,
                       ntc_X: np.ndarray, n_real_est: np.ndarray,
                       params: ZRampParams, seed: int, rng_for_target=None) -> tuple[np.ndarray, dict]:
    """D: (n_target, G) shrunk delta rows (self positions already zeroed).
    n_real_est: (n_target,) predicted n_real used to set n_hat per target.
    rng_for_target: optional callable(i, target) -> Generator (production keyed seed policy); None (default)
    keeps the original single stream default_rng(seed) consumed in target order.
    Returns (D_zramp, diag)."""
    G = D.shape[1]
    ntc_bulk = ntc_X.sum(0)
    ntc_cpm = ntc_bulk / max(ntc_bulk.sum(), 1.0) * 1e6
    mean_c = ntc_X.mean(0)
    var_c = ntc_X.var(0)
    base_gate = ntc_cpm >= GATE_CPM_MIN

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
        r_g, p_g = nb_from_moments(mean_c[gidx], var_c[gidx])
        delta_g = D[i, gidx]

        if params.select_mode == "score":
            n_hat = int(round(params.call_frac * M))
        else:
            n_hat = int(round(params.ramp_mult * max(n_real_est[i], 0)))
        n_hat = min(n_hat, M)
        p_target = params.alpha * max(n_hat, 1) / M

        # one null draw reused across all trial m; alt redrawn per m
        r_i = rng if rng_for_target is None else rng_for_target(i, t)
        null_s = _sample_nb(r_g, p_g, N_CELLS, r_i)
        base_p_raw = _wilcoxon_p(null_s, _sample_nb(r_g, p_g, N_CELLS, r_i, mean_mult=2.0 ** delta_g))
        base_padj = _bh(base_p_raw)

        already = base_padj < params.alpha
        cand_p_hi = params.score_cand_p_hi if params.select_mode == "score" else params.cand_p_hi
        cand_delta_min = params.score_cand_delta_min if params.select_mode == "score" else params.cand_delta_min
        cand = (~already) & (base_p_raw > p_target) & (base_p_raw < cand_p_hi) \
               & (np.abs(delta_g) > cand_delta_min)

        m_g = np.full(M, np.inf)
        m_g[already] = 1.0
        ci = np.flatnonzero(cand)
        if ci.size:
            # p_adj at each trial m, across the FULL gate (BH needs all genes),
            # but we only vary the candidate genes' amplification.
            crossed_at = np.full(ci.size, np.inf)
            for m in m_grid[1:]:
                d_try = delta_g.copy()
                d_try[ci] = delta_g[ci] * m
                alt_s = _sample_nb(r_g, p_g, N_CELLS, r_i, mean_mult=2.0 ** d_try)
                padj_try = _bh(_wilcoxon_p(null_s, alt_s))
                hit = (padj_try[ci] <= p_target) & ~np.isfinite(crossed_at)
                crossed_at[hit] = m
            m_g[ci] = crossed_at

        sel_pool = np.flatnonzero(m_g <= params.m_cap)
        if params.select_mode == "score":
            # score = |lfc|^lfc_exponent / need -- rank DESCENDING (high
            # score = low need i.e. reliably-expressed gene, small exponent
            # deliberately suppresses |lfc|'s own contribution per the memo).
            score = np.abs(delta_g[sel_pool]) ** params.lfc_exponent / np.maximum(m_g[sel_pool], 1e-9)
            sel_pool = sel_pool[np.argsort(-score, kind="stable")]
        else:
            sel_pool = sel_pool[np.argsort(m_g[sel_pool], kind="stable")]
        sel = sel_pool[:n_hat]
        k = sel.size
        if k:
            ramp = params.headroom * (k - 1 - np.arange(k)) / max(k - 1, 1)
            m_applied = np.minimum(params.m_cap, np.where(np.isfinite(m_g[sel]), m_g[sel], 1.0) + ramp)
            # do not touch genes that were already significant (m_g==1): leave as-is
            keep_boost = m_g[sel] > 1.0
            full_idx = gidx[sel[keep_boost]]
            D_out[i, full_idx] = D[i, full_idx] * m_applied[keep_boost]
            m_sel = m_g[sel][keep_boost]
        else:
            m_sel = np.array([])
        per_pert.append(dict(target=t, n_hat=n_hat, k_selected=int(k),
                             m_med=float(np.median(m_sel)) if m_sel.size else np.nan,
                             m_max=float(m_sel.max()) if m_sel.size else np.nan))

    # guardrails (context-level)
    g_rng = np.random.default_rng(seed + 1)
    null_gate = null_gate_count(ntc_X, base_gate, g_rng)
    lfc_bound = ntc_interguide_lfc_bound(ntc_X, base_gate, g_rng)
    # realised |lfc| p99 from the analytic target of the zramp'd matrix
    def _p99(M):
        v = [np.abs(M[i, base_gate][M[i, base_gate] != 0]) for i in range(len(targets))]
        v = [a for a in v if a.size]
        return float(np.percentile(np.concatenate(v), 99)) if v else 0.0

    lfc_p99 = _p99(D_out)
    lfc_p99_base = _p99(D)

    diag = dict(per_pert=per_pert, null_gate=int(null_gate),
                lfc_bound=lfc_bound, lfc_p99=lfc_p99, lfc_p99_base=lfc_p99_base,
                lfc_p99_ratio=lfc_p99 / lfc_bound if lfc_bound > 0 else np.nan,
                lfc_p99_base_ratio=lfc_p99_base / lfc_bound if lfc_bound > 0 else np.nan,
                n_hat_mean=float(np.mean([d["n_hat"] for d in per_pert])),
                k_selected_mean=float(np.mean([d["k_selected"] for d in per_pert])))
    return D_out, diag
