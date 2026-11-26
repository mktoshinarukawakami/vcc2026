"""Reference predictors: zero, mean_of_other_contexts, safe_analog_v0 (PROTOCOL.md section 7).

None of them trains on labels (label_pairs_used is empty). safe_analog_v0 re-implements, line for line, the
production PB-direction chain of scripts/build_vcc_submission_v11_topline.py (pb_env) +
src/vcc2026/production/neighbors.pb_final on SOURCE contexts; every step that cannot be reproduced from the npz
contract is listed in the fidelity table and in Prediction.info['fidelity'].
"""
from __future__ import annotations

import numpy as np

from .common import (SAFE_CLIP, SAFE_DONOR_SVD_K, SAFE_PB_ANTI_LAMBDA, SAFE_PB_NORM_MULT, SAFE_PSEUDO_COUNT_CPM,
                     SAFE_PSEUDO_COUNT_PB, SAFE_SHRINK, SAFE_VOTE_AGREEMENT_SHRINK, SAFE_WEIGHTS,
                     k562_priority_rank, norm_cell_line)
from .data import FoldInputs, Prediction


def _self_zero(D: np.ndarray, targets, genes) -> np.ndarray:
    gpos = {g: i for i, g in enumerate(np.asarray(genes).astype(str))}
    for i, t in enumerate(targets):
        j = gpos.get(str(t))
        if j is not None:
            D[i, j] = 0.0
    return D


class ZeroPredictor:
    name = "zero"

    def predict(self, inputs: FoldInputs) -> Prediction:
        G = len(inputs.genes)
        return Prediction(list(inputs.query_targets), inputs.genes, np.zeros((len(inputs.query_targets), G)))


class MeanOfOtherContexts:
    """Per query target: gene-wise nanmean of the contract `lfc` rows over every input context that has the
    target (equal weight per context); a target no input covers gets the mean of the covered rows; NaN -> 0;
    own gene -> 0."""
    name = "mean_of_other_contexts"

    def predict(self, inputs: FoldInputs) -> Prediction:
        q = list(inputs.query_targets)
        G = len(inputs.genes)
        D = np.zeros((len(q), G))
        covered = np.zeros(len(q), dtype=bool)
        for i, t in enumerate(q):
            rows = [cd.lfc[cd.row(t)].astype(np.float64) for cd in inputs.sources.values() if cd.has(t)]
            if not rows:
                continue
            st = np.stack(rows)
            fin = np.isfinite(st)
            cnt = fin.sum(axis=0)
            s = np.where(fin, st, 0.0).sum(axis=0)
            D[i] = np.where(cnt > 0, s / np.maximum(cnt, 1), 0.0)
            covered[i] = True
        if covered.any() and (~covered).any():
            D[~covered] = D[covered].mean(axis=0)
        D = _self_zero(D, q, inputs.genes)
        return Prediction(q, inputs.genes, D, info={"n_uncovered": int((~covered).sum())})


# ----------------------------------------------------------------------- production functions, re-implemented
def donor_svd(sources: dict, targets: list, k: int) -> dict:
    """renderer_pds_topline.donor_svd: per source, remove the top-k right singular vectors (no centring) of its
    (covered query targets x G) matrix; skipped when it covers <= k+1 targets."""
    if k <= 0:
        return sources
    for s, d in sources.items():
        cov_t = [t for t in targets if t in d]
        if len(cov_t) <= k + 1:
            continue
        Mx = np.stack([d[t] for t in cov_t])
        _, _, Vt = np.linalg.svd(Mx, full_matrices=False)
        Vk = Vt[:min(k, Vt.shape[0])]
        Mc = Mx - (Mx @ Vk.T) @ Vk
        for j, t in enumerate(cov_t):
            d[t] = Mc[j]
    return sources


def combine_vote(targets, sources, n_genes, weights, agreement_shrink: float = 0.0):
    """renderer_pds_topline.combine_vote (agreement_shrink=0) / combine_vote_agreement_shrink (rate>0)."""
    active = list(sources.keys())
    w_all = np.array([float(weights.get(s, 1.0)) for s in active])
    w_all = w_all / w_all.sum()
    T = len(targets)
    final = np.zeros((T, n_genes))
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
        if agreement_shrink != 0.0:
            n_agree = agree.sum(axis=0)
            row_s = row * np.where(n_agree >= 2, 1.0, agreement_shrink)
            n0, n1 = np.linalg.norm(row), np.linalg.norm(row_s)
            row = row_s * (n0 / n1 if n1 > 1e-12 else 1.0)
        final[i] = row
    template = final[covered].mean(axis=0) if covered.any() else np.zeros(n_genes)
    final[~covered] = template
    return final, covered


def anti_share(D: np.ndarray, lam: float) -> np.ndarray:
    """renderer_pds_topline.anti_share: subtract lam x across-target mean, restore row L2 norm, re-centre mass."""
    if lam == 0.0:
        return D
    D0 = np.asarray(D, dtype=np.float64).copy()
    mass0 = D0.sum(axis=1)
    D1 = D0 - lam * D0.mean(axis=0, keepdims=True)
    a, b = np.linalg.norm(D0, axis=1), np.linalg.norm(D1, axis=1)
    D2 = D1 * np.where(b > 1e-12, a / b, 1.0)[:, None]
    return D2 + ((mass0 - D2.sum(axis=1)) / D2.shape[1])[:, None]


def pb_final_norms(d_pb: np.ndarray, d_cpm: np.ndarray) -> np.ndarray:
    """neighbors.pb_final without the 2-50 kb cap: anti_share(pb) rescaled per row to 1.15 x
    ||anti_share(cpm)||."""
    pb = anti_share(d_pb, SAFE_PB_ANTI_LAMBDA)
    ref = anti_share(d_cpm, SAFE_PB_ANTI_LAMBDA)
    nn = np.linalg.norm(pb, axis=1)
    tgt = SAFE_PB_NORM_MULT * np.linalg.norm(ref, axis=1)
    out = pb.copy()
    s_ = nn > 1e-12
    out[s_] = pb[s_] / nn[s_, None] * tgt[s_, None]
    return out


class SafeAnalogV0:
    """Safe PB-direction rule on source contexts. Safe sources = the input contexts of cell line K562 (one, by
    K562_PRIORITY), HCT116, HEK293T; weights 3:1:1 renormalised over the available ones."""
    name = "safe_analog_v0"

    def __init__(self, use_pseudocount: bool = True):
        self.use_pseudocount = use_pseudocount

    @staticmethod
    def safe_sources(inputs: FoldInputs) -> dict:
        out = {}
        k562 = [cd for cd in inputs.sources.values() if norm_cell_line(cd.cell_line) == "K562"]
        if k562:
            k562.sort(key=lambda cd: (k562_priority_rank(cd.dataset_id, cd.context_id), cd.context_id))
            out["K562"] = k562[0]
        for name in ("HCT116", "HEK293T"):
            c = sorted([cd for cd in inputs.sources.values() if norm_cell_line(cd.cell_line) == name],
                       key=lambda cd: cd.context_id)
            if c:
                out[name] = c[0]
        return out

    def _source_delta(self, cd, targets, pc: float, flags: dict) -> dict:
        tot = cd.extras.get("total_umi")
        use_pc = self.use_pseudocount and pc > 0 and tot is not None
        flags[cd.context_id] = "pc_shrunk_log2_eps1e-9" if use_pc else "contract_lfc_pseudocount_1cpm"
        ctrl = np.nan_to_num(cd.ctrl_cpm.astype(np.float64), nan=0.0)
        out = {}
        for t in targets:
            if not cd.has(t):
                continue
            r = cd.row(t)
            if use_pc:
                cpm_t = np.clip(ctrl + cd.dcpm[r].astype(np.float64), 0.0, None)
                tt = max(float(tot[r]), 1.0)
                cpm_t = (cpm_t * tt + pc * ctrl) / (tt + pc)
                with np.errstate(divide="ignore", invalid="ignore"):
                    d = np.log2((cpm_t + 1e-9) / (ctrl + 1e-9))
            else:
                d = cd.lfc[r].astype(np.float64)
            d = np.where(cd.detected & np.isfinite(d), d, 0.0)      # production remap zero-fills
            out[t] = d
        return out

    def _side(self, inputs, q, srcs, pc, agreement, flags):
        G = len(inputs.genes)
        sources = {n: self._source_delta(cd, q, pc, flags) for n, cd in srcs.items()}
        gpos = {g: i for i, g in enumerate(inputs.genes)}
        for d in sources.values():                                   # remap: own gene of each target -> 0
            for t, v in d.items():
                j = gpos.get(t)
                if j is not None:
                    v[j] = 0.0
        sources = donor_svd(sources, q, SAFE_DONOR_SVD_K)
        w = {n: SAFE_WEIGHTS[n] for n in sources}
        D, covered = combine_vote(q, sources, G, w, agreement)
        D = _self_zero(D, q, inputs.genes)
        V = inputs.heldout.extras.get("ctrl_basis")                  # optional control PC basis (k x G)
        if V is not None:
            V = np.asarray(V, dtype=np.float64)
            D = D - (D @ V.T) @ V
        D = np.clip(D * SAFE_SHRINK, *SAFE_CLIP)                    # context_D: D_ctx = clip(Dc * SHRINKAGE)
        return D, covered

    def predict(self, inputs: FoldInputs) -> Prediction:
        q = list(inputs.query_targets)
        srcs = self.safe_sources(inputs)
        if not srcs:
            raise ValueError(f"{inputs.fold_id}: no Safe source context among the inputs")
        flags = {}
        d_pb, cov = self._side(inputs, q, srcs, SAFE_PSEUDO_COUNT_PB, SAFE_VOTE_AGREEMENT_SHRINK, flags)
        d_cpm, _ = self._side(inputs, q, srcs, SAFE_PSEUDO_COUNT_CPM, 0.0, {})
        D = pb_final_norms(d_pb, d_cpm)
        info = {"safe_sources": {n: cd.context_id for n, cd in srcs.items()},
                "weights": {n: SAFE_WEIGHTS[n] for n in srcs}, "n_uncovered": int((~cov).sum()),
                "fidelity": {"source_delta": flags,
                             "ctrl_cov_deflate_k20": "applied" if "ctrl_basis" in inputs.heldout.extras
                             else "SKIPPED (no control cells in contract)",
                             "zramp": "SKIPPED", "ntc_bound_clip": "SKIPPED", "promoter_override": "SKIPPED",
                             "cap_2_50kb": "SKIPPED"}}
        return Prediction(q, inputs.genes, D, info=info)
