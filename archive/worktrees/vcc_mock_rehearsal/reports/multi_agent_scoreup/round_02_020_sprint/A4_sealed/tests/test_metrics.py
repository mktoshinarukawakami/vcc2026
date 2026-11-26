"""Unit tests for every metric (synthetic, hand-checkable)."""
import hashlib

import numpy as np
import pytest

from a4sealed import metrics as M
from a4sealed.common import split_of, split_u, mask_sha256


def _rand(n=12, g=50, seed=0):
    rng = np.random.default_rng(seed)
    return rng.normal(size=(n, g))


def test_split_rule_exact_and_proportions():
    s = "TP53"
    u = int(hashlib.sha256(b"TP53").hexdigest()[:16], 16) / 16 ** 16
    assert split_u(s) == u and split_u(" TP53 ") == u
    assert split_of(s) == ("test" if u < 0.2 else "val" if u < 0.4 else "train")
    labs = [split_of(f"SYM{i}") for i in range(20000)]
    fr = {k: labs.count(k) / len(labs) for k in ("train", "val", "test")}
    assert abs(fr["test"] - 0.2) < 0.01 and abs(fr["val"] - 0.2) < 0.01 and abs(fr["train"] - 0.6) < 0.01


def test_centered_cosine_perfect_negated_and_shared_canary():
    T = _rand()
    feat = np.ones_like(T, dtype=bool)
    assert np.allclose(M.centered_cosine(T, T, feat), 1.0)
    assert np.allclose(M.centered_cosine(-T, T, feat), -1.0)
    shift = np.random.default_rng(1).normal(size=T.shape[1]) * 5
    assert np.allclose(M.centered_cosine(T + shift, T, feat), 1.0)          # shared offset costs nothing...
    assert np.median(M.raw_cosine(T + shift, T, feat)) < 0.9                  # ...but changes raw cosine
    mean_only = np.repeat(T.mean(axis=0, keepdims=True), T.shape[0], axis=0)  # "predict the mean response"
    assert np.allclose(M.centered_cosine(mean_only, T, feat), 0.0)           # shared-only -> 0 credit


def test_cosine_respects_feature_mask_and_zero_norm():
    T = _rand()
    P = T.copy()
    feat = np.ones_like(T, dtype=bool)
    feat[:, :5] = False
    P[:, :5] = 1e6                                     # garbage only on masked genes
    assert np.allclose(M.centered_cosine(P, T, feat), M.centered_cosine(T, T, feat))
    assert np.all(M.row_cosine(np.zeros_like(T), T, feat) == 0.0)


def test_strong_quartile_index_and_cosine():
    T = np.zeros((8, 4))
    for i in range(8):
        T[i, i % 4] = i + 1.0                       # norms 1..8
    feat = np.ones_like(T, dtype=bool)
    assert list(M.strong_quartile_index(T, feat)) == [6, 7]      # ceil(8/4) = 2 largest
    T9 = np.vstack([T, np.zeros((1, 4))])
    assert len(M.strong_quartile_index(T9, np.ones_like(T9, bool))) == 3   # ceil(9/4)
    rng = np.random.default_rng(3)
    T = rng.normal(size=(20, 30)) * np.linspace(0.1, 3, 20)[:, None]
    P = T.copy()
    P[:15] = rng.normal(size=(15, 30))               # weak rows wrong, strong rows right
    feat = np.ones_like(T, dtype=bool)
    assert M.strong_quartile_cosine(P, T, feat) > 0.9


def test_topk_sign_agreement():
    G = 300
    T = np.zeros((2, G))
    T[0, :150] = np.arange(150, 0, -1)               # top-100 = genes 0..99
    T[1, 150:] = -np.arange(1, 151)
    P = T.copy()
    P[0, :50] *= -1                                   # half of row 0's top-100 flipped
    feat = np.ones_like(T, dtype=bool)
    r = M.topk_sign_agreement(P, T, feat, k=100, centered=False)
    assert r[0] == pytest.approx(0.5) and r[1] == pytest.approx(1.0)
    assert np.all(M.topk_sign_agreement(np.zeros_like(T), T, feat, k=100, centered=False) == 0.0)
    feat2 = feat.copy(); feat2[0, :50] = False        # masking the flipped genes restores agreement
    assert M.topk_sign_agreement(P, T, feat2, k=100, centered=False)[0] == pytest.approx(1.0)


def test_mse_proxy_definition():
    T = _rand()
    feat = np.ones_like(T, dtype=bool)
    assert M.mse_proxy(np.zeros_like(T), T, feat)["mse"] == pytest.approx(1.0)
    r = M.mse_proxy(2 * T, T, feat)
    assert r["scale"] == pytest.approx(0.5) and r["mse"] == pytest.approx(0.0, abs=1e-12)
    r = M.mse_proxy(-T, T, feat)
    assert r["scale"] == 0.0 and r["mse"] == pytest.approx(1.0)       # no sign flip allowed
    assert M.mse_proxy(2 * T, T, feat, "unit")["mse"] == pytest.approx(1.0)
    # energy weighting: ratio of sums, dominated by the strong row
    T2 = np.array([[10.0, 0.0], [0.0, 0.1]])
    P2 = np.array([[10.0, 0.0], [0.0, -0.1]])
    r = M.mse_proxy(P2, T2, np.ones_like(T2, bool), "unit")
    assert r["mse"] == pytest.approx(0.04 / 100.01)
    # hand check of the optimal scale
    P3 = np.array([[1.0, 1.0]]); T3 = np.array([[2.0, 0.0]])
    r = M.mse_proxy(P3, T3, np.ones_like(T3, bool))
    assert r["scale"] == pytest.approx(1.0) and r["mse"] == pytest.approx(2.0 / 4.0)


def test_retrieval_perfect_zero_permuted_and_hand_case():
    T = _rand(10, 40, 5)
    panel = np.ones(40, dtype=bool)
    r = M.pds_like(T, T, panel)
    assert r["mean"] == pytest.approx(1.0) and r["top1"] == 1.0
    r0 = M.pds_like(np.zeros_like(T), T, panel)
    assert r0["mean"] == pytest.approx(0.5)                          # midrank: all ties -> 0.5
    perm = np.roll(np.arange(10), 1)
    assert M.pds_like(T[perm], T, panel)["mean"] < 0.6
    # hand case N=3: pred0 closest to real1, then real0, then real2 -> rank 1 -> score 1 - 1/2
    Tr = np.array([[1.0, 0, 0], [0, 1.0, 0], [0, 0, 1.0]])
    Pr = np.array([[0.6, 0.8, 0.0], [0, 1.0, 0], [0, 0, 1.0]])
    r = M.pds_like(Pr, Tr, np.ones(3, bool))
    assert r["per_target"][0] == pytest.approx(0.5) and r["per_target"][1] == 1.0
    st = M.same_target_retrieval(T + 7.0, T, panel)                  # centred variant ignores shared offset
    assert st["mean"] == pytest.approx(1.0)


def test_pds_panel_exclusion_blocks_target_gene_spike_attack():
    rng = np.random.default_rng(0)
    N, G = 6, 30
    T = rng.normal(size=(N, G))
    targets = [f"g{i}" for i in range(N)]
    genes = [f"g{i}" for i in range(G)]
    P = np.zeros((N, G))
    for i in range(N):                                   # spike every OTHER panel target gene (issue #343 attack)
        P[i, :N] = 5.0
        P[i, i] = 0.0
    feat, panel = M.build_feature_masks(np.ones(G, bool), genes, targets)
    assert not panel[:N].any() and panel[N:].all()
    assert M.pds_like(P, T, panel)["mean"] == pytest.approx(0.5)
    assert not feat[2, 2] and feat[2, 3]


def test_nonfinite_and_axis_mask_exact():
    X = np.zeros((3, 4)); X[0, 1] = np.nan; X[2, 3] = np.inf
    assert M.nonfinite_count(X) == 2
    g = np.array(["a", "b", "c"]); m = np.array([True, False, True])
    ok = M.axis_mask_exact(g, g, ["t1"], ["t1"], (1, 3), mask_sha256(m), mask_sha256(m))
    assert ok["exact"]
    assert not M.axis_mask_exact(g[::-1], g, ["t1"], ["t1"], (1, 3), mask_sha256(m), mask_sha256(m))["exact"]
    assert not M.axis_mask_exact(g, g, ["t2"], ["t1"], (1, 3), mask_sha256(m), mask_sha256(m))["exact"]
    assert not M.axis_mask_exact(g, g, ["t1"], ["t1"], (1, 3), mask_sha256(~m), mask_sha256(m))["exact"]
    assert not M.axis_mask_exact(g, g, ["t1"], ["t1"], (1, 2), mask_sha256(m), mask_sha256(m))["exact"]


def test_all_metrics_keys_and_ranges():
    T = _rand(16, 60, 9)
    P = T + 0.5 * _rand(16, 60, 10)
    feat, panel = M.build_feature_masks(np.ones(60, bool), [f"g{i}" for i in range(60)], [f"g{i}" for i in range(16)])
    r = M.all_metrics(P, T, feat, panel)
    for k in ("centered_cosine", "strong_quartile_cosine", "top100_sign", "mse_proxy", "same_target_retrieval",
              "pds_like"):
        assert np.isfinite(r[k])
    assert 0 <= r["pds_like"] <= 1 and 0 <= r["mse_proxy"] <= 1
