"""Gate logic, alpha selection, blend and the STATE-vs-linear rule (synthetic metric tables)."""
import numpy as np
import pytest

from a4sealed import gates as Gt

BASE = dict(centered_cosine=0.10, strong_quartile_cosine=0.10, top100_sign=0.55, mse_proxy=0.95,
            same_target_retrieval=0.70, pds_like=0.80)
GOOD = dict(centered_cosine=0.30, strong_quartile_cosine=0.35, top100_sign=0.62, mse_proxy=0.70,
            same_target_retrieval=0.72, pds_like=0.795)


def _res(fold, m, integ=True, split="test"):
    return {"fold_id": fold, "split": split, "metrics": dict(m),
            "integrity": {"nonfinite_zero": integ, "axis_mask_exact": True, "leakage_zero": True}}


def _suite(per_fold, integ=None):
    return {f: _res(f, m, True if integ is None else integ.get(f, True)) for f, m in per_fold.items()}


FOLDS = ["F1", "F2", "F3", "F4"]


def test_required_folds():
    assert Gt.required_folds(4) == 3 and Gt.required_folds(3) == 3
    with pytest.raises(ValueError):
        Gt.required_folds(2)


def test_pass_in_three_of_four_folds():
    safe = _suite({f: BASE for f in FOLDS})
    cand = _suite({"F1": GOOD, "F2": GOOD, "F3": GOOD, "F4": BASE})
    r = Gt.evaluate_gates(cand, safe)
    assert r["verdict"] == "PASS" and r["gates"]["centered_cosine"]["folds_passed"] == 3
    assert r["per_fold"]["F4"]["centered_cosine"]["pass"] is False


def test_fail_in_two_of_four_folds():
    safe = _suite({f: BASE for f in FOLDS})
    cand = _suite({"F1": GOOD, "F2": GOOD, "F3": BASE, "F4": BASE})
    assert Gt.evaluate_gates(cand, safe)["verdict"] == "FAIL"


def test_integrity_must_hold_in_every_fold():
    safe = _suite({f: BASE for f in FOLDS})
    cand = _suite({f: GOOD for f in FOLDS}, integ={"F2": False})
    r = Gt.evaluate_gates(cand, safe)
    assert r["verdict"] == "FAIL" and r["gates"]["nonfinite_zero"]["pass"] is False


def test_threshold_boundaries():
    safe = _suite({f: BASE for f in FOLDS})
    m = dict(GOOD, pds_like=BASE["pds_like"] - 0.0099)
    assert Gt.evaluate_gates(_suite({f: m for f in FOLDS}), safe)["gates"]["pds_like"]["pass"]
    m = dict(GOOD, pds_like=BASE["pds_like"] - 0.0101)
    assert not Gt.evaluate_gates(_suite({f: m for f in FOLDS}), safe)["gates"]["pds_like"]["pass"]
    m = dict(GOOD, mse_proxy=0.95 * 0.80 + 1e-6)          # 19.9999 % lower -> fail
    assert not Gt.evaluate_gates(_suite({f: m for f in FOLDS}), safe)["gates"]["mse_proxy"]["pass"]
    m = dict(GOOD, mse_proxy=0.95 * 0.79)
    assert Gt.evaluate_gates(_suite({f: m for f in FOLDS}), safe)["gates"]["mse_proxy"]["pass"]
    m = dict(GOOD, same_target_retrieval=BASE["same_target_retrieval"] - 1e-6)
    assert not Gt.evaluate_gates(_suite({f: m for f in FOLDS}), safe)["gates"]["same_target_retrieval"]["pass"]
    m = dict(GOOD, centered_cosine=BASE["centered_cosine"] + 0.149)
    assert not Gt.evaluate_gates(_suite({f: m for f in FOLDS}), safe)["gates"]["centered_cosine"]["pass"]


def test_safe_against_itself_fails_improvement_gates():
    safe = _suite({f: BASE for f in FOLDS})
    r = Gt.evaluate_gates(safe, safe)
    assert r["verdict"] == "FAIL"
    assert r["gates"]["pds_like"]["pass"] and r["gates"]["same_target_retrieval"]["pass"]
    assert not r["gates"]["centered_cosine"]["pass"]


def _alpha_tables(mse_by_alpha, cc_by_alpha=None, pds_by_alpha=None):
    out = {}
    for a, mse in mse_by_alpha.items():
        m = dict(BASE, mse_proxy=mse, centered_cosine=(cc_by_alpha or {}).get(a, 0.2),
                 pds_like=(pds_by_alpha or {}).get(a, 0.80))
        out[a] = _suite({f: m for f in FOLDS})
    return out


def test_select_alpha_rule():
    safe = _suite({f: BASE for f in FOLDS})
    sel = Gt.select_alpha(_alpha_tables({0.25: 0.90, 0.5: 0.85, 0.75: 0.80, 1.0: 0.82}), safe)
    assert sel["alpha"] == 0.75
    # tie within 0.005 of the best relative reduction -> larger d centered cosine wins, then smaller alpha
    sel = Gt.select_alpha(_alpha_tables({0.25: 0.90, 0.5: 0.85, 0.75: 0.802, 1.0: 0.800},
                                        cc_by_alpha={0.75: 0.30, 1.0: 0.25}), safe)
    assert sel["alpha"] == 0.75
    sel = Gt.select_alpha(_alpha_tables({0.25: 0.90, 0.5: 0.85, 0.75: 0.8001, 1.0: 0.8000}), safe)
    assert sel["alpha"] == 0.75                      # full tie -> smaller alpha
    # PDS guard breaks alpha 1.0 -> excluded
    sel = Gt.select_alpha(_alpha_tables({0.25: 0.90, 0.5: 0.85, 0.75: 0.84, 1.0: 0.70},
                                        pds_by_alpha={1.0: 0.75}), safe)
    assert sel["alpha"] == 0.75
    # nothing improves MSE -> None (Safe retained, route stops)
    sel = Gt.select_alpha(_alpha_tables({a: 0.96 for a in (0.25, 0.5, 0.75, 1.0)}), safe)
    assert sel["alpha"] is None


def test_blend_properties():
    rng = np.random.default_rng(0)
    S = rng.normal(size=(5, 20)); N = 10 * rng.normal(size=(5, 20))
    assert np.allclose(Gt.blend(S, N, 0.0), S)
    B1 = Gt.blend(S, N, 1.0)
    assert np.allclose(np.linalg.norm(B1, axis=1), np.linalg.norm(S, axis=1))
    cos = (B1 * N).sum(1) / (np.linalg.norm(B1, axis=1) * np.linalg.norm(N, axis=1))
    assert np.allclose(cos, 1.0)
    Bh = Gt.blend(S, N, 0.5)
    assert np.allclose(np.linalg.norm(Bh, axis=1), np.linalg.norm(S, axis=1))


def test_state_vs_linear_rule():
    lin = _suite({f: dict(GOOD, mse_proxy=0.70, centered_cosine=0.30) for f in FOLDS})
    st_ok = _suite({f: dict(GOOD, mse_proxy=0.60, centered_cosine=0.36) for f in FOLDS})
    st_meh = _suite({f: dict(GOOD, mse_proxy=0.66, centered_cosine=0.36) for f in FOLDS})
    gp, gf = {"verdict": "PASS"}, {"verdict": "FAIL"}
    assert Gt.compare_state_vs_linear(st_ok, lin, gp, True, 0, gp)["choice"] == "STATE"
    r = Gt.compare_state_vs_linear(st_meh, lin, gp, True, 0, gp)
    assert r["choice"] == "linear" and r["route"] == "PROCEED"
    assert Gt.compare_state_vs_linear(st_ok, lin, gp, False, 0, gp)["choice"] == "linear"
    assert Gt.compare_state_vs_linear(st_ok, lin, gf, True, 0, gf)["route"] == "STOP"
