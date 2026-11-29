import numpy as np
import pytest

from mapk.hashing import cv_seed
from mapk.inference import classify_estimator, grouped_bootstrap
from mapk.models import cv_repeat, lambda_grid, ols_predict, ridge_fwl
from mapk.pipeline import run_pipeline
from mapk.synth import gen_data, make_structure

SEEDS = [cv_seed(0), cv_seed(1)]


def _data(seed, **kw):
    st = make_structure(0)
    y, x, X = gen_data(st, np.random.default_rng(seed), p=kw.pop("p", 200), **kw)
    return st, y, x, X


def _run(st, y, x, X, **kw):
    return run_pipeline(y, x, st["D0"], X, st["strata"], st["groups"], st["ids"], seeds=SEEDS, boot_B=1000, boot_seed=11, **kw)


def test_fwl_equals_joint_ridge():
    rng = np.random.default_rng(0)
    n, p, d = 80, 40, 5
    D = np.column_stack([np.ones(n), rng.normal(size=(n, d - 1))])
    X = rng.normal(size=(n, p))
    y = rng.normal(size=n)
    lam = 3.0
    pred = ridge_fwl(D, X, y, D, X, [lam])[:, 0]
    A = np.column_stack([D, X])
    P = np.diag([0.0] * d + [lam] * p)
    beta = np.linalg.solve(A.T @ A + P, A.T @ y)
    assert np.abs(pred - A @ beta).max() < 1e-9


def test_lambda_grid():
    g = lambda_grid(100)
    assert len(g) == 8 and np.isclose(g[0], 1.0) and np.isclose(g[-1], 10000.0)


def test_planted_effect_detected_by_both_baselines():
    st, y, x, X = _data(3, delta_b1=0.06, r2b0=0.4, vE=0.1)
    r = _run(st, y, x, X)
    assert r["B0"]["cls"] == "S" and r["B1"]["cls"] == "S"
    assert r["B1"]["lower"] > 0 and r["B1"]["point"] > 0.01


def test_null_never_claims():
    for s in range(4):
        st, y, x, X = _data(100 + s, delta_b1=0.0)
        r = _run(st, y, x, X)
        assert r["B0"]["cls"] == "N" and r["B1"]["cls"] == "N", (s, r["B0"], r["B1"])


def test_exact_null_collinear_mpas_gives_zero():
    st, y, x, X = _data(5, delta_b1=0.05)
    x0 = st["D0"][:, 1:6] @ np.arange(1, 6.0) + 3.0       # lies in the B0 column space
    r = _run(st, y, x0, X)
    assert abs(r["B0"]["point"]) < 1e-9 and abs(r["B1"]["point"]) < 1e-9
    assert r["B0"]["cls"] == "N" and r["B1"]["cls"] == "N"


def test_determinism_by_seed():
    st, y, x, X = _data(7, delta_b1=0.03)
    a, b = _run(st, y, x, X), _run(st, y, x, X)
    assert a == b
    c = run_pipeline(y, x, st["D0"], X, st["strata"], st["groups"], st["ids"], seeds=[cv_seed(2), cv_seed(3)], boot_B=1000, boot_seed=11)
    assert c["B0"]["point"] != a["B0"]["point"]


def test_row_order_invariance_of_predictions():
    st, y, x, X = _data(8, delta_b1=0.03)
    kw = lambda p: dict(strata=st["strata"][p], groups=st["groups"][p], ids=st["ids"][p])
    ident = np.arange(len(y))
    perm = np.random.default_rng(1).permutation(len(y))
    a = cv_repeat(y, x, st["D0"], X, seed=SEEDS[0], keep_preds=True, **kw(ident))
    b = cv_repeat(y[perm], x[perm], st["D0"][perm], X[perm], seed=SEEDS[0], keep_preds=True, **kw(perm))
    for m in ("B0", "B0M", "B1", "B1M"):
        assert np.allclose(a["pred"][m][perm], b["pred"][m], atol=1e-9)


@pytest.mark.parametrize("corrupt", ["target"])
def test_no_leakage_held_out_target_does_not_change_its_prediction(corrupt):
    st, y, x, X = _data(9, delta_b1=0.03)
    kw = dict(strata=st["strata"], groups=st["groups"], ids=st["ids"], seed=SEEDS[0], keep_preds=True)
    base = cv_repeat(y, x, st["D0"], X, **kw)
    for f in range(5):
        te = base["fold"] == f
        y2 = y.copy()
        y2[te] = np.random.default_rng(f).normal(100, 50, te.sum())
        alt = cv_repeat(y2, x, st["D0"], X, **kw)
        for m in ("B0", "B0M", "B1", "B1M"):
            assert np.allclose(base["pred"][m][te], alt["pred"][m][te], atol=1e-10), (f, m)


def test_no_leakage_test_features_affect_only_their_own_prediction():
    st, y, x, X = _data(10, delta_b1=0.03)
    kw = dict(strata=st["strata"], groups=st["groups"], ids=st["ids"], seed=SEEDS[0], keep_preds=True)
    base = cv_repeat(y, x, st["D0"], X, **kw)
    te = np.where(base["fold"] == 0)[0]
    X2 = X.copy()
    X2[te[0]] += 50.0
    alt = cv_repeat(y, x, st["D0"], X2, **kw)
    others = te[1:]
    for m in ("B1", "B1M"):
        assert np.allclose(base["pred"][m][others], alt["pred"][m][others], atol=1e-10)
    assert not np.allclose(base["pred"]["B1"][te[0]], alt["pred"]["B1"][te[0]])


def test_bootstrap_resamples_groups_and_enforces_minimum():
    rng = np.random.default_rng(0)
    d = rng.normal(0.01, 0.1, 100)
    sst = np.ones(100)
    groups = np.repeat(np.arange(50), 2)
    pt, lo, hi = grouped_bootstrap(d, sst, groups, 1000, np.random.default_rng(1))
    assert lo < pt < hi and np.isclose(pt, d.sum() / 100)
    with pytest.raises(ValueError):
        grouped_bootstrap(d, sst, groups, 999, np.random.default_rng(1))


def test_missing_inputs_fail():
    st, y, x, X = _data(1)
    with pytest.raises(ValueError):
        cv_repeat(y, None, st["D0"], X, st["strata"], st["groups"], st["ids"], SEEDS[0])
    with pytest.raises(ValueError):
        cv_repeat(y, x, st["D0"], None, st["strata"], st["groups"], st["ids"], SEEDS[0])
