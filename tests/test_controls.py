import numpy as np
import pandas as pd
import pytest

from mapk import constants as C
from mapk.controls import (apply_variance_floor, gate_n2, gate_p2, gate_randsig, matched_signatures, n2_order,
                           n2_select, p1_flag, p2_baseline, p2_fold_seeds, p2_response)
from mapk.hashing import cv_seed
from mapk.mpas import mpas_columns
from mapk.pipeline import run_pipeline
from mapk.synth import gen_data, make_structure


def test_gates_boundaries():
    assert gate_p2(0.5) == "ok" and gate_p2(0.4999) == "stop"
    assert gate_n2(0) == "ok" and gate_n2(1) == "flag_investigate" and gate_n2(2) == "stop"
    assert gate_randsig(0.05) == "ok" and gate_randsig(0.0501) == "stop"
    assert p1_flag({"a": -0.1, "b": -0.2, "c": 0.3}) == "ok"
    assert p1_flag({"a": -0.1, "b": 0.2, "c": 0.3}) == "flag_p1_failed"


def _pool(n=60):
    rng = np.random.default_rng(0)
    moas = ["alpha agonist", "beta blocker", "EGFR inhibitor", "gamma ligand", "delta modulator", "HDAC inhibitor",
            "epsilon antagonist", "zeta channel blocker", "eta sensor", "theta pump inhibitor", "iota binder"]
    return pd.DataFrame({"broad_id": ["BRD-%03d" % i for i in range(n)], "name": ["c%d" % i for i in range(n)],
                         "moa": [moas[i % len(moas)] for i in range(n)], "n_lines": rng.integers(300, 700, n)})


def test_n2_pool_filters_and_determinism():
    df = _pool()
    order = n2_order(df)
    classes = [m for m, _ in order]
    assert "EGFR inhibitor" not in classes and "HDAC inhibitor" not in classes
    assert all(df.set_index("broad_id").loc[b, "n_lines"] >= C.N2_MIN_LINES for _, ids in order for b in ids)
    assert order == n2_order(df.sample(frac=1, random_state=3))             # independent of row order
    sel = n2_select(order)
    assert len(sel) == C.N2_SIZE and len(set(sel)) == 7
    assert len({df.set_index("broad_id").loc[b, "moa"] for b in sel}) == 7  # one per class


def test_n2_name_override_and_variance_floor():
    df = _pool()
    df.loc[0, ["name", "moa"]] = ["Thiotepa", "DNA alkylator"]
    classes = [m for m, _ in n2_order(df)]
    assert "alkylating agent" in classes and "DNA alkylator" not in classes
    order = n2_order(_pool())
    sd = {b: 0.2 for _, ids in order for b in ids}
    first = order[0][1][0]
    sd[first] = 0.001
    chosen, floor = apply_variance_floor(order, sd)
    assert first not in chosen and len(chosen) == 7 and floor > 0.001


def _ref(rng, ng=400):
    cols = ["G%d (%d)" % (i, i) for i in range(ng)] + mpas_columns()
    mean = pd.Series(np.r_[rng.uniform(0, 10, ng), rng.uniform(0, 10, 10)], index=cols)
    sd = pd.Series(np.r_[rng.uniform(0.1, 3, ng), rng.uniform(0.1, 3, 10)], index=cols)
    return mean, sd


def test_matched_signatures_properties():
    rng = np.random.default_rng(1)
    mean, sd = _ref(rng, 1500)
    excl = ["G%d (%d)" % (i, i) for i in range(50)]
    draws = matched_signatures(mean, sd, mpas_columns(), excl, n_draws=20)
    assert draws == matched_signatures(mean, sd, mpas_columns(), excl, n_draws=20)
    dec = np.digitize(mean, np.quantile(mean, np.linspace(0.1, 0.9, 9)))
    ter = np.digitize(sd, np.quantile(sd, [1 / 3, 2 / 3]))
    cell = dict(zip(mean.index, zip(dec, ter)))
    for sig in draws:
        assert len(set(sig)) == 10 and not set(sig) & set(mpas_columns()) and not set(sig) & set(excl)
        assert all(cell[g] == cell[m] for g, m in zip(sig, mpas_columns()))
    assert len({tuple(s) for s in draws}) > 15


def test_matched_signatures_empty_bin_raises():
    rng = np.random.default_rng(2)
    mean, sd = _ref(rng, 12)
    with pytest.raises(ValueError):
        matched_signatures(mean, sd, mpas_columns(), [], n_draws=5)


def _p2_setup():
    st = make_structure(0)
    y, x, X = gen_data(st, np.random.default_rng(21), p=200, delta_b1=0.0)
    seeds = [cv_seed(0), cv_seed(1)]
    r = run_pipeline(y, None, st["D0"], X, st["strata"], st["groups"], st["ids"], models=("B1",), seeds=seeds,
                     boot_B=1000, keep_preds_repeat0=True)
    base = p2_baseline(y, x, st["D0"], X, st["strata"], st["groups"], st["ids"], r["_preds_repeat0"]["B1"])
    return st, y, x, X, base, seeds


def test_p2_construction_properties():
    st, y, x, X, base, _ = _p2_setup()
    m = base["mpas_resid"]
    scale = np.linalg.norm(m)
    assert abs(m @ base["y_hat_E"]) / (scale * np.linalg.norm(base["y_hat_E"])) < 1e-8
    assert np.abs(st["D0"].T @ m).max() / scale < 1e-8
    y1 = p2_response(base, st["groups"], 0)
    assert np.array_equal(y1, p2_response(base, st["groups"], 0)) and not np.array_equal(y1, p2_response(base, st["groups"], 1))
    c = np.sqrt(C.P2_SHARE * np.var(y, ddof=1)) / np.std(m, ddof=1)
    assert np.isclose(np.var(c * m, ddof=1) / np.var(y, ddof=1), C.P2_SHARE)
    resid = (y1 - base["y_hat"] - c * m) / base["e_oof"]
    for g in set(st["groups"]):                                          # one sign per PatientID group
        r = np.round(resid[st["groups"] == g], 8)
        assert len(set(r)) == 1 and abs(r[0]) == 1.0
    assert len(set(p2_fold_seeds(0))) == C.N_REPEATS


def test_p2_recovers_a_planted_increment():
    st, y, x, X, base, seeds = _p2_setup()
    hits = 0
    for r in range(4):
        ys = p2_response(base, st["groups"], r, share=0.08)
        res = run_pipeline(ys, x, st["D0"], X, st["strata"], st["groups"], st["ids"], seeds=seeds, boot_B=1000, boot_seed=r)
        hits += res["B1"]["lower"] > 0
    assert hits >= 3
