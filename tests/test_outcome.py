import os
import re

import pytest

from mapk import constants as C
from mapk.inference import OUTCOME_TABLE, classify_estimator, classify_outcome, edge_share, evaluate_preconditions

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def test_estimator_boundaries():
    d = C.DELTA
    assert classify_estimator(d, 1e-12) == "S"            # estimate == delta -> S
    assert classify_estimator(d - 1e-12, 1e-12) == "D"
    assert classify_estimator(0.5, 0.0) == "N"            # lower == 0 -> N even with a huge estimate
    assert classify_estimator(0.5, -1e-12) == "N"
    assert classify_estimator(0.0, 1e-12) == "D"
    with pytest.raises(ValueError):
        classify_estimator(float("nan"), 0.1)


def _prereg_table():
    txt = open(os.path.join(ROOT, "docs/prereg/PREREG.md"), encoding="utf-8").read()
    rows = {}
    for line in txt.splitlines():
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if len(cells) == 4 and cells[0] in ("S", "D", "N"):
            rows[cells[0]] = cells[1:]
    return rows


def test_outcome_table_is_verbatim_prereg():
    rows = _prereg_table()
    assert set(rows) == {"S", "D", "N"}
    for b0, cells in rows.items():
        for b1, text in zip(("S", "D", "N"), cells):
            assert OUTCOME_TABLE[(b0, b1)] == text, (b0, b1)
    assert len(OUTCOME_TABLE) == 9


def test_only_ss_supports_the_claim():
    for (b0, b1) in OUTCOME_TABLE:
        o = classify_outcome(b0, b1)
        assert o["claim_supported"] == ((b0, b1) == ("S", "S"))


def test_preconditions_boundaries():
    ok = dict(n_eff=500, n_eligible=653, resid_var_share=0.25, genes_ok=True, n_auc_nonmissing=621)
    r = evaluate_preconditions(**ok)
    assert not r["stop"] and r["labels"] == []                       # exactly at thresholds passes
    assert evaluate_preconditions(**dict(ok, n_eff=499))["labels"] == ["n_eff<500"]
    assert evaluate_preconditions(**dict(ok, resid_var_share=0.2499))["labels"] == ["not_informative"]
    assert not evaluate_preconditions(**dict(ok, n_eligible=100, n_auc_nonmissing=95))["stop"]     # exactly 95%
    assert evaluate_preconditions(**dict(ok, n_eligible=100, n_auc_nonmissing=94))["stops"] == ["auc_coverage"]
    assert evaluate_preconditions(**dict(ok, genes_ok=False))["stops"] == ["mpas_gene_coverage"]


def test_stop_and_labels_in_outcome():
    stop = evaluate_preconditions(500, 653, 0.5, False, 653)
    o = classify_outcome("S", "S", stop)
    assert o["stop"] and o["cell"] is None and not o["claim_supported"]
    low_n = evaluate_preconditions(400, 653, 0.5, True, 653)
    o = classify_outcome("S", "S", low_n)
    assert o["cell"] == ("S", "S") and not o["claim_supported"] and "n_eff<500" in o["labels"]
    info = evaluate_preconditions(600, 653, 0.1, True, 653)
    o = classify_outcome("S", "S", info)
    assert o["claim_supported"] and "not_informative" in o["labels"]
    o = classify_outcome("N", "N", None, p1_failed=True, n2_positive=1)
    assert o["labels"] == ["P1_failed", "one_N2_positive"]


def test_edge_share():
    assert edge_share([0, 7, 3, 4]) == 0.5
