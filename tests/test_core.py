import hashlib

import numpy as np
import pandas as pd
import pytest

from mapk import constants as C
from mapk.cv import stratified_group_folds
from mapk.eligibility import (EXPECTED_AUDIT, EligibilityError, apply_row_rules, audit_mismatches, build_alias_map)
from mapk.features import (FeatureError, assign_strata, build_b0, check_mutation_inclusion, group_ids,
                           pool_small_lineages)
from mapk.hashing import cv_seed, cv_seeds, seed_from_string
from mapk.mpas import MpasError, compute_mpas, gene_coverage_ok, mpas_columns, reference_stats, resid_variance_share
from mapk.synth import make_structure


def test_seed_convention_pinned():
    for i in range(10):
        want = int(hashlib.sha256(("mapk-drug-response|cv|v1|%d" % i).encode()).hexdigest()[:8], 16)
        assert cv_seed(i) == want
    assert len(set(cv_seeds())) == 10


def _expr(rng, n=40):
    cols = mpas_columns() + ["G1 (1)", "G2 (2)"]
    return pd.DataFrame(rng.normal(5, 2, size=(n, len(cols))), columns=cols, index=["ACH-%03d" % i for i in range(n)])


def test_mpas_matches_definition():
    rng = np.random.default_rng(1)
    ref = _expr(rng, 100)
    mean, sd = reference_stats(ref, mpas_columns())
    tgt = ref.iloc[:7]
    got = compute_mpas(tgt, mean, sd)
    z = (tgt[mpas_columns()].to_numpy() - ref[mpas_columns()].mean().to_numpy()) / ref[mpas_columns()].std(ddof=1).to_numpy()
    assert np.allclose(got, z.sum(1) / np.sqrt(10))
    # reference sd uses ddof=1, not 0
    assert not np.allclose(sd.to_numpy(), ref[mpas_columns()].std(ddof=0).to_numpy())


def test_mpas_errors_and_coverage():
    rng = np.random.default_rng(2)
    ref = _expr(rng, 30)
    with pytest.raises(MpasError):
        reference_stats(ref.drop(columns=[mpas_columns()[0]]), mpas_columns())
    bad = ref.copy()
    bad[mpas_columns()[3]] = 1.0
    with pytest.raises(MpasError):
        reference_stats(bad, mpas_columns())
    assert gene_coverage_ok(ref)
    ref.iloc[0, 0] = np.nan
    assert not gene_coverage_ok(ref)


def test_resid_variance_share_bounds():
    st = make_structure(0)
    rng = np.random.default_rng(0)
    assert resid_variance_share(st["D0"] @ rng.normal(size=st["D0"].shape[1]) + 1e-9 * rng.normal(size=st["D0"].shape[0]), st["D0"]) < 1e-6
    assert resid_variance_share(rng.normal(size=st["D0"].shape[0]), st["D0"]) > 0.9


# ---------------------------------------------------------------- eligibility
def _rows():
    return pd.DataFrame({
        "depmap_id": ["A1", "A2", "OLD2", "A3", "A3", "A4", "A5", "A6"],
        "row_name": ["PR500_a", "PR300_b", "PR300_c", "PR300_d", "PR500_d", "PR500_e", "PR300_f", "PR300_g"],
        "passed_str_profiling": [True, True, True, True, True, False, "True", np.nan],
        "auc": [0.5, 1.4, 0.7, 0.9, 0.8, 0.6, 0.3, 0.4]})


def test_row_rules_order_and_counts():
    models = {"A1", "A2", "A3", "A4", "A5", "A6", "NEW2", "A9"}
    # NEW2 has a direct row? no: only an alias row OLD2 -> NEW2 and A2 has a direct row
    alias = {"OLD2": "NEW2"}
    out, c = apply_row_rules(_rows(), models, alias)
    assert c["n_rows_input"] == 8 and c["n_unmapped"] == 0
    assert c["n_after_alias"] == 8              # NEW2 has no direct row: alias row is kept
    assert c["n_after_str"] == 7 and c["n_lines_lost_str"] == 1   # A4 lost
    assert c["n_pr500_after_str"] == 2 and c["n_pr300_after_str"] == 5
    assert c["n_after_pr"] == 6 and c["n_pr300_only"] == 4
    assert sorted(out["ModelID"]) == ["A1", "A2", "A3", "A5", "A6", "NEW2"]
    a3 = out[out.ModelID == "A3"].iloc[0]
    assert a3["panel"] == "PR500" and a3["auc"] == 0.8      # PR500 preferred
    assert out[out.ModelID == "A2"].iloc[0]["auc"] == 1.0   # capped
    assert c["n_auc_capped"] == 1
    assert "A6" in set(out.ModelID)                         # missing STR flag is kept


def test_alias_row_dropped_when_direct_row_exists():
    rows = pd.DataFrame({"depmap_id": ["T", "OLD"], "row_name": ["PR500_x", "PR500_y"],
                         "passed_str_profiling": [True, True], "auc": [0.5, 0.6]})
    out, c = apply_row_rules(rows, {"T"}, {"OLD": "T"})
    assert c["n_after_alias"] == 1 and list(out["ModelID"]) == ["T"] and out["auc"].iloc[0] == 0.5


def test_row_rules_fail_loud():
    r = _rows()
    r.loc[0, "row_name"] = "XX_1"
    with pytest.raises(EligibilityError):
        apply_row_rules(r, {"A1", "A2", "A3", "A4", "A5", "A6"}, {})
    r = pd.DataFrame({"depmap_id": ["T", "T"], "row_name": ["PR500_a", "PR500_b"], "passed_str_profiling": [True, True]})
    with pytest.raises(EligibilityError):
        apply_row_rules(r, {"T"}, {})


def test_alias_map_and_audit():
    m = pd.DataFrame({"ModelID": ["ACH-000015", "ACH-000007", "X"], "ModelIDAlias": ["ACH-000010", "ACH-001078;ACH-009", np.nan]})
    am = build_alias_map(m)
    assert am == {"ACH-000010": "ACH-000015", "ACH-001078": "ACH-000007", "ACH-009": "ACH-000007"}
    assert audit_mismatches(dict(EXPECTED_AUDIT)) == []
    assert audit_mismatches(dict(EXPECTED_AUDIT, n_eligible=652)) == ["n_eligible"]


# ---------------------------------------------------------------- features
def test_lineage_pooling_matches_adr_counts():
    st = make_structure(0)
    assert len(st["lineage"]) == 653
    lab = np.array(["A"] * 12 + ["B"] * 9 + ["C"] * 3, dtype=object)
    out = pool_small_lineages(lab)
    assert (out == C.OTHER_SMALL).sum() == 12 and set(out) == {"A", C.OTHER_SMALL}
    with pytest.raises(FeatureError):
        pool_small_lineages(pd.Series(["A", None]))


def test_b0_design_shape_and_mutation_rule():
    st = make_structure(0)
    D0, names = build_b0(st["lineage"], st["muts"])
    assert D0.shape == (653, 1 + 18 + 5) and names[0] == "intercept" and names[-1] == "NF1_damaging_any"
    counts = check_mutation_inclusion(st["muts"])
    assert counts["HRAS_hotspot_any"] == 10
    low = dict(st["muts"])
    low["HRAS_hotspot_any"] = np.r_[np.ones(9), np.zeros(644)]
    with pytest.raises(FeatureError):
        check_mutation_inclusion(low)


def test_group_ids_and_strata_assignment():
    ids = np.array(["M3", "M1", "M2", "M4"], dtype=object)
    pat = np.array(["p", "p", "p", np.nan], dtype=object)
    g = group_ids(ids, pat)
    assert g[3] == "M:M4" and g[0] == g[1] == g[2]
    lin = np.array(["X", "Y", "Y", "Z"], dtype=object)
    assert set(assign_strata(lin, g, ids)[:3]) == {"Y"}                    # modal
    lin2 = np.array(["X", "Y", "Z", "Z"], dtype=object)
    s = assign_strata(lin2, np.array(["g", "g", "h", "h"], dtype=object), np.array(["M2", "M1", "M3", "M4"], dtype=object))
    assert s[0] == s[1] == "Y"                                              # tie: lineage of smallest ModelID (M1 -> Y)


# ---------------------------------------------------------------- CV
def test_group_split_integrity():
    st = make_structure(0)
    for seed in (cv_seed(0), cv_seed(1)):
        f = stratified_group_folds(st["strata"], st["groups"], st["ids"], np.random.default_rng(seed), 5)
        assert (f >= 0).all() and set(f) == set(range(5))
        for g in set(st["groups"]):
            assert len(set(f[st["groups"] == g])) == 1                      # a group is never split
        sizes = np.bincount(f)
        assert sizes.max() - sizes.min() <= 12                              # near-balanced
        for s in set(st["strata"]):
            m = st["strata"] == s
            if m.sum() >= 10:
                assert len(set(f[m])) == 5                                  # every fold sees every large lineage


def test_cv_determinism_and_row_order_invariance():
    st = make_structure(0)
    a = stratified_group_folds(st["strata"], st["groups"], st["ids"], np.random.default_rng(5), 5)
    b = stratified_group_folds(st["strata"], st["groups"], st["ids"], np.random.default_rng(5), 5)
    c = stratified_group_folds(st["strata"], st["groups"], st["ids"], np.random.default_rng(6), 5)
    assert (a == b).all() and not (a == c).all()
    perm = np.random.default_rng(0).permutation(len(a))
    d = stratified_group_folds(st["strata"][perm], st["groups"][perm], st["ids"][perm], np.random.default_rng(5), 5)
    assert (d == a[perm]).all()


def test_cv_rejects_split_strata():
    with pytest.raises(ValueError):
        stratified_group_folds(np.array(["a", "b"], dtype=object), np.array(["g", "g"], dtype=object),
                               np.array(["1", "2"], dtype=object), np.random.default_rng(0), 2)
