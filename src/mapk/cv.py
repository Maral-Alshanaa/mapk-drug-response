"""Repeated stratified group K-fold within lineage (ADR-004), seeded and independent of row order.

Units are PatientID groups (or ModelID for the cell-line sensitivity); a unit is never split. Within each
stratum the units are sorted by their smallest ModelID, permuted by the seeded generator and dealt out
round-robin; the dealing counter continues across strata from a random start so fold sizes stay balanced.
"""
import numpy as np


def stratified_group_folds(strata, groups, model_ids, rng, k=5):
    strata = np.asarray(strata, dtype=object)
    groups = np.asarray(groups, dtype=object)
    ids = np.asarray(model_ids, dtype=object)
    n = len(groups)
    if len(set(ids)) != n:
        raise ValueError("ModelIDs must be unique")
    members = {}
    for i, g in enumerate(groups):
        members.setdefault(g, []).append(i)
    by_s = {}
    for g, idx in members.items():
        s = {strata[i] for i in idx}
        if len(s) != 1:
            raise ValueError("a group spans several strata; call assign_strata first")
        by_s.setdefault(next(iter(s)), []).append(g)
    fold = np.full(n, -1, dtype=int)
    ctr = int(rng.integers(k))
    for s in sorted(by_s):
        gs = sorted(by_s[s], key=lambda g: min(ids[i] for i in members[g]))
        for j in rng.permutation(len(gs)):
            fold[members[gs[j]]] = ctr % k
            ctr += 1
    return fold
