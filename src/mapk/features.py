"""Baseline feature builders: lineage pooling, PatientID groups, B0 design, expression matrix for B1."""
import numpy as np
import pandas as pd

from . import constants as C


class FeatureError(ValueError):
    pass


def pool_small_lineages(lineage, min_n=C.SMALL_LINEAGE_N):
    """Lineages with n < min_n (counted on the given eligible set) become 'Other_small'; nothing is excluded."""
    lineage = pd.Series(lineage).astype(object)
    if lineage.isna().any():
        raise FeatureError("missing lineage for an eligible line (not specified; needs an ADR)")
    n = lineage.value_counts()
    small = set(n[n < min_n].index)
    return lineage.where(~lineage.isin(small), C.OTHER_SMALL).to_numpy(dtype=object)


def group_ids(model_ids, patient_ids):
    """Unit of splitting: PatientID; a missing PatientID makes the line its own group."""
    out = []
    for m, p in zip(model_ids, patient_ids):
        out.append("P:" + str(p) if not (p is None or (isinstance(p, float) and np.isnan(p)) or str(p) == "") else "M:" + str(m))
    return np.array(out, dtype=object)


def assign_strata(lineage_pooled, groups, model_ids):
    """Stratum of each row = stratum of its group; a group spanning strata goes to the modal one,
    ties broken by the lineage of the member with the lexicographically smallest ModelID (ADR-004)."""
    lineage_pooled = np.asarray(lineage_pooled, dtype=object)
    groups = np.asarray(groups, dtype=object)
    ids = np.asarray(model_ids, dtype=object)
    out = np.empty(len(groups), dtype=object)
    members = {}
    for i, g in enumerate(groups):
        members.setdefault(g, []).append(i)
    for g, idx in members.items():
        labs = [lineage_pooled[i] for i in idx]
        cnt = {}
        for l in labs:
            cnt[l] = cnt.get(l, 0) + 1
        top = max(cnt.values())
        tied = {l for l, c in cnt.items() if c == top}
        if len(tied) == 1:
            chosen = next(iter(tied))
        else:
            cand = [i for i in idx if lineage_pooled[i] in tied]
            chosen = lineage_pooled[min(cand, key=lambda i: ids[i])]
        for i in idx:
            out[i] = chosen
    return out


def mutation_indicator(values):
    """any = matrix value >= 1 (ADR-004)."""
    v = np.asarray(values, dtype=float)
    if np.isnan(v).any():
        raise FeatureError("NaN in a mutation matrix column")
    return (v >= 1).astype(float)


def check_mutation_inclusion(indicators, min_lines=C.MIN_MUTATED_LINES):
    """B0 is frozen as 5 indicators; one with fewer than min_lines mutated eligible lines is a deviation."""
    low = [k for k, v in indicators.items() if int(np.sum(v)) < min_lines]
    if low:
        raise FeatureError("mutation indicator below the inclusion rule: %s" % ", ".join(low))
    return {k: int(np.sum(v)) for k, v in indicators.items()}


def build_b0(lineage_pooled, indicators):
    """B0 design: intercept, lineage dummies (sorted levels, first level is the reference), then the indicators
    in the frozen order. Predictions do not depend on the choice of reference level."""
    lineage_pooled = np.asarray(lineage_pooled, dtype=object)
    levels = sorted(set(lineage_pooled))
    cols, names = [np.ones(len(lineage_pooled))], ["intercept"]
    for lv in levels[1:]:
        cols.append((lineage_pooled == lv).astype(float))
        names.append("lineage:" + lv)
    for name, _, _ in C.MUTATION_SPEC:
        if name not in indicators:
            raise FeatureError("missing indicator " + name)
        cols.append(np.asarray(indicators[name], dtype=float))
        names.append(name)
    return np.column_stack(cols), names


def expression_features(expr, exclude_columns):
    """Expression matrix for B1: every gene column except the MPAS genes. Returns (X float64, column names)."""
    excl = set(exclude_columns)
    cols = [c for c in expr.columns if c not in excl]
    X = expr[cols].to_numpy(dtype=np.float64)
    if not np.isfinite(X).all():
        raise FeatureError("non-finite value in expression features")
    return X, cols
