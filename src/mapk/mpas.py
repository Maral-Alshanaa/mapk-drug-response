"""MPAS exactly as defined in docs/mpas_definition.md and PREREG section 4.

MPAS = sum_i z_i / sqrt(10); z_i = (x_i - mean_ref_i) / sd_ref_i with the
2,130 default-entry lines as reference, ddof = 1, global scaling. Response-free.
The same formula scores any other 10-gene signature (random-signature control).
"""
import numpy as np
import pandas as pd

from . import constants as C


class MpasError(ValueError):
    pass


def reference_stats(expr_ref, columns):
    """Mean and sd (ddof=1) of `columns` over the reference lines (rows of expr_ref)."""
    missing = [c for c in columns if c not in expr_ref.columns]
    if missing:
        raise MpasError("reference is missing %d gene column(s)" % len(missing))
    sub = expr_ref[list(columns)].astype(float)
    if sub.isna().any().any():
        raise MpasError("NaN in reference expression")
    mean = sub.mean(axis=0, skipna=False)
    sd = sub.std(axis=0, ddof=1)
    if (sd <= 0).any():
        raise MpasError("zero reference sd for a signature gene")
    return mean, sd


def signature_score(expr, columns, ref_mean, ref_sd):
    """sum of z-scores / sqrt(len(columns)) for the rows of `expr` (DataFrame or ndarray-like with columns)."""
    cols = list(columns)
    x = expr[cols].to_numpy(dtype=float)
    if not np.isfinite(x).all():
        raise MpasError("non-finite expression in signature genes")
    z = (x - ref_mean[cols].to_numpy(dtype=float)) / ref_sd[cols].to_numpy(dtype=float)
    return z.sum(axis=1) / np.sqrt(len(cols))


def mpas_columns():
    return [C.MPAS_COLUMNS[g] for g in C.MPAS_GENES]


def compute_mpas(expr, ref_mean, ref_sd):
    """MPAS for the rows of `expr` given reference statistics (10 genes, divisor sqrt(10))."""
    cols = mpas_columns()
    missing = [c for c in cols if c not in expr.columns]
    if missing:
        raise MpasError("%d MPAS gene column(s) missing" % len(missing))
    return signature_score(expr, cols, ref_mean, ref_sd)


def gene_coverage_ok(expr):
    """Precondition: all 10 genes present with finite values in 100% of the given (eligible) lines."""
    cols = mpas_columns()
    if any(c not in expr.columns for c in cols):
        return False
    x = expr[cols].to_numpy(dtype=float)
    return bool(np.isfinite(x).all())


def resid_variance_share(mpas, D0):
    """1 - R^2 of the in-sample OLS of MPAS on the full B0 design (response-free precondition)."""
    mpas = np.asarray(mpas, float)
    beta, *_ = np.linalg.lstsq(D0, mpas, rcond=None)
    res = mpas - D0 @ beta
    tot = ((mpas - mpas.mean()) ** 2).sum()
    return float((res ** 2).sum() / tot)
