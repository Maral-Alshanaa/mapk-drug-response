"""B0 (OLS) and B1 (ridge on B0-residualised data, Frisch-Waugh) with out-of-fold evaluation.

Everything that learns from data (zero-variance filter, standardisation, residualisation, lambda selection,
coefficients, the SST mean) uses the training fold only; the only outside quantity is the response-free MPAS
reference. Standardisation uses ddof = 0 (scale convention; the lambda grid is rescaled by p_eff).
"""
import numpy as np

from . import constants as C
from .cv import stratified_group_folds
from .hashing import seed_from_string

MODELS = ("B0", "B0M", "B1", "B1M")


def lambda_grid(p_eff):
    lo, hi = C.LAMBDA_LOG10_RANGE
    return p_eff * np.logspace(lo, hi, C.LAMBDA_N)


def _basis(D):
    U, S, _ = np.linalg.svd(D, full_matrices=False)
    return U[:, S > 1e-8 * S[0]]


def nonconstant_columns(D):
    """Mask of design columns kept in a fold: the intercept (column 0) and columns that vary in the training rows."""
    m = D.std(axis=0) > 0
    m[0] = True
    return m


def ols_predict(Dtr, ytr, Dte):
    beta, *_ = np.linalg.lstsq(Dtr, ytr, rcond=None)
    return Dte @ beta


def standardize(Xtr, Xte):
    mu, sd = Xtr.mean(0), Xtr.std(0)
    keep = sd > 1e-8
    return (Xtr[:, keep] - mu[keep]) / sd[keep], (Xte[:, keep] - mu[keep]) / sd[keep], keep


def ridge_fwl(Dtr, Xs, ytr, Dte, Xs_te, lams, parts=False):
    """Ridge on X with the design D unpenalised, computed by Frisch-Waugh (identical to the joint solve).

    Returns predictions for Dte/Xs_te with one column per lambda; with parts=True also the D part and the
    expression part (Xs_te @ gamma) separately.
    """
    lams = np.atleast_1d(np.asarray(lams, float))
    Q = _basis(Dtr)
    Xt = Xs - Q @ (Q.T @ Xs)
    yt = ytr - Q @ (Q.T @ ytr)
    ev, U = np.linalg.eigh(Xt @ Xt.T)
    ev = np.maximum(ev, 0.0)
    a = U.T @ yt
    Gam = Xt.T @ (U @ (a[:, None] / (ev[:, None] + lams[None, :])))
    R = ytr[:, None] - Xs @ Gam
    Beta, *_ = np.linalg.lstsq(Dtr, R, rcond=None)
    d_part, x_part = Dte @ Beta, Xs_te @ Gam
    if parts:
        return d_part + x_part, d_part, x_part
    return d_part + x_part


def select_lambda(Dtr, Xtr, ytr, strata_tr, groups_tr, ids_tr, lams, rng, k_in=C.N_INNER_FOLDS):
    """Index of the lambda with the smallest pooled inner-CV squared error (ties: smallest lambda).

    The inner folds are stratified and grouped like the outer ones; each inner fold re-standardises and drops
    inner-constant columns, so nothing from an inner test fold reaches its own fit.
    """
    fold = stratified_group_folds(strata_tr, groups_tr, ids_tr, rng, k_in)
    sse = np.zeros(len(lams))
    for f in range(k_in):
        te, tr = fold == f, fold != f
        if not te.any() or not tr.any():
            raise ValueError("empty inner fold")
        Dt = Dtr[tr]
        mk = nonconstant_columns(Dt)
        Xs, Xs_te, _ = standardize(Xtr[tr], Xtr[te])
        pred = ridge_fwl(Dt[:, mk], Xs, ytr[tr], Dtr[te][:, mk], Xs_te, lams)
        sse += ((ytr[te][:, None] - pred) ** 2).sum(0)
    return int(np.argmin(sse))


def cv_repeat(y, mpas, D0, X, strata, groups, ids, seed, models=MODELS, k=C.N_FOLDS, keep_preds=False):
    """One repeat of the outer CV. Returns dict(fold, e2{model}, sst, lam_idx, p_eff, pred{model})."""
    need_x = "B1" in models or "B1M" in models
    need_m = "B0M" in models or "B1M" in models
    if need_x and X is None:
        raise ValueError("B1 requires the expression matrix")
    if need_m and mpas is None:
        raise ValueError("MPAS models require the MPAS vector")
    n = len(y)
    rng = np.random.default_rng(seed)
    fold = stratified_group_folds(strata, groups, ids, rng, k)
    e2 = {m: np.zeros(n) for m in models}
    pred = {m: np.zeros(n) for m in models}
    sst = np.zeros(n)
    lam_idx, p_eff = [], []
    for f in range(k):
        te, tr = fold == f, fold != f
        sst[te] = (y[te] - y[tr].mean()) ** 2
        mk = nonconstant_columns(D0[tr])
        Dtr, Dte = D0[tr][:, mk], D0[te][:, mk]
        DMtr = np.column_stack([Dtr, mpas[tr]]) if need_m else None
        DMte = np.column_stack([Dte, mpas[te]]) if need_m else None
        out = {}
        if "B0" in models:
            out["B0"] = ols_predict(Dtr, y[tr], Dte)
        if "B0M" in models:
            out["B0M"] = ols_predict(DMtr, y[tr], DMte)
        if need_x:
            keep = X[tr].std(0) > 1e-8
            Xtr, Xte = X[tr][:, keep], X[te][:, keep]
            p_eff.append(int(keep.sum()))
            lams = lambda_grid(p_eff[-1])
            inner = np.random.default_rng(seed_from_string(C.SEED_CV_INNER.format(outer_seed=seed, fold=f)))
            li = select_lambda(Dtr, Xtr, y[tr], strata[tr], groups[tr], ids[tr], lams, inner)
            lam_idx.append(li)
            Xs, Xs_te, _ = standardize(Xtr, Xte)
            if "B1" in models:
                out["B1"] = ridge_fwl(Dtr, Xs, y[tr], Dte, Xs_te, lams[li:li + 1])[:, 0]
            if "B1M" in models:
                out["B1M"] = ridge_fwl(DMtr, Xs, y[tr], DMte, Xs_te, lams[li:li + 1])[:, 0]
            del Xtr, Xte, Xs, Xs_te
        for m in models:
            e2[m][te] = (y[te] - out[m]) ** 2
            pred[m][te] = out[m]
    res = dict(fold=fold, e2=e2, sst=sst, lam_idx=lam_idx, p_eff=p_eff)
    if keep_preds:
        res["pred"] = pred
    return res


def fit_b1_full(y, D0, X, strata, groups, ids, seed_string=C.SEED_P2_FIT):
    """Primary B1 fitted on all lines (used by P2): returns (y_hat, expression_component, lambda_index).

    lambda is chosen by the same inner procedure on all lines, with a seed derived from `seed_string`.
    """
    mk = nonconstant_columns(D0)
    D = D0[:, mk]
    keep = X.std(0) > 1e-8
    Xk = X[:, keep]
    lams = lambda_grid(int(keep.sum()))
    inner = np.random.default_rng(seed_from_string(seed_string))
    li = select_lambda(D, Xk, y, strata, groups, ids, lams, inner)
    mu, sd = Xk.mean(0), Xk.std(0)
    Xs = (Xk - mu) / sd
    pred, _, xpart = ridge_fwl(D, Xs, y, D, Xs, lams[li:li + 1], parts=True)
    return pred[:, 0], xpart[:, 0], li
