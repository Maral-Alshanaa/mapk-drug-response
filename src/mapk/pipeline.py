"""Primary pipeline on arrays: repeated grouped CV, pooled out-of-fold R2, delta-R2 with grouped bootstrap."""
import numpy as np

from . import constants as C
from .hashing import cv_seeds, seed_from_string
from .inference import classify_estimator, edge_share, grouped_bootstrap
from .models import MODELS, cv_repeat


def run_pipeline(y, mpas, D0, X, strata, groups, ids, *, models=MODELS, seeds=None, boot_B=C.BOOT_B,
                 boot_seed=None, keep_preds_repeat0=False):
    """Returns a JSON-friendly dict. `seeds` default to the ten preregistered CV seeds.

    Point estimate = sum_i mean_r(e2_base - e2_mpas) / sum_i mean_r(sst) (ratio of repeat-averaged quantities,
    ADR-004); the arithmetic mean of the per-repeat values is reported as a diagnostic only.
    """
    y = np.asarray(y, float)
    strata = np.asarray(strata, dtype=object)
    groups = np.asarray(groups, dtype=object)
    ids = np.asarray(ids, dtype=object)
    seeds = list(cv_seeds() if seeds is None else seeds)
    R, n = len(seeds), len(y)
    acc = {m: np.zeros(n) for m in models}
    sst = np.zeros(n)
    per_repeat = {"B0": [], "B1": []}
    lam_all, preds0 = [], None
    for ri, sd in enumerate(seeds):
        r = cv_repeat(y, mpas, D0, X, strata, groups, ids, sd, models=models, keep_preds=keep_preds_repeat0 and ri == 0)
        for m in models:
            acc[m] += r["e2"][m] / R
        sst += r["sst"] / R
        lam_all += r["lam_idx"]
        if keep_preds_repeat0 and ri == 0:
            preds0 = r["pred"]
        for est, b, mm in (("B0", "B0", "B0M"), ("B1", "B1", "B1M")):
            if b in models and mm in models:
                per_repeat[est].append(float((r["e2"][b] - r["e2"][mm]).sum() / r["sst"].sum()))
    out = {"n": int(n), "n_groups": int(len(set(groups))), "repeats": R, "models": list(models),
           "r2_oof": {m: float(1 - acc[m].sum() / sst.sum()) for m in models}}
    if boot_seed is None:
        boot_seed = seed_from_string(C.SEED_BOOT.format(analysis_id="default"))
    rng = np.random.default_rng(boot_seed)
    for est, b, mm in (("B0", "B0", "B0M"), ("B1", "B1", "B1M")):
        if b in models and mm in models:
            pt, lo, hi = grouped_bootstrap(acc[b] - acc[mm], sst, groups, boot_B, rng)
            out[est] = dict(point=pt, lower=lo, upper=hi, cls=classify_estimator(pt, lo),
                            mean_of_repeats=float(np.mean(per_repeat[est])))
    if lam_all:
        out["lambda_idx_counts"] = np.bincount(lam_all, minlength=C.LAMBDA_N).tolist()
        out["lambda_edge_share"] = edge_share(lam_all)
    if preds0 is not None:
        out["_preds_repeat0"] = preds0
    return out
