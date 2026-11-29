"""Delta-R2 estimand, grouped bootstrap, success criterion, preconditions and the exhaustive outcome table.

Frozen order of the estimator classification (PREREG section 9):
  S: lower bound > 0 and estimate >= delta;  D: lower bound > 0 and estimate < delta;  N: lower bound <= 0.
Comparisons are exact float comparisons (no tolerance): estimate == delta is S, lower == 0 is N.
"""
import numpy as np

from . import constants as C


def grouped_bootstrap(d, sst, groups, B, rng):
    """Point estimate and percentile interval of sum(d)/sum(sst), resampling PatientID groups B times.

    d, sst are per-observation quantities already averaged over the CV repeats (ADR-004). Returns
    (point, lower 2.5%, upper 97.5%). B below the preregistered minimum is refused.
    """
    if B < C.BOOT_B_MIN:
        raise ValueError("bootstrap replicates below the preregistered minimum")
    d, sst = np.asarray(d, float), np.asarray(sst, float)
    ug, gi = np.unique(np.asarray(groups, dtype=object).astype(str), return_inverse=True)
    cnt = rng.multinomial(len(ug), np.full(len(ug), 1.0 / len(ug)), size=B)
    w = cnt[:, gi].astype(float)
    bs = (w @ d) / (w @ sst)
    pt = d.sum() / sst.sum()
    return float(pt), float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))


def classify_estimator(point, lower, delta=C.DELTA):
    if not (np.isfinite(point) and np.isfinite(lower)):
        raise ValueError("non-finite estimate or bound")
    if lower > 0:
        return "S" if point >= delta else "D"
    return "N"


OUTCOME_TABLE = {  # (B0 class, B1 class) -> text, verbatim from PREREG section 9 (checked by a test)
    ("S", "S"): "Claim supported",
    ("S", "D"): "Not supported: increment over B1 detectable but below δ",
    ("S", "N"): "Not supported: MPAS signal captured by the broader expression baseline",
    ("D", "S"): "B1-only success: not supported (the claim requires both); report both estimates",
    ("D", "D"): "Not supported: small increment over both baselines",
    ("D", "N"): "Not supported: MPAS adds a detectable but sub-threshold increment over B0, but no detectable increment over B1",
    ("N", "S"): "B1-only success: not supported (the claim requires both); report both estimates",
    ("N", "D"): "B1-only detectable increment: not supported; report both estimates",
    ("N", "N"): "No detectable added value (interpret with the disclosed power)",
}


def evaluate_preconditions(n_eff, n_eligible, resid_var_share, genes_ok, n_auc_nonmissing):
    """PREREG section 7. Stops (gene coverage, AUC coverage) take precedence; labels never stop the run.

    Integer arithmetic for the AUC coverage so that exactly 95% passes.
    """
    stops, labels = [], []
    if not genes_ok:
        stops.append("mpas_gene_coverage")
    if n_auc_nonmissing * 100 < C.AUC_COVERAGE_MIN_PERCENT * n_eligible:
        stops.append("auc_coverage")
    if n_eff < C.N_EFF_MIN:
        labels.append("n_eff<500")
    if resid_var_share < C.RESID_VAR_MIN:
        labels.append("not_informative")
    return dict(stop=bool(stops), stops=stops, labels=labels)


def classify_outcome(b0, b1, preconditions=None, p1_failed=False, n2_positive=0):
    """Outcome cell plus labels. claim_supported needs cell (S,S) and no n_eff<500 label; 'not_informative'
    is a label only (PREREG section 7). A precondition stop returns no cell."""
    pre = preconditions or dict(stop=False, stops=[], labels=[])
    if pre["stop"]:
        return dict(cell=None, text="STOP: " + ", ".join(pre["stops"]), claim_supported=False, labels=list(pre["labels"]), stop=True)
    labels = list(pre["labels"])
    if p1_failed:
        labels.append("P1_failed")
    if n2_positive == 1:
        labels.append("one_N2_positive")
    text = OUTCOME_TABLE[(b0, b1)]
    supported = (b0, b1) == ("S", "S") and "n_eff<500" not in labels
    return dict(cell=(b0, b1), text=text, claim_supported=supported, labels=labels, stop=False)


def edge_share(lam_idx, n_grid=C.LAMBDA_N):
    """Share of selected lambdas at either end of the grid (> 20% opens an ADR, ADR-004)."""
    a = np.asarray(lam_idx)
    return float(np.mean((a == 0) | (a == n_grid - 1))) if a.size else float("nan")
