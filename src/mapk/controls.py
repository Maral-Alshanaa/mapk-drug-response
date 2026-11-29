"""Control generators (ADR-006 and PREREG section 8). Tested on synthetic data only.

Nothing here reads real response data: the callers (Phase 3) pass arrays/frames.
"""
import re

import numpy as np
import pandas as pd

from . import constants as C
from .hashing import seed_from_string, sha256_bytes
from .mpas import signature_score  # noqa: F401  (re-exported: same formula as MPAS)
from .models import _basis, fit_b1_full

# ---------------------------------------------------------------- gates (ADR-006)

def gate_p2(recovery):
    return "stop" if recovery < C.P2_RECOVERY_MIN else "ok"


def gate_n2(n_positive):
    if n_positive >= C.N2_STOP_MIN:
        return "stop"
    return "flag_investigate" if n_positive == 1 else "ok"


def gate_randsig(fraction_meeting_b0):
    return "stop" if fraction_meeting_b0 > C.RANDSIG_STOP_FRACTION else "ok"


def p1_flag(spearman_by_drug):
    """P1: negative Spearman in at least 2 of the 3 named MEK inhibitors; failure is a flag, not a stop."""
    neg = sum(1 for v in spearman_by_drug.values() if v < 0)
    return "ok" if neg >= 2 else "flag_p1_failed"

# ---------------------------------------------------------------- N2 draw (ADR-006)

N2_EXCLUDE_PATTERNS = [
    r"EGFR", r"ERBB", r"HER2", r"MEK", r"MAP2K", r"\bRAF\b", r"\bERK\b", r"MAPK", r"\bRAS\b", r"KRAS", r"FGFR",
    r"VEGFR", r"PDGFR", r"\bKIT\b", r"FLT3", r"\bRET\b", r"\bMET\b", r"c-Met", r"IGF", r"\bJAK\b", r"\bSTAT\b",
    r"\bsrc\b", r"tyrosine kinase", r"PI3K", r"mTOR", r"\bAKT\b", r"\bCDK\b", r"\bCHK\b", r"\bPLK\b", r"aurora",
    r"tubulin", r"topoisomerase", r"\bDNA\b", r"folate", r"HDAC", r"HSP", r"proteasome", r"bromodomain",
    r"kinesin", r"WEE1", r"thymidylate", r"purine", r"dihydroorotate", r"inosine monophosphate", r"protein synthesis",
    r"nedd", r"phosphoribosyltransferase", r"oxidative stress", r"caspase", r"apoptosis stimulant",
    r"hypoxia inducible", r"radical formation",
]
N2_NAME_OVERRIDES = {"thiotepa": "alkylating agent"}  # ADR-006: Hub MOA field is wrong [to verify in Phase 3]


def _h(s):
    return sha256_bytes((C.SEED_NEGCTRL + s).encode("utf-8"))


def n2_order(compounds, moa_col="moa", id_col="broad_id", name_col="name", min_lines_col="n_lines"):
    """Deterministic class-first draw. `compounds`: DataFrame with broad_id, name, moa, n_lines (row counts only).

    Returns the ordered list of (moa class, [broad_id in draw order]); the first N2_SIZE classes' first
    compounds are N2, later ones are ordered backups. Pool: n_lines >= 400, non-missing MOA, no excluded pattern.
    """
    df = compounds.copy()
    df = df[df[min_lines_col] >= C.N2_MIN_LINES]
    df = df[df[moa_col].notna()].copy()
    pat = re.compile("|".join("(?:%s)" % p for p in N2_EXCLUDE_PATTERNS), re.IGNORECASE)
    ov = df[name_col].astype(str).str.lower().map(N2_NAME_OVERRIDES)
    df["moa_eff"] = ov.where(ov.notna(), df[moa_col])
    df = df[~df["moa_eff"].astype(str).map(lambda s: bool(pat.search(s)))]
    classes = sorted(set(df["moa_eff"]), key=lambda m: _h("class|" + m))
    return [(m, sorted(df.loc[df["moa_eff"] == m, id_col], key=lambda b: _h("cmpd|" + b))) for m in classes]


def n2_select(order, n=C.N2_SIZE):
    return [ids[0] for _, ids in order[:n]]


def apply_variance_floor(order, sd_by_id, n=C.N2_SIZE, q=C.VARIANCE_FLOOR_QUANTILE, all_sds=None):
    """Replace a drawn compound whose AUC sd is below the q-th percentile of `all_sds` by the next compound in its
    class, else by the next class in the order. Returns (selected ids, floor)."""
    floor = float(np.percentile(list(all_sds if all_sds is not None else sd_by_id.values()), q))
    chosen, used = [], set()
    for ci, (_, ids) in enumerate(order):
        if len(chosen) == n:
            break
        for b in ids:
            if sd_by_id[b] >= floor and b not in used:
                chosen.append(b)
                used.add(b)
                break
    return chosen, floor

# ---------------------------------------------------------------- matched random signatures

def matched_signatures(ref_mean, ref_sd, mpas_cols, excluded_cols, n_draws=C.RANDSIG_DRAWS):
    """Draw n_draws signatures of len(mpas_cols) distinct genes, one per MPAS gene, matched on the decile of mean
    expression and the tercile of sd (cut points over all genes with sd > 0 in the 2,130-line reference).
    Excluded: the MPAS genes and `excluded_cols`. Seeds from SEED_RANDSIG; an empty bin raises."""
    mean, sd = ref_mean[ref_sd > 0], ref_sd[ref_sd > 0]
    dec = np.digitize(mean, np.quantile(mean, np.linspace(0.1, 0.9, 9)))
    ter = np.digitize(sd, np.quantile(sd, [1 / 3, 2 / 3]))
    cell = pd.Series(list(zip(dec, ter)), index=mean.index)
    banned = set(mpas_cols) | set(excluded_cols)
    pool = {}
    for g, c in cell.items():
        if g not in banned:
            pool.setdefault(c, []).append(g)
    pool = {c: sorted(v) for c, v in pool.items()}
    draws = []
    for k in range(n_draws):
        rng = np.random.default_rng(seed_from_string(C.SEED_RANDSIG.format(k=k)))
        taken, sig = set(), []
        for m in mpas_cols:
            cands = [g for g in pool.get(cell[m], []) if g not in taken]
            if not cands:
                raise ValueError("empty matching bin for an MPAS gene")
            g = cands[int(rng.integers(len(cands)))]
            taken.add(g)
            sig.append(g)
        draws.append(sig)
    return draws

# ---------------------------------------------------------------- P2 spike-in (PREREG section 8)

def p2_baseline(y, mpas, D0, X, strata, groups, ids, oof_pred_b1_repeat0):
    """Steps 1-2: full-data B1 fit, out-of-fold residual of repeat 0, MPAS_resid.

    oof_pred_b1_repeat0: out-of-fold B1 predictions of repeat 0 (seed_0) from run_pipeline(keep_preds_repeat0=True).
    """
    y = np.asarray(y, float)
    y_hat, y_hat_E, _ = fit_b1_full(y, D0, X, strata, groups, ids)
    e = y - np.asarray(oof_pred_b1_repeat0, float)
    A = np.column_stack([D0, y_hat_E])
    Q = _basis(A)
    m = np.asarray(mpas, float)
    mres = m - Q @ (Q.T @ m)
    return dict(y_hat=y_hat, y_hat_E=y_hat_E, e_oof=e, mpas_resid=mres, var_y=float(np.var(y, ddof=1)))


def p2_response(base, groups, r, share=C.P2_SHARE):
    """Step 3: y*_r = y_hat + Rademacher-signed OOF residuals (one sign per PatientID group) + c * MPAS_resid,
    c = sqrt(share * Var(y)) / sd(MPAS_resid)."""
    groups = np.asarray(groups, dtype=object).astype(str)
    ug, gi = np.unique(groups, return_inverse=True)
    rng = np.random.default_rng(seed_from_string(C.SEED_P2_SIGNS.format(r=r)))
    signs = rng.integers(0, 2, size=len(ug)) * 2 - 1
    mres = base["mpas_resid"]
    c = np.sqrt(share * base["var_y"]) / np.std(mres, ddof=1)
    return base["y_hat"] + signs[gi] * base["e_oof"] + c * mres


def p2_fold_seeds(r, n_repeats=C.N_REPEATS):
    """Fold seeds of replicate r: repeat j uses seed_from_string('<SEED_P2>|rep|j') (ADR-008 choice)."""
    base = C.SEED_P2.format(r=r)
    return [seed_from_string("%s|rep|%d" % (base, j)) for j in range(n_repeats)]
