"""Synthetic data for tests and benchmarks (no real values; only the sample sizes and counts of the Phase 1 audit)."""
import numpy as np

from .eligibility import EXPECTED_LINEAGE_COUNTS as LIN_SIZES, EXPECTED_MUTATION_COUNTS as MUT_COUNTS

PAIR_LINEAGES = ["Skin", "Skin", "Ovary/Fallopian Tube", "Bladder/Urinary Tract", "Bowel", "Uterus",
                 "Myeloid", "Bone", "Pancreas", "CNS/Brain", "Other_small"]


def _resid(M, A):
    U, S, _ = np.linalg.svd(A, full_matrices=False)
    U = U[:, S > 1e-8 * S[0]]
    return M - U @ (U.T @ M)


def make_structure(seed=0, scale=1.0):
    """Lineage labels, group ids, ModelIDs and B0 design with the real counts (scale<1 shrinks lineages for speed)."""
    rng = np.random.default_rng(seed)
    sizes = {k: max(int(round(v * scale)), 4) for k, v in LIN_SIZES.items()}
    names = list(sizes)
    lab = np.concatenate([np.full(c, i) for i, c in enumerate(sizes.values())])
    n = lab.size
    grp = np.arange(n)
    used = set()
    for ln in PAIR_LINEAGES:
        idx = [i for i in np.where(lab == names.index(ln))[0] if i not in used]
        a, b = rng.choice(idx, 2, replace=False)
        grp[b] = grp[a]
        used.update([a, b])
    muts = {}
    for k, c in MUT_COUNTS.items():
        v = np.zeros(n)
        v[rng.choice(n, max(int(round(c * scale)), 2), replace=False)] = 1.0
        muts[k] = v
    ids = np.array(["ACH-%06d" % (i + 1) for i in range(n)], dtype=object)
    lineage = np.array([names[i] for i in lab], dtype=object)
    groups = np.array(["P:%d" % g for g in grp], dtype=object)
    D0 = np.column_stack([np.ones(n), np.eye(len(names))[lab][:, 1:]] + list(muts.values()))
    return dict(lineage=lineage, groups=groups, ids=ids, D0=D0, muts=muts, strata=lineage, lab=lab, grp=grp)


def gen_data(st, rng, r2b0=0.4, delta_b1=0.0, vE=0.10, rho=0.0, pair_rho=0.5, p=300, K=10, share1=0.5, lin_share=0.53):
    """Outcome = B0 signal + expression signal + MPAS-specific signal + noise (as in the Phase 1 generator).
    Returns y, mpas (x), X. delta_b1 is the variance share of the MPAS-specific part."""
    lab, grp, D0 = st["lab"], st["grp"], st["D0"]
    n, L = lab.size, lab.max() + 1
    onehot = np.eye(L)[lab]
    zlin = rng.normal(size=L)[lab]
    zlin = (zlin - zlin.mean()) / zlin.std()
    r = _resid(rng.normal(size=n)[:, None], onehot)[:, 0]
    r /= r.std()
    x = np.sqrt(lin_share) * zlin + np.sqrt(1 - lin_share) * r
    xres = _resid(x[:, None], D0)[:, 0]
    xres /= xres.std()
    u = rng.normal(size=n)
    f1 = rho * xres + np.sqrt(1 - rho ** 2) * u
    w = np.sqrt(1 - rho ** 2) * xres - rho * u
    F = rng.normal(size=(n, K))
    F[:, 0] = f1
    W = rng.normal(size=(K, p)) / np.sqrt(K)
    X = np.sqrt(0.6) * (F @ W) + np.sqrt(0.4) * rng.normal(size=(n, p))
    s0 = D0[:, 1:] @ rng.normal(size=D0.shape[1] - 1)
    s0 = (s0 - s0.mean()) / s0.std() * np.sqrt(r2b0)
    c = np.full(K, np.sqrt(vE * (1 - share1) / (K - 1)))
    c[0] = np.sqrt(vE * share1)
    var_eps = 1 - r2b0 - vE - delta_b1
    assert var_eps > 0.05
    cnt = np.bincount(grp, minlength=n)
    g = rng.normal(size=n)[grp]
    z = rng.normal(size=n)
    eps = np.sqrt(var_eps) * np.where(cnt[grp] > 1, np.sqrt(pair_rho) * g + np.sqrt(1 - pair_rho) * z, z)
    y = s0 + F @ c + np.sqrt(delta_b1) * w + eps
    return y, x, X
