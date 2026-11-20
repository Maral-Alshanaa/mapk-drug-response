import time
import numpy as np

LIN_SIZES = {
    "Lung": 105, "Lymphoid": 61, "Esophagus/Stomach": 48, "CNS/Brain": 47, "Skin": 40,
    "Pancreas": 36, "Bowel": 35, "Ovary/Fallopian Tube": 31, "Myeloid": 31,
    "Head and Neck": 27, "Kidney": 24, "Bone": 23, "Breast": 23,
    "Bladder/Urinary Tract": 22, "Uterus": 22, "Liver": 20, "Soft Tissue": 19,
    "Peripheral Nervous System": 13, "Other_small": 26,
}
PAIR_LINEAGES = ["Skin", "Skin", "Ovary/Fallopian Tube", "Bladder/Urinary Tract", "Bowel",
                 "Uterus", "Myeloid", "Bone", "Pancreas", "CNS/Brain", "Other_small"]
MUT_COUNTS = {"BRAF": 56, "NRAS": 41, "KRAS": 119, "HRAS": 10, "NF1": 45}
assert sum(LIN_SIZES.values()) == 653 and len(PAIR_LINEAGES) == 11


def build_structure(seed=0):
    rng = np.random.default_rng(seed)
    names = list(LIN_SIZES)
    lab = np.concatenate([np.full(c, i) for i, c in enumerate(LIN_SIZES.values())])
    n = lab.size
    grp = np.arange(n)
    used = set()
    for ln in PAIR_LINEAGES:
        idx = [i for i in np.where(lab == names.index(ln))[0] if i not in used]
        a, b = rng.choice(idx, 2, replace=False)
        grp[b] = grp[a]
        used.update([a, b])
    muts = np.zeros((n, len(MUT_COUNTS)))
    for j, c in enumerate(MUT_COUNTS.values()):
        muts[rng.choice(n, c, replace=False), j] = 1.0
    D0 = np.column_stack([np.ones(n), np.eye(len(names))[lab][:, 1:], muts])
    return lab, grp, D0


def _resid(M, A):
    U, S, _ = np.linalg.svd(A, full_matrices=False)
    U = U[:, S > 1e-8 * S[0]]
    return M - U @ (U.T @ M)


def gen_data(struct, rng, r2b0, delta_b1, vE, rho, pair_rho=0.5, p=1000, K=10,
             share1=0.5, lin_share=0.53):
    lab, grp, D0 = struct
    n = lab.size
    L = lab.max() + 1
    onehot = np.eye(L)[lab]
    zlin = rng.normal(size=L)[lab]
    zlin = (zlin - zlin.mean()) / zlin.std()
    r = rng.normal(size=n)
    r = _resid(r[:, None], onehot)[:, 0]
    r = r / r.std()
    x = np.sqrt(lin_share) * zlin + np.sqrt(1 - lin_share) * r
    xres = _resid(x[:, None], D0)[:, 0]
    xres = xres / xres.std()
    u = rng.normal(size=n)
    f1 = rho * xres + np.sqrt(1 - rho ** 2) * u
    w = np.sqrt(1 - rho ** 2) * xres - rho * u
    F = rng.normal(size=(n, K))
    F[:, 0] = f1
    W = rng.normal(size=(K, p)) / np.sqrt(K)
    X = np.sqrt(0.6) * (F @ W) + np.sqrt(0.4) * rng.normal(size=(n, p))
    theta = rng.normal(size=D0.shape[1] - 1)
    s0 = D0[:, 1:] @ theta
    s0 = (s0 - s0.mean()) / s0.std() * np.sqrt(r2b0)
    c = np.full(K, np.sqrt(vE * (1 - share1) / (K - 1)))
    c[0] = np.sqrt(vE * share1)
    sE = F @ c
    bw = np.sqrt(delta_b1)
    sM = bw * w
    var_eps = 1 - r2b0 - vE - delta_b1
    assert var_eps > 0.05, "noise variance too small for this cell"
    cnt = np.bincount(grp, minlength=n)
    is_pair = cnt[grp] > 1
    g = rng.normal(size=n)[grp]
    z = rng.normal(size=n)
    eps = np.sqrt(var_eps) * np.where(is_pair, np.sqrt(pair_rho) * g + np.sqrt(1 - pair_rho) * z, z)
    y = s0 + sE + sM + eps
    oracle_b0 = (rho * c[0] + np.sqrt(1 - rho ** 2) * bw) ** 2
    return y, x, X, dict(delta_b1=delta_b1, delta_b0=oracle_b0)


def make_folds(lab, grp, rng, k=5):
    units = {}
    for i, g in enumerate(grp):
        units.setdefault(g, []).append(i)
    by_lin = {}
    for g, mem in units.items():
        by_lin.setdefault(lab[mem[0]], []).append(g)
    fold = np.empty(len(lab), int)
    ctr = int(rng.integers(k))
    for l in sorted(by_lin):
        gs = by_lin[l]
        rng.shuffle(gs)
        for g in gs:
            fold[units[g]] = ctr % k
            ctr += 1
    return fold


def _basis(D):
    U, S, _ = np.linalg.svd(D, full_matrices=False)
    return U[:, S > 1e-8 * S[0]]


def _std(Xtr, Xte):
    mu, sd = Xtr.mean(0), Xtr.std(0)
    keep = sd > 1e-8
    return (Xtr[:, keep] - mu[keep]) / sd[keep], (Xte[:, keep] - mu[keep]) / sd[keep]


def ridge_fwl(Dtr, Xs, ytr, Dte, Xs_te, lams):
    Q = _basis(Dtr)
    Xt = Xs - Q @ (Q.T @ Xs)
    yt = ytr - Q @ (Q.T @ ytr)
    ev, U = np.linalg.eigh(Xt @ Xt.T)
    ev = np.maximum(ev, 0)
    a = U.T @ yt
    Gam = Xt.T @ (U @ (a[:, None] / (ev[:, None] + lams[None, :])))
    R = ytr[:, None] - Xs @ Gam
    Beta = np.linalg.pinv(Dtr) @ R
    return Dte @ Beta + Xs_te @ Gam


def ols_pred(Dtr, ytr, Dte):
    beta, *_ = np.linalg.lstsq(Dtr, ytr, rcond=None)
    return Dte @ beta


def select_lambda(Dtr, Xs, ytr, lab_tr, grp_tr, rng, lams, k_in=5):
    fold = make_folds(lab_tr, grp_tr, rng, k_in)
    sse = np.zeros(len(lams))
    for f in range(k_in):
        te, tr = fold == f, fold != f
        pred = ridge_fwl(Dtr[tr], Xs[tr], ytr[tr], Dtr[te], Xs[te], lams)
        sse += ((ytr[te][:, None] - pred) ** 2).sum(0)
    return int(np.argmin(sse))


def cv_repeat(y, x, X, D0, lab, grp, rng, lams, k=5):
    n = len(y)
    fold = make_folds(lab, grp, rng, k)
    e2 = {m: np.zeros(n) for m in ("B0", "B0M", "B1", "B1M")}
    sst = np.zeros(n)
    lam_idx = []
    for f in range(k):
        te, tr = fold == f, fold != f
        sst[te] = (y[te] - y[tr].mean()) ** 2
        Dtr, Dte = D0[tr], D0[te]
        DMtr, DMte = np.column_stack([Dtr, x[tr]]), np.column_stack([Dte, x[te]])
        e2["B0"][te] = (y[te] - ols_pred(Dtr, y[tr], Dte)) ** 2
        e2["B0M"][te] = (y[te] - ols_pred(DMtr, y[tr], DMte)) ** 2
        Xs, Xs_te = _std(X[tr], X[te])
        li = select_lambda(Dtr, Xs, y[tr], lab[tr], grp[tr], rng, lams)
        lam_idx.append(li)
        lam = lams[li:li + 1]
        e2["B1"][te] = (y[te] - ridge_fwl(Dtr, Xs, y[tr], Dte, Xs_te, lam)[:, 0]) ** 2
        e2["B1M"][te] = (y[te] - ridge_fwl(DMtr, Xs, y[tr], DMte, Xs_te, lam)[:, 0]) ** 2
    return e2, sst, lam_idx


def run_dataset(y, x, X, D0, lab, grp, rng, lams, repeats=10, B=2000):
    n = len(y)
    d0 = np.zeros(n); d1 = np.zeros(n); sst = np.zeros(n); lam_all = []
    for _ in range(repeats):
        e2, s, li = cv_repeat(y, x, X, D0, lab, grp, rng, lams)
        d0 += (e2["B0"] - e2["B0M"]) / repeats
        d1 += (e2["B1"] - e2["B1M"]) / repeats
        sst += s / repeats
        lam_all += li
    ug, gi = np.unique(grp, return_inverse=True)
    cnt = rng.multinomial(len(ug), np.full(len(ug), 1 / len(ug)), size=B)
    w = cnt[:, gi].astype(float)
    out = {}
    for name, d in (("B0", d0), ("B1", d1)):
        pt = d.sum() / sst.sum()
        bs = (w @ d) / (w @ sst)
        out[name] = (pt, np.percentile(bs, 2.5))
    return out, lam_all


def benchmark(seed=1, repeats=10, B=2000, p=1000, r2b0=0.5, delta=0.02, vE=0.10, rho=0.5):
    lams = np.logspace(1, 5, 8)
    struct = build_structure(0)
    rng = np.random.default_rng(seed)
    t0 = time.perf_counter()
    y, x, X, orc = gen_data(struct, rng, r2b0, delta, vE, rho, p=p)
    t1 = time.perf_counter()
    lab, grp, D0 = struct
    res, lam_all = run_dataset(y, x, X, D0, lab, grp, rng, lams, repeats, B)
    t2 = time.perf_counter()
    return dict(gen_s=t1 - t0, run_s=t2 - t1, res=res, oracle=orc,
                lam_idx_counts=np.bincount(lam_all, minlength=len(lams)).tolist())
