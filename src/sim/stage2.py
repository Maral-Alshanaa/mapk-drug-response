import os, time, csv, hashlib
import numpy as np
import powersim as P

FIELDS2 = ["key", "r2b0", "delta_b1", "vE", "rho", "sim", "b0_pt", "b0_lo", "b0_hi", "b1_pt",
           "b1_lo", "b1_hi", "oracle_b0", "oracle_b1", "p", "repeats", "B", "seconds"]


def _run_ci(y, x, X, D0, lab, grp, rng, lams, repeats, B):
    n = len(y)
    d0 = np.zeros(n); d1 = np.zeros(n); sst = np.zeros(n)
    for _ in range(repeats):
        e2, s, _li = P.cv_repeat(y, x, X, D0, lab, grp, rng, lams)
        d0 += (e2["B0"] - e2["B0M"]) / repeats
        d1 += (e2["B1"] - e2["B1M"]) / repeats
        sst += s / repeats
    ug, gi = np.unique(grp, return_inverse=True)
    cnt = rng.multinomial(len(ug), np.full(len(ug), 1 / len(ug)), size=B)
    w = cnt[:, gi].astype(float)
    out = {}
    for name, d in (("B0", d0), ("B1", d1)):
        pt = d.sum() / sst.sum()
        bs = (w @ d) / (w @ sst)
        out[name] = (pt, np.percentile(bs, 2.5), np.percentile(bs, 97.5))
    return out


def _task(cell, sim, p, repeats, B):
    r2b0, delta, vE, rho = cell
    seed = int(hashlib.sha256(f"stage1|{cell}|{sim}".encode()).hexdigest()[:8], 16)
    struct = P.build_structure(0)
    lab, grp, D0 = struct
    rng = np.random.default_rng(seed)
    t0 = time.perf_counter()
    y, x, X, orc = P.gen_data(struct, rng, r2b0, delta, vE, rho, p=p)
    out = _run_ci(y, x, X, D0, lab, grp, rng, np.logspace(1, 5, 8), repeats, B)
    return dict(key=f"{r2b0}|{delta}|{vE}|{rho}|{sim}", r2b0=r2b0, delta_b1=delta, vE=vE, rho=rho,
                sim=sim, b0_pt=out["B0"][0], b0_lo=out["B0"][1], b0_hi=out["B0"][2],
                b1_pt=out["B1"][0], b1_lo=out["B1"][1], b1_hi=out["B1"][2],
                oracle_b0=orc["delta_b0"], oracle_b1=orc["delta_b1"],
                p=p, repeats=repeats, B=B, seconds=time.perf_counter() - t0)


def run(cells, n_sims, path, p=500, repeats=3, B=2000, max_minutes=60, workers=1):
    done = set()
    if os.path.exists(path):
        with open(path) as f:
            done = {r["key"] for r in csv.DictReader(f)}
    else:
        with open(path, "w", newline="") as f:
            csv.DictWriter(f, FIELDS2).writeheader()
    pending = [(c, s) for s in range(n_sims) for c in cells
               if f"{c[0]}|{c[1]}|{c[2]}|{c[3]}|{s}" not in done]
    print(f"done: {len(done)} | pending: {len(pending)}")
    chunk = max(1, workers)
    t_start = time.perf_counter()
    i = 0
    while i < len(pending) and (time.perf_counter() - t_start) / 60 < max_minutes:
        batch = pending[i:i + chunk]
        if workers > 1:
            from joblib import Parallel, delayed
            rows = Parallel(n_jobs=workers)(delayed(_task)(c, s, p, repeats, B) for c, s in batch)
        else:
            rows = [_task(c, s, p, repeats, B) for c, s in batch]
        with open(path, "a", newline="") as f:
            w = csv.DictWriter(f, FIELDS2)
            for r in rows:
                w.writerow(r)
        i += len(batch)
        if (i // chunk) % 20 == 0:
            print(f"{i}/{len(pending)} | elapsed {(time.perf_counter() - t_start) / 60:.1f} min")
    print("stopped at", i, "of", len(pending), "pending")


def coverage(path):
    import pandas as pd
    d = pd.read_csv(path)
    d["cov_b0"] = (d.b0_lo <= d.oracle_b0) & (d.oracle_b0 <= d.b0_hi)
    d["cov_b1"] = (d.b1_lo <= d.oracle_b1) & (d.oracle_b1 <= d.b1_hi)
    d["width_b0"] = d.b0_hi - d.b0_lo
    d["width_b1"] = d.b1_hi - d.b1_lo
    return d
