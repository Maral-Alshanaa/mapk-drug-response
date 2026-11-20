import os, time, csv, hashlib, itertools
import numpy as np
import powersim as P

FIELDS = ["key", "r2b0", "delta_b1", "vE", "rho", "sim", "b0_pt", "b0_lo", "b1_pt", "b1_lo",
          "oracle_b0", "oracle_b1", "p", "repeats", "B", "seconds"]


def _task(cell, sim, p, repeats, B):
    r2b0, delta, vE, rho = cell
    seed = int(hashlib.sha256(f"stage1|{cell}|{sim}".encode()).hexdigest()[:8], 16)
    struct = P.build_structure(0)
    lab, grp, D0 = struct
    rng = np.random.default_rng(seed)
    t0 = time.perf_counter()
    y, x, X, orc = P.gen_data(struct, rng, r2b0, delta, vE, rho, p=p)
    out, _ = P.run_dataset(y, x, X, D0, lab, grp, rng, np.logspace(1, 5, 8), repeats, B)
    return dict(key=f"{r2b0}|{delta}|{vE}|{rho}|{sim}", r2b0=r2b0, delta_b1=delta, vE=vE, rho=rho,
                sim=sim, b0_pt=out["B0"][0], b0_lo=out["B0"][1], b1_pt=out["B1"][0],
                b1_lo=out["B1"][1], oracle_b0=orc["delta_b0"], oracle_b1=orc["delta_b1"],
                p=p, repeats=repeats, B=B, seconds=time.perf_counter() - t0)


def run(cells, n_sims, path, p=500, repeats=3, B=2000, max_minutes=60, workers=1, chunk=None):
    done = set()
    if os.path.exists(path):
        with open(path) as f:
            done = {r["key"] for r in csv.DictReader(f)}
    else:
        with open(path, "w", newline="") as f:
            csv.DictWriter(f, FIELDS).writeheader()
    pending = [(c, s) for s in range(n_sims) for c in cells
               if f"{c[0]}|{c[1]}|{c[2]}|{c[3]}|{s}" not in done]
    print(f"done: {len(done)} | pending: {len(pending)}")
    chunk = chunk or max(1, workers)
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
            w = csv.DictWriter(f, FIELDS)
            for r in rows:
                w.writerow(r)
        i += len(batch)
        if (i // chunk) % 10 == 0:
            print(f"{i}/{len(pending)} | elapsed {(time.perf_counter() - t_start) / 60:.1f} min")
    print("stopped at", i, "of", len(pending), "pending")


def summarize(path, deltas=(0.005, 0.01, 0.02)):
    import pandas as pd
    d = pd.read_csv(path)
    rows = []
    for (r2, vE, rho, db1), g in d.groupby(["r2b0", "vE", "rho", "delta_b1"]):
        for dl in deltas:
            s0 = (g.b0_pt >= dl) & (g.b0_lo > 0)
            s1 = (g.b1_pt >= dl) & (g.b1_lo > 0)
            sj = s0 & s1
            n = len(g)
            rows.append(dict(r2b0=r2, vE=vE, rho=rho, dB1=db1, dB0_oracle=round(g.oracle_b0.iloc[0], 4),
                             delta=dl, n=n, pow_B0=s0.mean(), pow_B1=s1.mean(), pow_joint=sj.mean(),
                             mc_se_joint=np.sqrt(max(sj.mean() * (1 - sj.mean()), 1e-9) / n)))
    return pd.DataFrame(rows).round(3)
