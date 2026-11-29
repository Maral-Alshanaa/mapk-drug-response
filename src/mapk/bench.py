"""Memory and time benchmark on SYNTHETIC arrays of the real shape (no real data, no response values).

python -m mapk.bench --n 653 --p 19200 --repeats 1 --boot 200
Reports peak RSS (MB), seconds per repeat, and extrapolations (labelled as such) for the controls.
"""
import argparse
import resource
import time

import numpy as np

from . import constants as C
from .pipeline import run_pipeline
from .synth import gen_data, make_structure


def rss_mb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-scale", type=float, default=1.0)
    ap.add_argument("--p", type=int, default=19200)
    ap.add_argument("--repeats", type=int, default=1)
    ap.add_argument("--boot", type=int, default=200)
    a = ap.parse_args(argv)
    st = make_structure(0, a.n_scale)
    rng = np.random.default_rng(0)
    t0 = time.time()
    y, x, X = gen_data(st, rng, p=a.p, delta_b1=0.02)
    print("generated n=%d p=%d in %.1fs, RSS %.0f MB" % (len(y), X.shape[1], time.time() - t0, rss_mb()))
    t0 = time.time()
    res = run_pipeline(y, x, st["D0"], X, st["strata"], st["groups"], st["ids"],
                       seeds=[1000 + i for i in range(a.repeats)], boot_B=max(a.boot, C.BOOT_B_MIN))
    dt = time.time() - t0
    per = dt / a.repeats
    print("pipeline: %.1fs total, %.1fs per repeat, peak RSS %.0f MB" % (dt, per, rss_mb()))
    print("lambda edge share (synthetic): %.2f" % res["lambda_edge_share"])
    full = per * C.N_REPEATS
    print("[extrapolation on this machine] one full analysis (10 repeats): %.0f s (%.1f min)" % (full, full / 60))
    print("[extrapolation] P2, %d replicates: %.1f h" % (C.P2_REPLICATES, full * C.P2_REPLICATES / 3600))
    print("[extrapolation] N2 (7 compounds) + P1 + N1 B1-only runs: ~%.1f min" % (full * 10 / 60))


if __name__ == "__main__":
    main()
