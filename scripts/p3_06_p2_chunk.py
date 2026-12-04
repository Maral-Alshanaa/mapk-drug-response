"""P2 chunk k (ADR-009): replicates 25(k-1)+1..25k. Prints no estimate, class or count (no interim look)."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p3_lib as Z
from p3_lib import C, L
from mapk import controls as K
from mapk.hashing import cv_seeds, seed_from_string
from mapk.pipeline import run_pipeline
import numpy as np

CHUNKS, PER = 8, 25


def chunk_id(k):
    return "p2-chunk-%02d" % k


def main(cfg, k):
    if k not in range(1, CHUNKS + 1):
        raise Z.ScriptError("chunk index out of range")
    Z.require_gate(cfg, "randsig-b0-1000", ("ok",))

    def run(ctx):
        w = Z.load_world(cfg)
        rows = L.read_curve_rows(Z.P(cfg, "CURVE"), C.SCREEN_ID, C.TRAMETINIB_BROAD_ID, allow_response=True)
        inp = Z.build_compound(w, rows)
        y = Z.finite_y_or_raise(inp)
        a = (inp["D0"], inp["X"], inp["strata"], inp["groups"], inp["ids"])
        r0 = run_pipeline(y, None, *a, models=("B1",), seeds=[cv_seeds()[0]], keep_preds_repeat0=True)
        base = K.p2_baseline(y, inp["mpas"], *a, r0["_preds_repeat0"]["B1"])
        c = float(np.sqrt(C.P2_SHARE * base["var_y"]) / np.std(base["mpas_resid"], ddof=1))
        summ = dict(sum_y_hat=float(base["y_hat"].sum()), ss_e_oof=float((base["e_oof"] ** 2).sum()),
                    ss_mpas_resid=float((base["mpas_resid"] ** 2).sum()), c=c, var_y=base["var_y"], n=inp["n"])
        reps = []
        for r in range(PER * (k - 1) + 1, PER * k + 1):
            ys = K.p2_response(base, inp["groups"], r)
            o = run_pipeline(ys, inp["mpas"], *a, seeds=K.p2_fold_seeds(r),
                             boot_seed=seed_from_string(C.SEED_BOOT.format(analysis_id="p2-rep-%03d" % r)))
            reps.append(dict(r=r, B0=o["B0"], B1=o["B1"], joint=bool(o["B0"]["cls"] == "S" and o["B1"]["cls"] == "S"),
                             lambda_edge_share=o.get("lambda_edge_share")))
        return dict(chunk=k, replicates=reps, baseline=summ)
    return Z.guarded(cfg, chunk_id(k), "scripts/p3_06_p2_chunk.py", run, Z.ALL_FIVE)
