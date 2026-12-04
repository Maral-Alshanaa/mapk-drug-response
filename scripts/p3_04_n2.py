"""N2 (ADR-006): variance floor, class-first draw, seven compounds through the primary pipeline; gate on positives."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p3_lib as Z
from p3_lib import C, L
from mapk import controls as K
from mapk.hashing import seed_from_string
from mapk.pipeline import run_pipeline
import numpy as np

ID = "n2-negative-controls"


def main(cfg):
    Z.load_result(cfg, "p1-mek-spearman")                    # P1 done (flag only)
    import json
    if not json.load(open(os.path.join(cfg["out_dir"], "p3-responsefree.report.json")))["responsefree"]["all_ok"]:
        raise Z.ScriptError("response-free checks did not pass")

    def run(ctx):
        meta = Z.read_compound_meta(cfg)
        order = K.n2_order(meta)
        pool_ids = [b for _, ids in order for b in ids]
        big = list(meta.loc[meta["n_lines"] >= C.N2_MIN_LINES, "broad_id"])
        auc = Z.read_auc_by_compound(cfg, big)
        sd = {b: float(np.std(v, ddof=1)) for b, v in auc.items() if len(v) > 1}
        chosen, floor = K.apply_variance_floor(order, {b: sd[b] for b in pool_ids}, all_sds=[sd[b] for b in big if b in sd])
        w = Z.load_world(cfg)
        per = {}
        for b in chosen:
            rows = L.read_curve_rows(Z.P(cfg, "CURVE"), C.SCREEN_ID, b, allow_response=True)
            inp = Z.build_compound(w, rows)
            y = Z.finite_y_or_raise(inp)
            r = run_pipeline(y, inp["mpas"], inp["D0"], inp["X"], inp["strata"], inp["groups"], inp["ids"],
                             boot_seed=seed_from_string(C.SEED_BOOT.format(analysis_id="n2-" + b)))
            per[b] = dict(n=inp["n"], B0=r["B0"], B1=r["B1"], positive=bool(r["B0"]["cls"] == "S" and r["B1"]["cls"] == "S"),
                          lambda_edge_share=r.get("lambda_edge_share"), mut_counts=inp["mut_counts"], sd_auc=sd[b])
        npos = sum(v["positive"] for v in per.values())
        return dict(variance_floor=floor, chosen=chosen, drawn_before_floor=[ids[0] for _, ids in order[:C.N2_SIZE]],
                    per_compound=per, n_positive=npos, gate=K.gate_n2(npos))
    return Z.guarded(cfg, ID, "scripts/p3_04_n2.py", run, Z.ALL_FIVE)
