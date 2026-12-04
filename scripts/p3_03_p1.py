"""P1 (ADR-006): sign of Spearman(MPAS, AUC) in selumetinib, cobimetinib, AS-703026. Flag only, never a stop."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p3_lib as Z
from p3_lib import C, L
from mapk import controls as K
import numpy as np, pandas as pd

ID = "p1-mek-spearman"


def main(cfg):
    rf = __import__("json").load(open(os.path.join(cfg["out_dir"], "p3-responsefree.report.json")))
    if not rf["responsefree"]["all_ok"]:
        raise Z.ScriptError("response-free checks did not pass")
    bids = {n: rf["responsefree"]["notes"]["p1_compounds"][n]["broad_ids"][0] for n in Z.P1_NAMES}

    def run(ctx):
        w = Z.load_world(cfg)
        res = {}
        for n, b in bids.items():
            rows = L.read_curve_rows(Z.P(cfg, "CURVE"), C.SCREEN_ID, b, allow_response=True)
            inp = Z.build_compound(w, rows, with_x=False)
            y = Z.finite_y_or_raise(inp)
            rho = float(pd.Series(inp["mpas"]).corr(pd.Series(y), method="spearman"))
            res[n] = dict(broad_id=b, n=inp["n"], spearman=rho)
        flag = K.p1_flag({n: v["spearman"] for n, v in res.items()})
        return dict(per_drug=res, gate=flag, n_negative=sum(v["spearman"] < 0 for v in res.values()))
    return Z.guarded(cfg, ID, "scripts/p3_03_p1.py", run, Z.ALL_FIVE)
