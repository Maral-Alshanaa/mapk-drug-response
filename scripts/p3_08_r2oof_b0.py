"""R2_oof(B0) for trametinib (ADR-005 disclosure), B0 models only: no MPAS term enters."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p3_lib as Z
from p3_lib import C, L
from mapk.pipeline import run_pipeline

ID = "r2oof-b0-trametinib"
POWER = {0.5: (0.78, 0.92), 0.3: (0.51, 0.66)}   # ADR-005: joint power at (0.02, 0.01), R2(B0), vE=0.10, rho=0 / 0.5


def main(cfg):
    adr5 = open(os.path.join(cfg["adr_dir"], "ADR-005-ci-procedure-power-and-go.md"), encoding="utf-8").read()
    assert "| 0.5 | 0.10 | 0.78 | 0.92 |" in adr5 and "| 0.3 | 0.10 | 0.51 | 0.66 |" in adr5
    Z.require_gate(cfg, "p2-assemble", ("ok",))

    def run(ctx):
        w = Z.load_world(cfg)
        rows = L.read_curve_rows(Z.P(cfg, "CURVE"), C.SCREEN_ID, C.TRAMETINIB_BROAD_ID, allow_response=True)
        inp = Z.build_compound(w, rows, with_x=False)
        y = Z.finite_y_or_raise(inp)
        o = run_pipeline(y, None, inp["D0"], None, inp["strata"], inp["groups"], inp["ids"], models=("B0",))
        r2 = o["r2_oof"]["B0"]
        near = min(POWER, key=lambda s: abs(r2 - s))
        return dict(n=inp["n"], r2_oof_b0=r2, closest_scenario_r2=near, power_rho0_rho05=POWER[near], gate="none")
    return Z.guarded(cfg, ID, "scripts/p3_08_r2oof_b0.py", run, Z.ALL_FIVE)
