"""Matched random signatures (ADR-006): 1000 draws, B0 only; stop if more than 5% meet the B0 criterion (class S)."""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p3_lib as Z
from p3_lib import C, L, M
from mapk import controls as K
from mapk.hashing import seed_from_string
from mapk.pipeline import run_pipeline
import numpy as np

ID = "randsig-b0-1000"
KEYS = Z.ALL_FIVE + list(Z.GENE_SET_FILES.values())


def excluded_columns(cfg, columns):
    sets = json.load(open(os.path.join(cfg["repo"], "config", "exclusion_sets.json")))
    if set(sets) != set(Z.GENE_SET_FILES):
        raise Z.ScriptError("exclusion sets incomplete")
    sym = {}
    for c in columns:
        sym.setdefault(c.split(" (")[0], []).append(c)
    cols, unmapped = set(), {}
    for name, v in sets.items():
        miss = 0
        for g in v["genes"]:
            if g in sym:
                cols.update(sym[g])
            else:
                miss += 1
        unmapped[name] = miss
    return sorted(cols), unmapped


def main(cfg):
    Z.require_gate(cfg, "n2-negative-controls", ("ok", "flag_investigate"))

    def run(ctx):
        w = Z.load_world(cfg)
        rows = L.read_curve_rows(Z.P(cfg, "CURVE"), C.SCREEN_ID, C.TRAMETINIB_BROAD_ID, allow_response=True)
        inp = Z.build_compound(w, rows, with_x=False)
        y = Z.finite_y_or_raise(inp)
        ref_mean, ref_sd = w.expr.mean(axis=0), w.expr.std(axis=0, ddof=1)
        excl, unmapped = excluded_columns(cfg, list(w.expr.columns))
        draws = K.matched_signatures(ref_mean, ref_sd, M.mpas_columns(), excl, C.RANDSIG_DRAWS)
        pts, los, cls = [], [], []
        for k, sig in enumerate(draws):
            sc = M.signature_score(inp["expr_sub"], sig, ref_mean, ref_sd)
            r = run_pipeline(y, sc, inp["D0"], None, inp["strata"], inp["groups"], inp["ids"], models=("B0", "B0M"),
                             boot_seed=seed_from_string(C.SEED_BOOT.format(analysis_id="randsig-%04d" % k)))
            pts.append(r["B0"]["point"]); los.append(r["B0"]["lower"]); cls.append(r["B0"]["cls"])
        frac = float(np.mean([c == "S" for c in cls]))
        return dict(n=inp["n"], n_excluded_columns=len(excl), unmapped_symbols=unmapped, points=pts, lowers=los, classes=cls,
                    fraction_meeting_b0=frac, gate=K.gate_randsig(frac), signatures=draws,
                    n_random_signatures=len(draws), mpas_rank_deferred_to_phase4=True,
                    random_signature_distribution_path=os.path.join(cfg["out_dir"], ID + ".result.json"),
                    phase4_required_inputs=["this result file (points)", "MPAS B0 point estimate from the Phase 4 primary run"])
    return Z.guarded(cfg, ID, "scripts/p3_05_randsig.py", run, KEYS)
