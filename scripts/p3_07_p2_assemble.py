"""P2 recovery gate, computed once over all 200 replicates (ADR-009 D5). Refuses unless all 8 chunk results exist."""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p3_lib as Z
from p3_lib import C
from mapk import controls as K
from mapk.hashing import sha256_file

ID = "p2-assemble"


def main(cfg):
    ids = ["p2-chunk-%02d" % k for k in range(1, 9)]
    for i in ids:
        if not os.path.isfile(Z.result_path(cfg, i)):
            raise Z.ScriptError("not all chunk results exist; no gate is computed")
    def run(ctx):
        ch = [Z.load_result(cfg, i) for i in ids]
        reps = [r for c in ch for r in c["replicates"]]
        if sorted(r["r"] for r in reps) != list(range(1, C.P2_REPLICATES + 1)):
            raise Z.ScriptError("replicate set is not 1..200")
        b0 = ch[0]["baseline"]
        for c in ch[1:]:
            for key, v in c["baseline"].items():
                if abs(v - b0[key]) > 1e-6 * max(1.0, abs(b0[key])):
                    raise Z.ScriptError("baseline differs between chunks")
        rec = sum(r["joint"] for r in reps) / len(reps)
        return dict(recovery=rec, n_joint=int(sum(r["joint"] for r in reps)), n_replicates=len(reps),
                    b0_success=int(sum(r["B0"]["cls"] == "S" for r in reps)), b1_success=int(sum(r["B1"]["cls"] == "S" for r in reps)),
                    chunk_sha256={i: sha256_file(Z.result_path(cfg, i)) for i in ids}, gate=K.gate_p2(rec))
    return Z.guarded(cfg, ID, "scripts/p3_07_p2_assemble.py", run, [])
