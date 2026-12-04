"""Phase 3, steps 1 and 3: verification of the repository state and response-free checks.

No response column is read here. Outputs: a JSON report in out_dir and one experiment_log row.
`verify()` raises on any failure (no partial pass); `responsefree()` records every comparison and sets `all_ok`.
"""
import hashlib
import json
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p3_lib as Z  # noqa: E402
from p3_lib import C, E, L, M, R  # noqa: E402
from mapk import controls as K, guards as G  # noqa: E402
from mapk.hashing import check_data_files, check_manifest_consistency, read_manifest, sha256_file  # noqa: E402

PACK_SHA256 = "4ac3b4700e8a77c4d5c527d2f2ae0f1674bc103d409bdc8e3951a0f211033e72"


def verify(cfg, pack_zip=None):
    rep = {}
    if pack_zip:
        got = sha256_file(pack_zip)
        if got != PACK_SHA256:
            raise Z.ScriptError("context pack sha256 differs from the recorded value")
        rep["pack_sha256"] = got
    repo = cfg["repo"]
    rep["head"] = G.head_sha(repo)
    G.guard_clean_tree(repo)
    rep["prereg_tag_commit"] = G.guard_tag(repo, C.PREREG_TAG, expected_commit=C.PREREG_TAG_COMMIT)
    rep["code_tag_commit"] = G.guard_tag(repo, "code-v1", expected_commit=Z.CODE_V1_COMMIT)
    G.guard_paths_unchanged_since_tag(repo, "code-v1", ["src/mapk"])
    rep["n_frozen_files"] = G.guard_frozen_files(repo, cfg["frozen_manifest"])
    check_manifest_consistency(cfg["data_manifest_csv"], cfg["data_freeze_yaml"])
    man = read_manifest(cfg["data_manifest_csv"])
    rep["n_data_files_hashed"] = len(check_data_files(cfg["data_manifest_csv"], cfg["data_root"], list(man)))
    # src/mapk file hashes against the table in docs/handoff/phase-2.md
    txt = open(os.path.join(repo, "docs", "handoff", "phase-2.md"), encoding="utf-8").read()
    bad = []
    for rel, sha in re.findall(r"\| (src/mapk/[A-Za-z_]+\.py) \| ([0-9a-f]{64}) \|", txt):
        if sha256_file(os.path.join(repo, rel)) != sha:
            bad.append(rel)
    if bad:
        raise Z.ScriptError("src/mapk file hash differs from handoff-2: " + ", ".join(bad))
    rep["src_files_checked"] = len(re.findall(r"\| src/mapk/", txt))
    # ADR-009 must exist and be committed before anything else
    if not os.path.isfile(os.path.join(cfg["adr_dir"], "ADR-009-phase3-run-protocol-and-p2-chunking.md")):
        raise Z.ScriptError("ADR-009 is missing")
    return rep


def _cmp(name, got, want, rep):
    ok = got == want
    rep["checks"][name] = dict(ok=bool(ok), got=got, expected=want)
    return ok


def responsefree(cfg):
    rep = dict(checks={}, notes={})
    w = Z.load_world(cfg)
    rep["notes"]["n_reference_lines"] = w.n_reference
    rep["checks"]["alias_known_pairs"] = dict(
        ok=bool(w.alias_map.get("ACH-000010") == "ACH-000015" and w.alias_map.get("ACH-001078") == "ACH-000007"),
        got={k: w.alias_map.get(k) for k in ("ACH-000010", "ACH-001078")})
    rows = L.read_curve_rows(Z.P(cfg, "CURVE"), C.SCREEN_ID, C.TRAMETINIB_BROAD_ID, allow_response=False)
    inp = Z.build_compound(w, rows, with_x=False, enforce_inclusion=True)
    cnt = inp["counts"]
    rep["notes"]["eligibility_counts"] = cnt
    for k, v in E.EXPECTED_AUDIT.items():
        _cmp("audit:" + k, cnt.get(k), v, rep)
    _cmp("lineage_counts", inp["lineage_counts"], E.EXPECTED_LINEAGE_COUNTS, rep)
    _cmp("mutation_counts", inp["mut_counts"], E.EXPECTED_MUTATION_COUNTS, rep)
    _cmp("patient_pairs", inp["n_pairs"], E.EXPECTED_PATIENT_PAIRS, rep)
    _cmp("max_group_size", inp["max_group"], 2, rep)
    rep["checks"]["mpas_gene_coverage"] = dict(ok=bool(inp["genes_ok"]), got="10 of 10" if inp["genes_ok"] else "incomplete")
    rs = inp["resid_share"]
    rep["checks"]["residual_variance_share"] = dict(ok=bool(rs >= C.RESID_VAR_MIN), got=float(rs), threshold=C.RESID_VAR_MIN)
    rep["notes"]["n_eff_candidate"] = inp["n"]
    rep["checks"]["n_eff_ge_500"] = dict(ok=bool(inp["n"] >= C.N_EFF_MIN), got=inp["n"])

    # ---- N2 table from metadata only
    meta = Z.read_compound_meta(cfg)
    rep["notes"]["meta_inconsistent_name_or_moa"] = int(((meta["n_name"] > 1) | (meta["n_moa"] > 1)).sum())
    ge = meta[meta["n_lines"] >= C.N2_MIN_LINES]
    pool0 = ge[ge["moa"].notna()]
    _cmp("n_compounds_ge400_rows", int(len(ge)), 174, rep)
    _cmp("pool_before_exclusion_compounds", int(len(pool0)), 48, rep)
    _cmp("pool_before_exclusion_classes", int(pool0["moa"].nunique()), 35, rep)
    order = K.n2_order(meta)
    names = dict(zip(meta["broad_id"], meta["name"]))
    _cmp("pool_after_exclusion_compounds", int(sum(len(i) for _, i in order)), 31, rep)
    _cmp("pool_after_exclusion_classes", int(len(order)), 18, rep)
    table = Z.parse_adr006_table(os.path.join(cfg["adr_dir"], "ADR-006-controls-and-gates.md"))
    got = [(i + 1, m, [names[b] for b in ids]) for i, (m, ids) in enumerate(order)]
    rep["checks"]["n2_order_equals_adr006_table"] = dict(ok=bool(got == table), n_rows_adr=len(table), n_rows_got=len(got))
    if got != table:
        rep["checks"]["n2_order_equals_adr006_table"]["first_difference"] = next(
            ({"rank": a[0], "got": [a[1]] + a[2], "adr": [b[1]] + b[2]} for a, b in zip(got, table) if a != b),
            "length differs")
    # thiotepa
    t = meta[meta["name"].astype(str).str.lower() == "thiotepa"]
    rep["notes"]["thiotepa"] = [dict(broad_id=r.broad_id, moa_in_file=r.moa, n_lines=int(r.n_lines),
                                     in_ge400_pool=bool(r.n_lines >= C.N2_MIN_LINES)) for r in t.itertuples()]
    rep["notes"]["thiotepa_override_matches_an_exclusion_pattern"] = bool(re.search(
        "|".join("(?:%s)" % p for p in K.N2_EXCLUDE_PATTERNS), K.N2_NAME_OVERRIDES["thiotepa"], re.I))
    # P1 name resolution (G4)
    p1 = {}
    for nm in Z.P1_NAMES:
        h = meta[meta["name"].astype(str).str.lower() == nm.lower()]
        p1[nm] = dict(broad_ids=list(h["broad_id"]), n_lines=[int(x) for x in h["n_lines"]], moa=list(h["moa"]))
        rep["checks"]["p1_name_resolves_to_one_broad_id:" + nm] = dict(ok=bool(len(h) == 1), got=len(h))
    rep["notes"]["p1_compounds"] = p1
    rep["all_ok"] = bool(all(c["ok"] for c in rep["checks"].values()))
    rep["failed"] = [k for k, c in rep["checks"].items() if not c["ok"]]
    return rep


def main(cfg, pack_zip=None):
    os.makedirs(cfg["out_dir"], exist_ok=True)
    out = dict(verify=verify(cfg, pack_zip))
    Z.say("verify: all guards passed (%d frozen files, %d data files hashed)" % (
        out["verify"]["n_frozen_files"], out["verify"]["n_data_files_hashed"]))
    out["responsefree"] = responsefree(cfg)
    path = os.path.join(cfg["out_dir"], "p3-responsefree.report.json")
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1, sort_keys=True, default=lambda o: o.item() if hasattr(o, "item") else str(o))
    sha = sha256_file(path)
    R.append_log(cfg["log_path"], timestamp_utc=R._now(), phase="3", run_id="p3-responsefree",
                 script="scripts/p3_01_verify_and_responsefree.py", git_sha=out["verify"]["head"],
                 output_path=path, status="completed" if out["responsefree"]["all_ok"] else "checks_failed",
                 notes="response-free; report sha256 " + sha)
    Z.commit_log(cfg, "phase3: response-free checks log row")
    rf = out["responsefree"]
    Z.say("response-free checks: %s; failed: %s; report sha256 %s" % ("ALL OK" if rf["all_ok"] else "FAILED", rf["failed"], sha))
    return out


if __name__ == "__main__":
    main(Z.make_cfg(sys.argv[1], sys.argv[2]), sys.argv[3] if len(sys.argv) > 3 else None)
