"""Phase 3 helpers. Lives in scripts/ (src/mapk is frozen at tag code-v1).

Nothing here reads a response column except functions that are only called inside a guarded run
(`read_auc_by_compound`, and `build_compound` with rows read by `allow_response=True`).
Printing is limited to fixed strings, identifiers and counts of response-free quantities.
"""
import json
import os
import shutil
import subprocess
import sys

import numpy as np
import pandas as pd

_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(_HERE), "src"))

from mapk import constants as C  # noqa: E402
from mapk import eligibility as E  # noqa: E402
from mapk import features as F  # noqa: E402
from mapk import loaders as L  # noqa: E402
from mapk import mpas as M  # noqa: E402
from mapk import runner as R  # noqa: E402

CODE_V1_COMMIT = "dadf9a8b832be21a39f55bcadb3df735ad568428"  # docs/handoff/phase-2.md
FILES = {
    "MODEL": "data/raw/depmap_26Q3/Model.csv",
    "EXPR": "data/raw/depmap_26Q3/OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv",
    "HOT": "data/raw/depmap_26Q3/OmicsSomaticMutationsMatrixHotspot.csv",
    "DAM": "data/raw/depmap_26Q3/OmicsSomaticMutationsMatrixDamaging.csv",
    "CURVE": "data/raw/prism_repurposing/repurposing_20q2/"
             "prism-repurposing-20q2-secondary-screen-dose-response-curve-parameters.csv",
}
ALL_FIVE = ["MODEL", "EXPR", "HOT", "DAM", "CURVE"]
GENE_SET_FILES = {
    "KEGG_MAPK_SIGNALING_PATHWAY": "data/raw/gene_sets/msigdb/KEGG_MAPK_SIGNALING_PATHWAY.gmt",
    "HALLMARK_KRAS_SIGNALING_UP": "data/raw/gene_sets/msigdb/HALLMARK_KRAS_SIGNALING_UP.gmt",
    "HALLMARK_KRAS_SIGNALING_DN": "data/raw/gene_sets/msigdb/HALLMARK_KRAS_SIGNALING_DN.gmt",
    "PROGENY_MAPK_FOOTPRINT": "data/raw/gene_sets/progeny/progeny_mapk_footprint.tsv",
}
P1_NAMES = ("selumetinib", "cobimetinib", "AS-703026")


class ScriptError(RuntimeError):
    pass


def make_cfg(repo, drive_dir, data_root=None):
    repo = os.path.abspath(repo)
    drive_dir = os.path.abspath(drive_dir)
    return dict(
        repo=repo, data_root=os.path.abspath(data_root or repo), drive_dir=drive_dir,
        lock_dir=os.path.join(drive_dir, "locks"), out_dir=os.path.join(drive_dir, "results"),
        log_path=os.path.join(repo, "experiment_log.csv"),
        frozen_manifest=os.path.join(repo, "config", "frozen_files.json"),
        data_manifest_csv=os.path.join(repo, "data", "manifest.csv"),
        data_freeze_yaml=os.path.join(repo, "config", "data_freeze.yaml"),
        adr_dir=os.path.join(repo, "docs", "decisions"),
    )


def P(cfg, key):
    return os.path.join(cfg["data_root"], FILES.get(key, key))


def say(msg):
    print(msg, flush=True)

# ------------------------------------------------------------------ local git (no credential, no output)

def _env():
    bad = ("TOKEN", "SECRET", "ASKPASS", "PASSWORD", "CREDENTIAL", "AUTH")
    env = {k: v for k, v in os.environ.items() if not any(b in k.upper() for b in bad)}
    env["GIT_TERMINAL_PROMPT"] = "0"
    return env


def _git(repo, *args, ok=(0,)):
    try:
        p = subprocess.run(["git", "-C", repo] + list(args), capture_output=True, env=_env(), timeout=300)
    except Exception:
        raise ScriptError("git step could not run") from None
    if p.returncode not in ok:
        raise ScriptError("git step failed")
    return p.returncode


def commit_log(cfg, message):
    """Commit experiment_log.csv locally (the clean-tree guard of the next run needs it) and back it up on Drive."""
    os.makedirs(cfg["drive_dir"], exist_ok=True)
    shutil.copy2(cfg["log_path"], os.path.join(cfg["drive_dir"], "experiment_log.backup.csv"))
    _git(cfg["repo"], "add", "experiment_log.csv")
    if _git(cfg["repo"], "diff", "--cached", "--quiet", ok=(0, 1)) == 0:
        return
    _git(cfg["repo"], "-c", "user.name=mapk-phase3", "-c", "user.email=phase3@users.noreply.github.com",
         "commit", "-q", "-m", message)

# ------------------------------------------------------------------ results and gates

def result_path(cfg, analysis_id):
    return os.path.join(cfg["out_dir"], analysis_id + ".result.json")


def load_result(cfg, analysis_id):
    p = result_path(cfg, analysis_id)
    if not os.path.isfile(p):
        raise ScriptError("prerequisite result missing: " + analysis_id)
    with open(p, encoding="utf-8") as fh:
        return json.load(fh)


def require_gate(cfg, analysis_id, allowed):
    g = load_result(cfg, analysis_id).get("gate")
    if g not in allowed:
        raise ScriptError("a stop gate or an unexpected state blocks this step (%s: %s)" % (analysis_id, g))


def guarded(cfg, analysis_id, script, run_fn, data_keys, notes=""):
    """One guarded official run. Returns the result file path; prints only fixed text."""
    files = [FILES[k] if k in FILES else k for k in data_keys]
    path = R.guarded_run(
        analysis_id=analysis_id, phase="3", script=script, run_fn=run_fn, repo_dir=cfg["repo"],
        lock_dir=cfg["lock_dir"], out_dir=cfg["out_dir"], log_path=cfg["log_path"],
        frozen_manifest=cfg["frozen_manifest"], data_manifest_csv=cfg["data_manifest_csv"],
        data_freeze_yaml=cfg["data_freeze_yaml"], data_root=cfg["data_root"], data_files=files,
        prereg_tag=C.PREREG_TAG, prereg_commit=C.PREREG_TAG_COMMIT, code_tag="code-v1", notes=notes)
    commit_log(cfg, "phase3: log row(s) for " + analysis_id)
    from mapk.hashing import sha256_file
    say("%s: completed; result sha256 %s" % (analysis_id, sha256_file(path)))
    return path

# ------------------------------------------------------------------ world (response-free inputs)

class World:
    pass


def load_world(cfg):
    """Model table, alias map, all default-entry expression rows, the four hotspot columns, NF1 damaging, MPAS reference."""
    w = World()
    w.model_df = L.read_model_table(P(cfg, "MODEL"))
    w.model = w.model_df.set_index("ModelID", drop=False)
    w.alias_map = E.build_alias_map(w.model_df)
    w.expr = L.read_omics(P(cfg, "EXPR"))
    hot_h, dam_h = L.read_header(P(cfg, "HOT")), L.read_header(P(cfg, "DAM"))
    w.mut_cols = {}
    for name, matrix, sym in C.MUTATION_SPEC:
        w.mut_cols[name] = L.resolve_symbol_column(hot_h if matrix == "hotspot" else dam_h, sym)
    hot_cols = [w.mut_cols[n] for n, m, _ in C.MUTATION_SPEC if m == "hotspot"]
    dam_cols = [w.mut_cols[n] for n, m, _ in C.MUTATION_SPEC if m == "damaging"]
    w.hot = L.read_omics(P(cfg, "HOT"), gene_columns=hot_cols)
    w.dam = L.read_omics(P(cfg, "DAM"), gene_columns=dam_cols)
    w.ref_mean, w.ref_sd = M.reference_stats(w.expr, M.mpas_columns())
    w.n_reference = int(len(w.expr))
    return w


def build_compound(w, rows, with_x=True, enforce_inclusion=False):
    """Eligible lines, B0 design, strata, groups, MPAS and (optionally) X for one compound's MTS010 rows.

    `rows` carries `auc` only if it came from read_curve_rows(..., allow_response=True).
    """
    elig, counts = E.apply_row_rules(rows, set(w.model_df["ModelID"]), w.alias_map)
    elig = E.restrict_to_omics(elig, w.expr.index, w.hot.index, w.dam.index)
    elig = elig.sort_values("ModelID").reset_index(drop=True)
    counts["n_eligible"] = int(len(elig))
    ids = elig["ModelID"].to_numpy(dtype=object)
    mrow = w.model.loc[ids]
    lin = F.pool_small_lineages(mrow["OncotreeLineage"].to_numpy(dtype=object))
    groups = F.group_ids(ids, mrow["PatientID"].to_numpy(dtype=object))
    strata = F.assign_strata(lin, groups, ids)
    ind = {}
    for name, matrix, _ in C.MUTATION_SPEC:
        src = w.hot if matrix == "hotspot" else w.dam
        ind[name] = F.mutation_indicator(src.loc[ids, w.mut_cols[name]].to_numpy(dtype=float))
    mut_counts = {k: int(v.sum()) for k, v in ind.items()}
    if enforce_inclusion:
        F.check_mutation_inclusion(ind)
    D0, d0_names = F.build_b0(lin, ind)
    expr_sub = w.expr.loc[ids]
    genes_ok = M.gene_coverage_ok(expr_sub)
    mpas = M.compute_mpas(expr_sub, w.ref_mean, w.ref_sd)
    resid_share = M.resid_variance_share(mpas, D0)
    cnt = pd.Series(groups).value_counts()
    out = dict(
        elig=elig, counts=counts, ids=ids, lineage_pooled=lin, groups=groups, strata=strata, D0=D0, d0_names=d0_names,
        mpas=mpas, genes_ok=bool(genes_ok), resid_share=float(resid_share), mut_counts=mut_counts,
        lineage_counts={str(k): int(v) for k, v in pd.Series(lin).value_counts().items()},
        n_pairs=int((cnt == 2).sum()), max_group=int(cnt.max()), n=int(len(ids)), expr_sub=expr_sub)
    if with_x:
        out["X"], _ = F.expression_features(expr_sub, M.mpas_columns())
    if "auc" in elig.columns:
        y = elig["auc"].to_numpy(dtype=float)
        out["n_auc_nonmissing"] = int(np.isfinite(y).sum())
        out["y"] = y
    return out


def finite_y_or_raise(inp):
    if "y" not in inp or not np.isfinite(inp["y"]).all():
        raise ScriptError("AUC missing or non-finite for an eligible line (precondition stop)")
    return inp["y"]

# ------------------------------------------------------------------ compound metadata (no response column)

def read_compound_meta(cfg):
    """One row per MTS010 broad_id: name, moa, n_lines (= MTS010 row count), n_distinct, n_name, n_moa."""
    path = P(cfg, "CURVE")
    header = L.read_header(path)
    need = ["screen_id", "broad_id", "name", "moa", "depmap_id"]
    miss = [c for c in need if c not in header]
    if miss:
        raise ScriptError("curve file lacks column(s): " + ", ".join(miss))
    parts = []
    for ch in pd.read_csv(path, usecols=need, dtype=str, chunksize=100000):
        parts.append(ch.loc[ch["screen_id"].eq(C.SCREEN_ID)])
    df = pd.concat(parts, ignore_index=True)
    g = df.groupby("broad_id", sort=True)
    meta = pd.DataFrame({
        "name": g["name"].agg(lambda s: s.dropna().iloc[0] if s.notna().any() else None),
        "moa": g["moa"].agg(lambda s: s.dropna().iloc[0] if s.notna().any() else None),
        "n_lines": g["depmap_id"].size(),
        "n_distinct": g["depmap_id"].nunique(),
        "n_name": g["name"].nunique(),
        "n_moa": g["moa"].nunique(),
    }).reset_index()
    return meta


def read_auc_by_compound(cfg, broad_ids):
    """RESPONSE READ. Capped AUC of all MTS010 rows per compound (G2). Only call inside a guarded run."""
    want = set(broad_ids)
    acc = {b: [] for b in want}
    for ch in pd.read_csv(P(cfg, "CURVE"), usecols=["screen_id", "broad_id", "auc"],
                          dtype={"screen_id": str, "broad_id": str, "auc": float}, chunksize=100000):
        m = ch["screen_id"].eq(C.SCREEN_ID) & ch["broad_id"].isin(want)
        for b, s in ch.loc[m].groupby("broad_id")["auc"]:
            acc[b].append(s.dropna().to_numpy(dtype=float))
    return {b: np.minimum(np.concatenate(v), C.AUC_CAP) if v else np.array([]) for b, v in acc.items()}


def parse_adr006_table(adr_path):
    """Rank, MOA class and compound names (draw order) from the ADR-006 markdown table."""
    out = []
    with open(adr_path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("|") and line.split("|")[1].strip().isdigit():
                c = [x.strip() for x in line.strip().strip("|").split("|")]
                out.append((int(c[0]), c[1], [s.strip() for s in c[2].split(",")]))
    return out
