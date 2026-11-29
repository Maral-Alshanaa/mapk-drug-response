import os
import subprocess

import numpy as np
import pandas as pd
import pytest

from mapk.loaders import (LoaderError, RESPONSE_COLS, read_curve_rows, read_model_table, read_omics,
                          resolve_symbol_column)
from mapk.mpas import mpas_columns
from tools.safe_git import SafeGit, SafeGitError
from tools.secret_scan import scan_repo

META = ["Unnamed: 0", "SequencingID", "ModelConditionID", "ModelID", "IsDefaultEntryForMC", "IsDefaultEntryForModel"]


def _omics(path, ids, genes, default_flags=None):
    rng = np.random.default_rng(0)
    df = pd.DataFrame(rng.normal(size=(len(ids), len(genes))), columns=genes)
    df.insert(0, "IsDefaultEntryForModel", default_flags or ["Yes"] * len(ids))
    df.insert(0, "IsDefaultEntryForMC", "Yes")
    df.insert(0, "ModelID", ids)
    df.insert(0, "ModelConditionID", "MC")
    df.insert(0, "SequencingID", "SQ")
    df.insert(0, "", range(len(ids)))
    df.to_csv(path, index=False)
    return df


def test_read_omics_default_rows_columns_and_filter(tmp_path):
    genes = mpas_columns() + ["G1 (1)", "BRAF (673)"]
    p = tmp_path / "expr.csv"
    _omics(p, ["A", "B", "C", "A"], genes, ["Yes", "Yes", "No", "No"])
    out = read_omics(p, chunksize=2)
    assert list(out.index) == ["A", "B"] and out.shape[1] == len(genes)
    sub = read_omics(p, gene_columns=mpas_columns(), model_ids=["B"])
    assert list(sub.index) == ["B"] and list(sub.columns) == mpas_columns()
    assert out.dtypes.eq(np.float64).all()
    with pytest.raises(LoaderError):
        read_omics(p, gene_columns=["NOPE (1)"])
    _omics(tmp_path / "dup.csv", ["A", "A"], genes)
    with pytest.raises(LoaderError):
        read_omics(tmp_path / "dup.csv")


def test_symbol_resolution():
    h = ["BRAF (673)", "BRAFP1 (1)", "KRAS (3845)", "KRAS (Unknown)"]
    assert resolve_symbol_column(h, "BRAF") == "BRAF (673)"
    with pytest.raises(LoaderError):
        resolve_symbol_column(h, "KRAS")


def _curves(path):
    df = pd.DataFrame({"depmap_id": ["A", "B", "C"], "screen_id": ["MTS010", "MTS010", "HTS002"],
                       "broad_id": ["T", "T", "T"], "row_name": ["PR500_1", "PR300_2", "PR500_3"],
                       "passed_str_profiling": [True, False, True], "auc": [0.4, 0.5, 0.6], "ic50": [1, 2, 3], "ec50": [1, 2, 3]})
    df.to_csv(path, index=False)


def test_curve_loader_hides_response_by_default(tmp_path):
    p = tmp_path / "curves.csv"
    _curves(p)
    blind = read_curve_rows(p, "MTS010", "T")
    assert len(blind) == 2 and not set(RESPONSE_COLS) & set(blind.columns)
    seen = read_curve_rows(p, "MTS010", "T", allow_response=True)
    assert list(seen["auc"]) == [0.4, 0.5] and "ic50" not in seen.columns
    with pytest.raises(LoaderError):
        read_curve_rows(p, "MTS010", "ZZ")


def test_model_table(tmp_path):
    p = tmp_path / "m.csv"
    pd.DataFrame({"ModelID": ["A", "B"], "PatientID": ["P1", None], "OncotreeLineage": ["Lung", "Skin"]}).to_csv(p, index=False)
    assert len(read_model_table(p)) == 2
    pd.DataFrame({"ModelID": ["A", "A"], "PatientID": ["P", "P"], "OncotreeLineage": ["x", "x"]}).to_csv(p, index=False)
    with pytest.raises(LoaderError):
        read_model_table(p)


FAKE = "ghp_" + "A1b2C3d4" * 5          # fake, only used by these tests


def test_safe_git_redacts_and_stays_generic(tmp_path, capsys):
    repo = tmp_path / "r"
    subprocess.run(["git", "init", "-q", str(repo)], check=True)
    g = SafeGit(repo, secret=FAKE)
    assert FAKE not in repr(g)
    assert g.local("status") is None
    out = capsys.readouterr().out
    assert FAKE not in out
    assert g._redact("x %s y" % FAKE) == "x *** y"
    import base64
    assert FAKE not in g._redact(base64.b64encode(FAKE.encode()).decode())
    with pytest.raises(SafeGitError) as ei:
        g.net("fetch", "file:///nonexistent-%s" % "path")
    assert FAKE not in str(ei.value) and "fetch" not in str(ei.value)
    with pytest.raises(SafeGitError):
        g.query("config", "--list")
    assert isinstance(g.query("rev-parse", "--is-inside-work-tree"), str)
    # the credential is not in the environment of local/query commands
    assert "MAPK_GIT_SECRET" not in g._env(False) and g._env(True)["MAPK_GIT_SECRET"] == FAKE


def test_secret_scan_flags_without_printing(tmp_path):
    repo = tmp_path / "r"
    subprocess.run(["git", "init", "-q", str(repo)], check=True)
    (repo / "ok.md").write_text("Use http.extraheader per command, never a token in the URL.\n")
    assert scan_repo(str(repo)) == []
    cred_url = "https://" + "user:" + "pw123" + "@github.com/x"        # built at runtime: no credential-shaped literal in the file
    (repo / "bad.py").write_text("t = '%s'\nu = '%s'\n" % (FAKE, cred_url))
    kinds = {k for _, _, k in scan_repo(str(repo))}
    assert {"github_token", "url_with_credentials"} <= kinds
    (repo / "bad.py").unlink()
    (repo / "n.txt").write_text("value=%s\n" % FAKE[:20])
    assert [k for *_, k in scan_repo(str(repo), extra_secrets=[FAKE[:20]])] == ["exact_secret"]
