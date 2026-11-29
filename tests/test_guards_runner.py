import json
import os
import subprocess

import numpy as np
import pytest

from mapk import guards as G
from mapk import runner as R
from mapk.hashing import (DataIntegrityError, check_data_files, check_manifest_consistency, read_freeze_yaml,
                          read_manifest, sha256_file)

GENV = dict(os.environ, GIT_AUTHOR_NAME="t", GIT_AUTHOR_EMAIL="t@t", GIT_COMMITTER_NAME="t", GIT_COMMITTER_EMAIL="t@t",
            GIT_CONFIG_GLOBAL="/dev/null", GIT_CONFIG_NOSYSTEM="1")


def git(repo, *a):
    return subprocess.run(["git", "-C", str(repo)] + list(a), check=True, capture_output=True, text=True, env=GENV).stdout.strip()


@pytest.fixture
def world(tmp_path):
    repo = tmp_path / "repo"
    (repo / "docs").mkdir(parents=True)
    (repo / "src").mkdir()
    (repo / ".gitignore").write_text("*.lock\nresults/\n")
    (repo / "docs" / "prereg.md").write_text("frozen text\n")
    (repo / "src" / "code.py").write_text("x = 1\n")
    (repo / "experiment_log.csv").write_text("timestamp_utc,phase,run_id,script,git_sha,input_sha256,output_path,status,notes\n")
    subprocess.run(["git", "init", "-q", "-b", "main", str(repo)], check=True, env=GENV)
    git(repo, "add", "-A")
    git(repo, "commit", "-q", "-m", "init")
    git(repo, "tag", "-a", "prereg-v1", "-m", "freeze")
    commit = git(repo, "rev-parse", "HEAD")
    man = {"tag": "prereg-v1", "files": [{"path": "docs/prereg.md", "tag_path": "docs/prereg.md",
                                         "sha256": sha256_file(repo / "docs" / "prereg.md")}]}
    (repo / "config").mkdir()
    (repo / "config" / "frozen.json").write_text(json.dumps(man))
    git(repo, "add", "-A")
    git(repo, "commit", "-q", "-m", "manifest")
    # data
    data = tmp_path / "data"
    (data / "data" / "raw").mkdir(parents=True)
    f = data / "data" / "raw" / "a.csv"
    f.write_text("a,b\n1,2\n")
    (repo / "data").mkdir()
    (repo / "data" / "manifest.csv").write_text("path,sha256,size_bytes\r\ndata/raw/a.csv,%s,%d\r\n" % (sha256_file(f), f.stat().st_size))
    (repo / "config" / "freeze.yaml").write_text("files:\n  - path: data/raw/a.csv\n    sha256: %s\n    size_bytes: %d\nanalysis_choices:\n  x: 1\n"
                                                % (sha256_file(f), f.stat().st_size))
    git(repo, "add", "-A")
    git(repo, "commit", "-q", "-m", "data manifest")
    return dict(repo=repo, commit=commit, data=data, tmp=tmp_path)


def kwargs(w, run_fn, analysis_id="run1", **over):
    repo = w["repo"]
    k = dict(analysis_id=analysis_id, phase="test", script="t.py", run_fn=run_fn, repo_dir=str(repo),
             lock_dir=str(w["tmp"] / "locks"), out_dir=str(w["tmp"] / "out"), log_path=str(repo / "experiment_log.csv"),
             frozen_manifest=str(repo / "config" / "frozen.json"), data_manifest_csv=str(repo / "data" / "manifest.csv"),
             data_freeze_yaml=str(repo / "config" / "freeze.yaml"), data_root=str(w["data"]),
             data_files=["data/raw/a.csv"], prereg_tag="prereg-v1", prereg_commit=w["commit"])
    k.update(over)
    return k


def commit_log(w):
    git(w["repo"], "add", "-A")
    git(w["repo"], "commit", "-q", "-m", "log")


def test_happy_path_logs_and_result(world):
    out = R.guarded_run(**kwargs(world, lambda ctx: {"v": np.float64(1.5), "arr": np.arange(3)}))
    assert json.load(open(out)) == {"v": 1.5, "arr": [0, 1, 2]}
    rows = open(world["repo"] / "experiment_log.csv").read().strip().splitlines()
    assert [r.split(",")[7] for r in rows[1:]] == ["started", "completed"]
    assert R.last_status(str(world["repo"] / "experiment_log.csv"), "run1") == "completed"


def test_second_run_refused(world):
    R.guarded_run(**kwargs(world, lambda ctx: {"v": 1}))
    commit_log(world)
    with pytest.raises(R.RunRefused):
        R.guarded_run(**kwargs(world, lambda ctx: {"v": 2}))


def test_second_run_refused_even_if_log_row_is_missing(world):
    R.guarded_run(**kwargs(world, lambda ctx: {"v": 1}))
    git(world["repo"], "checkout", "-q", "--", "experiment_log.csv")      # log lost: lock/result still refuse
    with pytest.raises(R.RunRefused):
        R.guarded_run(**kwargs(world, lambda ctx: {"v": 2}))


def test_failed_run_keeps_lock_then_release_needs_adr(world):
    def boom(ctx):
        raise RuntimeError("secret-free failure")
    with pytest.raises(RuntimeError):
        R.guarded_run(**kwargs(world, boom))
    lock = world["tmp"] / "locks" / "run1.lock"
    assert lock.exists() and json.load(open(lock))["status"] == "failed"
    commit_log(world)
    with pytest.raises(R.RunRefused):
        R.guarded_run(**kwargs(world, lambda ctx: {"v": 1}))
    rel = dict(analysis_id="run1", lock_dir=str(world["tmp"] / "locks"), out_dir=str(world["tmp"] / "out"),
               log_path=str(world["repo"] / "experiment_log.csv"))
    with pytest.raises(R.RunRefused):
        R.release_interrupted_lock(adr_path=str(world["tmp"] / "missing.md"), **rel)
    adr = world["tmp"] / "ADR-X.md"
    adr.write_text("interrupted run\n")
    R.release_interrupted_lock(adr_path=str(adr), **rel)
    commit_log(world)
    assert not lock.exists()
    R.guarded_run(**kwargs(world, lambda ctx: {"v": 3}))
    commit_log(world)
    with pytest.raises(R.RunRefused):
        R.release_interrupted_lock(adr_path=str(adr), **rel)               # completed runs are never released


def test_guard_failures_do_not_consume_the_run(world):
    repo = world["repo"]
    called = []
    fn = lambda ctx: called.append(1) or {"v": 1}
    # dirty tree
    (repo / "dirty.txt").write_text("x")
    with pytest.raises(G.GuardError):
        R.guarded_run(**kwargs(world, fn))
    os.remove(repo / "dirty.txt")
    # wrong expected commit
    with pytest.raises(G.GuardError):
        R.guarded_run(**kwargs(world, fn, prereg_commit="0" * 40))
    # missing tag
    with pytest.raises(G.GuardError):
        R.guarded_run(**kwargs(world, fn, prereg_tag="nope"))
    assert not called and not (world["tmp"] / "locks" / "run1.lock").exists()
    assert R.last_status(str(repo / "experiment_log.csv"), "run1") is None


def test_lightweight_tag_and_non_ancestor_tag_fail(world):
    repo = world["repo"]
    git(repo, "tag", "light")
    with pytest.raises(G.GuardError):
        G.guard_tag(str(repo), "light")
    git(repo, "checkout", "-q", "-b", "side", world["commit"])
    (repo / "side.txt").write_text("s")
    git(repo, "add", "-A")
    git(repo, "commit", "-q", "-m", "side")
    git(repo, "tag", "-a", "sidetag", "-m", "s")
    git(repo, "checkout", "-q", "main")
    with pytest.raises(G.GuardError):
        G.guard_tag(str(repo), "sidetag")


def test_frozen_file_modified_fails(world):
    repo = world["repo"]
    assert G.guard_frozen_files(str(repo), str(repo / "config" / "frozen.json")) == 1
    (repo / "docs" / "prereg.md").write_text("changed\n")
    git(repo, "add", "-A")
    git(repo, "commit", "-q", "-m", "edit frozen file")                     # clean tree, but content differs
    with pytest.raises(G.GuardError):
        R.guarded_run(**kwargs(world, lambda ctx: {}))


def test_code_changed_since_code_tag_fails(world):
    repo = world["repo"]
    git(repo, "tag", "-a", "code-v1", "-m", "code")
    R.guarded_run(**kwargs(world, lambda ctx: {}, code_tag="code-v1", code_paths=("src",)))
    commit_log(world)
    (repo / "src" / "code.py").write_text("x = 2\n")
    git(repo, "add", "-A")
    git(repo, "commit", "-q", "-m", "change code")
    with pytest.raises(G.GuardError):
        R.guarded_run(**kwargs(world, lambda ctx: {}, analysis_id="run2", code_tag="code-v1", code_paths=("src",)))


def test_data_integrity_failures(world):
    w = world
    k = kwargs(w, lambda ctx: {})
    (w["data"] / "data" / "raw" / "a.csv").write_text("a,b\n9,9\n")        # same size, different content
    with pytest.raises(DataIntegrityError):
        R.guarded_run(**k)
    with pytest.raises(DataIntegrityError):
        check_data_files(k["data_manifest_csv"], k["data_root"], ["data/raw/unknown.csv"])
    assert not (w["tmp"] / "locks" / "run1.lock").exists()


def test_manifest_and_freeze_must_agree(world):
    repo = world["repo"]
    assert check_manifest_consistency(str(repo / "data" / "manifest.csv"), str(repo / "config" / "freeze.yaml"))
    y = (repo / "config" / "freeze.yaml").read_text().replace("size_bytes: ", "size_bytes: 1")
    (repo / "config" / "freeze.yaml").write_text(y)
    with pytest.raises(DataIntegrityError):
        check_manifest_consistency(str(repo / "data" / "manifest.csv"), str(repo / "config" / "freeze.yaml"))


def test_real_manifest_files_parse():
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    man = read_manifest(os.path.join(root, "data", "manifest.csv"))
    fz = read_freeze_yaml(os.path.join(root, "config", "data_freeze.yaml"))
    assert len(man) >= 5 and set(fz) <= set(man)
    check_manifest_consistency(os.path.join(root, "data", "manifest.csv"), os.path.join(root, "config", "data_freeze.yaml"))
