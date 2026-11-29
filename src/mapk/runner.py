"""Guarded runner for official analyses: guards, exclusive lock, experiment_log row, atomic result file.

State machine per analysis_id (last row of experiment_log.csv for that id):
  none / lock_released -> may run;  started / failed / completed -> refused.
A failed or interrupted run keeps its lock. A run that produced no result file is not counted, but the lock is
removed only by release_interrupted_lock(), which needs an ADR file (PREREG section 13). A completed run is never released.
"""
import csv
import json
import os
import re
from datetime import datetime, timezone

import numpy as np

from . import guards as G
from .hashing import check_data_files, check_manifest_consistency, combined_input_sha, sha256_file

LOG_COLUMNS = ["timestamp_utc", "phase", "run_id", "script", "git_sha", "input_sha256", "output_path", "status", "notes"]


class RunRefused(RuntimeError):
    pass


def _now():
    return datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")


def _json_default(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    raise TypeError("not serialisable")


def append_log(log_path, **row):
    new = not os.path.exists(log_path) or os.path.getsize(log_path) == 0
    if not new:
        with open(log_path, "rb") as fh:
            fh.seek(-1, 2)
            needs_nl = fh.read(1) != b"\n"
        if needs_nl:
            with open(log_path, "ab") as fh:
                fh.write(b"\n")
    with open(log_path, "a", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, lineterminator="\n")
        if new:
            w.writerow(LOG_COLUMNS)
        w.writerow([row.get(c, "") for c in LOG_COLUMNS])


def last_status(log_path, run_id):
    if not os.path.exists(log_path):
        return None
    st = None
    with open(log_path, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            if r.get("run_id") == run_id:
                st = r.get("status")
    return st


def _lock_path(lock_dir, analysis_id):
    return os.path.join(lock_dir, analysis_id + ".lock")


def _update_lock(path, **kw):
    with open(path, encoding="utf-8") as fh:
        d = json.load(fh)
    d.update(kw)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(d, fh)


def guarded_run(*, analysis_id, phase, script, run_fn, repo_dir, lock_dir, out_dir, log_path,
                frozen_manifest, data_manifest_csv, data_freeze_yaml, data_root, data_files,
                prereg_tag, prereg_commit, code_tag=None, code_paths=("src/mapk",), notes=""):
    """Run `run_fn(ctx)` once. ctx = dict(analysis_id, git_sha, data_hashes). Returns the result file path."""
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", analysis_id):
        raise RunRefused("invalid analysis_id")
    st = last_status(log_path, analysis_id)
    lock = _lock_path(lock_dir, analysis_id)
    result = os.path.join(out_dir, analysis_id + ".result.json")
    if st not in (None, "lock_released"):
        raise RunRefused("analysis already started or run (status in log: %s)" % st)
    if os.path.exists(lock) or os.path.exists(result):
        raise RunRefused("lock or result file exists")

    # guards (a failing guard does not consume the official run)
    G.guard_clean_tree(repo_dir)
    G.guard_tag(repo_dir, prereg_tag, expected_commit=prereg_commit)
    G.guard_frozen_files(repo_dir, frozen_manifest)
    if code_tag:
        G.guard_tag(repo_dir, code_tag)
        G.guard_paths_unchanged_since_tag(repo_dir, code_tag, list(code_paths))
    check_manifest_consistency(data_manifest_csv, data_freeze_yaml)
    hashes = check_data_files(data_manifest_csv, data_root, data_files)

    os.makedirs(lock_dir, exist_ok=True)
    os.makedirs(out_dir, exist_ok=True)
    sha = G.head_sha(repo_dir)
    try:
        fd = os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
    except FileExistsError:
        raise RunRefused("lock exists") from None
    with os.fdopen(fd, "w", encoding="utf-8") as fh:
        json.dump({"analysis_id": analysis_id, "started_utc": _now(), "git_sha": sha, "status": "running"}, fh)
    insha = combined_input_sha(hashes)
    append_log(log_path, timestamp_utc=_now(), phase=phase, run_id=analysis_id, script=script, git_sha=sha,
               input_sha256=insha, output_path="", status="started", notes=notes)
    try:
        res = run_fn({"analysis_id": analysis_id, "git_sha": sha, "data_hashes": hashes})
        tmp = result + ".tmp"
        with open(tmp, "w", encoding="utf-8") as fh:
            json.dump(res, fh, default=_json_default, sort_keys=True)
        os.replace(tmp, result)
    except BaseException as exc:  # lock is kept on purpose
        _update_lock(lock, status="failed", error_type=type(exc).__name__)
        append_log(log_path, timestamp_utc=_now(), phase=phase, run_id=analysis_id, script=script, git_sha=sha,
                   input_sha256=insha, output_path="", status="failed", notes="error type: " + type(exc).__name__)
        raise
    _update_lock(lock, status="completed")
    append_log(log_path, timestamp_utc=_now(), phase=phase, run_id=analysis_id, script=script, git_sha=sha,
               input_sha256=insha, output_path=result, status="completed", notes="result sha256 " + sha_short(result))
    return result


def sha_short(path):
    return sha256_file(path)


def release_interrupted_lock(*, analysis_id, lock_dir, out_dir, log_path, adr_path, phase="", script=""):
    """Remove the lock of a run that produced no result file; requires an existing ADR file. Never for completed runs."""
    lock = _lock_path(lock_dir, analysis_id)
    if last_status(log_path, analysis_id) == "completed":
        raise RunRefused("a completed run cannot be released")
    if os.path.exists(os.path.join(out_dir, analysis_id + ".result.json")):
        raise RunRefused("a result file exists")
    if not os.path.isfile(adr_path):
        raise RunRefused("ADR file required")
    if not os.path.exists(lock):
        raise RunRefused("no lock to release")
    os.remove(lock)
    append_log(log_path, timestamp_utc=_now(), phase=phase, run_id=analysis_id, script=script, status="lock_released",
               notes="ADR: " + os.path.basename(adr_path))
