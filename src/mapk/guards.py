"""Pre-run guards: clean tree, annotated tag, ancestry, frozen files, unchanged code since a tag.

These helpers run git without any credential (the environment is scrubbed of token-like variables), capture
all output, and raise generic errors that never contain the command line. They return only what a guard needs
(bool, a commit sha, or a short text); network operations live in tools/safe_git.py.
"""
import hashlib
import json
import os
import subprocess


class GuardError(RuntimeError):
    pass


def _env():
    bad = ("TOKEN", "SECRET", "ASKPASS", "PASSWORD", "CREDENTIAL", "AUTH")
    env = {k: v for k, v in os.environ.items() if not any(b in k.upper() for b in bad)}
    env["GIT_TERMINAL_PROMPT"] = "0"
    env["GIT_CONFIG_NOSYSTEM"] = "1"
    return env


def _run(repo, args, text=True):
    try:
        p = subprocess.run(["git", "-C", str(repo)] + list(args), capture_output=True, env=_env(), timeout=120)
    except Exception:
        raise GuardError("git invocation failed") from None
    return p.returncode, (p.stdout.decode("utf-8", "replace") if text else p.stdout)


def _ok(repo, args):
    rc, out = _run(repo, args)
    if rc != 0:
        raise GuardError("git query failed")
    return out.strip()


def head_sha(repo):
    return _ok(repo, ["rev-parse", "HEAD"])


def guard_clean_tree(repo):
    if _ok(repo, ["status", "--porcelain", "--untracked-files=normal"]) != "":
        raise GuardError("working tree is not clean")
    return True


def tag_commit(repo, tag):
    rc, out = _run(repo, ["rev-parse", "--verify", "-q", "refs/tags/%s^{commit}" % tag])
    return out.strip() if rc == 0 else None


def guard_tag(repo, tag, expected_commit=None, annotated=True, ancestor_of_head=True):
    commit = tag_commit(repo, tag)
    if commit is None:
        raise GuardError("tag not found: %s" % tag)
    if annotated and _ok(repo, ["cat-file", "-t", "refs/tags/%s" % tag]) != "tag":
        raise GuardError("tag is not annotated: %s" % tag)
    if expected_commit is not None and commit != expected_commit:
        raise GuardError("tag %s does not point at the expected commit" % tag)
    if ancestor_of_head:
        rc, _ = _run(repo, ["merge-base", "--is-ancestor", commit, "HEAD"])
        if rc != 0:
            raise GuardError("tag %s is not an ancestor of HEAD" % tag)
    return commit


def _sha_bytes(b):
    return hashlib.sha256(b).hexdigest()


def guard_frozen_files(repo, manifest_json):
    """Each frozen file must hash to the recorded value in the working tree AND in the tag commit (tag_path)."""
    with open(manifest_json, encoding="utf-8") as fh:
        man = json.load(fh)
    tag = man["tag"]
    bad = []
    for f in man["files"]:
        wt = os.path.join(str(repo), f["path"])
        if not os.path.isfile(wt):
            bad.append(f["path"] + " (missing)")
            continue
        with open(wt, "rb") as fh:
            if _sha_bytes(fh.read()) != f["sha256"]:
                bad.append(f["path"] + " (working tree differs)")
        rc, blob = _run(repo, ["show", "%s:%s" % (tag, f.get("tag_path", f["path"]))], text=False)
        if rc != 0 or _sha_bytes(blob) != f["sha256"]:
            bad.append(f["path"] + " (tag content differs)")
    if bad:
        raise GuardError("frozen file check failed: " + "; ".join(bad))
    return len(man["files"])


def guard_paths_unchanged_since_tag(repo, tag, paths):
    rc, _ = _run(repo, ["diff", "--quiet", "refs/tags/%s" % tag, "HEAD", "--"] + list(paths))
    if rc != 0:
        raise GuardError("code under %s changed since tag %s" % (", ".join(paths), tag))
    return True
