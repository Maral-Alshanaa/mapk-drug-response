"""Scan tracked and untracked (non-ignored) repository files for credential-shaped content. Prints only
file path, line number and kind; never the matched text."""
import base64
import os
import re
import subprocess

PATTERNS = {
    "github_token": re.compile(r"\b(?:ghp|gho|ghs|ghu|ghr)_[A-Za-z0-9]{30,}\b"),
    "github_fine_grained": re.compile(r"\bgithub_pat_[A-Za-z0-9_]{20,}\b"),
    "url_with_credentials": re.compile(r"https?://[^/\s:@]+:[^@\s/]+@"),
    "auth_header_value": re.compile(r"[Aa]uthorization:\s*(?:[Bb]asic|[Bb]earer)\s+[A-Za-z0-9+/=_\-.]{16,}"),
    "private_key": re.compile(r"-----BEGIN [A-Z ]*PRIVATE KEY-----"),
}


def _files(repo):
    p = subprocess.run(["git", "-C", repo, "ls-files", "--cached", "--others", "--exclude-standard"],
                       capture_output=True, text=True)
    return [f for f in p.stdout.splitlines() if f]


def scan_repo(repo, extra_secrets=()):
    """Return list of (path, line_no, kind). extra_secrets: exact secret strings to look for (not printed)."""
    needles = []
    for s in extra_secrets:
        if s:
            needles += [s, base64.b64encode(s.encode()).decode()]
    hits = []
    for f in _files(repo):
        path = os.path.join(repo, f)
        try:
            with open(path, "r", encoding="utf-8", errors="ignore") as fh:
                for i, line in enumerate(fh, 1):
                    for kind, rx in PATTERNS.items():
                        if rx.search(line):
                            hits.append((f, i, kind))
                    for nd in needles:
                        if nd in line:
                            hits.append((f, i, "exact_secret"))
        except (IsADirectoryError, FileNotFoundError):
            continue
    return hits
