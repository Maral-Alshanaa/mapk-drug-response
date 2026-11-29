"""Secrets-safe git for Colab. The credential is read from Colab Secrets (or getpass) and handed to git only through
GIT_ASKPASS for the single network command; it never appears on a command line, in a URL, in a file inside the
repository, or in any output. Every method captures output, redacts the token and its base64 form, returns None
(except `query`, which never receives the credential and returns short non-secret text), and raises generic errors.
"""
import base64
import os
import stat
import subprocess
import tempfile

_ASKPASS = """#!/usr/bin/env python3
import os, sys
p = (sys.argv[1] if len(sys.argv) > 1 else "").lower()
print(os.environ.get("MAPK_GIT_USER", "x-access-token") if "username" in p else os.environ.get("MAPK_GIT_SECRET", ""))
"""


class SafeGitError(RuntimeError):
    pass


def load_secret(name="GITHUB_TOKEN"):
    try:
        from google.colab import userdata
        return userdata.get(name)
    except Exception:
        import getpass
        return getpass.getpass("Secret (input hidden): ")


class SafeGit:
    def __init__(self, repo_dir, secret_name="GITHUB_TOKEN", user="x-access-token", secret=None):
        self.repo = str(repo_dir)
        self._secret = secret if secret is not None else load_secret(secret_name)
        self._user = user
        self._dir = tempfile.mkdtemp(prefix="askpass_")
        self._script = os.path.join(self._dir, "askpass.py")
        with open(self._script, "w") as fh:
            fh.write(_ASKPASS)
        os.chmod(self._script, stat.S_IRWXU)

    def __repr__(self):
        return "SafeGit(<redacted>)"

    def _redact(self, text):
        s = self._secret or ""
        if not s:
            return text
        for v in (s, base64.b64encode(s.encode()).decode(), base64.b64encode((self._user + ":" + s).encode()).decode()):
            text = text.replace(v, "***")
        return text

    def _env(self, with_secret):
        env = {k: v for k, v in os.environ.items() if not any(b in k.upper() for b in ("TOKEN", "SECRET", "ASKPASS", "AUTH"))}
        env["GIT_TERMINAL_PROMPT"] = "0"
        if with_secret:
            env["GIT_ASKPASS"] = self._script
            env["MAPK_GIT_USER"] = self._user
            env["MAPK_GIT_SECRET"] = self._secret
        return env

    def _go(self, args, with_secret, cwd=None, show=True):
        try:
            p = subprocess.run(["git"] + list(args), cwd=cwd or self.repo, capture_output=True, text=True,
                               env=self._env(with_secret), timeout=900)
        except Exception:
            raise SafeGitError("git command could not run") from None
        out = self._redact((p.stdout or "") + (p.stderr or "")).strip()
        if show and out:
            print(out)
        if p.returncode != 0:
            raise SafeGitError("git command failed (exit status %d)" % p.returncode)

    def net(self, *args, cwd=None):
        """clone / fetch / push. Uses the credential. Returns None."""
        self._go(args, True, cwd=cwd)

    def local(self, *args):
        """Local git command without credential. Returns None."""
        self._go(args, False)

    def query(self, *args):
        """Read-only local query without credential; returns stripped stdout (never use for remote/config dumps)."""
        if args and args[0] in ("remote", "config"):
            raise SafeGitError("query refuses remote/config")
        try:
            p = subprocess.run(["git", "-C", self.repo] + list(args), capture_output=True, text=True,
                               env=self._env(False), timeout=120)
        except Exception:
            raise SafeGitError("git query could not run") from None
        if p.returncode != 0:
            raise SafeGitError("git query failed")
        return p.stdout.strip()
