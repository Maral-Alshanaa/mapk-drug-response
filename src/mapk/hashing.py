"""SHA-256 helpers, seed derivation and the data-file integrity guard."""
import csv
import hashlib
import os
import re

from . import constants as C


class DataIntegrityError(RuntimeError):
    pass


def sha256_file(path, chunk=1 << 20):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            b = fh.read(chunk)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()


def seed_from_string(s):
    """int(sha256(s)[:8], 16): the seed convention of ADR-004 / PREREG section 8."""
    return int(hashlib.sha256(s.encode("utf-8")).hexdigest()[:8], 16)


def cv_seed(i):
    return seed_from_string(C.SEED_CV.format(i=i))


def cv_seeds(n=C.N_REPEATS):
    return [cv_seed(i) for i in range(n)]


def read_manifest(manifest_csv):
    """data/manifest.csv -> {path: (sha256, size_bytes)} (columns path, sha256, size_bytes)."""
    out = {}
    with open(manifest_csv, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            out[row["path"]] = (row["sha256"], int(row["size_bytes"]))
    return out


def read_freeze_yaml(freeze_yaml):
    """Minimal reader for the flat `files:` list of config/data_freeze.yaml (no PyYAML needed)."""
    out, cur = {}, None
    with open(freeze_yaml, encoding="utf-8") as fh:
        for line in fh:
            m = re.match(r"\s*-\s*path:\s*(\S+)", line)
            if m:
                cur = m.group(1)
                out[cur] = {}
                continue
            m = re.match(r"\s+(sha256|size_bytes):\s*(\S+)", line)
            if m and cur is not None:
                out[cur][m.group(1)] = m.group(2)
            if line.startswith("analysis_choices"):
                break
    return {p: (v["sha256"], int(v["size_bytes"])) for p, v in out.items()}


def check_manifest_consistency(manifest_csv, freeze_yaml):
    """The manifest and the Phase 0 freeze file must agree on every shared path."""
    a, b = read_manifest(manifest_csv), read_freeze_yaml(freeze_yaml)
    bad = [p for p in b if p in a and a[p] != b[p]]
    missing = [p for p in b if p not in a]
    if bad or missing:
        raise DataIntegrityError("manifest and freeze file disagree (%d differ, %d missing)" % (len(bad), len(missing)))
    return True


def check_data_files(manifest_csv, data_root, rel_paths):
    """Verify size and sha256 of the listed files (paths as stored in the manifest, relative to data_root's parent).

    `rel_paths` are manifest keys such as 'data/raw/depmap_26Q3/Model.csv'; the file is read from
    os.path.join(data_root, key). Returns {key: sha256}. Raises DataIntegrityError without echoing hashes.
    """
    man = read_manifest(manifest_csv)
    got = {}
    for key in rel_paths:
        if key not in man:
            raise DataIntegrityError("file not in manifest: %s" % key)
        path = os.path.join(data_root, key)
        if not os.path.isfile(path):
            raise DataIntegrityError("file missing: %s" % key)
        want_sha, want_size = man[key]
        if os.path.getsize(path) != want_size:
            raise DataIntegrityError("size mismatch: %s" % key)
        if sha256_file(path) != want_sha:
            raise DataIntegrityError("sha256 mismatch: %s" % key)
        got[key] = want_sha
    return got


def combined_input_sha(hashes):
    """One sha256 for a set of inputs: sha256 of sorted 'path:sha' lines (documented in ADR-008)."""
    return sha256_bytes("\n".join(sorted("%s:%s" % kv for kv in hashes.items())).encode("utf-8"))
