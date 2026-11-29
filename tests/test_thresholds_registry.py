import os
import re

import pytest

from mapk import constants as C

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def _norm(s):
    return re.sub(r"\s+", " ", s)


@pytest.mark.parametrize("name,value,src,needle", C.THRESHOLD_REGISTRY, ids=[r[0] for r in C.THRESHOLD_REGISTRY])
def test_value_has_frozen_source(name, value, src, needle):
    with open(os.path.join(ROOT, src), encoding="utf-8") as fh:
        text = _norm(fh.read())
    assert _norm(needle) in text, "%s: needle not found in %s" % (name, src)


def test_frozen_manifest_matches_files():
    from mapk.guards import _sha_bytes
    import json
    man = json.load(open(os.path.join(ROOT, "config", "frozen_files.json")))
    for f in man["files"]:
        assert _sha_bytes(open(os.path.join(ROOT, f["path"]), "rb").read()) == f["sha256"]
