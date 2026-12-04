"""After all guarded runs: copy result files from Drive into results/phase3/, write MANIFEST.sha256 (no secrets, no printing of values)."""
import os, shutil, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p3_lib as Z
from mapk.hashing import sha256_file


def main(cfg):
    dst = os.path.join(cfg["repo"], "results", "phase3")
    os.makedirs(dst, exist_ok=True)
    lines = []
    for f in sorted(os.listdir(cfg["out_dir"])):
        if f.endswith(".json"):
            shutil.copy2(os.path.join(cfg["out_dir"], f), os.path.join(dst, f))
            lines.append("%s  %s" % (sha256_file(os.path.join(dst, f)), f))
    open(os.path.join(dst, "MANIFEST.sha256"), "w").write("\n".join(lines) + "\n")
    Z.say("%d result files copied; manifest written" % len(lines))
