"""Step 3b (response-free): record the random-signature exclusion gene sets (ADR-009 G7).
Files are placed by the author under data/raw/gene_sets/ (see p3_lib.GENE_SET_FILES). This script hashes them,
appends rows to data/manifest.csv, and writes config/exclusion_sets.json. `meta` (release/source strings) comes from the author."""
import csv, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p3_lib as Z
from mapk.hashing import read_manifest, sha256_file


def parse_genes(path):
    genes = set()
    if path.endswith(".gmt"):
        for line in open(path, encoding="utf-8"):
            parts = line.rstrip("\n").split("\t")
            genes.update(g for g in parts[2:] if g)
    else:  # progeny tsv: columns source, target, weight; keep the MAPK pathway rows only
        import pandas as pd
        df = pd.read_csv(path, sep="\t")
        if not {"source", "target"} <= set(df.columns):
            raise Z.ScriptError("PROGENy file needs columns source and target")
        genes.update(df.loc[df["source"].astype(str).str.upper() == "MAPK", "target"].astype(str))
    return sorted(genes)


def main(cfg, meta):
    """meta: {set_name: 'release or source text typed by the author'} for all four sets."""
    out, man = {}, read_manifest(cfg["data_manifest_csv"])
    for name, rel in Z.GENE_SET_FILES.items():
        p = os.path.join(cfg["data_root"], rel)
        if not os.path.isfile(p):
            raise Z.ScriptError("gene-set file missing (random-signature control cannot run): " + name)
        if name not in meta or not meta[name]:
            raise Z.ScriptError("source/release string missing for " + name)
        genes = parse_genes(p)
        if not genes:
            raise Z.ScriptError("no genes parsed for " + name)
        sha, size = sha256_file(p), os.path.getsize(p)
        out[name] = dict(path=rel, sha256=sha, size_bytes=size, n_genes=len(genes), source=meta[name], genes=genes)
        if rel not in man:
            with open(cfg["data_manifest_csv"], "a", newline="", encoding="utf-8") as fh:
                csv.writer(fh, lineterminator="\r\n").writerow([rel, sha, size, meta[name], "", "gene set for ADR-009 G7"])
    with open(os.path.join(cfg["repo"], "config", "exclusion_sets.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1, sort_keys=True)
    for k, v in out.items():
        Z.say("%s: %d genes, sha256 %s" % (k, v["n_genes"], v["sha256"]))
