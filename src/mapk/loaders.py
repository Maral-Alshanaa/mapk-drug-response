"""Chunked CSV readers that keep memory low and never read response values by default.

- Omics matrices (expression, hotspot, damaging): read only default-entry rows (IsDefaultEntryForModel == "Yes")
  and, optionally, selected ModelIDs / columns, in chunks.
- Dose-response curve file: rows of one screen and one compound; the response columns auc, ic50, ec50 are
  read only with allow_response=True (the guarded official runner is the only caller that sets it).
Column names come from data_contracts.md; a missing column raises LoaderError.
"""
import re

import pandas as pd

META_COLS = ("Unnamed: 0", "SequencingID", "ModelConditionID", "ModelID", "IsDefaultEntryForMC", "IsDefaultEntryForModel")
RESPONSE_COLS = ("auc", "ic50", "ec50")
CURVE_ID_COLS = ("depmap_id", "screen_id", "broad_id", "row_name", "passed_str_profiling")


class LoaderError(RuntimeError):
    pass


def read_header(path):
    return list(pd.read_csv(path, nrows=0).columns)


def resolve_symbol_column(header, symbol):
    """The single header entry that starts with 'SYMBOL (' (exactly one, else LoaderError)."""
    hits = [c for c in header if re.match(r"^" + re.escape(symbol) + r" \(", c)]
    if len(hits) != 1:
        raise LoaderError("expected exactly one column for %s, found %d" % (symbol, len(hits)))
    return hits[0]


def read_omics(path, gene_columns=None, model_ids=None, chunksize=256, default_only=True):
    """Return a DataFrame indexed by ModelID with the requested gene columns (all genes if None).

    Rows with IsDefaultEntryForModel == "Yes" only (one row per ModelID is verified). Values float64.
    """
    header = read_header(path)
    for c in ("ModelID", "IsDefaultEntryForModel"):
        if c not in header:
            raise LoaderError("missing column " + c)
    genes = [c for c in header if c not in META_COLS] if gene_columns is None else list(gene_columns)
    absent = [g for g in genes if g not in header]
    if absent:
        raise LoaderError("%d requested gene column(s) not in file" % len(absent))
    use = ["ModelID", "IsDefaultEntryForModel"] + genes
    dtype = {"ModelID": str, "IsDefaultEntryForModel": str}
    dtype.update({g: "float64" for g in genes})
    wanted = None if model_ids is None else set(model_ids)
    parts = []
    for ch in pd.read_csv(path, usecols=use, dtype=dtype, chunksize=chunksize):
        m = ch["IsDefaultEntryForModel"].eq("Yes") if default_only else pd.Series(True, index=ch.index)
        if wanted is not None:
            m &= ch["ModelID"].isin(wanted)
        if m.any():
            parts.append(ch.loc[m, ["ModelID"] + genes])
    if not parts:
        raise LoaderError("no rows selected")
    out = pd.concat(parts, ignore_index=True)
    if out["ModelID"].duplicated().any():
        raise LoaderError("more than one default row per ModelID")
    return out.set_index("ModelID")


def read_model_table(path):
    df = pd.read_csv(path, dtype=str)
    for c in ("ModelID", "PatientID", "OncotreeLineage"):
        if c not in df.columns:
            raise LoaderError("Model table lacks column " + c)
    if df["ModelID"].duplicated().any():
        raise LoaderError("ModelID is not unique")
    return df


def read_curve_rows(path, screen_id, broad_id, allow_response=False, chunksize=100000):
    """Rows of one screen/compound from the curve-parameter file. Response columns only if allow_response."""
    header = read_header(path)
    miss = [c for c in CURVE_ID_COLS if c not in header]
    if miss:
        raise LoaderError("curve file lacks column(s): " + ", ".join(miss))
    use = list(CURVE_ID_COLS)
    if allow_response:
        if "auc" not in header:
            raise LoaderError("curve file lacks auc")
        use.append("auc")
    parts = []
    for ch in pd.read_csv(path, usecols=use, dtype={"depmap_id": str, "screen_id": str, "broad_id": str,
                                                    "row_name": str, "passed_str_profiling": str}, chunksize=chunksize):
        m = ch["screen_id"].eq(screen_id) & ch["broad_id"].eq(broad_id)
        if m.any():
            parts.append(ch.loc[m])
    if not parts:
        raise LoaderError("no rows for the requested screen/compound")
    return pd.concat(parts, ignore_index=True)
