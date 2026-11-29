"""Row rules of ADR-003, in the fixed order: alias, STR, PR300/PR500, AUC cap.

Pure functions on DataFrames. Required columns of `rows` (trametinib MTS010 rows only):
depmap_id, row_name, passed_str_profiling; optional auc (response; only the guarded runner supplies it).
Counts returned in `counts` are compared with the Phase 1 audit (EXPECTED_AUDIT) before any real run.
"""
import re

import numpy as np
import pandas as pd

from . import constants as C

# Counts recorded in ADR-003 / ADR-004 (Phase 1 audit output). A mismatch on real data means the inputs differ.
EXPECTED_AUDIT = {
    "n_rows_input": 687, "n_unmapped": 0, "n_after_alias": 685, "n_after_str": 678,
    "n_lines_lost_str": 7, "n_pr500_after_str": 422, "n_pr300_after_str": 256,
    "n_after_pr": 658, "n_pr300_only": 236, "n_eligible": 653,
}
EXPECTED_LINEAGE_COUNTS = {
    "Lung": 105, "Lymphoid": 61, "Esophagus/Stomach": 48, "CNS/Brain": 47, "Skin": 40, "Pancreas": 36,
    "Bowel": 35, "Ovary/Fallopian Tube": 31, "Myeloid": 31, "Head and Neck": 27, "Kidney": 24, "Bone": 23,
    "Breast": 23, "Bladder/Urinary Tract": 22, "Uterus": 22, "Liver": 20, "Soft Tissue": 19,
    "Peripheral Nervous System": 13, "Other_small": 26,
}
EXPECTED_MUTATION_COUNTS = {
    "BRAF_hotspot_any": 56, "NRAS_hotspot_any": 41, "KRAS_hotspot_any": 119,
    "HRAS_hotspot_any": 10, "NF1_damaging_any": 45,
}
EXPECTED_PATIENT_PAIRS = 11


class EligibilityError(ValueError):
    pass


def build_alias_map(model_df, alias_col="ModelIDAlias"):
    """alias -> ModelID from Model.csv.

    [unverified] The cell format of ModelIDAlias is not documented in the pack; this splits on
    commas, semicolons, pipes and whitespace. tools/descriptive check cell prints the two known
    aliases (ACH-000010 -> ACH-000015, ACH-001078 -> ACH-000007; data_contracts.md section 5) to confirm.
    """
    out = {}
    if alias_col not in model_df.columns:
        return out
    for mid, val in zip(model_df["ModelID"], model_df[alias_col]):
        if pd.isna(val):
            continue
        for a in re.split(r"[,;|\s]+", str(val).strip()):
            if a:
                out[a] = mid
    return out


def _str_flag(v):
    if isinstance(v, (bool, np.bool_)):
        return bool(v)
    if v is None or (isinstance(v, float) and np.isnan(v)):
        return None  # missing: kept (ADR-003 excludes only an explicit False)
    s = str(v).strip().lower()
    if s == "true":
        return True
    if s == "false":
        return False
    raise EligibilityError("unrecognised passed_str_profiling value")


def apply_row_rules(rows, model_ids, alias_map, cap=C.AUC_CAP):
    """Return (eligible_rows_before_omics, counts). One row per ModelID or EligibilityError."""
    need = {"depmap_id", "row_name", "passed_str_profiling"}
    if not need.issubset(rows.columns):
        raise EligibilityError("missing required columns")
    model_ids = set(model_ids)
    df = rows.copy().reset_index(drop=True)
    counts = {"n_rows_input": len(df)}

    # 1. map to ModelID; alias rows are dropped when the target has a direct row in the same screen
    ids = df["depmap_id"]
    direct = ids.isin(model_ids)
    via_alias = (~direct) & ids.isin(list(alias_map))
    df["ModelID"] = np.where(direct, ids, ids.map(alias_map))
    unmapped = df["ModelID"].isna() | ~df["ModelID"].isin(model_ids)
    counts["n_unmapped"] = int(unmapped.sum())
    df = df.loc[~unmapped].copy()
    df["via_alias"] = via_alias.loc[df.index].to_numpy()
    has_direct = set(df.loc[~df["via_alias"], "ModelID"])
    drop_alias = df["via_alias"] & df["ModelID"].isin(has_direct)
    df = df.loc[~drop_alias].copy()
    counts["n_after_alias"] = len(df)

    # 2. STR: drop explicit False rows; a line is lost only if all of its rows fail
    flags = df["passed_str_profiling"].map(_str_flag)
    lines_before = set(df["ModelID"])
    df = df.loc[~flags.map(lambda f: f is False)].copy()
    counts["n_after_str"] = len(df)
    counts["n_lines_lost_str"] = len(lines_before - set(df["ModelID"]))

    # 3. PR300 / PR500: keep PR500 where both exist; PR300-only lines stay
    panel = df["row_name"].astype(str).str.extract(r"^(PR300|PR500)_")[0]
    if panel.isna().any():
        raise EligibilityError("row_name with an unknown panel prefix")
    df["panel"] = panel.to_numpy()
    counts["n_pr500_after_str"] = int((df["panel"] == "PR500").sum())
    counts["n_pr300_after_str"] = int((df["panel"] == "PR300").sum())
    has500 = set(df.loc[df["panel"] == "PR500", "ModelID"])
    df = df.loc[~((df["panel"] == "PR300") & df["ModelID"].isin(has500))].copy()
    counts["n_after_pr"] = len(df)
    counts["n_pr300_only"] = int((df["panel"] == "PR300").sum())
    if df["ModelID"].duplicated().any():
        raise EligibilityError("more than one row per ModelID after the PR300/PR500 rule (not specified in ADR-003)")

    # 4. cap AUC at 1.0 (no other transformation); record how many were capped
    if "auc" in df.columns:
        df["auc_raw"] = df["auc"].astype(float)
        counts["n_auc_capped"] = int((df["auc_raw"] > cap).sum())
        df["auc"] = df["auc_raw"].clip(upper=cap)
    return df.reset_index(drop=True), counts


def restrict_to_omics(elig, expr_ids, hotspot_ids, damaging_ids):
    """Keep lines with default-entry expression and both mutation matrices."""
    keep = elig["ModelID"].isin(set(expr_ids)) & elig["ModelID"].isin(set(hotspot_ids)) & elig["ModelID"].isin(set(damaging_ids))
    return elig.loc[keep].reset_index(drop=True)


def audit_mismatches(counts, expected=EXPECTED_AUDIT):
    """Names of audit counts that differ from the Phase 1 record (empty list = reproduced)."""
    return [k for k, v in expected.items() if k in counts and counts[k] != v]
