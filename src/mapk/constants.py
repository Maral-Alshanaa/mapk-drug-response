"""Frozen constants of the preregistration.

Every value below is taken from docs/prereg/PREREG.md, docs/thresholds.md or an ADR.
THRESHOLD_REGISTRY names the source file and a text needle for each value;
tests/test_thresholds_registry.py checks that the needle exists in that file, so a
number that is not in a frozen document cannot be added silently.
"""
import numpy as np

PROJECT = "mapk-drug-response"

# --- data identity (ADR-003, data_contracts.md) ---------------------------------
SCREEN_ID = "MTS010"
TRAMETINIB_BROAD_ID = "BRD-K12343256-001-14-7"
OTHER_SMALL = "Other_small"

# --- MPAS (docs/mpas_definition.md; column names from data_contracts.md section 8) -
MPAS_COLUMNS = {
    "PHLDA1": "PHLDA1 (22822)", "SPRY2": "SPRY2 (10253)", "SPRY4": "SPRY4 (81848)",
    "DUSP4": "DUSP4 (1846)", "DUSP6": "DUSP6 (1848)", "CCND1": "CCND1 (595)",
    "EPHA2": "EPHA2 (1969)", "EPHA4": "EPHA4 (2043)", "ETV4": "ETV4 (2118)",
    "ETV5": "ETV5 (2119)",
}
MPAS_GENES = tuple(MPAS_COLUMNS)
MPAS_SCALE = float(np.sqrt(len(MPAS_GENES)))

# --- B0 mutation indicators (ADR-004) ---------------------------------------------
MUTATION_SPEC = (  # (indicator name, matrix, gene symbol)
    ("BRAF_hotspot_any", "hotspot", "BRAF"),
    ("NRAS_hotspot_any", "hotspot", "NRAS"),
    ("KRAS_hotspot_any", "hotspot", "KRAS"),
    ("HRAS_hotspot_any", "hotspot", "HRAS"),
    ("NF1_damaging_any", "damaging", "NF1"),
)

# --- thresholds ---------------------------------------------------------------------
DELTA_STAR = 0.02
DELTA = 0.01
CI_PERCENT = 95
BOOT_B = 2000
BOOT_B_MIN = 1000
N_FOLDS = 5
N_REPEATS = 10
N_INNER_FOLDS = 5
LAMBDA_LOG10_RANGE = (-2, 2)
LAMBDA_N = 8
SMALL_LINEAGE_N = 10
MIN_MUTATED_LINES = 10
AUC_CAP = 1.0
N_EFF_MIN = 500
RESID_VAR_MIN = 0.25
AUC_COVERAGE_MIN_PERCENT = 95
P2_RECOVERY_MIN = 0.5
P2_REPLICATES = 200
P2_SHARE = 0.02
N2_SIZE = 7
N2_STOP_MIN = 2
N2_MIN_LINES = 400
VARIANCE_FLOOR_QUANTILE = 25
RANDSIG_DRAWS = 1000
RANDSIG_STOP_FRACTION = 0.05
EDGE_SHARE_ADR = 0.20

# --- seed strings (PREREG section 8, ADR-004, ADR-006) --------------------------------
SEED_CV = "mapk-drug-response|cv|v1|{i}"
SEED_CV_INNER = "mapk-drug-response|cv-inner|v1|{outer_seed}|{fold}"
SEED_BOOT = "mapk-drug-response|boot|v1|{analysis_id}"
SEED_P2 = "mapk-drug-response|p2|v1|{r}"
SEED_P2_SIGNS = "mapk-drug-response|p2|v1|{r}|signs"
SEED_P2_FIT = "mapk-drug-response|p2|v1|fit"
SEED_NEGCTRL = "mapk-drug-response|negctrl|v1|"
SEED_RANDSIG = "mapk-drug-response|randsig|v1|{k}"

# --- repository facts (handoff-1) ------------------------------------------------------
PREREG_TAG = "prereg-v1"
PREREG_TAG_COMMIT = "4096380f3a01db7d5c52142de84dea4b02e8ecc5"

# (name, value, source file, needle that must occur in the source file)
THRESHOLD_REGISTRY = [
    ("DELTA_STAR", DELTA_STAR, "docs/thresholds.md", "Smallest effect of interest"),
    ("DELTA", DELTA, "docs/thresholds.md", "Success threshold"),
    ("CI_PERCENT", CI_PERCENT, "docs/thresholds.md", "95%, lower bound > 0"),
    ("BOOT_B", BOOT_B, "docs/thresholds.md", "2000 (minimum 1000)"),
    ("BOOT_B_MIN", BOOT_B_MIN, "docs/thresholds.md", "2000 (minimum 1000)"),
    ("N_FOLDS/N_REPEATS", (N_FOLDS, N_REPEATS), "docs/thresholds.md", "5 folds x 10 repeats"),
    ("N_INNER_FOLDS", N_INNER_FOLDS, "docs/thresholds.md", "5 folds, grouped by PatientID"),
    ("LAMBDA grid", (LAMBDA_LOG10_RANGE, LAMBDA_N), "docs/thresholds.md", "p_eff x logspace(-2, 2, 8)"),
    ("SMALL_LINEAGE_N", SMALL_LINEAGE_N, "docs/thresholds.md", "n < 10 into Other_small"),
    ("MIN_MUTATED_LINES", MIN_MUTATED_LINES, "docs/thresholds.md", ">= 10 mutated eligible lines"),
    ("AUC_CAP", AUC_CAP, "docs/thresholds.md", "AUC cap | 1.0"),
    ("N_EFF_MIN", N_EFF_MIN, "docs/thresholds.md", "n_eff | >= 500"),
    ("RESID_VAR_MIN", RESID_VAR_MIN, "docs/thresholds.md", "Residual MPAS variance 1 − R²(MPAS ~ B0) | >= 0.25"),
    ("AUC_COVERAGE_MIN_PERCENT", AUC_COVERAGE_MIN_PERCENT, "docs/thresholds.md", ">= 95% of eligible lines"),
    ("P2_RECOVERY_MIN/P2_REPLICATES", (P2_RECOVERY_MIN, P2_REPLICATES), "docs/thresholds.md", ">= 0.5 of 200 replicates"),
    ("P2_SHARE", P2_SHARE, "docs/thresholds.md", "injected variance share 0.02 of Var(y)"),
    ("N2_SIZE/N2_STOP_MIN", (N2_SIZE, N2_STOP_MIN), "docs/thresholds.md", "7 compounds, stop at >= 2 positive"),
    ("VARIANCE_FLOOR_QUANTILE", VARIANCE_FLOOR_QUANTILE, "docs/thresholds.md", "25th percentile of AUC SD"),
    ("RANDSIG_DRAWS/STOP", (RANDSIG_DRAWS, RANDSIG_STOP_FRACTION), "docs/thresholds.md", "1000 draws, stop if > 5% meet B0 criterion"),
    ("EDGE_SHARE_ADR", EDGE_SHARE_ADR, "docs/thresholds.md", "> 20% selections at an edge opens an ADR"),
    ("N2_MIN_LINES", N2_MIN_LINES, "docs/decisions/ADR-006-controls-and-gates.md", "at least 400 eligible lines"),
    ("SEED_CV", SEED_CV, "docs/decisions/ADR-004-cv-design-and-models.md", "mapk-drug-response|cv|v1|{i}"),
    ("SEED_P2", SEED_P2, "docs/prereg/PREREG.md", "mapk-drug-response|p2|v1|{r}"),
    ("SEED_NEGCTRL", SEED_NEGCTRL, "docs/decisions/ADR-006-controls-and-gates.md", "mapk-drug-response|negctrl|v1|"),
    ("SEED_RANDSIG", SEED_RANDSIG, "docs/decisions/ADR-006-controls-and-gates.md", "mapk-drug-response|randsig|v1|{k}"),
    ("PREREG_TAG_COMMIT", PREREG_TAG_COMMIT, "docs/handoff/phase-1.md", "4096380f3a01db7d5c52142de84dea4b02e8ecc5"),
]
