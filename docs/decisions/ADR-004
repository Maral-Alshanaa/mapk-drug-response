# ADR-004: Cross-validation design, estimand and models (B0, B1, MPAS)

Status: accepted (pre-freeze draft)
Date: 2026-11-21

## Estimand

ΔR²_oof = R²_oof(B0 + MPAS) − R²_oof(B0), and the same difference for B1.
R²_oof uses pooled out-of-fold residuals; SST uses the mean of the training fold for each test fold.
Per repeat the pooled quantity is computed once; the reported value is the mean over repeats
(per-observation squared-error differences are averaged over repeats before any bootstrap).
CV estimates the performance of models fitted on training sets of this size, not of the single model fitted on all data
(Bates, Hastie and Tibshirani, JASA 2024).

## Primary CV (author-defined)

- Repeated stratified group K-fold within lineage; 5 folds, 10 repeats.
- The unit of splitting is the PatientID group: all cell lines sharing a non-missing PatientID stay in the same fold;
  a missing PatientID makes the line its own group.
- If a PatientID group spans lineages: assign it to the lineage of its largest member, tie broken by the lexicographically
  smallest ModelID; the group is never split across folds.
- Lineage strata: the 18 lineages with n >= 10 plus `Other_small` (all lineages with n < 10, no exclusion).
- Repeat seeds: `seed_i = int(sha256("mapk-drug-response|cv|v1|{i}")[:8], 16)` for i = 0..9.
- Observed structure (primary 653 lines): 11 PatientID groups with two lines each (22 lines), none spanning lineages,
  three spanning both PR300 and PR500; the PatientID column has no missing value among eligible lines.
- PatientID definition: DepMap README, "unique identifier for models derived from the same tissue sample" (source-verified).

| Lineage level | n |
|---|---|
| Lung | 105 |
| Lymphoid | 61 |
| Esophagus/Stomach | 48 |
| CNS/Brain | 47 |
| Skin | 40 |
| Pancreas | 36 |
| Bowel | 35 |
| Ovary/Fallopian Tube | 31 |
| Myeloid | 31 |
| Head and Neck | 27 |
| Kidney | 24 |
| Bone | 23 |
| Breast | 23 |
| Bladder/Urinary Tract | 22 |
| Uterus | 22 |
| Liver | 20 |
| Soft Tissue | 19 |
| Peripheral Nervous System | 13 |
| Other_small | 26 (Thyroid 7, Pleura 7, Biliary Tract 6, Prostate 3, Cervix 1, Fibroblast 1, Ampulla of Vater 1) |

`Other_small` is a pooled category, not a lineage; the original lineage is kept in metadata for descriptive work.

## Sensitivity and secondary CV

- Sensitivity: cell-line (ModelID) splitting instead of PatientID groups.
- Secondary (descriptive, no success criterion): leave-lineage-out. Each of the 18 real lineages is held out in turn;
  `Other_small` always stays in training; lineage is removed from B0 (mutation indicators only).
  ΔR²_oof is pooled over held-out lines; per-lineage ΔR² is reported and lineages with n < 30 are flagged unstable.
  No PatientID bootstrap and no lineage bootstrap interval is used as a primary interval.
- Exploratory (no criterion): within-lineage ΔR² for the nine lineages with n >= 30
  (Lung, Lymphoid, Esophagus/Stomach, CNS/Brain, Skin, Pancreas, Bowel, Ovary/Fallopian Tube, Myeloid).

## B0 (author-defined)

Intercept + lineage (19 levels incl. `Other_small`) + binary mutation indicators:
BRAF_hotspot_any, NRAS_hotspot_any, KRAS_hotspot_any, HRAS_hotspot_any, NF1_damaging_any, where any = (matrix value >= 1).
The DepMap README codes 1 as sum of allele fractions <= 0.95 and 2 as > 0.95, so 1 vs 2 differs in allele fraction, not functional strength.
Inclusion rule: at least 10 mutated eligible lines, evaluated once on the primary 653 lines and frozen;
a column that is constant within a training fold is dropped in that fold.
Counts on the 653 lines: BRAF 56 (48+8), NRAS 41 (34+7), KRAS 119 (80+39), HRAS 10 (8+2), NF1 damaging 45 (20+25);
MAP2K1 hotspot has 3 and is excluded by the rule (not for lack of biological interest).
Model: OLS. No `panel` term (sensitivity "B0 + panel").

## MPAS (see docs/mpas_definition.md)

Ten genes, MPAS = sum(z_i)/sqrt(10). z-scores use the 2,130 default-entry expression lines as reference,
ddof = 1, global scaling (not within lineage). This is response-free and fixed before the folds.
Spearman between this reference and the 712-line reference was 0.9999 (Phase 0), so the choice is numerically immaterial.
Lineage explains about 53% of MPAS variance on the 712-line Phase 0 set (eta² 0.531); recomputation on the primary set is a Phase 2 descriptive step.

## B1 (author-defined)

- Features: all protein-coding gene columns of the expression matrix except the 10 MPAS genes (log2(TPM+1)).
- Inside every outer training fold: drop zero-variance features, standardize, residualize expression and outcome on B0
  (Frisch–Waugh), fit ridge to the residualized outcome (no re-standardization after residualization), recover B0
  coefficients by OLS on y − X_E γ̂.
- With B0 unpenalized (including the intercept) this is algebraically identical to the joint fit
  min ||y − X0 b − X_E g||² + λ||g||²; a unit test compares them (tolerance 1e-8; the Colab run gave 3.4e-14).
- λ: 5-fold inner CV grouped by PatientID, minimum inner MSE, grid λ = p_eff × logspace(−2, 2, 8) where p_eff is the number
  of features kept in the fold. Share of selections at a grid edge is recorded; above 20% opens an ADR (no silent change).
- B1 + MPAS: MPAS enters unpenalized; λ is the value selected for B1 and is reused (no separate selection).
- Everything (variance filter, standardization, residualization, λ selection) happens inside the outer training fold;
  the only step outside is MPAS z-scoring against the response-free 2,130-line reference.

## Alternatives considered

Leave-lineage-out as primary (rejected: it cannot hold lineage in B0, so MPAS would proxy lineage); cell-line splitting as primary
(rejected: possible leakage between models from the same sample); adapting the number of folds per lineage (rejected: researcher degree of freedom).
