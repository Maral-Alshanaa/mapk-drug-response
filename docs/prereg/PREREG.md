# Preregistration: does MPAS add out-of-sample value for trametinib sensitivity?

Status: FROZEN by the annotated tag `prereg-v1`, applied to the merge commit of the pull request that contains this text. Any change after the tag requires a deviation ADR.
Date of draft: 2026-11-21. Decisions are recorded in ADR-003 to ADR-006; thresholds in docs/thresholds.md; sources in docs/prereg/literature.md.

## 1. Question and hypothesis

Does the published MAPK Pathway Activity Score (MPAS; Wagle et al. 2018, npj Precision Oncology, doi 10.1038/s41698-018-0051-4) add out-of-sample
predictive value for trametinib sensitivity in cancer cell lines beyond (B0) lineage plus named mutations and (B1) a broader expression baseline
that excludes the MPAS genes? The hypothesis comes from the published MPAS paper, not from an earlier analysis of the author (see docs/history.md).
A single success does not establish biological or clinical validity.

## 2. Blinding

Until Phase 3 no association between MPAS (or any MAPK gene or score) and any drug response was or will be computed; only descriptive statistics of each
variable separately. Phase 1 used synthetic data only. No analysis code on real data exists before the tag.

## 3. Data and eligibility (ADR-003)

PRISM Repurposing 20q2 secondary screen MTS010, trametinib (BRD-K12343256-001-14-7), measure AUC; DepMap 26Q3 expression, hotspot and damaging mutation matrices
(default entries); row rules in fixed order alias, STR, PR300/PR500, AUC cap at 1.0. Primary n = 653 lines (653 with non-missing AUC).

## 4. Estimand and models (ADR-004)

ΔR²_oof = R²_oof(B0 + MPAS) − R²_oof(B0), and the same with B1. B0 = lineage (19 levels incl. Other_small) + BRAF/NRAS/KRAS/HRAS hotspot-any + NF1 damaging-any,
OLS. B1 = B0 unpenalized + ridge on all protein-coding genes except the 10 MPAS genes (Frisch–Waugh implementation, λ shared with B1 + MPAS).
MPAS = sum of 10 z-scores / sqrt(10), reference = 2,130 default-entry lines, ddof = 1.

## 5. Cross-validation (ADR-004)

Repeated stratified group 5-fold CV within lineage, 10 repeats, grouped by PatientID, small lineages (n < 10) pooled as Other_small, seeds derived by SHA-256.
Sensitivity: cell-line splitting. Secondary descriptive: leave-lineage-out. Exploratory: within-lineage ΔR² for lineages with n >= 30.

## 6. Success criterion and interval (ADR-005)

An estimator succeeds if ΔR²_oof >= δ = 0.01 and the lower bound of the 95% grouped-bootstrap interval (2000 replicates; PatientID groups) is > 0.
The claim "MPAS adds value" requires B0 and B1 both to succeed. Planning effect Δ* = 0.02.

## 7. Preconditions (checked before the official run)

| Condition | Value | If not met |
|---|---|---|
| n_eff (lines with AUC) | >= 500 | analysis reported descriptively, no claim |
| 1 − R²(MPAS ~ B0) in-sample (response-free: uses no drug-response variable, including AUC, IC50 or any other PRISM endpoint) | >= 0.25 | result labelled "not informative" |
| MPAS genes present with values | 10 of 10 in 100% of eligible lines | stop |
| AUC non-missing among eligible lines | >= 95% | stop and ADR |

## 8. Controls and gates (ADR-006)

Hard stops: P2 recovery < 0.5; 2 or more of 7 N2 compounds positive; more than 5% of 1000 matched random signatures meeting the B0 criterion.
Flags without stop: P1 failure (Spearman not negative in at least 2 of 3 MEK inhibitors); exactly 1 N2 positive (investigation mandatory); any N1 association.
Mandatory disclosures: MPAS rank among random signatures; power of the closest simulated scenario given R²_oof(B0) of trametinib.

### P2 construction (fixed before the tag; Phase 3; real covariates)

1. Fit the primary B1 pipeline on all eligible lines: ŷ_B1 = fitted values of the full-data fit. e_i = out-of-fold residual of the primary B1 model
   from repeat 0 (seed_0). The response enters only through this baseline.
2. MPAS_resid = residual of MPAS after OLS on the full B0 design matrix (intercept, lineage dummies, mutation indicators) and on the full-data fitted
   expression component ŷ_E = X_E γ̂ (a single vector). It is orthogonal to the B0 column space and to ŷ_E by construction. It is NOT orthogonal to the
   individual expression features (impossible when p exceeds n), so the primary B1 can absorb part of it.
3. Replicate r = 1..200: multiply the residuals of every PatientID group by one independent Rademacher sign (wild bootstrap; keeps pair dependence and
   lineage heteroscedasticity, assumes symmetric residuals): e*_i = s_g(i) e_i. Then y*_r = ŷ_B1 + e*_r + c · MPAS_resid with
   c = sqrt(0.02 · Var(y)) / sd(MPAS_resid), so the injected variance share equals 0.02 of Var(y). Any real MPAS association in the residuals is destroyed by the sign flips.
4. Run the full primary pipeline (B0, B1, interval procedure) on each y*_r with fold seeds `int(sha256("mapk-drug-response|p2|v1|{r}")[:8], 16)`.
   Recovery = fraction of replicates meeting the joint success criterion. Gate: recovery < 0.5 stops the programme.
5. Limits: the realized increment over B1 depends on how much of MPAS_resid B1 absorbs, so 0.02 is an injected variance share, not an exact population
   increment over B1; the total variance of y* can slightly exceed that of y (out-of-fold residuals added to in-sample fitted values); the check is
   conditional on the assumed model. It is a pipeline recovery check, not real power.

## 9. Exhaustive outcome table (single official run)

Per estimator: S = success (>= δ and lower bound > 0); D = detectable but below δ (lower bound > 0, estimate < δ); N = not detectable (lower bound <= 0).

| B0 \ B1 | S | D | N |
|---|---|---|---|
| S | Claim supported | Not supported: increment over B1 detectable but below δ | Not supported: MPAS signal captured by the broader expression baseline |
| D | B1-only success: not supported (the claim requires both); report both estimates | Not supported: small increment over both baselines | Not supported: MPAS adds a detectable but sub-threshold increment over B0, but no detectable increment over B1 |
| N | B1-only success: not supported (the claim requires both); report both estimates | B1-only detectable increment: not supported; report both estimates | No detectable added value (interpret with the disclosed power) |

B1-only outcomes are not anomalies: in stage 1a at ρ = 0 and ΔR² = 0.02 (δ = 0.01) the B1 criterion alone was met in 90% of datasets, the B0 criterion in 80% and the joint rule in 78%, because the expression baseline removes outcome noise. They are reported with both estimates and never count as support.

Labels attached to any cell: P1 failed; one N2 positive; precondition "not informative"; n_eff < 500.
A negative result means "no effect, or an effect smaller than about 0.02".

## 10. Preregistered sensitivities (descriptive; they never change the primary result)

1. PR300 preferred at duplicates. 2. Mean of PR300/PR500. 3. Include failed-STR rows. 4. No AUC cap (report number capped). 5. HTS002 only. 6. MTS010 + HTS002 pooled (priority: the MTS010 row; HTS002 only for lines absent from MTS010). Items 5 and 6 are preregistered only if the required HTS002 fields are verified in Phase 2; if they are absent or incompatible, the sensitivity is reported as not executable with the reason documented in an ADR. 7. IC50 complete cases (response-dependent by nature).
8. Cell-line splitting. 9. B0 + panel. 10. Leave-lineage-out. 11. GDSC2/CTRP as separate external replication, only if downloaded.
12. Phase 5: full-refit bootstrap with out-of-bag evaluation as a check of the interval.

## 11. Explicitly exploratory

Within-lineage ΔR² (lineages n >= 30: Lung, Lymphoid, Esophagus/Stomach, CNS/Brain, Skin, Pancreas, Bowel, Ovary/Fallopian Tube, Myeloid);
within-lineage MPAS variance; RAF inhibitors; N1 (PI3K inhibitors); MPAS × mutation interaction; any analysis not listed above.

## 12. Power and GO (ADR-005)

Synthetic power: joint power 0.78 at (Δ*, δ) = (0.02, 0.01) in the reference scenario (R²(B0) = 0.5, vE = 0.10, ρ = 0); range 0.51 to 0.92 across scenarios.
Rule: NO-GO if the reference power is below 0.5 under the final interval procedure. Decision: GO. Power may be slightly optimistic (positive bias, p = 500, 3 repeats).

## 13. Stop and deviation rules

Any change after the tag requires a deviation ADR. One official run per analysis, guarded by a lock file; an interrupted run that produced no metric or
result file is not counted and is documented in an ADR. Work happens on branches with a PR to main; tags freeze.

## 14. Known limits

Synthetic power rests on assumptions (not real-data power); the interval is the naive grouped bootstrap on out-of-fold predictions (conservative in simulation,
not validated on real data; Phase 5 check); P2 estimates recovery under an assumed model; the PROGENy implementation and MSigDB hashes are unresolved;
thiotepa's annotation is unverified; the HTS002 priority rule was not checked against HTS002 columns; AUC definitions differ between sources.

## 15. Items to close before Phase 3 (do not alter thresholds)

Record MSigDB version, gene-set sizes and sha256 (KEGG_MAPK_SIGNALING_PATHWAY, HALLMARK_KRAS_SIGNALING_UP/DN) and the PROGENy source; verify thiotepa in the Repurposing Hub;
descriptive count of panel by lineage; Zotero verification of Cohen 1988 and Efron and Tibshirani 1993 (page numbers); save eligibility script and tests in Phase 2.
