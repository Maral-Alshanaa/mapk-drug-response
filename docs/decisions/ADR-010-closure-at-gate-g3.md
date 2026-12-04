# ADR-010: Project closed at pre-registered gate G3 (before any response value was read)

Status: accepted. Date: 2026-11-30.
Decision by the author: stop the project here and publish the repository as a documented early termination.

## What this is
The study asked whether the MAPK pathway activity score (MPAS) adds out-of-sample value for trametinib sensitivity in
DepMap/PRISM. The protocol was pre-registered (tag `prereg-v1`), implemented and tested on synthetic data (tag `code-v1`),
and Phase 3 (gated controls) was prepared under ADR-009. Phase 3 stopped at gate G3 of ADR-009: the frozen N2 table of ADR-006
could not be reproduced from the data.

## Not done (stated explicitly)
- No drug-response (AUC) value was read in Phase 3. No MPAS-versus-trametinib association was computed, in any form.
- P1, N2, matched random signatures, P2 and R2_oof(B0) were not run. Phase 4 and 5 were not started.
- The study therefore has no result about MPAS. This is an early termination, not a negative finding.

## Observed (response-free, Phase 3)
- Verification passed: 7 frozen files, 17 data files hashed against `data/manifest.csv`, tags and `src/mapk` unchanged since `code-v1`.
- Eligibility, lineage, mutation, PatientID-pair, MPAS-coverage and residual-variance checks did not fail.
- The three P1 compounds each resolve to one `broad_id` (selumetinib, cobimetinib, AS-703026).
- N2 pool: 185 compounds with at least 400 MTS010 rows (ADR-006: 174); 178 with a MOA (ADR-006: 48 in 35 classes);
  41 compounds in 26 classes after the exclusion patterns (ADR-006: 31 in 18). The first rank differed.
- All 31 compounds of the ADR-006 table exist in the data with the same MOA class and at least 400 rows. The 10 extra compounds
  of today's pool are 9 compounds with 400 to 454 rows and thiotepa (637 rows, MOA "cytochrome P450 inhibitor" in the file).
- `controls.N2_NAME_OVERRIDES["thiotepa"] = "alkylating agent"` matches no exclusion pattern, while the frozen table does not contain thiotepa.
- Tested and rejected as the missing definition of the pool: raw rows, rows after the ADR-003 row rules, rows after the rules and omics
  restriction, and MOA from the 20q2 primary-screen file (exact or 13-character join).
- Untested hypothesis: "400 eligible lines" meant lines shared with the 653 trametinib-eligible lines.

## Why the project stopped
Changing the pool definition or the thiotepa handling after the fact would be a protocol deviation that needs a new code tag and
a new ADR. The author chose not to continue. The frozen documents and code are left unchanged.

## For anyone continuing
Start by deciding the N2 pool definition (the untested hypothesis above), then handle thiotepa through a deviation ADR and `code-v2`.
Gene-set files for the random-signature control (KEGG_MAPK, HALLMARK_KRAS UP/DN, PROGENy MAPK) were never obtained.
