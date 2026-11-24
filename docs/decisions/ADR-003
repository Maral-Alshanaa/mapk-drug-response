# ADR-003: Primary response source, measure and row rules

Status: accepted (pre-freeze draft)
Date: 2026-11-21
Supersedes nothing. Builds on ADR-001 (candidate datasets) and ADR-002 (acquisition notes).

## Context

The Phase 0 audit located trametinib in the PRISM Repurposing 20q2 secondary curve-parameter file
(screens HTS002 and MTS010) and in no PRISM Public 24Q2 table (absence of evidence only, see data_contracts.md).
GDSC1/GDSC2 and CTRP register trametinib (GDSC1:1372, GDSC2:1372, CTRP:687418 in DepMap PortalCompounds)
but those files were not downloaded.

## Decision

1. Primary response: PRISM Repurposing 20q2 secondary screen, `screen_id` = MTS010, compound
   `broad_id` = BRD-K12343256-001-14-7 (trametinib), measure `auc`.
2. Reasons: the PRISM README recommends MTS010 when available (770 cell lines, 192 oncology compounds);
   AUC has no missing values; IC50 is missing in 204 of 687 MTS010 rows and the reason is not documented.
   MTS010 was not part of the analysis in Corsello et al. (stated in the README), so that paper describes the platform only.
3. Row rules, applied in this fixed order:
   1. Map `depmap_id` to `ModelID` and resolve aliases: if a target model has a direct-identifier row in the same screen,
      drop rows associated with an alternate identifier. Do not drop a model solely because it lacks a direct row.
   2. STR quality: exclude rows with `passed_str_profiling == False`; drop a cell line only if all of its MTS010 rows fail.
   3. PR300/PR500: for a line represented by both, retain the PR500 row and drop the PR300 row.
      Lines present only in PR300 remain in the primary analysis.
   4. Cap AUC at 1.0. No winsorization, no transformation, no response-dependent filtering.
   Any later change requires a deviation ADR.
4. AUC values from different sources are never pooled (definitions differ).

## Observed counts (recorded from the Phase 1 audit output, no response value printed)

| Step | Rows | Note |
|---|---|---|
| MTS010 trametinib rows | 687 | 0 unmapped ids |
| After alias rule | 685 | 2 alias-mapped rows removed |
| After STR rule | 678 | 7 rows failed; 7 lines had no row left |
| Panels after STR | PR500 422 / PR300 256 | |
| After PR300/PR500 rule | 658 | 20 duplicate PR300 rows dropped; 422 PR500 lines and 236 PR300-only lines |
| With default-entry expression, hotspot and damaging matrices | 653 eligible lines | primary n |
| Eligible lines with non-missing AUC | 653 of 653 | counts only |

## Provenance of the choices

- The PR500-at-duplicates rule follows operational guidance on the DepMap forum (not citable): status author-defined.
  The Broad PRISM processing repository keeps PR300 and PR500 as separate input sets (found). A claim that the cell set is
  derived from the compound plate name with a PR500 default was not verified and is not used.
- The STR, alias and cap rules are author-defined.

## Known limits

- The README lists a `convergence` column that is absent from the curve file, so non-converged fits cannot be filtered;
  filtering on r2 would be response-dependent and is excluded from the primary analysis.
- The README defines `auc` only as the area under the dose-response curve (four-parameter log-logistic fit, drc);
  the MTS010-specific dose range was not verified.
- n = 653 is a count after the rules; the full eligibility script is a Phase 2 deliverable.

## Registered alternatives (descriptive sensitivities, see PREREG.md)

PR300 preferred at duplicates; mean of PR300/PR500; include failed-STR rows; no AUC cap; HTS002 only;
MTS010+HTS002 pooled; IC50 complete cases; GDSC2/CTRP as separate external replication if downloaded.
