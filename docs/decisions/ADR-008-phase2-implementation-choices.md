# ADR-008: Implementation choices left open by the frozen documents (Phase 2)

Status: accepted with the `code-v1` tag. Type: implementation detail, not a deviation.

## Context
PREREG.md, thresholds.md and ADR-003 to ADR-006 (tag `prereg-v1`) fix every analysis rule and threshold. They leave
mechanical details open. This ADR lists the details chosen in `src/mapk`; the same list is in the header of
`src/mapk/__init__.py`. No threshold was added: `tests/test_thresholds_registry.py` checks that every numeric constant in
`src/mapk/constants.py` occurs in the frozen document named in `THRESHOLD_REGISTRY`.

## Choices
See the numbered list in `src/mapk/__init__.py` (items 1 to 14). Two points deserve attention:

1. Inner lambda selection re-standardises inside each inner fold. The Phase 1 simulation code standardised once per outer
   fold. The new procedure is stricter (no inner test row influences its own fit) and follows the wording of ADR-004
   ("everything happens inside the outer training fold"); simulated power is not expected to change materially.
2. `N2_MIN_LINES = 400` exists only in ADR-006, not in thresholds.md. It is used as written in ADR-006.

## Not a deviation because
Each choice implements a rule without changing which analysis is run, which threshold is used, or how a result is classified.
If a later phase finds that one of them changes a result materially, it is reported as a deviation ADR then.

## Known limits (Phase 3 inputs)
- ModelIDAlias cell format is [unverified]; a descriptive check on Model.csv is required before the eligibility step.
- The N2 draw cannot be reproduced here (broad_ids and MOA strings are real metadata); Phase 3 must reproduce the ADR-006
  table from metadata only before using it.
- P2 with 200 replicates is the most expensive control (see handoff for measured cost).
- Not implemented in Phase 2 (Phase 5): leave-lineage-out, within-lineage analysis, B0+panel, HTS002 sensitivities.
