# ADR-007: Post-tag correction of ADR file names

Status: accepted
Date: 2026-11-27
Classification: non-substantive deviation after tag `prereg-v1` (file names only; no content, threshold or analysis change).

## Context

In the tag commit `4096380f3a01db7d5c52142de84dea4b02e8ecc5` the files for ADR-003 to ADR-006 were stored as `docs/decisions/ADR-003`, `ADR-004`, `ADR-005`, `ADR-006`
(no descriptive suffix and no `.md` extension). The package that was reviewed contained the long names with the `.md` extension; the cause of the
difference is not confirmed (most likely the download or re-compression of the package). The sha256 values of the stored files equal those of the reviewed files.
The tag message lists the short names with their hashes.

## Decision

Rename the four files with `git mv` in a pull request merged after the tag. The tag is not moved or recreated. Every hash is checked before and after the rename.

| Name in the tag commit | Corrected name | sha256 (unchanged) |
|---|---|---|
| docs/decisions/ADR-003 | docs/decisions/ADR-003-primary-response-and-row-rules.md | 5509dc236e4b7ca97cc5cf769d05ef7610a3999b23fbc95a5078bc7edaa61d3c |
| docs/decisions/ADR-004 | docs/decisions/ADR-004-cv-design-and-models.md | 86e4a28a7ff559a9d889ecd95eb1fc4f97e91eecfcd42d6b3ccd5df4b2f6bd99 |
| docs/decisions/ADR-005 | docs/decisions/ADR-005-ci-procedure-power-and-go.md | 2bd4359ae87dce36ada1ab84602af4e06ac5f187a16bbfd9ab99e5e1c23a5bec |
| docs/decisions/ADR-006 | docs/decisions/ADR-006-controls-and-gates.md | 56251c26b90ef72a275e3025e536410eecc00b304fa16a77e906a4cb472bc08a |

The frozen `docs/prereg/PREREG.md` (sha256 748b4a168c25e4358f29786766e9f5a85ca82d466857f221d6985f8a154320a2) is unchanged by this pull request.

## Consequences

The frozen state is reproducible with `git show prereg-v1:docs/decisions/ADR-003` (and the same for 004 to 006), or by matching the hashes above.
