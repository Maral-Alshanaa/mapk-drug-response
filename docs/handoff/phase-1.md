# Handoff: Phase 1 (preregistration and power simulation)

Written: 2026-11-27 11:51 UTC. Status: preregistration frozen at tag `prereg-v1`.

## What was done

- Literature table and sources: docs/prereg/literature.md (every entry still to be checked in Zotero by the author).
- Decisions recorded as ADR-003 to ADR-006 (ADR-007 corrects their file names after the tag); thresholds in docs/thresholds.md;
  preregistration in docs/prereg/PREREG.md.
- Synthetic power study (stages 1a, 1b, 2) with code in src/sim/, results in results/sim/, a unit test in tests/ and three rows in experiment_log.csv.
- No association between MPAS (or any MAPK gene or score) and any drug response was computed on real data. On real data only mappings, counts and metadata were produced.

## Commits and tags

| Item | Value |
|---|---|
| Phase 0 PR #1 merge | 9a45f3d (tag phase0-complete) |
| Phase 1 PR #2 merge | db6171e (contains commit 54ca9e8: simulation code, results, tests, log) |
| Phase 1 PR #3 merge | fbffce0 (contains commit 13880de: ADR-003..006, thresholds, literature, PREREG draft) |
| Freeze PR merge = tag commit | 4096380f3a01db7d5c52142de84dea4b02e8ecc5 (annotated tag prereg-v1) |
| Post-tag PR (this handoff, ADR-007 and renames) | see git log after merge |

## sha256 of frozen documents (as stored in the tag commit)

| File (corrected name) | sha256 |
|---|---|
| docs/prereg/PREREG.md | 748b4a168c25e4358f29786766e9f5a85ca82d466857f221d6985f8a154320a2 |
| docs/thresholds.md | 46a481a957567b2e54ae708e12c8bb82ae39317d23190fed4c771e696b1c93b7 |
| docs/prereg/literature.md | 0484ad51cdc5c05ca72b1fca3f36bf1bfaba5f76e85631042e1fa1073376f346 |
| docs/decisions/ADR-003-primary-response-and-row-rules.md | 5509dc236e4b7ca97cc5cf769d05ef7610a3999b23fbc95a5078bc7edaa61d3c |
| docs/decisions/ADR-004-cv-design-and-models.md | 86e4a28a7ff559a9d889ecd95eb1fc4f97e91eecfcd42d6b3ccd5df4b2f6bd99 |
| docs/decisions/ADR-005-ci-procedure-power-and-go.md | 2bd4359ae87dce36ada1ab84602af4e06ac5f187a16bbfd9ab99e5e1c23a5bec |
| docs/decisions/ADR-006-controls-and-gates.md | 56251c26b90ef72a275e3025e536410eecc00b304fa16a77e906a4cb472bc08a |

The reviewed draft of PREREG.md had sha256 8b2555e0efe4e8fc798ceb2c47ce67837ad2b26c87b2cfba6d5d1c48f5de7c67; the freeze changed only its status line.

Simulation outputs (also in results/sim/MANIFEST.sha256):
stage1a_p500_r3.csv 8b278b90ff3b410e56e431889e3325e4a1e816daa7549f9f06ba71a34230c497;
stage1b_p500_r3.csv 2178d1a6228d7d821e4ae14c2c61a012d0b30d4ebc51ab48f4a9207e778e8f25;
stage2_p500_r3.csv e1a8da271a9705fb9fa2e8db1f9ae391c7d2e48b0006152ab9baee62d316c451.

## Decisions (see the ADRs)

Primary response MTS010 AUC for trametinib (n = 653); row rules alias, STR, PR300/PR500, cap; PatientID-grouped repeated stratified 5-fold CV with 10 repeats;
B0 (lineage + 5 binary mutation indicators), B1 (ridge on B0-residualized expression, MPAS genes excluded), MPAS from a 2,130-line reference;
success = estimate >= 0.01 and lower bound > 0 for both B0 and B1; Δ* = 0.02; grouped bootstrap interval; GO decision (reference power 0.78);
controls P1, P2, N1, N2 and matched random signatures with the gate rules in ADR-006.

## Deviations and disclosures

1. The interval acceptance criteria were rewritten after seeing synthetic results (pre-tag design change, ADR-005).
2. The repository was found public (not private) while Phase 0 content was already pushed; it was made private before any Phase 1 content was pushed. A scan of the 21 tracked files found no secrets, notebooks or data.
3. The simulation code ran on Colab before it was committed; the sha256 of the committed modules are in results/sim/MANIFEST.sha256 and the log rows say so.
4. ADR file names in the tag commit were wrong (ADR-007); content hashes are unchanged and the tag was not moved.
5. The first P2 draft (MPAS_resid defined through fitted values) was corrected before the tag (PREREG section 8).

## Open items before Phase 3 (PREREG section 15; none changes a threshold)

- Download KEGG_MAPK_SIGNALING_PATHWAY and HALLMARK_KRAS_SIGNALING_UP/DN from MSigDB and record version, size and sha256; locate and verify the PROGENy MAPK footprint genes.
- Verify thiotepa in the Repurposing Hub; descriptive count of panel by lineage; verify HTS002 fields for the two HTS002 sensitivities.
- Verify Cohen 1988 and Efron and Tibshirani 1993 (page numbers) in Zotero.

## Files the next phase needs

PREREG.md, thresholds.md, literature.md, ADR-003 to ADR-007, docs/mpas_definition.md, docs/data_contracts.md, config/data_freeze.yaml, data/manifest.csv, experiment_log.csv,
src/sim/*, tests/test_fwl_identity.py, results/sim/*. Raw data stay outside the repository (Drive folder mapk-drug-response-raw); simulation CSVs are also in the Drive folder mapk-drug-response-sim.

## Phase 2 deliverables (implementation and synthetic tests; no real association)

Eligibility script reproducing n = 653; MPAS computation with tests; B0, B1 and interval code on the real covariate matrix with cost benchmark at about 19,000 features;
lock-file guard for the official run; N2, random-signature and P2 code tested on synthetic data only; descriptive checks (residual MPAS variance, gene coverage, panel by lineage, patient groups);
ADR for any detail that the preregistration leaves open (none of which may change a threshold).

## Things not to do

- Do not compute any association between MPAS or any MAPK gene or score and any drug response before Phase 3.
- Do not move or recreate the tag; do not change a threshold or rule without a deviation ADR; do not push to main; do not commit notebooks or outputs.
- Do not print, echo or log tokens, headers, credentialed URLs, remotes or environments; use Colab Secrets and the redacting git wrapper.
- Do not pool AUC across sources; do not run the HTS002 sensitivities before the fields are verified; do not treat P2 as real power; do not call a threshold literature-supported without a verified source.
