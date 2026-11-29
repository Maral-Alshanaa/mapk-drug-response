# Handoff: Phase 2 (implementation and synthetic tests)

Date: 2026-11-29 03:36 UTC. Main HEAD: dadf9a8b832be21a39f55bcadb3df735ad568428. Tag `code-v1` (annotated) -> dadf9a8b832be21a39f55bcadb3df735ad568428. Frozen tag `prereg-v1` -> 4096380f3a01db7d5c52142de84dea4b02e8ecc5.

## What was done
- Verified tag `prereg-v1`: annotated, recorded commit, 7 frozen documents identical in tag, working tree and the Phase 1 pack.
- Wrote `src/mapk` (pure functions: MPAS, row rules, B0 builders, grouped CV, B0/B1 models, out-of-fold delta-R2, grouped
  bootstrap, outcome classifier, control generators N2 / matched signatures / P2) and the guarded runner (sha256 data check,
  tag/ancestor/frozen-file/clean-tree guards, exclusive lock, experiment_log state machine).
- Wrote `tools/safe_git.py` (credential via GIT_ASKPASS only) and `tools/secret_scan.py`.
- Synthetic tests only: 83 passed in 77.17s (0:01:17). No real response value was read.

## Files (sha256)
| file | sha256 |
|---|---|
| src/mapk/__init__.py | f9bdb89ede54c6107d2d724bff02c358e0a48430a31cdec5d6dc278ceaaef1ad |
| src/mapk/bench.py | cee9dea5ed9a3a1405dc41605b224853ff78f9e7ded486ac0194cbbbd01dae9f |
| src/mapk/constants.py | 37e1481113000abdd49f7b7fdbe8cdb5a7a63fc0c31102898d780a9d73866a8d |
| src/mapk/controls.py | 94c5ba81a01030bcbf88bd842f7c0eea1be93975e2ab5b9f6df249ac79c259be |
| src/mapk/cv.py | 9cf1e962876558b21d3f124d17a66cdce9bfff0661ca084d67debfc5f0ca3f04 |
| src/mapk/eligibility.py | 050b190777ca8aae8bd315a5ec66c7342411c933f2b7a0b6c2d456aa2efec6ef |
| src/mapk/features.py | 20fbd022d84ab2fb466fbe0222a14c07a528eb2909e7d5a9669fca269cdebb70 |
| src/mapk/guards.py | 51daf07850f9c7fbb37a1c6573531d2575a3d4c544721efa557ebfb9fa1b5ea8 |
| src/mapk/hashing.py | 6e72caf14e69dc31a84df65965f13b24c37a219ce5a63509fb08499f2336df0f |
| src/mapk/inference.py | 28901bf15f29fe671ba776936630b0ca72c8cc7840c559596f44704cd678b1be |
| src/mapk/loaders.py | 4738d7dd05d859c1d925d53a77c432cca07e0645b2eda07b682ce5af7304559f |
| src/mapk/models.py | dd23423e551a1b9515184e42ca9c41c3ce496b09e05caf127da9f1828f78288e |
| src/mapk/mpas.py | 98911d114a4fe00579114d29166911a0085949bcb278578751651f4941f55b84 |
| src/mapk/pipeline.py | fd634469abc7689d8501eec06a46f0f967ff5ab377fbfddacda0ece1bfa6c594 |
| src/mapk/runner.py | b415626f1d5febed0130124b09923b49c7318f9548301da433bcefa4823917c2 |
| src/mapk/synth.py | bed2aa08811506145355762f325d21db80357e770dd62e93b9c596b3663acc0a |

## Decisions
- ADR-008 lists 14 implementation choices left open by the frozen documents. None changes a rule or a threshold.

## Deviations
- None.

## Memory and time (Colab, synthetic arrays of the real shape)
- generated n=653 p=19200 in 0.4s, RSS 392 MB
- pipeline: 23.2s total, 23.2s per repeat, peak RSS 656 MB
- lambda edge share (synthetic): 0.00
- [extrapolation on this machine] one full analysis (10 repeats): 232 s (3.9 min)
- [extrapolation] P2, 200 replicates: 12.9 h
- [extrapolation] N2 (7 compounds) + P1 + N1 B1-only runs: ~38.6 min

## Open items for Phase 3
- ModelIDAlias cell format: confirm with the A6 output (known pairs ACH-000010 -> ACH-000015, ACH-001078 -> ACH-000007).
- Reproduce the ADR-006 N2 table from metadata only (broad_id, MOA, row counts) before using it; thiotepa MOA check.
- N2 pool filter (>= 400 lines) exists in ADR-006 but not in thresholds.md.
- P2 with 200 replicates is the most expensive control: decide before Phase 3 whether per-replicate checkpoint files are
  allowed to resume an interrupted P2 run without counting as a second official run (needs an ADR; not implemented).
- MSigDB / PROGENy versions and hashes, HTS002 field check, Zotero checks (from handoff-1).
- Not implemented (Phase 5): leave-lineage-out, within-lineage analysis, B0+panel, HTS002 sensitivities.

## Files the next phase needs
`src/mapk` at tag `code-v1`, `config/frozen_files.json`, `docs/prereg/PREREG.md`, `docs/thresholds.md`, ADR-003..008,
`data/manifest.csv`, `config/data_freeze.yaml`, `docs/handoff/phase-1.md` and this file.

## Do not
- Edit `src/mapk` after `code-v1` without a deviation ADR and a new tag (the runner refuses changed code).
- Use a threshold that is not in thresholds.md or a frozen ADR.
- Read any response value outside a guarded run (`allow_response=True` is only for the runner).
- Run an official analysis twice; a failed run keeps its lock until an ADR releases it.
