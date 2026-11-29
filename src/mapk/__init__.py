"""mapk-drug-response: Phase 2 implementation (pure functions plus a guarded runner).

Nothing in this package reads drug-response values unless a caller passes
``allow_response=True`` to a loader (only the guarded official runner does).

IMPLEMENTATION CHOICES left open by the frozen documents (full text: docs/decisions/ADR-008). None changes an
analysis rule or a threshold; each is deterministic and tested.
 1. Point estimate = sum(mean_r d)/sum(mean_r sst) (ratio of repeat-averaged quantities, as in ADR-004); the mean of
    per-repeat values is a diagnostic only.
 2. Inner lambda selection: inner folds are stratified+grouped like the outer ones, re-standardise and drop
    inner-constant columns (stricter than the Phase 1 simulation code); inner seeds from SEED_CV_INNER; the grid is
    anchored on the outer-fold p_eff; ties go to the smallest lambda.
 3. Standardisation ddof=0; a feature is zero-variance if sd <= 1e-8; design columns constant in a training fold are dropped.
 4. Fold dealing: units sorted by smallest ModelID, permuted by the seeded generator, dealt round-robin with a random
    start that continues across strata (sorted lineage names). Strata are the pooled lineages.
 5. B0 reference lineage = first level in sorted order (predictions do not depend on it).
 6. Bootstrap seed from SEED_BOOT with the analysis id; multinomial resampling of PatientID groups; linear-interpolation percentiles.
 7. Outcome: gene-coverage and AUC-coverage stops take precedence; n_eff<500 removes the claim; not_informative is a label only;
    all comparisons are exact float comparisons; AUC coverage uses integer arithmetic.
 8. Eligibility: a missing passed_str_profiling is kept (only explicit False drops a row); unknown panel prefix, more than
    one row per ModelID after the PR rule, or a missing lineage raises; ModelIDAlias is split on , ; | and whitespace [unverified].
 9. P2: lambda of the full-data fit chosen by the inner procedure (seed SEED_P2_FIT); fold seed of repeat j of replicate r =
    seed_from_string(SEED_P2 + '|rep|j'); sign seed SEED_P2_SIGNS; variances with ddof=1.
10. Random signatures: decile/tercile cut points over all genes with sd>0 in the reference; uniform draw per MPAS gene
    from the matching bin, distinct genes, an empty bin raises.
11. N2: classes ordered by sha256 hex of 'class|<moa>', compounds by sha256 hex of 'cmpd|<broad_id>' (prefix SEED_NEGCTRL).
12. Runner: lock directory is configurable (use a persistent folder); the log state machine is none/lock_released -> may run;
    started/failed/completed -> refused; input_sha256 = sha256 of sorted 'path:sha' lines of the inputs.
13. Git: guard helpers in src/mapk run without credentials and may return text; tools/safe_git.py holds the credential
    for network commands only and returns None.
14. All numerics float64; omics files are read in chunks keeping default-entry rows only.
"""
__version__ = "0.2.0"
