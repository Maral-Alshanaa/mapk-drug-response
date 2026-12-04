# ADR-009: Phase 3 run protocol and P2 chunking

Status: accepted before any drug-response value is read in Phase 3.
Date: 2026-11-29
Type: implementation protocol (not a deviation). No change to `src/mapk`, to any threshold, or to any frozen document
(tag `prereg-v1`: PREREG.md, thresholds.md, literature.md, ADR-003 to ADR-006; code tag `code-v1`).

## Context

ADR-006 and PREREG section 8 fix the controls, the gates and the P2 construction (200 replicates). They do not say how the
200 replicates are executed. The Phase 2 benchmark extrapolates one full analysis to about 3.9 minutes and P2 with 200
replicates to about 12.9 hours on Colab [extrapolation, handoff-2], which is longer than a reliable Colab session. The runner
(`mapk.runner.guarded_run`) allows one official run per `analysis_id`; an interrupted run keeps its lock until an ADR releases it.
This ADR fixes the execution protocol before any response value is read.

## Decisions on P2 (requested)

1. Chunking. The 200 replicates r = 1..200 are split into 8 chunks of 25 consecutive replicates. Chunk k (k = 1..8) runs
   r = 25(k-1)+1 .. 25k under the guarded `analysis_id` `p2-chunk-01` .. `p2-chunk-08`. One chunk is one official run.
2. Seeds do not depend on chunking. Everything random in replicate r is a function of r only:
   - sign flips: `mapk-drug-response|p2|v1|{r}|signs` (constants.SEED_P2_SIGNS);
   - CV fold seeds of repeat j: `sha256("mapk-drug-response|p2|v1|{r}|rep|{j}")` (`controls.p2_fold_seeds`, ADR-008 item 9);
   - full-data B1 lambda choice: `mapk-drug-response|p2|v1|fit` (constants.SEED_P2_FIT), identical in every chunk;
   - bootstrap seed of replicate r: `seed_from_string(SEED_BOOT.format(analysis_id="p2-rep-{r:03d}"))`. PREREG does not fix the
     bootstrap seed of a P2 replicate; ADR-008 item 6 derives it from the analysis id, which would make it depend on the chunk.
     It is therefore keyed by the replicate label instead (a choice made here, before any response value is read).
3. The baseline of PREREG section 8 steps 1-2 (full-data B1 fit, out-of-fold residual of repeat 0, MPAS_resid) is deterministic and
   is recomputed inside each chunk. Each chunk result stores scalar summaries of it (sum of the fitted values, sum of squared
   out-of-fold residuals, sum of squares of MPAS_resid, c, Var(y)). The assembly step refuses to compute the gate if the eight
   chunks disagree by more than a relative 1e-6.
4. `lock_dir` is on Google Drive (persistent). `out_dir` (result files) is on Drive, outside the repository, so that a result file
   does not make the working tree dirty. `experiment_log.csv` stays in the repository, is committed locally between runs
   (the clean-tree guard requires it) and is copied to Drive after every run.
5. The recovery gate is computed once, over all 200 replicates, by the guarded analysis `p2-assemble`. It refuses to run unless
   all eight chunk result files exist. Chunk scripts print no estimate, no class and no count of successes; the chunk result files
   are not opened, plotted or summarised by anyone before `p2-assemble`. There is no interim look at partial P2 results.
6. No checkpoint or resume files. A chunk that ends without a result file (runtime disconnect, error) is not counted; its lock
   stays; it is released only by `mapk.runner.release_interrupted_lock` with an ADR file (ADR-010 and following) that records
   what happened, and is then re-run with the same seeds. A chunk with a result file is final and is never re-run.
   (This closes the Phase 2 open item on checkpoints: a checkpoint file would be a partial result.)
7. `src/mapk` is not changed. All Phase 3 code is in `scripts/`.

## Run order and gates (from ADR-006; nothing added)

Response-free checks first (no response column is read). Then each of the following is one guarded run, in this order, and
a script refuses to start if an earlier stop gate fired:

| Order | analysis_id | Gate (ADR-006) |
|---|---|---|
| 1 | `p1-mek-spearman` | negative Spearman in at least 2 of 3 of selumetinib, cobimetinib, AS-703026; failure = flag, no stop |
| 2 | `n2-negative-controls` | 2 or more of 7 positive = stop; exactly 1 = flag and mandatory investigation |
| 3 | `randsig-b0-1000` | more than 5% of 1000 draws meeting the B0 criterion = stop |
| 4 | `p2-chunk-01` .. `p2-chunk-08`, then `p2-assemble` | recovery below 0.5 = stop |
| 5 | `r2oof-b0-trametinib` | no gate; B0 models only (ADR-005 disclosure) |

On any stop gate the programme stops and the result is reported; no later control is run.

## Gaps in the frozen documents, handled as implementation choices

These items are not specified in the frozen documents. They are fixed here, before any response value is read. A different
choice after seeing a result would be a deviation.

- G1. Eligibility for control compounds (P1, N2). The ADR-003 row rules (alias, STR, PR300/PR500, cap at 1.0), the restriction to lines
  with default-entry expression and both mutation matrices, lineage pooling (n < 10), PatientID groups and strata are applied to
  each compound's own MTS010 rows. The B0 design is the same five indicators; the inclusion count (>= 10 mutated lines) is reported
  but not enforced for controls (a control needs the same design, and a compound with fewer lines can fall below 10 for HRAS).
- G2. N2 pool counts use the number of MTS010 rows per `broad_id` (ADR-006: row counts, rules not applied). The variance floor is the
  25th percentile of the standard deviations (ddof = 1) of the AUC, capped at 1.0, over all MTS010 rows of the compounds with at
  least 400 rows; a compound's own value is computed the same way.
- G3. Before the N2 draw is used, the ADR-006 table (48 compounds in 35 classes before exclusions, 31 in 18 after, the 18 ranks and the
  compound order inside each class) and the count of 174 compounds are reproduced from metadata only. Any difference stops the
  programme before any response value is read.
- G4. P1 compound names are resolved by exact, case-insensitive match of `name` in the MTS010 rows. Exactly one `broad_id` per name is
  required; otherwise stop (no substitution).
- G5. N1 (PI3K inhibitors) is not run in Phase 3 (PREREG section 11: exploratory).
- G6. The mandatory disclosure "rank of MPAS among random signatures" needs MPAS versus trametinib, which is Phase 4. Phase 3 stores the
  1000 random-signature estimates; the rank is computed in Phase 4 beside the primary result.
- G7. Random-signature exclusion sets (KEGG_MAPK_SIGNALING_PATHWAY, HALLMARK_KRAS_SIGNALING_UP and _DN, PROGENy MAPK footprint) are read
  from files whose sha256 and size are recorded in `data/manifest.csv` before the run, together with the release or source named by the
  author. Symbols are mapped to expression columns by the prefix `SYMBOL (`; unmapped symbols are counted. If any of the four sets is
  unavailable, the random-signature control does not run (an ADR is needed); a set is never dropped silently.
- G8. A control compound is "positive" if both B0 and B1 are class S (ADR-006). Random signatures are scored on B0 only; a draw "meets
  the B0 criterion" if the B0 class is S. Bootstrap seeds: `SEED_BOOT` with `n2-{broad_id}` for N2 compounds and `randsig-{k:04d}` for
  random signatures.
- G9. R2_oof(B0) is computed with `models=("B0",)`; no MPAS term enters. The closest simulated scenario is chosen by |R2 - 0.3| versus
  |R2 - 0.5|, and the ADR-005 power values of that scenario are disclosed.

## Known risks recorded in advance

- `controls.N2_NAME_OVERRIDES["thiotepa"] = "alkylating agent"` does not match any exclusion pattern of ADR-006 (checked with the
  patterns in `controls.py`). If thiotepa has at least 400 rows, the pool gets an extra class that is not in the ADR-006 table. The
  metadata reproduction (G3) decides; a mismatch stops the programme and needs a deviation ADR and a new code tag, not a script workaround.
- Colab sessions can end during a 25-replicate chunk (about 1.6 h on the benchmark extrapolation). Loss of a chunk costs time, not validity.
