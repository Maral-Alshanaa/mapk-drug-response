# Thresholds

Status values: `literature-supported (source)` or `author-defined`. "Context only" means a source informed but did not set the value.

| Threshold | Value | Status | Rationale | Sensitivity |
|---|---|---|---|---|
| Smallest effect of interest Δ* (ΔR²_oof) | 0.02 | author-defined | scientific relevance chosen by the author; planning effect | power table, ADR-005 |
| Success threshold δ | 0.01 | author-defined | below Δ* to avoid coin-flip power; Cohen f² = 0.02 equals about 0.01 at R²(B0)=0.5 (context only, in-sample F-test convention) | δ = 0.02 columns in power table |
| Interval level / bound | 95%, lower bound > 0 | author-defined | one-sided lower-bound criterion; acceptance criteria below | Phase 5 full-refit bootstrap |
| Bootstrap replicates | 2000 (minimum 1000) | author-defined | secondary sources attribute about 200 replicates for SE and up to 1000 for intervals to Efron and Tibshirani 1993 (book page unverified) | 5000 as check |
| CI acceptance (1) P(lower > 0 given no effect) | <= 0.05 | author-defined | type-I control; observed 0/400 and 0/200 | none |
| CI acceptance (2) lower-bound miss in effect cells | <= 0.05 | author-defined | observed 0.016 and 0.027 | none |
| Outer CV | 5 folds x 10 repeats | author-defined | stability/cost trade-off; block CV supported in principle by Roberts et al. 2017 (no numbers) | cell-line splitting |
| Inner CV for λ | 5 folds, grouped by PatientID, min MSE | author-defined | matches outer structure | share at grid edge |
| λ grid | p_eff x logspace(-2, 2, 8) | author-defined | simulation grid 10..1e5 at p=1000 rescaled | > 20% selections at an edge opens an ADR |
| Small lineage pooling | n < 10 into Other_small | author-defined | keeps 18 lineages with n >= 13 (2+ lines per test fold) | none |
| Mutation inclusion | >= 10 mutated eligible lines | author-defined | coefficient stability under 5 folds | MAP2K1 excluded (3 lines) |
| Mutation coding | any = value >= 1 | author-defined | 1 vs 2 differs in allele fraction, not strength (DepMap README definition) | none |
| MPAS z-score reference | 2,130 default-entry lines, ddof = 1, global | author-defined | response-free; Spearman 0.9999 against 712-line reference | none |
| PatientID definition | grouping unit | source-verified (DepMap README) | README: identifier for models derived from the same tissue sample; leakage rationale is author-defined | cell-line splitting |
| Cross-lineage patient group | modal lineage, tie by smallest ModelID | author-defined | deterministic assignment | none (no such group observed) |
| AUC cap | 1.0 | author-defined | noise above 1 reported on DepMap forum (not citable) | no-cap sensitivity |
| Row-rule order | alias, STR, PR300/PR500, cap | author-defined | PR500 chosen only if its row passes STR | alternatives in PREREG section 10 |
| n_eff | >= 500 | author-defined | observed 653 | descriptive only below |
| Residual MPAS variance 1 − R²(MPAS ~ B0) | >= 0.25 | author-defined | collinearity guard; lineage alone explains about 53% (Phase 0) | label "not informative" |
| MPAS gene coverage | 10 of 10 | author-defined | the formula divides by sqrt(10) | stop |
| AUC coverage | >= 95% of eligible lines | author-defined | observed 100% | stop and ADR |
| NO-GO rule | joint power at (Δ*, δ) < 0.5, reference scenario | author-defined | below it a null is more likely than not at Δ* | full power table disclosed |
| P1 | negative Spearman in >= 2 of 3 MEK inhibitors | author-defined (sign: literature-supported, Wagle et al. 2018) | direction only | flag, no stop |
| P2 recovery | >= 0.5 of 200 replicates | author-defined | equals NO-GO level; model-based check | hard stop |
| P2 MPAS_resid and injection | residual of MPAS on full B0 design and on ŷ_E; sign-flipped OOF residuals by PatientID group; injected variance share 0.02 of Var(y) | author-defined | orthogonal to B0 and ŷ_E by construction; Rademacher signs keep pair dependence | none |
| N2 size and rule | 7 compounds, stop at >= 2 positive | author-defined | binomial reasoning in ADR-006 | 1 positive = investigation |
| Variance floor for N2 | 25th percentile of AUC SD across the 174 compounds | author-defined | self-calibrating | none |
| Random signatures | 1000 draws, stop if > 5% meet B0 criterion | author-defined | analogy to Venet et al. 2011 (expression signatures vs outcome) | rank disclosure |
| Signature matching | decile of mean x tercile of SD | author-defined | match size and level | none |
| Seeds | SHA-256 of fixed strings (cv, negctrl, randsig) | author-defined | avoids seed selection | none |
| Exploratory lineage size | n >= 30 | author-defined | nine lineages | none |
| LLO instability flag | n < 30 | author-defined | descriptive only | none |
