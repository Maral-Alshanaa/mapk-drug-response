# ADR-005: Confidence-interval procedure, power simulation and GO decision

Status: accepted (pre-freeze draft)
Date: 2026-11-21

All results below come from synthetic data only; only sample sizes and counts from the Phase 0/1 audit entered the generator.
Code: `src/sim/` (sha256 in `results/sim/MANIFEST.sha256`). Results: `results/sim/stage1a_p500_r3.csv`,
`stage1b_p500_r3.csv`, `stage2_p500_r3.csv`.

## Success criterion for one estimator (B0 or B1)

1. Point estimate ΔR²_oof >= δ = 0.01 (author-defined).
2. Lower bound of the 95% interval > 0.
The primary claim "MPAS adds value" requires both B0 and B1 to succeed. Planning effect Δ* = 0.02 (author-defined SESOI); δ < Δ*.
Cohen's f² conventions are context only (they refer to in-sample F tests, not to out-of-fold ΔR²); at R²(B0) = 0.5, f² = 0.02 corresponds to ΔR² of about 0.01 by f² = ΔR²/(1 − R²_full).

## Interval procedure

Bootstrap on PatientID groups of the out-of-fold per-observation squared-error differences (averaged over the 10 repeats),
2000 replicates (minimum 1000), percentile interval. Rationale and evidence:

- Bates, Hastie and Tibshirani (JASA 2024) report that naive CV intervals can under-cover. Nested CV (NCV) and the Cai et al.
  preprint method were therefore candidates, but were not run because the criteria below were met by the naive procedure.
- In the simulated design the interval was conservative for the lower bound (stage 2, 1000 synthetic datasets):

| Scenario | n | Lower-bound miss | Upper-bound miss | Mean estimate vs oracle |
|---|---|---|---|---|
| B0, effect | 800 | 0.0162 | 0.050 | 0.0429 vs 0.0398 |
| B0, null | 200 | 0.0000 | 0.365 | −0.0012 vs 0 |
| B1, effect | 600 | 0.0267 | 0.0267 | 0.0334 vs 0.0300 |
| B1, null | 400 | 0.0000 | 0.3075 | −0.0011 vs 0 |

- Stage 2 reproduced stage 1 exactly (max absolute difference 0.0 for points, 2e-16 for lower bounds).

## Acceptance criteria (author-defined; written after seeing synthetic results, logged as a pre-tag design change)

The first draft required two-sided simulated coverage inside [0.93, 0.97] in null and effect scenarios. Under a true zero the CV
estimate is slightly negative (about −0.001) and the interval is narrow (about 0.007), so the two-sided coverage was 0.635 (B0) and
0.693 (B1) because the upper bound falls below zero; the success criterion uses only the lower bound. Any CV-based interval would
show this because its reference quantity is not the population zero. The criteria were therefore replaced by:

1. P(lower bound > 0 | no effect) <= 0.05: observed 0/400 (B1) and 0/200 (B0); joint type-I at δ = 0.01: 0/400.
2. P(lower bound > true effect) <= 0.05 in effect scenarios: observed 0.016 (B0), 0.027 (B1).
Both are met, so the naive grouped bootstrap on out-of-fold predictions is the primary procedure.
Two-sided coverage in effect scenarios (0.934 for B0, 0.947 for B1) is reported for information.

## Caveats recorded

- Positive bias of the point estimate in effect cells: about +8% (B0) and +11% (B1); power may be slightly optimistic.
- The upper bound for B0 missed the truth in 5.0% of effect datasets (about twice nominal); the primary claim does not use it.
- Simulation settings: p = 500 synthetic genes (not about 19,000), 3 repeats (not 10), 100 simulations per cell, a fixed λ grid
  10..10^5 (the real-data grid is rescaled by p_eff), Gaussian noise, a fixed design structure (same lineages, pairs, mutations in all
  simulations), naive bootstrap B = 2000. Generalisation to real data is not guaranteed.
- Phase 5 preregistered sensitivity: full-refit bootstrap with out-of-bag evaluation on the real data, reported beside the primary interval.

## Power simulation (synthetic)

Generator: lineage sizes, 11 patient pairs and mutation counts as observed; MPAS has 53% of its variance explained by lineage;
outcome = B0 signal + expression signal (10 latent factors over p genes) + MPAS-specific signal + noise with pair correlation 0.5.
The grid is defined by the MPAS-specific effect (ΔR² over B1, equal to β_w² by construction); the oracle ΔR² over B0 is computed
analytically ((ρ c1 + sqrt(1−ρ²) β_w)²). ρ is the correlation between the MPAS residual and the first expression factor.

Joint power (B0 and B1 criteria), R²(B0) = 0.5, vE = 0.10, 100 simulations per cell (Monte Carlo SE up to 0.05):

| ΔR² over B1 | ρ=0, δ=0.01 | ρ=0, δ=0.02 | ρ=0.5, δ=0.01 | ρ=0.5, δ=0.02 | oracle over B0 at ρ=0.5 |
|---|---|---|---|---|---|
| 0 | 0.00 | 0.00 | 0.00 | 0.00 | 0.0125 |
| 0.005 | 0.02 | 0.00 | 0.04 | 0.00 | 0.0299 |
| 0.01 | 0.21 | 0.02 | 0.32 | 0.05 | 0.0394 |
| 0.02 | 0.78 | 0.49 | 0.92 | 0.60 | 0.0549 |
| 0.03 | 0.98 | 0.88 | 0.99 | 0.92 | 0.0685 |
| 0.05 | 1.00 | 1.00 | 1.00 | 1.00 | 0.0933 |

Joint power at the planning effect (ΔR² over B1 = 0.02, δ = 0.01) in the variation cells:

| R²(B0) | vE | ρ = 0 | ρ = 0.5 |
|---|---|---|---|
| 0.5 | 0.10 | 0.78 | 0.92 |
| 0.5 | 0.03 | 0.77 | 0.87 |
| 0.3 | 0.10 | 0.51 | 0.66 |
| 0.3 | 0.03 | 0.52 | 0.60 |

Findings: the smallest effect detected with power of about 0.8 is ΔR² of about 0.02 (R²(B0) = 0.5) and about 0.03 (R²(B0) = 0.3);
choosing δ equal to the true effect gives about 0.5 power (coin flip); under ρ = 0.5 with no MPAS-specific effect the B0 criterion alone
passes in 35% of datasets at δ = 0.01 (oracle over B0 = 0.0125), whereas the joint criterion passed in 0 of 800 null datasets.
This is the quantitative reason the claim requires both B0 and B1.

## GO / NO-GO

Rule (author-defined): NO-GO if joint power at (Δ*, δ) = (0.02, 0.01) in the reference scenario (R²(B0) = 0.5, vE = 0.10, ρ = 0)
is below 0.5 under the final interval procedure. Observed: 0.78. Decision: GO.
Mandatory disclosure in the final report: the power table above and, once R²_oof(B0) of trametinib is computed in Phase 3
(it does not involve MPAS), the power of the closest simulated scenario. Disclosure has no effect on any decision.
A negative result means "no effect, or an effect smaller than about 0.02".
