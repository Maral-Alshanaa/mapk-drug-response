# Phase 1 power simulation (synthetic data only)

- `powersim.py`: data generator, CV pipeline (B0 OLS, B1 ridge via FWL), grouped bootstrap.
- `stage1.py`: resumable power-simulation runner (stages 1a/1b).
- `stage2.py`: two-sided coverage check; reuses stage-1 seeds and reproduces them exactly.

No real response, expression or mutation values are used; only sample sizes and counts.
These modules were run on Colab before being committed; their sha256 are in
`results/sim/MANIFEST.sha256`.
