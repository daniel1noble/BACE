# Handover for Shinichi, December 2026: the n = 50 add-on

**What and why.** Patrice (reviewing the manuscript) asked how BACE does on datasets smaller
than 100 species, which are common. We add one tree size, n = 50, to the finished campaign: the
same 27 scenarios (signal 0.3 / 0.7 / 0.9 × independent traits / correlated traits / correlated
traits + covariate × random / driver-dependent / whole-clade missingness), the same MCMC
settings, 500 seeds each. 13,500 datasets at roughly 10–15 minutes apiece, about 2,700
core-hours. It puts a third point on every panel of the two simulation figures.

**What changed in the scripts (commit "Simulation: n = 50 scenario", 2026-12-23).**
- `R/01_scenarios.R`: `make_scenarios()` now defaults to `n_species = c(50, 100, 500)`, so the
  ids `n50_ps0.3_floor_mcar` … exist and `run_one.R` finds them.
- `run_all.sh`: a new `ONLY=` filter (a regular expression on the scenario id) so you can queue
  just the add-on. A plain `bash run_all.sh` would also queue n = 50 and skip the n = 100 and 500
  datasets that already have a result file.
- `design_baselines.R`: seeds rule covers n = 50 (200 seeds, like n = 100).
- `README.md`: section "The n = 50 add-on (December 2026)".

**Please run it on BACE 1.0.6** (the campaign ran 1.0.4). 1.0.6 leaves an ordinal level that
nobody observes out of that model instead of crashing (the 7 crashes in the campaign; more likely
at n = 50) and records the posterior-predictive count interval next to the default one. Neither
change alters the imputations. `run_all.sh` refuses to start below 1.0.4 and prints the version.

```bash
cd <BACE repo root> && git pull && R CMD INSTALL .
cd dev/simulation_2026-11
ONLY='^n50_' REPS=500 DRY_RUN=1 bash run_all.sh        # task list only: 13,500 lines
ONLY='^n50_' REPS=500 CORES=<cores> OUT=<the campaign results dir> bash run_all.sh
Rscript collect.R <the campaign results dir>
Rscript design_baselines.R
```

Writing into the campaign's results directory is deliberate: `collect.R` then makes one set of
tables for all three tree sizes, and the current collector also writes `per_dataset_coverage.csv`
and `summary_coverage.csv` (per-value interval coverage) and, for 1.0.6 files,
`per_dataset_coverage_predictive.csv` / `summary_coverage_predictive.csv`.

**What to send back.** The CSVs written by `collect.R` and the three by `design_baselines.R`
(not the .rds files), plus the usual notes: anything that failed or timed out, and the wall time
per dataset. Expect the complete-case arm to decline under random missingness (about 6 of 50
species complete, below the 10-species floor) and more singular fits than at n = 100.

**What happens next on our side.** The manuscript chunk that computes the simulation numbers
assumes two tree sizes in a few places (replicate counts, the "7,500 distinct datasets"
sentence); it will be generalised when the tables arrive, and the small-n sentences in the
Discussion will be replaced by the measured numbers.
