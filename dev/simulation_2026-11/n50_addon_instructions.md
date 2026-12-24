# Instructions: run the n = 50 add-on of the BACE simulation (and, optionally, top up n = 500)

These instructions are for whoever (person or agent) runs the add-on on Shinichi's machines.
They are complete on their own. Follow them in order and report back at the end; do not
change settings or edit scripts, and if a step fails, stop and report rather than patch.

## What this is

BACE is an R package for multiple imputation of missing trait data in phylogenetic comparative
datasets (https://github.com/daniel1noble/BACE). Its simulation campaign of November 2026 ran
54 scenarios at 100 and 500 species. A reviewer asked how BACE does on smaller datasets, so one
tree size has been added: **n = 50 species**, the same 27 combinations of phylogenetic signal
(0.3 / 0.7 / 0.9), trait relationships (slope 0 / slope 0.5 / slope 0.5 plus a covariate) and
missingness (random / driver-dependent / by clade), the same MCMC settings, **500 replicate
datasets per scenario**. That is 13,500 datasets at roughly 10–15 minutes each, about 2,700
core-hours in total. Everything needed is in the repository under `dev/simulation_2026-11/`;
the scripts are plain R and shell and each one explains itself at the top.

## 1. Get the code

```bash
git clone https://github.com/daniel1noble/BACE.git      # or: cd BACE && git pull
cd BACE
git log --oneline -1                                      # must be at or after commit 9d8f952
```

Commit 9d8f952 ("Simulation: n = 50 scenario as an add-on") added the n = 50 scenarios and an
`ONLY=` filter to the launcher. Anything older does not know the n = 50 scenario ids.

## 2. Install BACE 1.0.6 (the version that must run this)

```bash
R CMD INSTALL .
Rscript -e 'cat(as.character(packageVersion("BACE")), as.character(getRversion()), "\n")'
```

Expected: `1.0.6` (or later) and R 4.5 or newer. The November campaign ran 1.0.4; 1.0.6 is
required here because it leaves an ordinal level that nobody observes out of that model instead
of crashing (7 crashes in the campaign, more likely at n = 50) and records a second kind of
count interval alongside the default. Neither change alters the imputations. Install **before**
launching anything, and never reinstall while workers are running against this library.

Installing BACE pulls in its own dependencies (MCMCglmm, ape, coda, dplyr, MASS, stringi and a
few others). The simulation scripts also need **phytools** and **nlme**, which the package only
suggests, so install those two explicitly: `Rscript -e 'install.packages(c("phytools", "nlme"))'`.

## 3. Check that your machine generates the same data

```bash
cd dev/simulation_2026-11
Rscript reproducibility_probe.R > probe.txt
diff <(sed -n '/SECTION A/,/SECTION B/p' probe.txt | grep -v 'SECTION B') <(grep -v '^#' reproducibility_probe_reference.txt) && echo OK
```

The probe takes seconds and runs no MCMC. It must print `OK`: Section A has to match the
reference exactly, and any difference means this machine is not producing the campaign's data,
so report it instead of running. (This command was tested on the authors' machine with BACE
1.0.6 and R 4.6.2 and printed OK.)

## 4. Look at the task list before running

```bash
ONLY='^n50_' REPS=500 DRY_RUN=1 OUT=<results dir> bash run_all.sh
```

`<results dir>` should be the directory that holds the November campaign's `.rds` result
files, so that one collection covers all three tree sizes. If that directory is not on this
machine, use a fresh directory; the tables can be merged later.

Expected output: `scenarios : 27`, `datasets  : 13500 queued (500 per scenario)`, and a file
`<results dir>/tasks.txt` with 13,500 lines, each a complete `run_one.R` call such as
`--id n50_ps0.3_floor_clade --seed 1 --out <results dir> --M 20 --nitt 50000 --burnin 10000 --thin 25 --runs 7`.
Nothing is launched with `DRY_RUN=1`.

## 5. Run

On one machine:

```bash
ONLY='^n50_' REPS=500 CORES=<number of cores> OUT=<results dir> bash run_all.sh
```

On a cluster with a scheduler, use the task list instead: every line of `tasks.txt` is
independent, so split the file across jobs and run each line as
`Rscript dev/simulation_2026-11/run_one.R <the line>` from the repository root. Give each
dataset at least one hour of wall time (most take 10–15 minutes at n = 50). A dataset whose
result file already exists is skipped, so jobs can be stopped and relaunched freely, and the
same command finishes whatever is missing.

Disk: BACE checkpoints each dataset while it runs (under `<results dir>/checkpoints/`) and
deletes the checkpoint when the dataset succeeds. Budget about 1 GB per concurrently running
dataset. If scratch space is tight, add `--no_checkpoint` to each task line; an interrupted
dataset then simply reruns from the start.

Progress: `ls <results dir>/n50_*.rds | wc -l` counts finished datasets (13,500 when done).
Any `*.SEGFAULT` file in the results directory means a crash inside MCMCglmm; report it with the
scenario id and seed.

## 6. Collect the results

```bash
cd dev/simulation_2026-11
Rscript collect.R <results dir>
Rscript design_baselines.R
```

`collect.R` reads every `.rds` file and writes CSV tables into `<results dir>` (per-dataset
and per-scenario recovery, slopes, coverage, runs, failures; with 1.0.6 files also
`per_dataset_coverage_predictive.csv` and `summary_coverage_predictive.csv`). It prints the
failed datasets and an oracle sanity check; the oracle coverage should be roughly 0.94–0.97.
`design_baselines.R` takes about ten minutes and writes three small CSVs into
`BACE_campaign_results_2026-11/` (it now includes n = 50).

## 7. Optional: top up the n = 500 scenarios from 250 to 1,000 replicates

The November campaign ran 1,000 replicate datasets per scenario at n = 100 but only 250 at
n = 500 (the n = 500 arm was 83% of the computing bill, so it was trimmed). Running the
missing 750 per scenario makes the design symmetric. Whether to do it is Shinichi's call; the
facts needed to decide:

- **Command.** The same launcher, with the n = 500 filter and the full seed count. It skips
  every dataset that already has a result file, so only the missing seeds (251–1,000) run:

  ```bash
  ONLY='^n500_' REPS=1000 DRY_RUN=1 OUT=<results dir> bash run_all.sh
  ONLY='^n500_' REPS=1000 CORES=<number of cores> OUT=<results dir> bash run_all.sh
  ```

  The dry run reports `datasets : 27000 queued (1000 per scenario)` and, under `already`, the
  number of result files of every tree size in the directory; the 6,750 existing n = 500
  datasets are skipped one by one as they come up. `<results dir>` must be the directory
  holding the November n = 500 result files, otherwise the launcher will not know they are
  done and will rerun all 1,000.
- **Cost.** 27 scenarios × 750 datasets = 20,250 datasets at about 134 minutes each, roughly
  45,000 core-hours: 1.7 times everything run so far. About nine days on 200 cores, about four
  days with 500 running at once.
- **Disk.** Checkpoints take about 7.5 GB per running n = 500 dataset (about 3.75 TB with 500
  at once). If that is too much, add `--no_checkpoint` to each task line; an interrupted
  dataset then reruns from the start (about 2 hours lost each time).
- **Version mix.** The existing 250 ran on BACE 1.0.4; the top-up runs on 1.0.6. The
  imputations are the same (1.0.6 only avoids a crash when an ordinal level is unobserved, and
  records a second count interval), so the two can be pooled, but the paper will say that the
  n = 500 arm mixes the two versions. Do not try to recreate 1.0.4 to avoid this.
- **What it buys.** The Monte Carlo standard error of a scenario's coverage halves, from 0.014
  to 0.007, so the n = 500 scenario ranges tighten; the conclusions at n = 500 do not change.
- **Order.** Run the n = 50 add-on first (section 5; about 2,700 core-hours, answers a
  reviewer). Top up n = 500 afterwards if allocation allows. Nothing else changes: `collect.R`
  and the manuscript take the replicate counts from the result files.

If both are run, do them one after the other, not interleaved, and collect once at the end.

## 8. What to send back

1. All CSV files that `collect.R` wrote (zip them; do not send the `.rds` files).
2. The three CSVs from `design_baselines.R`.
3. `<results dir>/versions.txt` (BACE and R versions, written by the launcher).
4. The number of datasets that finished, failed (from `failures.csv`), timed out, or crashed
   (`.SEGFAULT` files), and the typical wall time per dataset (`wall_s` in `summary_runs.csv`).
5. The result of the probe check in step 3.
6. If the n = 500 top-up was run: say so, and how many of its datasets finished.

## What to expect, so nothing surprises you

- With six traits each 30% missing at random, only about 6 of 50 species have all six traits,
  below the 10-species floor, so the complete-case comparison will be skipped in most
  random-missingness datasets. That is a finding, not a failure.
- Singular mixed-model fits ("Mixed model equations singular") will be more frequent than the
  1.3% seen at n = 100 with strong signal. They are recorded in `failures.csv`; do not rerun them.
- Clades are 3–8 species at n = 50.

## Do not

- change `M`, `nitt`, `burnin`, `thin` or `runs` (the launcher's defaults are the campaign's);
- rerun the n = 100 scenarios, or the n = 500 ones except as the optional top-up in section 7
  (a plain `bash run_all.sh` would queue everything but skips the datasets already done; use
  the `ONLY=` filter to be safe);
- edit any script. If something does not work, report the command, the message and the
  environment (`sessionInfo()` in R), and we will fix it in the repository.

Questions go to Dan Noble; the design and every decision behind it are in
`dev/simulation_2026-11/README.md` and `.agents/handover-shinichi-2026-12.md` in the repository.
