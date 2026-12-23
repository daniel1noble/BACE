# The simulation

Make comparative datasets where we know the true answer. Hide some values. Ask BACE to
fill them back in. Check whether it got them right, and whether it was honest about how
sure it was.

Full reasoning and the measured costs behind every number here:
[`.agents/plans/simulation-plan-2026-11.md`](../../.agents/plans/simulation-plan-2026-11.md).

---

## What we want to test

**1. BACE beats throwing data away.**
What people normally do with gaps is delete every species that has one. That is fine if
the gaps are purely random. It is not fine when the gaps depend on something — say,
poorly studied species are both more likely to be missing a trait *and* genuinely
different in it. We want to show that deleting gives the wrong answer in that case and
BACE does not.

**2. A good covariate rescues you when the family tree cannot.**
BACE borrows information from two places: related species, and other traits on the same
species. When species don't resemble their relatives much, the first source dries up. We
want to show that isn't fatal, as long as you have another trait that tracks the missing
one. This is the practical advice the paper can give: what to put in your imputation
model.

**3. BACE is honest about every kind of trait.**
Little bias, and its "95% sure" ranges really do contain the truth about 95% of the time
— for continuous, count, binary, ordinal and categorical traits alike.

---

## What will actually run

Four things are varied:

| | values | why |
|---|---|---|
| species | 100, 500 | does the answer hold on bigger trees? |
| how much relatives resemble each other | 0.3, 0.7, 0.9 | weak, moderate, strong |
| what else there is to borrow from | three settings, below | this is Claim 2 |
| how the gaps are made | three ways, below | this is Claim 1 |

**What else there is to borrow from:**

| name | meaning |
|---|---|
| `floor` | traits unrelated to each other, no helper variable — nothing to go on but the tree |
| `typical` | traits related to each other — the ordinary situation |
| `good_covariate` | traits related, *plus* one fully observed helper (think body size) |

**How the gaps are made:**

| name | meaning |
|---|---|
| `mcar` | purely at random |
| `mar` | driven by another variable we can see |
| `clade` | whole related groups go missing — the realistic bad case |

30% of values are hidden in each trait.

That is **54 scenarios**, each run **1000 times** with different random data =
**54,000 datasets**.

Per dataset, at the campaign's real settings (M = 20, nitt = 50,000): **20-30 minutes**
at 100 species, **about 2 hours** at 500. That totals **52,000-72,000 core-hours**, or
roughly **12-17 days on 200 cores**. The range is machine speed, not uncertainty about
the design: the plan was costed on one Mac at 27.6 min per n = 100 dataset, and a faster
box measured 18-23 min, which is where the lower figure comes from. Time one dataset on
your own machine before committing to a schedule.

**The 500-species runs are 83% of that bill.** If three weeks is too long, that is the
only place worth cutting — and cutting replicates there is the cheapest trim. 1000 runs
at 100 species plus 250 at 500 species comes to about **6 days on 200 cores** and still
answers the question that arm is there to answer.

---

## What it is compared against

| | what it is | what it's for |
|---|---|---|
| `truth` | the complete data, before anything was hidden | the best anyone could do — **and the sanity check**: if its answer isn't roughly unbiased with ~95% coverage, something is wrong with the setup. Count it once per distinct dataset: the truth is the same in the mcar, mar and clade files, and the floor and typical regimes share their random draws, so one unlucky seed shows up 18 times across files. `collect.R` does this; measured on 900 generated datasets the oracle covers 0.94–0.97 |
| `complete_case` | delete every species with a gap | what people do now. Claim 1 is this versus BACE |
| `bace` | fill the gaps with `bace()` | the method the paper is about |

---

## What gets measured

**Did it get the values right?**
For continuous and count traits, the error in the filled-in values, measured in units of
that trait's own spread. 0 is perfect; 1 is no better than using the average.
For counts, the same error on the log(1 + count) scale as well (`zrmse_log`): at strong
signal the counts span orders of magnitude and a few giants dominate the raw-scale error, so
the raw number says how the tail came out and the log number how the typical species did.
For categories, how often the most-imputed category was the right one (a tie shares the credit).
"Chance" for that score is not 1/2, 1/4 or 1/3: the categorical trait has one class holding
about half the species, so always guessing that class already scores about 0.5.
`design_baselines.R` measures that baseline for every scenario from the campaign's own generator
and seeds (`BACE_campaign_results_2026-11/majority_baseline.csv`), and the manuscript's accuracy
panels draw it as the reference line. The same script records how overdispersed the count trait
is (`count_dispersion.csv`) and what whole-clade masking leaves partly observed (`clade_masking.csv`),
so the manuscript's statements about the design are computed, not remembered.

**Did BACE's count cap bite?** BACE caps an imputed count's rate at 3 × the largest observed
count + 5 to stop runaway draws, and that biases counts down exactly when the hidden counts
are the large ones. Every result file records how many rates were capped and in which traits
(`rate_cap`; `n_rates_capped` and `capped_vars` in the tables), so the affected datasets can
be identified rather than guessed at.

**Was it honest about how sure it was?**
How often the "95% sure" range actually contained the truth. Should be 95%.

**Does the downstream answer come out right?**
The relationship between two traits, fitted on the filled-in data, compared against the
truth — for all three arms.

---

## What we expect to see

Written down before running, so we can't talk ourselves into whatever appears.

| | random gaps | driven gaps | whole groups missing |
|---|---|---|---|
| deleting — relationship | fine | mildly wrong | wrong |
| deleting — correlation | fine | **wrong** | **badly wrong** |
| BACE — relationship | fine | fine | fine |
| BACE — correlation | fine | **fine** | **fine** |
| BACE — honesty | ~95% | ~95% | ~95%, maybe slightly low |
| BACE — range width | narrow | narrow | **wider** — correctly so |

**The last column is the one to watch.** BACE's ranges *should* get wider when whole
groups go missing, because that genuinely is a harder problem. Wider but still catching
the truth is the right answer. Narrow and still catching it would be suspicious. Narrow
and missing it would be a real problem — and far better found now than after submission.

For Claim 2: BACE should only get worse as relatives stop resembling each other **when
there's nothing else to borrow from**. With a good helper variable, weak phylogenetic
signal shouldn't hurt much.

---

## The n = 50 add-on (December 2026)

A reviewer pointed out that many comparative datasets have far fewer than 100 species. So the
grid gained a third tree size, **n = 50**, run as an add-on to the finished campaign: the same
27 combinations of signal, information regime and missingness, the same settings (M = 20,
nitt = 50,000, burn-in 10,000, thin 25, 7 chained runs), **500 seeds** each. That is 13,500
datasets at roughly 10–15 minutes apiece, about 2,700 core-hours.

What to expect: the complete-case arm will usually decline under random missingness (with six
traits each 30% missing, about 6 of 50 species are complete, below the 10-species floor), which
is itself a finding; singular fits will be more frequent than the 1.3% seen at n = 100 with
strong signal; whole clades are 3–8 species.

Run it on **BACE 1.0.6** (the campaign ran 1.0.4): 1.0.6 drops an ordinal level that nobody
observes instead of crashing (7 crashes in the campaign, all whole-clade at strong signal, and
more likely at n = 50) and records the posterior-predictive count interval next to the default
one. Neither change alters the imputations; say so in the paper.

```bash
cd <BACE repo root> && git pull && R CMD INSTALL .      # 1.0.6
cd dev/simulation_2026-11
ONLY='^n50_' REPS=500 DRY_RUN=1 bash run_all.sh        # look at the task list first
ONLY='^n50_' REPS=500 CORES=<cores> OUT=<the campaign results dir> bash run_all.sh
Rscript collect.R <the campaign results dir>            # tables for all three tree sizes
Rscript design_baselines.R                              # the three design tables, now with n = 50
```

Writing into the campaign's results directory is deliberate: `collect.R` then produces one set of
tables for n = 50, 100 and 500, and the current collector also writes `per_dataset_coverage.csv`
and `summary_coverage.csv` (per-value interval coverage), which the November tables lacked.
Send back the CSVs that `collect.R` and `design_baselines.R` write (not the .rds files).

## Running it

```bash
# 1. Install the package being measured. The scripts refuse to start on an older one.
cd <BACE repo root> && R CMD INSTALL .

# 2. One dataset, to watch it work end to end (20-30 min at n = 100,
#    about 2 h at n = 500, at the campaign's real settings)
Rscript run_one.R --id n100_ps0.7_good_covariate_clade --seed 1 --out results

# 3. See what the whole campaign would do, without doing it
DRY_RUN=1 bash run_all.sh        # writes results/tasks.txt — every command, readable

# 4. Run it. Stop and restart whenever you like.
CORES=8 bash run_all.sh

# 5. Turn the results into tables
Rscript collect.R results
```

Two flags on `run_one.R` exist for experiments, not for the campaign: `--rate_cap <number|off>`
sets the multiplier in BACE's guard on imputed count rates (needs BACE 1.0.5; see below), and
`--tag <text>` is appended to the output file name so experiment files never collide with the
campaign's.

### The code, one file per step

| file | step |
|---|---|
| `R/01_scenarios.R` | the list of scenarios — print `make_scenarios()` to see exactly what will run |
| `R/02_simulate.R` | one dataset: traits, tree, and the three ways of making gaps |
| `R/03_fit.R` | run BACE, and the delete-the-gaps comparison |
| `R/04_score.R` | the scoring |
| `run_one.R` | one dataset end to end — the unit of work |
| `run_all.sh` | runs `run_one.R` once per dataset |
| `collect.R` | gathers everything into five CSVs |
| `design_baselines.R` | three facts about the simulated data from the same generator and seeds: the accuracy of guessing the commonest category, the count trait's overdispersion, and what whole-clade masking leaves partly observed |

---

## Things that will bite

**The wrong version of BACE.** An old copy sitting in the R library produces results that
look completely normal and mean nothing. This has already happened once, on 2026-11-09.
Both `run_one.R` and `run_all.sh` refuse to start below **1.0.4**, and every result file
records the version that made it. If you change the package, reinstall it *and* bump the
version — the guard can only catch what the version number tells it.

**Ordinal traits from 1.0.3 or earlier were not four-level, and every 1.0.3 result must be
rerun.** The generator cut the hidden value behind `ord` at fixed constants (−2.25 / 0 /
+2.25) while that value's spread grows with the signal asked for (its standard deviation is
1.00 / 1.53 / 2.65 at signal 0.3 / 0.7 / 0.9 here), so at signal 0.3 about two species in a
hundred reached the outer cuts. Measured on 40 seeds per setting at n = 100:

| signal | fewer than 4 levels in truth | a level with nobody observed, after clade masking |
|---|---|---|
| 0.3 | 27/40 | 31/40 |
| 0.7 | 7/40 | 9/40 |
| 0.9 | 2/40 | 4/40 |

The dataset that ran for an hour on Totoro (seed 1, `n100_ps0.7_good_covariate_clade`) was
one of those: its ordinal was observed as 0/29/39/0, two levels with nobody in them, and
MCMCglmm's cutpoint sampler had nothing to anchor the cutpoints between.

From **1.0.4** the cuts are *population* constants: the quartiles of the hidden value's known
distribution, `qnorm(c(.25, .5, .75)) * sqrt((2 * trait_beta² + 0.2) / (1 − signal))`
(derivation in `R/02_simulate.R`, step 3b). So every level has 25 species in expectation at
every signal, and the hidden and observed cells are draws from the same population. We did
**not** cut at the sample quartiles, which would have given exactly 25/25/25/25 every time:
that makes the hidden cells' level counts the exact complement of the observed cells', which
pushes any method that estimates cutpoints from observed cells (BACE's threshold model does)
the wrong way and puts the "guess the commonest level" floor *below* chance (0.11–0.21
against 0.25). Under population cuts the floor is 0.27–0.43, and a phylogenetic threshold model
scored 0.03–0.12 higher on identical data.

The price is honest and recorded. A strongly phylogenetic trait shifts whole clades together,
so at signal 0.9 and n = 100 about 1 dataset in 20 has an ordinal level with no species at
all, and 1 in 10–20 has a level unobserved after clade masking (at signal 0.7, once in 40); at
n = 500, none in 10 seeds. A
level nobody observes cannot be imputed by any method, and those are the slow datasets. Every
result file now carries `realised$levels_truth` and `levels_observed` (counts per level of
`ord`, `cat3` and `bin`, before and after masking), so the analysis can report ordinal
accuracy with and without those datasets instead of discovering them.

The fix draws no random numbers, so the tree, the masks and every other trait are
bit-identical to 1.0.3 by position; only `ord` changes, and `cat3` with it, because `cat3` is
simulated from `ord`. (1.0.4 also sorts species names in C order — plain byte order, the same
on every computer — so the *names* attached to each row differ from a 1.0.3 run on a non-C
machine; the values do not.) **But the campaign imputes every trait from every other, so a
changed `ord` changes the imputation of `x1`, `x2`, `cnt` and `bin` too: nothing from 1.0.3 or
earlier can go in the same table as 1.0.4 results. Only the timings carry over.**

**Interruptions.** A wall-time limit or a dead node can hit any dataset, and at 500
species that's 2.2 hours lost. BACE checkpoints by default, so a resumed run costs about
5% of the time and gives an identical answer. They're deleted as soon as a dataset
succeeds — only interrupted ones leave anything behind, which is exactly what should be
resumed. `--no_checkpoint` turns it off.

They are **big**, and the size grows in direct proportion to the number of species:

| | per running dataset | × 200 concurrent |
|---|---|---|
| n = 100 | 1.5 GB | 300 GB |
| n = 500 | 7.5 GB | **~1.5 TB** |

It does not accumulate, but that much scratch space has to exist while the run is going.
The scenarios are sorted by tree size, so the two halves run one after the other: the
300 GB and the 1.5 TB are separate peaks, not a sum, and **the 1.5 TB belongs entirely to
the n = 500 half**.

If 1.5 TB is awkward, the choice is between disk and time:

| | disk at peak | n = 500 phase | cost |
|---|---|---|---|
| 200 at once, checkpointed | 1.46 TB | 11.2 days | baseline |
| 100 at once, checkpointed | 0.73 TB | 22.5 days | **+11 days** |
| 200 at once, no checkpoints | 0 | 11.2 days | re-run whatever is interrupted |

Dropping checkpoints looks like the worse idea and is usually the better one.
Checkpointing is insurance: you pay disk on *every* run to avoid a loss that only happens
to *some*. At 500 species a lost dataset costs one 2-hour re-run, so even a 20 per cent
interruption rate across the whole half is about 10,800 core-hours — roughly 2 days at 200
cores, against the 11 days that halving concurrency costs.

**The exception, and it is the reason checkpointing exists: a wall-time limit shorter than
a single dataset.** If jobs are killed at, say, 1 hour, then *every* n = 500 run is
interrupted, the rate is 100 per cent rather than 5, and checkpointing is the only thing
that lets the half finish at all. Check the queue's wall-time limit before deciding.

**The R version used to change the data.** `sample()` changed in R 3.6.0, so before
2026-11-12 the same seed produced *different* trees and hid *different* cells on different
R versions — not slightly different, unrelated. Measured on seed 1: tree length 230.4 vs
182.0, ordinal counts 2/36/51/11 vs 4/31/49/16 (counts from the pre-1.0.4 cutter; from 1.0.4
the ordinal is cut at population thresholds and the probe prints the codes themselves as
well as the table). `run_one.R` now pins the generator
explicitly, and every result file records the R version, platform and package versions. If
you are comparing results between machines, run `reproducibility_probe.R` on both first —
it takes seconds, runs no MCMC, and tells you whether you are even analysing the same data.
Its Section A for 1.0.4, as produced on the Mac, is committed as
`reproducibility_probe_reference.txt`: diff your Section A against it. Any difference at
all means your machine is not generating the campaign's data.
Note the pin fixes the *data* for R >= 3.6; it does not make results identical across
different MCMCglmm or ape versions, which is why those are recorded.

**Stopping and restarting is always safe.** Any dataset whose result file already exists
is skipped, so you can interrupt the campaign freely, and add more replicates later
without redoing earlier ones.

**Failures don't lose data.** If any stage fails, the failure is recorded and the dataset
still writes its file. `collect.R` counts them into `failures.csv`.

---

## The count-cap experiment (needs BACE 1.0.5)

BACE caps an imputed count's rate at 3 × the largest observed count + 5, to stop a chain
excursion on the log scale from producing an astronomical count. The cap is set from the counts
BACE can see, so it binds, and pulls the imputations down, exactly when the missing counts are
the large ones: driven and clade missingness hide those, and at strong signal the counts span
orders of magnitude. It fired in 77% of the first 301 campaign datasets. Whether that costs
anything is measured, not assumed:

```bash
# on a machine with BACE 1.0.5 in ITS OWN library (never reinstall over the campaign's):
R CMD INSTALL --library=/path/to/lib105 .
R_LIBS=/path/to/lib105 CORES=10 bash cap_experiment.sh results/   # 20 runs -> results_cap/
Rscript cap_compare.R results_cap/
```

`cap_experiment.sh` reruns the ten campaign datasets where the cap fired most (`cap_pick.R`
reads that from the result files; given no results directory it falls back to signal-0.3
datasets, where it is known to fire — at signal 0.9 the observed counts already include giants
and the cap did not fire at all in one test), twice each: the cap as in the campaign (`_capon`)
and switched off (`_capoff`). Same seed, same data, same MCMC settings, so
the pairs differ only in the cap. `cap_compare.R` reports, for the count trait's hidden cells,
the raw- and log-scale error, the **bias on the log scale** (negative = imputations run low),
interval coverage and width, how many rates were capped, the downstream slope, and the wall
time, each as cap on, cap off, and the paired difference with its standard error. If the cap-on
bias is clearly negative and the cap-off bias is not, the cap is doing the damage described in
open item 2 and the recorded cap counts say which campaign datasets to rerun under a revised
rule; if the two agree, it is not, and nothing changes.

---

## Two numbers that are easy to misread

**Phylogenetic signal** is set on the hidden scale the models actually work on, not on the
values you see. The two are the same thing for a continuous trait and very different for a
categorical one, so "asked 0.7, measured 0.17" is not a failure. Measured over 25 seeds,
all asked for 0.7:

| trait | mean realised lambda | how often exactly 0.00 |
|---|---|---|
| `x1` continuous | 0.68 | 0% |
| `cnt` count | 0.45 | 0% |
| `ord` ordinal | 0.54 | 4% |
| `bin` binary | **0.17** | **16%** |

A binary trait reading 0.00 is ordinary; the same from `x1` is not, and would be worth
chasing. Every dataset records what it actually realised.

**`trait_beta` and `aux_beta` are regression slopes, not correlations**, and a slope buys
less correlation than its own value: slope 0.5 gave a correlation of 0.45, slope 0.8 gave
0.62. Every dataset records its own realised correlation, so the paper reports what the
data had rather than what was asked for.

---

## Open — needs a decision, not a code fix

1. **BACE's ranges are drawn slightly too narrow.** The plan says to use the
   Barnard–Rubin small-sample adjustment; the code doesn't apply it (`pool_mi()` is
   called without `df_fun`). Costs about half a percentage point of coverage at 100
   species, less at 500, and it makes BACE look slightly *worse* than it is. Small enough
   to note in the paper rather than fix.
2. **Counts come out about 8% low when the big values are the missing ones.** BACE caps
   imputed counts to stop runaway values, and that cap is set from the counts it can see
   — which are the small ones. It warns when this happens from 1.0.2, but the cap itself
   is unchanged. Affects the count trait under driven and clade missingness, and more at
   strong signal, where the counts span orders of magnitude (item 5). Since 2026-11-14 every
   result file records how often the cap bit, and counts are also scored on the log scale.
   **Measured 2026-11-16 (Shinichi, Totoro, `cap_experiment.sh` on the ten most-capped
   datasets): keep the cap.** With the cap off, BACE failed on 4 of the 10 ("mixed model
   equations singular"; an imputed count in the millions sits on the right-hand side of every
   other trait's model), and on the 6 pairs that finished the uncapped run was worse on every
   count measure (log-scale error 3.8 vs 1.8, raw-scale error about 16,000 vs 4.7, interval
   width about 130,000 vs 48). The downstream slope did not move. So the cap is a stabiliser,
   not just a guard, and the "counts come out low" worry is smaller than the alternative. One
   caution on reading the bias: `bias_log` averages the imputations on the raw scale first,
   which big draws pull upward, so it reads positive even with the cap on; `bias_logdraws`
   (added 2026-11-16, NA in earlier files) averages on the log scale first and is the one to
   read for "is a typical imputation too high or too low".
3. **The delete-the-gaps arm deletes on all six traits**, though the analysis only uses
   two. That's harsher than any real analyst would be, and the penalty depends on the
   mechanism, so some of the Claim 1 pattern comes from the comparison rule rather than
   from the missingness. A deliberate choice — worth revisiting before the paper, not
   before the run.
4. **A trait losing a whole level after masking crashed R, and now does not.** The first
   campaign had 7 datasets that died inside MCMCglmm ("bus error, invalid alignment"), all
   at strong signal with whole clades hidden, deterministic, written as `.SEGFAULT` files
   with no `.rds`. Cause, reproduced on seed 79 of `n100_ps0.9_good_covariate_clade`
   (observed ordinal 0/7/24/34): an ordinal level that exists in the factor but has no
   observed row reaches MCMCglmm's threshold sampler, which crashes. BACE 1.0.6 leaves such
   a level out of that variable's model (and warns), so the dataset runs; its imputed values
   cannot take the empty level, which is honest. The `levels_observed` record says which
   datasets this touched.
5. **Counts are wildly overdispersed at strong signal.** The count trait's hidden scale also
   grows with signal (it inherits `0.5 * x1`): at signal 0.3 / 0.7 / 0.9 the counts have
   variance-to-mean ratios of about 5 / 33 / 1600 and maxima of 47 / 270 / 5778, with ~40%
   zeros throughout. Not a bug and unchanged by 1.0.4, but "signal 0.9" count results are
   results on a very different kind of count trait, and the count-cap warning (item 2) will
   fire there often.
6. **Count intervals under-cover because of their shape, not the model.** Per-cell 95%
   intervals for hidden counts covered 0.93 overall and only 0.76 of counts above 20
   (Shinichi, 729 hidden counts in 24 datasets): BACE's default interval is symmetric, so its
   lower bound goes below zero and its upper bound comes up short where the big counts are.
   Quantiles of the fitted models' own predictive draws covered 0.99 and 0.92. That interval
   is in BACE 1.0.6 as `get_imputation_intervals(method = "predictive")`; `run_one.R` now
   records its coverage next to the default one (`cell_coverage_predictive`, from 1.0.6), and
   `collect.R` writes both. The first campaign's files carry only the default.
