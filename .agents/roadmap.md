# BACE completion roadmap

**2026-12-23 — manuscript simulation section now reports the 2026-11 campaign** (see
project-state.md). Of the paper decisions listed below: (1) the attenuation sentence is written
(Results and Discussion, with the mechanism dependence and candidates, cause not isolated);
(2) the completed-fits caveat is stated, with the stability-check verdicts reported separately;
(3) the convergence flag is reported as rates by mechanism, with the explicit statement that
flagged-versus-passed cannot be compared from the summaries; (4) count coverage reports the
campaign's Rubin interval and cites the 24-dataset predictive check as a separate check;
(5) the complete-case rule is stated as "an analyst who intends to use every trait" and its
unbiasedness explained. New open items: the n = 50 add-on (Patrice), the Abstract-vs-availability
CRAN wording, a public archive for the per-dataset result files.

**2026-11-22 — trimmed campaign COMPLETE (27,000 + 6,750 datasets); BACE 1.0.6.** Headline
numbers and the full ledger are in `project-state.md`. Two package fixes came out of the run:
an unobserved factor level no longer crashes MCMCglmm (the 7 `.SEGFAULT` datasets), and
`get_imputation_intervals(method = "predictive")` gives counts a properly shaped interval
(Rubin's symmetric one covered 0.93, this 0.99). **Decisions for the paper, not code:** (1) the
slope attenuation at n = 100 (−0.02 to −0.04, growing with signal) needs a sentence; (2) results
at signal 0.9 describe successful fits (132 singular failures, all ≥ 0.7); (3) check whether
"non-converged" datasets differ in coverage before the flag is reported (19% in one n = 500
cell); (4) count coverage in the paper: report the Rubin figure as measured, with the
predictive-interval result from Shinichi's 24-dataset check, or rerun a subset on 1.0.6 with
both intervals recorded; (5) the complete-case arm's deletion rule (all six traits vs the two
analysed); (6) what to commit from the 40 MB results zip.

**2026-11-14 — BACE 1.0.4: the simulated ordinal trait is cut at population thresholds.**
Shinichi's hold on the campaign lifts once 1.0.4 is installed on Totoro and rorqual and
`reproducibility_probe.R` Section A matches `reproducibility_probe_reference.txt`.
**Everything run on 1.0.3 must be rerun** (every trait is imputed from every other, so a
changed ordinal changes them all; only timings carry over). A first fix (sample-quartile
cuts) was rejected by review for coupling the hidden cells to the observed ones; the
shipped rule is population thresholds, with level counts now recorded per dataset. The
generator is pinned for *every* trait type and locale by a golden test. Record:
[investigation-ordinal-generator-2026-11.md](investigation-ordinal-generator-2026-11.md);
the companion 1.0.3 fix (machine-dependent trait draws) is in
[investigation-simulator-reproducibility-2026-11.md](investigation-simulator-reproducibility-2026-11.md).
Analysis-stage decisions now on the table: report ordinal accuracy with and without the
datasets whose ordinal lost a level; the count trait is wildly overdispersed at signal 0.9
(README open item 5).

**2026-11-05 — bird manuscript example and figure:** Ayumi's case-study text and
panels c–d are in `ms/ms.qmd`, with per-category social accuracy and four verified
species illustrations. PDF/Word and standalone figure exports refreshed. Details
and asset provenance are in `project-state.md` and `vignettes/figs/bird_social/`.
Edit source files directly; keep scratch/render-preview files outside the repo.

**2026-11-05 — performance-measure wording:** zRMSE and classification
accuracy equations added; coverage, uniform-guessing baselines and optimistic
oracle references clarified in the manuscript and matching caption.

**2026-11-04 — manuscript simulation text checked and tightened:** design,
results and captions now match the campaign implementation and saved results.
Discrete-set coverage is 0.89–1.00, and categorical traits are not uniformly
binary at λ=1. See the latest entry in `project-state.md`, which supersedes the
earlier categorical and failure-selection interpretations. Author review remains.

**2026-10-26 insert — current priority:** Ayumi's PR #15 review → five
pre-release fixes, all landed (see
[plans/fixes-2026-10-ayumi.md](plans/fixes-2026-10-ayumi.md) for status and
[investigation-2026-10.md](investigation-2026-10.md) for evidence). Sweeps
calibration done 2026-10-27: default sweeps = 3 confirmed; the 1-pass arm
quantified the old bug (slope biased up ~15%, spread understated). Remaining
before CRAN: Study A no-regression re-run, dev/archive-2026/13 categorical cells (the
2026-08 categorical numbers are stale — produced with phylogeny silently
off), SIMULATION_REPORT update, R CMD check, tutorial re-render, tarball +
win-builder re-run. Track B/C items below resume after that. Suite: 1418/0.

**2026-10-29 — Rubin-study campaign, n=100 tier complete (300/300; 342/750
overall):** nominal per-value coverage across all trait types (continuous
0.946–0.970, counts 0.948–0.964, proportions 0.951–0.969); downstream slope/cor
coverage ≥0.96; discrete accuracy ≈ 2026-09 with better calibration. Two flags
for the ms: (1) λ=1 × ρ=0.5 slope attenuation −0.10 (known, conservative,
needs an honest sentence); (2) 15/100 λ=1 cells failed with MCMCglmm
singular-MME (recorded, not silent; survivors at λ=1 ρ=0.5 are a non-random
39/50). Details in [project-state.md](project-state.md).

**2026-11-04 — campaign COMPLETE (750/750), aggregated, ms figures in:** final
ledger 22/750 failures (all λ=1 singular-MME); per-value coverage 0.94–0.97
everywhere; downstream coverage 0.94–1.00 with the λ=1 × ρ=0.5 attenuation
−0.10 → −0.02 across n. `code/rubin_full_aggregate.R` → agg CSVs in
`results_2026-10/`; ms/ms.qmd "Simulation results" now carries drafted text +
`fig-sim-values` + `fig-sim-downstream` (render-verified to docx; text marked
DRAFT for Shinichi & Dan). Remaining from this thread: Shinichi's design
section, tbl-studyb (Study B response-type table), and the roadmap candidate
"auto-strengthen prior on singular-MME retry in bace()".

Consolidated view of everything remaining to take BACE from "usable research code"
to "submittable manuscript + release-ready package". Created 2026-07-11.
Priorities weight the user's stated emphasis: **numerical accuracy + careful testing**.

Current health: `devtools::test()` = 1268 pass / 0 fail / 0 skip / 0 warn (R 4.4.2,
MCMCglmm 2.36). Coverage-calibration fix (R nu=2, par_expand, K=1) merged to main.
Reference datasets generated (180 reps); production evaluation NOT yet run.
Manuscript `ms/ms.qmd` is a 98-line skeleton whose bib/template assets are missing.

---

## Robustness bugs surfaced by the n=1000 simulation (2026-07-12)

**RESOLVED 2026-08-08** — the 4-agent investigation found the true root causes
(P1/P2 as stated below were both partially misdiagnosed); all six defects are
fixed and regression-tested. See
[investigation-2026-08.md](investigation-2026-08.md). Summary:

- [x] **P1. Poisson catastrophic counts.** Deeper than the rate clip: the point
  estimate was an UNclipped mean-of-exponentials (`.pred_count`), one chain
  excursion dominated it, and the (now fixed) improper final phase froze the
  catastrophic point into every dataset. Fixed via median-based point estimate +
  data-adaptive rate guard (3·max_obs+5) + NA reinstatement + poisson-specific
  priors. Rep 587: 1,039,177 → 17.
- [x] **P2. Continuous 95% PI under-coverage.** NOT a too-tight residual
  posterior (nu=2 actually *inflates* it). Real causes: (a) `bace_final_imp`
  fit models on point-imputed data as if observed (improper MI — the dominant
  bug, hurt every type); (b) the evaluation's n_final=15 quantile interval has
  a ~0.845 ceiling even for a perfect imputer. Fixed (a) + added
  ceiling-free `cover95_t` / prob-based set metrics; R prior reverted to
  Hadfield's nu=0.002.
- [x] **New: poisson/gaussian type detection** raced marginal AICs and silently
  imputed strong-signal count variables as gaussian (negative "counts").
  Now deterministic: non-negative integers → poisson.
- [x] **Re-validation (2026-08-09)**: full Study A/B re-runs complete (9,997/10,000
  ok, same seeds). Gaussian t-interval coverage **0.949/0.947** (nominal);
  quantile coverage at its 0.845 metric ceiling. Poisson recovery 0.58→0.69
  (MAR), max |std bias| 217,838→**5.3**. Categorical accuracy 0.50→0.81, at
  ~89% of its Bayes ceiling. Study A MAR slope coverage 0.925→0.950.
  SIMULATION_REPORT re-rendered with before/after section. Numbers in
  [project-state.md](project-state.md).
- [ ] **Minor follow-ups from re-validation**: poisson t-coverage decomposed
  (2026-08-09 MC check): the t-interval assumes a normal predictive, so a
  PERFECT count imputer scores only ~0.93–0.94 when the predictive is skewed
  (latent SD 0.6–1.0); observed poisson MCAR 0.932 is therefore AT its metric
  ceiling, and MAR 0.916 carries only a ~1.5–2.5pp real gap (log-link
  extrapolation, matching the +0.15 SD mean bias). For the ms run use a
  skew-respecting interval for counts: per-cell mixture predictive CDF over
  the per-imputation rate draws, P(Y<=y) = mean_k Ppois(y; lambda_k), exact
  quantiles from that (count analogue of cover95_prob — no normality
  assumption, no draw-count ceiling); or asymmetric quantile intervals at
  n_final=50. Also: mild positive poisson mean bias; 3/10,000 rep failures
  (2 "argument is of length zero", 1 singular-MME) worth a trace.

## Track A — Numerical-correctness hardening  (DONE 2026-07-11)

Cheap, high-value, and exactly the "accuracy + testing" emphasis. Hardened the
pipeline before spending compute on it (Track B). Full suite after: 1274 pass /
0 fail / 0 warn / 0 skip.

- [x] **A1. Stale `K=3` comments in `.predict_bace`** — fixed in all FIVE sample
  branches (gaussian, poisson, threshold/ordinal, categorical, and the OVR path in
  `.fit_predict_ovr`). Comments now say "single draw (K=1)"; the K-loop/median/
  `.cat_mode` scaffolding is left in place (correct, RNG-equivalent) and annotated as
  a no-op hook — deliberately NOT refactored, to avoid regression risk on validated
  numerical code.
- [x] **A2. Explicit `sample = FALSE` at `bace_imp.R:352`** with a comment explaining
  why it must never be TRUE (two-phase invariant).
- [x] **A3. Determinism regression tests** (`tests/testthat/test-track-a-hardening.R`):
  `.predict_bace(sample=FALSE)` identical across calls (no RNG); `sample=TRUE` varies.
- [x] **A4. Aligned oracle-comparator prior** in `dev/archive-2026/10` to BACE's own gaussian prior
  (R nu=2 + Gelman par-expanded G) so `ci_width_ratio` is apples-to-apples.
- [x] **A5. Stacking-variance test** — `pool_posteriors()` coefficient variance =
  within + between (mixture identity), validating it propagates imputation uncertainty.
  (Full nominal-coverage validation is Track B's multi-rep job.)

## Track B — Run the evidence base  (compute-heavy; the manuscript's Performance section)

- [ ] **B1. Local smoke run** of `dev/archive-2026/10` (1-2 reps) to confirm the Track-A-fixed
  pipeline end-to-end before committing hours of MCMC.
- [ ] **B2. Production reference-benchmark run** (sim_ideal/typical/heterogeneous/hard,
  180 reps) via the GitHub Actions `sim-reference-benchmark` workflow or overnight
  locally. Produces the accuracy / coverage / calibration / beta-recovery tables.
- [ ] **B3. Competitor benchmark arm.** Abstract promises comparison "to leading
  alternatives"; the eval currently only scores vs oracle + dialled truth. Add at
  minimum `missForest` + a phylo-aware baseline (`Rphylopars`); `mice` if feasible.
  Note: `pigauto` is a companion package, not a competitor — frame accordingly.
- [ ] **B4. Full 2000-species AVONET run** at production MCMC (April report only did
  the 300-species subset; flagged as "worth doing before release").

## Track C — Manuscript + release

- [x] **C1. Restore missing bib/template assets** — DONE 2026-09-22.
  `ms/ms.qmd` now points at the shared `bib/BACE.bib` (one bibliography for
  package + tutorial + ms); `bib/trends-in-ecology-and-evolution.csl` fetched
  (the official Trends-journals parent style); `bib/template.docx` is
  pandoc's default reference doc (restyle in Word as desired). Renders to
  both HTML and docx. The skeleton was also extended into a full
  scaffold (headers + pointer-placeholders + figure/table stubs incl. the
  function-map figure; pipeline pseudo-code uses the real API) — **no prose
  written; all text is the authors' to write** (placeholders point at where
  the numbers live in `.agents/`).
- [ ] **C2. Draft Methods + Results** around Track B outputs (currently a bullet skeleton).
- [ ] **C3. Pooling section** — write up stacking vs Rubin with the O(1/M) table, and
  the pigauto companion-package positioning (division of labour, not rivalry).
- [ ] **C4. Release hygiene** — `NEWS.md`; prune exported internals (dozens of
  `.`-prefixed functions are in NAMESPACE); tighten toward a CRAN-ready surface.

## Track D — Rubin's-rules pooling pathway  (D1/D2/D4 DONE 2026-07-11)

Model-agnostic MI layer + free choice of combiner. Plan: `.agents/plans/pool_mi_rubin.md`.

- [x] **D1. `with_imputations(object, .f, tree=)`** (`R/with_imputations.R`) — fits any
  model (frequentist or MCMCglmm) per imputed dataset; accepts bace_complete /
  bace_final / list; captures per-fit errors. Class `bace_mi_fits`.
- [x] **D2. `pool_mi()`** (`R/pool_mi.R`) — Rubin's rules; accepts MCMCglmm (posterior
  mean/var of fixed effects, with a NOTE steering to pool_posteriors + away from
  variance components), Barnard-Rubin df, reports `fmi`/`riv`. Mirrors pigauto columns.
- [ ] **D3. Generalize `pool_posteriors()`** to accept `with_imputations()` output —
  DEFERRED (keep this PR focused; existing pool_posteriors tests untouched).
- [x] **D4. Tests** (`tests/testthat/test-pool_mi.R`, 26 assertions) — **golden test vs
  `mice::pool` matches to machine precision** (estimate/SE/df/fmi, ~1e-15); MCMCglmm
  path extracts only fixed effects + warns; edge cases (M<2, term mismatch, dropped
  failures). Full suite: 1300 pass / 0 fail.

## Recovery simulation — parameter + value recovery under MCAR and MAR

`dev/archive-2026/12_recovery_simulation.R` (env-var scaled; smoke defaults tiny). Uses the Track D
pathway: bace_imp -> bace_final_imp -> with_imputations(gls) -> pool_mi(). Compares
oracle / complete-case / BACE on slope recovery (bias, 95% coverage), marginal-mean
recovery (the MAR signature), and hidden-cell correlation.

DONE 2026-07-11 — two production studies, full report in
`dev/archive-2026/simulation_results/SIMULATION_REPORT.qmd`:
- **Study A** (dev/archive-2026/12, 40 reps, gaussian, known b1): BACE slope 95% coverage 0.925 (MAR)
  / 1.00 (MCAR) = nominal; slope bias equals the oracle's (unbiased vs full data); under
  MAR complete-case mean bias -0.26 vs BACE +0.005 (MI corrects MAR selection).
- **Study B** (dev/archive-2026/13, 300 datasets, 5 response types x MCAR/MAR x 30 reps, 0 failures,
  18.2 min): recovery stable across MCAR/MAR. Ranking ordinal (acc 0.82, ord_mae 0.17) >
  binary (0.63) > gaussian/poisson (cor ~0.4) > **categorical (bal-acc 0.35-0.39, near
  chance — FLAGGED)**. Timing 15-18 s/run except categorical ~42 s. Cell-level PI
  coverage 0.73-0.89 (mild under-coverage at n=80 weak-signal).
- [x] **Follow-up: categorical sub-study** — RESOLVED by the 2026-08
  investigation: it was a DGP artifact (degenerate shared-liability multinomial
  DGP + silently weak random betas; Bayes ceiling ≈ 0.50, so 0.43–0.46 was
  near-optimal). DGP de-degenerated (`beta_resp_liab`), dev/archive-2026/13 now reports the
  per-rep Bayes ceiling, AND the OVR default was genuinely miscalibrated —
  flipped to true multinomial (better calibrated, ~2.6× faster).
- [ ] Optional: larger-n runs for tighter cell-PI coverage.

---

## Recommended order

1. **Track A** (all of it) — days, low risk, closes the correctness gaps.
2. **Track D** — build on the hardened pipeline; independent of compute.
3. **Track B** (B1 smoke → B2 production → B3 competitors → B4 AVONET) — the long pole.
4. **Track C** — needs B's numbers; C1 (bib fix) can happen anytime.

## Already done (context, not TODO)

- **Tutorial/vignette modernised + BACE function-map figure (2026-09-18)** —
  `vignettes/figs/bace_function_map.{svg,png}`, post-2026-08 API updates
  (`Species` column, type-detection rules, `ovr_categorical`, `n_final`), new
  Rubin's-rules section (`with_imputations()` + `pool_mi()`), 8 missing bib
  entries added. Details in project-state.md.
- Coverage-calibration investigation + fix (`dev/archive-2026/benchmark_report_2026-04-19.md`).
- Reference-dataset generation pipeline (`dev/archive-2026/09`) + eval/aggregate scripts (`dev/archive-2026/10`,
  `dev/archive-2026/11`) + sharded GHA workflow. Datasets on disk (180 reps).
- `phylo_signal_summary()` (branch `feature/phylo-signal-summary`; tested).
- `sim_bace()` simulation engine; OVR categorical; `nitt_cat_mult`; posterior-
  predictive final imputation; parallel final runs; accessors.

## Open decisions still to confirm

- Track B: run production benchmark on GitHub Actions vs locally overnight?
- Track B3: which competitors are in scope (missForest + Rphylopars minimum; add mice?).
- Track C4: how aggressive on trimming the exported API for v1?

## Post-submission features (planned 2026-11-07)

Four features picked by Dan, planned in detail (code touch points, breakage
analysis, tests, workflow impact) and adversarially reviewed against the code:
**[plans/next-features-2026-11.md](plans/next-features-2026-11.md)** —
(1) multiPhylo tree-per-imputation, (2) `bace_validate()` overimputation check,
(3) checkpoint/resume, (4) runtime (inverseA cache, final-phase MCMC args,
convergence-phase parallelism, per-run ESS floor). Order of work and effort
estimates in the plan. Speed is a first-class acceptance criterion throughout
(Dan, 2026-11-07); measured: multiPhylo adds ~2.5 s to a case-study run.

- **2026-11-08:** feature 4b landed — `bace()` gained `final_nitt`,
  `final_thin`, `final_burnin` (per-phase MCMC settings), so the one-call
  wrapper can now do what the bird case study needed. Features 1 (multiPhylo),
  2 (`bace_validate`/`get_imputation_intervals`) and 4a also landed; feature 3
  (checkpoint/resume) is in progress. See
  [plans/next-features-2026-11.md](plans/next-features-2026-11.md).
