
#' @title bace
#' @description Wrapper function to perform complete Bayesian imputation using BACE with 
#'   convergence checking and posterior pooling across multiple imputations.
#' @param fixformula A character string specifying the fixed effects formula that is of major 
#'   interest or a list of formulas that one wishes to estimate. This should be of the form: 
#'   y ~ x. Providing a list gives users complex flexibility in the types of models fit for 
#'   the different variables. Note that users can also include interaction terms using the 
#'   standard R formula syntax (e.g., x1*x2). 
#' @param ran_phylo_form A character string specifying the random effects and phylogenetic 
#'   structure formula used in the model.
#' @param phylo A phylogenetic tree of class \code{phylo} (ape), or a
#'   \code{multiPhylo} / list of trees to propagate phylogenetic (tree)
#'   uncertainty: the convergence chain conditions on the first tree, and each
#'   of the \code{n_final} final imputation runs is fit under its own tree
#'   (tree \code{m} for run \code{m}, chosen deterministically -- an evenly
#'   spaced subsequence when more trees than runs are supplied, balanced
#'   recycling otherwise), so between-imputation variance includes tree
#'   uncertainty (Rubin 1987; Nakagawa & de Villemereuil 2019, Systematic
#'   Biology 68:632-641). Supply a post-burn-in posterior sample of trees in
#'   common units (drop any leading consensus/MCC summary tree). All trees
#'   must contain every species in the data; node labels are stripped
#'   internally. See \code{\link{bace_final_imp}} for details.
#' @param data A data frame containing the dataset with missing values to be imputed.
#' @param runs An integer specifying the number of initial imputation iterations for convergence 
#'   checking. Default is 10.
#' @param nitt An integer or list specifying the number of iterations to run the MCMC algorithm. 
#'   Can be a single value (applied to all models) or a list of values (one per formula). 
#'   Default is 6000.
#' @param thin An integer or list specifying the thinning rate for the MCMC algorithm. Can be a 
#'   single value (applied to all models) or a list of values (one per formula). Default is 5.
#' @param burnin An integer or list specifying the number of iterations to discard as burnin. 
#'   Can be a single value (applied to all models) or a list of values (one per formula). 
#'   Default is 1000.
#' @param final_nitt,final_thin,final_burnin Optional MCMC settings for the
#'   FINAL imputation runs only, in the same form as \code{nitt}, \code{thin}
#'   and \code{burnin} (a single value, or a list with one value per formula).
#'   Default \code{NULL}: the final runs reuse the chained-phase settings,
#'   exactly as before. The two phases do different jobs, so they often want
#'   different chains: the chained phase only needs the imputed values to
#'   settle, while the final runs supply the posterior draws that are pooled
#'   for inference and so benefit from longer chains. Scale the thinning with
#'   the chain, because every retained draw is stored for all \code{n_final}
#'   runs: each model keeps \code{(final_nitt - final_burnin) / final_thin}
#'   draws per imputation, so raising \code{final_nitt} alone multiplies
#'   memory by the same factor. For example \code{nitt = 50000, thin = 40}
#'   with \code{final_nitt = 5e5, final_thin = 450} (the settings of the bird
#'   case study) keeps about 1,000 draws per model in each phase.
#'   \code{nitt_cat_mult} multiplies \code{final_nitt} and
#'   \code{final_burnin} for categorical and threshold variables, exactly as
#'   it does \code{nitt} and \code{burnin}; thinning is never multiplied.
#' @param n_final An integer specifying the number of final imputation runs to
#'   perform after convergence is achieved. Default is 50. These runs are used
#'   for posterior pooling and to estimate per-cell prediction intervals. For
#'   per-cell intervals use \code{\link{get_imputation_intervals}}: its
#'   t-based interval holds its stated 95 percent level for any n_final of
#'   about 20 or more. (Raw empirical 2.5/97.5 percent quantiles of the
#'   imputed values undercover instead: roughly 67 percent at n_final = 5,
#'   92 percent at n_final = 50.) Reduce n_final only if compute is
#'   constrained AND you do not need calibrated intervals.
#' @param species A logical indicating whether to decompose phylogenetic and non-phylogenetic 
#'   species effects. Default is FALSE. When TRUE, the random effects structure is modified to 
#'   include both a phylogenetic effect and a non-phylogenetic species effect (with identity 
#'   matrix in ginverse). This requires sufficient replicated observations per species.
#' @param verbose A logical indicating whether to print progress messages. Default is TRUE.
#' @param plot A logical indicating whether to plot convergence diagnostics. Default is FALSE.
#' @param max_attempts Maximum number of attempts when the stability check
#'   detects DRIFT (the chained equations still travelling), each retry using
#'   50 per cent more chained runs. Drift is the one pathology that more runs can
#'   cure, so the retry fires only for it; an oscillating or stuck chain is
#'   reported with its remedy and not retried (see
#'   \code{\link{assess_convergence}}). Default is 3.
#' @param skip_conv A logical indicating whether to skip the retry logic
#'   entirely. When TRUE, stability is still assessed and recorded, but the
#'   function proceeds directly to final imputation. Default is FALSE.
#' @param sample_size Integer specifying how many posterior samples to draw from each
#'   imputation before pooling. If NULL (default), uses all posterior samples. Setting this
#'   to a smaller value (e.g., 1000) can greatly reduce memory usage of the final pooled
#'   models while still properly accounting for imputation and parameter uncertainty.
#' @param nitt_cat_mult Integer multiplier applied to nitt and burnin for categorical and
#'   threshold/ordinal variables. Default is 1 (no change). Set to 2 or 3 to give harder-to-mix
#'   categorical models proportionally longer chains.
#' @param ovr_categorical Logical. If TRUE, categorical variables are modelled using
#'   one-vs-rest binary threshold MCMCglmm models (J models per variable, one per level)
#'   instead of a single multinomial logit. Default is FALSE: in the common
#'   one-observation-per-species regime the OVR binary models are prone to
#'   quasi-separation (the phylogenetic variance escapes upward and the
#'   normalized probabilities become overconfident and jointly incoherent),
#'   while the single multinomial logit is both better calibrated and faster
#'   (it avoids the J-fold refit). Set to TRUE only if a specific multinomial
#'   model mixes too poorly to use (check effective sample sizes first).
#' @param phylo_signal Logical. If TRUE, run \code{\link{phylo_signal_summary}} for every
#'   variable in the formula instead of performing the full BACE imputation pipeline. The
#'   function returns the signal-only preview object (class \code{c("phylo_signal",
#'   "bace_preview")}); no call to \code{bace_imp()}, \code{bace_final_imp()}, or
#'   \code{pool_posteriors()} is made. Use this to check whether the data carry enough
#'   phylogenetic signal to justify a full BACE run. Default is FALSE.
#' @param n_cores Integer specifying the number of parallel cores to use for the final
#'   imputation runs. Default is 1 (serial). Values > 1 use \code{parallel::mclapply}.
#'   Note: parallel execution may be unstable on macOS with multithreaded BLAS; the
#'   function falls back to serial automatically if worker failures are detected.
#' @param priors Optional named list of MCMCglmm prior overrides, one element per
#'   imputed variable; passed to both \code{bace_imp()} and \code{bace_final_imp()}
#'   so the two phases target the same models. See the \strong{Priors} section.
#' @param sweeps Integer (default 3): stochastic passes over the variables within
#'   each final imputation run, so that every variable - including the first-
#'   listed one - is imputed conditional on fresh posterior-predictive draws of
#'   the other variables rather than on fixed point estimates. Automatically
#'   reduced to 1 when at most one variable has missing data. See
#'   \code{?bace_final_imp}.
#' @param checkpoint_compress Logical; compress the saved final runs. Default
#'   \code{FALSE}. See \code{\link{bace_final_imp}}.
#' @param checkpoint_dir Optional directory in which to save progress, so an
#'   interrupted run can be resumed instead of restarted. The convergence
#'   chain is saved when it finishes and each final imputation run is saved as
#'   soon as it completes; calling \code{bace()} again with the same arguments
#'   and the same directory loads that work and computes only what is missing.
#'   Requires \code{seed}, which is what makes a resumed run identical to one
#'   that was never interrupted. If any setting that would change the results
#'   differs from the saved work, the resume is refused and the differing
#'   settings are named, so results from two different analyses are never
#'   mixed; use a new, empty directory to start fresh. \code{n_final} is part
#'   of the saved settings, so asking for more imputations later needs a fresh
#'   directory. Use one directory per analysis, and one process at a time: the
#'   directory is not safe for several \code{bace()} calls running against it
#'   concurrently. The convergence chain is saved only once it finishes, so a
#'   crash during that phase restarts it; the final runs are saved
#'   individually. Default \code{NULL} (no checkpointing). Saved final runs
#'   hold full model fits, so the files are large for big datasets.
#' @param seed Optional integer passed to \code{bace_final_imp()}: per-run RNG
#'   streams make the final imputations reproducible and identical across serial
#'   and parallel execution. Note it does not seed the convergence phase.
#' @param ... Additional arguments to be passed to the underlying modeling functions.
#'
#' @section Priors:
#' Each per-variable imputation model uses a weakly informative default prior
#' chosen for its variable type (all random effects use Gelman-2006
#' parameter-expanded priors):
#' \itemize{
#'   \item gaussian: \code{R = list(V = 1, nu = 0.002)};
#'     \code{G = list(V = 1, nu = 0.002, alpha.mu = 0, alpha.V = 1e4)} per random effect.
#'   \item poisson (log link): \code{R = list(V = 0.1, nu = 1)};
#'     \code{G = list(V = 1, nu = 0.02, alpha.mu = 0, alpha.V = 1)}.
#'   \item threshold/ordinal (probit): \code{R = list(V = 1, fix = 1)} (latent
#'     residual fixed at 1); \code{G = list(V = 1, nu = 0.002, alpha.mu = 0,
#'     alpha.V = 1e4)}.
#'   \item categorical (multinomial logit, MCMCglmm's \code{categorical} family, J = n_levels - 1 latent traits):
#'     \code{R = list(V = (I + J)/n_levels, fix = 1)}; \code{G} as threshold but
#'     J x J; a pseudo-Gelman \code{B} prior on fixed effects
#'     (\code{V = (1 + pi^2/3) I}).
#' }
#' \code{priors} overrides these per variable: each element may contain any of
#' \code{G}, \code{R}, \code{B}, and a supplied block replaces the default block
#' wholesale (no element-wise merging). Example - a half-Cauchy(5) prior on the
#' phylogenetic standard deviation of \code{y}:
#' \code{priors = list(y = list(G = list(list(V = 1, nu = 1, alpha.mu = 0,
#' alpha.V = 25))))}. Restrictions: the \code{R} block cannot be overridden for
#' threshold/ordinal/categorical variables (their latent residual scale is fixed
#' and the category-probability computations rely on it); \code{G} must supply
#' one element per random effect (two when \code{species = TRUE}) with the
#' dimensions of the default; for a one-vs-rest categorical variable the same
#' prior is reused for each binary sub-model.
#' @return A list of class 'bace_complete' containing:
#'   - pooled_models: Pooled posterior distributions accounting for imputation uncertainty
#'   - final_results: Results from final imputation runs (bace_final object)
#'   - imputed_datasets: List of n_final imputed datasets from final runs (for convenient access)
#'   - prob_preds: For categorical/threshold/binary variables, one list per final
#'     run with each variable's posterior-averaged probability matrix at its
#'     originally missing rows (rownames = species). Averaging a variable's
#'     matrices across the runs gives its MI-pooled category probabilities.
#'   - initial_results: Results from initial convergence runs (bace object)
#'   - convergence: Convergence assessment results
#'   - converged: Logical indicating if convergence was achieved
#'   - n_attempts: Number of attempts needed to achieve convergence
#'   - call: The function call
#'
#'   Rather than indexing these slots directly, use the accessor helpers:
#'   \code{\link{get_pooled_model}} for the pooled models and
#'   \code{\link{get_imputed_data}} for the imputed datasets.
#' @seealso \code{\link{get_pooled_model}}, \code{\link{get_imputed_data}},
#'   \code{\link{bace_imp}}, \code{\link{assess_convergence}},
#'   \code{\link{bace_final_imp}}, \code{\link{pool_posteriors}},
#'   \code{\link{with_imputations}}, \code{\link{pool_mi}}
#' @examples
#' \donttest{
#' # Minimal end-to-end run on simulated data. The settings below are
#' # deliberately small so the example runs quickly; for real analyses use
#' # the defaults (runs = 10, n_final = 50, nitt = 6000, burnin = 1000)
#' # and do not set skip_conv = TRUE.
#' set.seed(1)
#' sim <- sim_bace(response_type = "gaussian", predictor_types = "gaussian",
#'                 phylo_signal = c(0.6, 0.6), missingness = c(0.2, 0),
#'                 n_cases = 40, n_species = 40)
#'
#' res <- bace(fixformula = "y ~ x1", ran_phylo_form = "~ 1 | Species",
#'             phylo = sim$tree, data = sim$data,
#'             runs = 2, n_final = 2, nitt = 600, burnin = 100, thin = 2,
#'             skip_conv = TRUE, verbose = FALSE)
#'
#' # Pooled posterior model for the response (standard MCMCglmm methods apply)
#' pooled_y <- get_pooled_model(res, "y")
#' summary(pooled_y)
#'
#' # First completed (imputed) dataset
#' head(res$imputed_datasets[[1]])
#' }
#' @export
bace <- function(fixformula, ran_phylo_form, phylo, data, nitt = 6000, thin = 5,
                burnin = 1000, runs = 10, n_final = 50, species = FALSE,
                verbose = TRUE, plot = FALSE, max_attempts = 3, skip_conv = FALSE,
                sample_size = NULL, n_cores = 1L,
                nitt_cat_mult = 1L, ovr_categorical = FALSE,
                phylo_signal = FALSE, priors = NULL, sweeps = 3L,
                seed = NULL, final_nitt = NULL, final_thin = NULL,
                final_burnin = NULL, checkpoint_dir = NULL,
                checkpoint_compress = FALSE, ...) {

# A character vector of several formulas is the list the user meant. Normalise
# BEFORE n_models_chk is computed below, or the final-phase parameter check
# would size itself from only the first formula. See .normalise_fixformula().
fixformula <- .normalise_fixformula(fixformula)

# Arguments in ... have no consumer downstream (bace_imp / bace_final_imp
# accept but never use them), so a typo like prior = ... would vanish
# silently. Warn once here.
dots <- list(...)
if (length(dots) > 0) {
  dot_names <- names(dots)
  if (is.null(dot_names)) dot_names <- rep("", length(dots))
  dot_names[dot_names == ""] <- "<unnamed>"
  warning("bace() received argument(s) it does not use: ",
          paste(dot_names, collapse = ", "),
          ". Did you mean one of the documented arguments (e.g. 'priors')?",
          call. = FALSE)
}

# The final imputation runs reuse the chained-phase MCMC settings unless the
# user asked for their own. Resolved here, once, so both bace_final_imp()
# call sites below (converged and skip_conv/non-converged) get the same
# values; leaving these NULL reproduces the previous behaviour exactly.
# Checkpointing needs a seed: each final run draws from its own stream
# derived from the seed and the run number, which is what makes a resumed run
# identical to one that was never interrupted. Checked here so the user is
# told before any fitting starts, not hours later.
if (!is.null(checkpoint_dir) && is.null(seed)) {
  stop("bace(): checkpoint_dir needs a seed, so that a resumed run gives ",
       "exactly the same results as one that was never interrupted. ",
       "Please supply seed.", call. = FALSE)
}

# Check the user's final-phase settings BEFORE the chained phase runs: a typo
# here would otherwise surface hours later, reported under the name "nitt".
if (!is.null(final_nitt) || !is.null(final_thin) || !is.null(final_burnin)) {
  n_models_chk <- length(if (is.list(fixformula) && !inherits(fixformula, "formula"))
                           fixformula else .build_formula_string(fixformula))
  if (!is.null(final_nitt))
    invisible(.standardize_mcmc_params(final_nitt, n_models_chk, "final_nitt"))
  if (!is.null(final_thin))
    invisible(.standardize_mcmc_params(final_thin, n_models_chk, "final_thin"))
  if (!is.null(final_burnin))
    invisible(.standardize_mcmc_params(final_burnin, n_models_chk, "final_burnin"))
}

final_nitt   <- final_nitt   %||% nitt
final_thin   <- final_thin   %||% thin
final_burnin <- final_burnin %||% burnin

# The final runs produce the draws that inference is based on, so a shorter
# final chain than the convergence chain is almost always a mistake: the
# convergence check says nothing about the final chains.
if (is.numeric(final_nitt) && is.numeric(nitt) &&
    length(final_nitt) == 1L && length(nitt) == 1L && final_nitt < nitt) {
  warning("final_nitt (", final_nitt, ") is shorter than nitt (", nitt,
          "). The final imputation runs supply the draws used for inference, ",
          "so they normally need at least as long a chain as the ",
          "convergence phase.", call. = FALSE)
}

##-----------------------##
# phylo_signal = TRUE: short-circuit to signal-only preview
##-----------------------##
if (isTRUE(phylo_signal)) {
  if (verbose) {
    cat("\n=======================================================\n")
    cat("BACE: phylo_signal = TRUE (signal-only preview)\n")
    cat("=======================================================\n\n")
  }
  # Collect all variables across fix formula(s)
  if (is.list(fixformula) && !inherits(fixformula, "formula")) {
    sig_vars <- unique(unlist(lapply(fixformula,
                                     function(f) .get_variables(f, fix = TRUE)$fix)))
  } else {
    sig_vars <- .get_variables(fixformula, fix = TRUE)$fix
  }
  # Extract species column from ran_phylo_form
  sig_cluster <- .get_variables(ran_phylo_form, fix = FALSE)$cluster
  sig_species_col <- if (length(sig_cluster) >= 1) sig_cluster[[1]] else "Species"

  # phylo_signal_summary() works on a single tree; with a multiPhylo the
  # preview runs on the first tree (H2/lambda are per-tree quantities).
  if (!inherits(phylo, "phylo")) {
    message("phylo_signal preview: multiple trees supplied; running the ",
            "signal screen on the first tree only.")
  }
  preview <- phylo_signal_summary(
    data            = data,
    tree            = .first_tree(phylo),
    species_col     = sig_species_col,
    variables       = sig_vars,
    species         = species,
    ovr_categorical = ovr_categorical,
    verbose         = verbose
  )
  if (verbose) print(preview)
  class(preview) <- c("phylo_signal", "bace_preview")
  message("phylo_signal = TRUE: returning signal-only preview. ",
          "Rerun with phylo_signal = FALSE to proceed with imputation.")
  return(invisible(preview))
}

##-----------------------##
# Run bace_imp first
##-----------------------##
if (verbose) {
  cat("\n=======================================================\n")
  cat("BACE: Bayesian Augmentation by Chained Equations\n")
  cat("=======================================================\n\n")
  cat("Step 1: Initial imputation for convergence assessment\n")
  cat("-------------------------------------------------------\n")
}

start <- bace_imp(fixformula = fixformula, ran_phylo_form = ran_phylo_form,
                 phylo = phylo, data = data, nitt = nitt, thin = thin,
                 burnin = burnin, runs = runs, species = species,
                 verbose = verbose, nitt_cat_mult = nitt_cat_mult,
                 ovr_categorical = ovr_categorical, priors = priors,
                 checkpoint_dir = checkpoint_dir, checkpoint_tag = "a01", ...)

##-----------------------## 
# Check convergence 
##-----------------------##
if (verbose) {
  cat("\n\nStep 2: Convergence assessment\n")
  cat("-------------------------------------------------------\n")
}

converge <- assess_convergence(start)

if (plot && inherits(converge, "bace_convergence") &&
    !is.null(converge$summary_stats)) {
  plot(converge)
}

# Track convergence attempts
n_attempts <- 1
converged <- converge$converged

# Treat NA as not converged
if (is.na(converged)) converged <- FALSE

# More chained runs can cure DRIFT (the chain is still travelling), but not
# oscillation (variables feeding back on each other) or a stuck chain
# (collapsing imputation variance) - retrying on those burns compute for
# nothing. When the verdicts are available, retry only for drift; when they
# are not (old objects), fall back to retrying on any failure.
.conv_retry_can_help <- function(cv) {
  if (is.null(cv$verdicts)) return(TRUE)
  any(cv$verdicts == "drift")
}

##-----------------------##
# If not converged, try again with more runs (unless skip_conv is TRUE)
##-----------------------##
while (!converged && n_attempts < max_attempts && !skip_conv &&
       .conv_retry_can_help(converge)) {

  if (verbose) {
    cat("\n\nDrift detected (the chained equations are still travelling).\n")
    cat("Re-running with more chained runs...\n")
    cat("Attempt", n_attempts + 1, "of", max_attempts, "\n")
    cat("-------------------------------------------------------\n")
  }
  
  # Increase runs by 50% each attempt
  runs_new <- round(runs * (1.5 ^ n_attempts))
  
  start <- bace_imp(fixformula = fixformula, ran_phylo_form = ran_phylo_form,
                   phylo = phylo, data = data, nitt = nitt, thin = thin,
                   burnin = burnin, runs = runs_new, species = species,
                   verbose = verbose, nitt_cat_mult = nitt_cat_mult,
                   ovr_categorical = ovr_categorical, priors = priors,
                   checkpoint_dir = checkpoint_dir,
                   checkpoint_tag = sprintf("a%02d", n_attempts + 1L), ...)
  
  converge <- assess_convergence(start)

  if (plot && inherits(converge, "bace_convergence") &&
      !is.null(converge$summary_stats)) {
    plot(converge)
  }

  converged <- converge$converged
  # Treat NA as not converged
  if (is.na(converged)) converged <- FALSE
  n_attempts <- n_attempts + 1
}

##-----------------------## 
# Starting from last dataset, do final runs and pool posteriors
##-----------------------##
if (converged) {
  
  if (verbose) {
    cat("\n\nStep 3: Final imputation runs for posterior pooling\n")
    cat("-------------------------------------------------------\n")
  }
  
  # Run final imputations starting from converged data
  final_results <- bace_final_imp(
    bace_object = start,
    fixformula = fixformula,
    ran_phylo_form = ran_phylo_form,
    phylo = phylo,
    nitt = final_nitt,
    thin = final_thin,
    burnin = final_burnin,
    n_final = n_final,
    species = species,
    verbose = verbose,
    n_cores = n_cores,
    nitt_cat_mult = nitt_cat_mult,
    ovr_categorical = ovr_categorical,
    priors = priors,
    sweeps = sweeps,
    seed = seed,
    checkpoint_dir = checkpoint_dir,
    checkpoint_compress = checkpoint_compress,
    ...
  )

  # Pool posteriors across imputations
  if (verbose) {
    cat("\n\nStep 4: Pooling posteriors across imputations\n")
    cat("-------------------------------------------------------\n")
    if (!is.null(sample_size)) {
      cat("Using posterior sampling:", sample_size, "samples per imputation\n")
    }
  }

  # Seeded so that the subsample does not depend on how far the ambient
  # random stream has advanced: a resumed run skips the chained phase, so
  # without this the pooled draws would differ from an uninterrupted run.
  pooled <- .with_seed(seed, pool_posteriors(final_results,
                                             sample_size = sample_size))

  if (verbose) {
    cat("\nPosterior pooling complete!\n")
    cat("Pooled", length(pooled$models), "variable model(s) across",
        n_final, "imputations\n")
  }

} else {

  if (verbose) {
    if (skip_conv) {
      cat("\n\nSkipping convergence retry (skip_conv = TRUE)\n")
    } else if (!.conv_retry_can_help(converge)) {
      cat("\n\nWARNING: Stability check flagged a pathology that more chained",
          "runs cannot cure:\n")
      bad <- converge$verdicts[converge$verdicts != "ok"]
      for (v in names(bad)) {
        remedy <- switch(bad[[v]],
          oscillation = "flip-flops between runs - look for variables feeding back on each other (derived or collinear predictors)",
          stuck = "imputation spread is collapsing - check this variable's model (priors, separation, near-constant values)",
          "see print(assess_convergence(...))")
        cat("  -", v, ":", remedy, "\n")
      }
      cat("Not retrying; inspect plot(assess_convergence(<bace_imp fit>)).\n")
    } else {
      cat("\n\nWARNING: Drift still detected after", max_attempts, "attempts\n")
      cat("Consider increasing 'runs' or 'max_attempts' parameters\n")
    }
    cat("Proceeding with final imputation: multiple imputation propagates\n")
    cat("the remaining disagreement between runs into wider intervals.\n")
    cat("-------------------------------------------------------\n")
  }

  # Still proceed with final runs, but warn user (only if not explicitly skipping)
  final_results <- bace_final_imp(
    bace_object = start,
    fixformula = fixformula,
    ran_phylo_form = ran_phylo_form,
    phylo = phylo,
    nitt = final_nitt,
    thin = final_thin,
    burnin = final_burnin,
    n_final = n_final,
    species = species,
    verbose = verbose,
    n_cores = n_cores,
    nitt_cat_mult = nitt_cat_mult,
    ovr_categorical = ovr_categorical,
    priors = priors,
    sweeps = sweeps,
    seed = seed,
    checkpoint_dir = checkpoint_dir,
    checkpoint_compress = checkpoint_compress,
    ...
  )

  if (verbose && !is.null(sample_size)) {
    cat("\nPooling posteriors with sampling:", sample_size, "samples per imputation\n")
  }
  
  # Seeded so that the subsample does not depend on how far the ambient
  # random stream has advanced: a resumed run skips the chained phase, so
  # without this the pooled draws would differ from an uninterrupted run.
  pooled <- .with_seed(seed, pool_posteriors(final_results,
                                             sample_size = sample_size))
  
  # Only warn if convergence was attempted but not achieved (not when explicitly skipped)
  if (!skip_conv) {
    warning("BACE completed but convergence was not achieved. Results should be interpreted with caution.")
  }
}

##-----------------------## 
# Prepare and return output
##-----------------------##
out <- list(
  pooled_models = pooled,
  final_results = final_results,
  imputed_datasets = final_results$all_datasets,   # For convenient access
  prob_preds       = final_results$all_prob_preds, # Pooled probability matrices (cat/threshold)
  # The z-scoring constants each final run was fit on, so a coefficient from
  # $pooled_models can be returned to the data scale. See get_scaling().
  scaling          = final_results$scaling,
  initial_results = start,
  convergence = converge,
  converged = converged,
  n_attempts = n_attempts,
  # Both phases' MCMC settings, so a later bace_validate(fit) can re-run the
  # pipeline the way it was actually run. The final phase's own record
  # (final_results$settings) necessarily holds the FINAL values, which are not
  # the chained ones once final_* are used.
  settings = list(nitt = nitt, thin = thin, burnin = burnin,
                  final_nitt = final_nitt, final_thin = final_thin,
                  final_burnin = final_burnin),
  call = match.call()
)

class(out) <- "bace_complete"

if (verbose) {
  cat("\n=======================================================\n")
  cat("BACE Analysis Complete!\n")
  cat("=======================================================\n\n")
  cat("Convergence achieved:", converged, "\n")
  cat("Number of attempts:", n_attempts, "\n")
  cat("Final imputations:", n_final, "\n")
  cat("\nAccess results via:\n")
  cat("  - get_pooled_model(result, \"y\"): pooled posterior model for a variable ($pooled_models)\n")
  cat("  - get_imputed_data(result): list of", n_final, "imputed datasets ($imputed_datasets)\n")
  cat("  - $convergence: Convergence diagnostics\n")
  cat("  - $final_results: Full final imputation results (per-run models and datasets)\n\n")
}

return(out)
}


#' @title print.bace_complete
#' @description Print method for bace_complete objects
#' @param x Object of class bace_complete
#' @param ... Additional arguments
#' @return Returns \code{x} invisibly; called for its side effect of printing
#'   a summary of the \code{bace_complete} object to the console.
#' @export
print.bace_complete <- function(x, ...) {
  cat("\n=== BACE Complete Analysis Results ===\n\n")
  cat("Convergence Status:", ifelse(x$converged, "ACHIEVED", "NOT ACHIEVED"), "\n")
  cat("Number of attempts:", x$n_attempts, "\n")
  cat("Final imputations:", x$pooled_models$n_imputations, "\n")
  cat("Variables analyzed:", length(x$pooled_models$models), "\n")
  cat("  -", paste(x$pooled_models$variables, collapse = ", "), "\n\n")
  
  if (!x$converged) {
    cat("WARNING: Convergence was not achieved. Results should be interpreted with caution.\n\n")
  }
  
  cat("Components:\n")
  cat("  $pooled_models - Contains MCMCglmm objects with imputation uncertainty\n")
  cat("  $imputed_datasets - List of", length(x$imputed_datasets), "imputed datasets for additional analyses\n")
  cat("  $convergence - Convergence assessment details\n")
  cat("  $final_results - Full final imputation results\n")
  cat("  $initial_results - Initial convergence runs\n\n")
  
  cat("Access pooled MCMCglmm models:\n")
  cat("  get_pooled_model(result, \"variable_name\")  # one variable\n")
  cat("  get_pooled_model(result)                   # named list, all variables\n\n")
  cat("Access imputed datasets:\n")
  cat("  get_imputed_data(result)                        # list, one per imputation\n")
  cat("  get_imputed_data(result, format = \"data.frame\") # stacked, with .imputation column\n\n")
  cat("Use standard MCMCglmm methods on a pooled model:\n")
  cat("  summary(get_pooled_model(result, \"y\"))\n")
  cat("  plot(get_pooled_model(result, \"y\"))\n")
  invisible(x)
}