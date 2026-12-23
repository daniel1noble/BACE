#' @title .model_fit
#' @description Function takes incomplete data and a formula string and fits a model using MCMCglmm
#' @param data A dataframe containing missing data.
#' @param tree A phylogenetic tree of class 'phylo' from the ape package.
#' @param fixformula A string that specifies the fixed effect structure in the model.
#' @param randformula A formula or list of formulas that specifies the random effect structure in the model. If a list, should have elements named 'phylo' and 'species'.
#' @param type A string that specifies the type of model to fit. Options are "normal", "binary", "count", "categorical", "ordinal" and the appropriate family will be used in MCMCglmm.
#' @param nitt An integer specifying the number of iterations to run the MCMC algorithm for this specific model. Default is 6000. Note: when called from bace_imp, this can be model-specific if a list was provided.
#' @param thin An integer specifying the thinning rate for the MCMC algorithm for this specific model. Default is 5. Note: when called from bace_imp, this can be model-specific if a list was provided.
#' @param burnin An integer specifying the number of iterations to discard as burnin for this specific model. Default is 1000. Note: when called from bace_imp, this can be model-specific if a list was provided.
#' @param prior A list specifying the prior distributions for the MCMCglmm model.
#' @return A list of draws from the posterior distribution of the model parameters.
#' @importFrom methods as
#' @noRd

#' @title .drop_unobserved_levels
#' @description A factor response can declare a level that no observed row has:
#'   the level was there before the gaps, and every row that had it is now
#'   missing. MCMCglmm's threshold sampler, handed such a category, crashes R
#'   (bus error, "invalid alignment"; 7 datasets of the 2026-11 simulation, all
#'   at strong signal with whole clades hidden; reproduced on seed 79 of
#'   n100_ps0.9_good_covariate_clade, 2026-11-22). Dropping the empty level for
#'   the fit makes the same dataset run. Imputed values then cannot take that
#'   level, which is right: there is nothing to learn it from. The data column
#'   outside the model keeps its full set of levels.
#' @param data The prepared data for one model.
#' @param response_var Its response.
#' @param type The response's type.
#' @param warn Say so (once is enough: the chained phase warns, the final phase does not).
#' @return `data` with the empty levels dropped from the response.
#' @keywords internal
#' @noRd
.drop_unobserved_levels <- function(data, response_var, type, warn = TRUE) {
  if (!type %in% c("threshold", "ordinal", "categorical", "binary")) return(data)
  y <- data[[response_var]]
  if (!is.factor(y)) return(data)
  counts <- table(factor(y[!is.na(y)], levels = levels(y)))
  empty  <- names(counts)[counts == 0]
  if (length(empty) == 0L) return(data)
  if (sum(counts > 0) < 2L) {
    stop("'", response_var, "' has observed values in only one of its levels (",
         paste(names(counts)[counts > 0], collapse = ", "), "); a model for it cannot be ",
         "fitted. Levels with no observed value: ", paste(empty, collapse = ", "), ".",
         call. = FALSE)
  }
  if (warn) {
    warning("BACE: '", response_var, "' has ", length(empty), " level(s) with no observed ",
            "value (", paste(empty, collapse = ", "), "). They are left out of its ",
            "imputation model, so imputed values can never take them: there is nothing ",
            "to learn them from. (Fitting with an empty category crashes MCMCglmm.)",
            call. = FALSE)
  }
  data[[response_var]] <- droplevels(y)
  data
}

.model_fit <- function(data, tree, fixformula, randformula, type, prior, nitt = 6000, thin = 5, burnin = 1000) {

	# Sparse inverse phylogenetic covariance, cached per tree (.get_ainv,
	# R/tree_functions.R): bace_imp/bace_final_imp fit many models on the same
	# tree(s), and inverseA(nodes = "ALL") need only run once per distinct tree
	# per phase. nodes = "ALL" is more stable and orders of magnitude faster on
	# large trees.
		   A  <- .get_ainv(tree)
	
	# Handle random formula structure - can be a single formula or a list with phylo and species
	if (is.list(randformula) && !inherits(randformula, "formula")) {
		# Dual random effects: phylo + species
		if (!all(c("phylo", "species") %in% names(randformula))) {
			stop("When randformula is a list, it must have elements named 'phylo' and 'species'")
		}
		
		# Extract grouping variable from formulas
		# For formulas like ~Species or ~us(1 + x):Species, need to get the grouping variable
		phylo_vars <- all.vars(randformula$phylo)
		species_vars <- all.vars(randformula$species)
		
		# The grouping variable is the last variable in the formula
		# For ~Species, it's Species
		# For ~us(1 + x):Species, it's Species (last in all.vars)
		phylo_name <- phylo_vars[length(phylo_vars)]
		species_name <- species_vars[length(species_vars)]
		
		# The second copy of the species column should already exist in data (added by bace_imp)
		species2_name <- paste0(species_name, "2")
		if (!species2_name %in% colnames(data)) {
			stop("When using dual random effects, data must contain a column named '", species2_name, "'")
		}
		
		# Create identity matrix for non-phylogenetic species effect
		# Use tree tip labels to ensure matrix dimensions match phylogeny
		species_levels <- tree$tip.label
		n_species <- length(species_levels)
		I_species <- diag(n_species)
		rownames(I_species) <- colnames(I_species) <- species_levels
		
		# Convert to sparse matrix format (dgCMatrix) as required by MCMCglmm
		I_species_sparse <- as(I_species, "dgCMatrix")
		
		# Combine random formulas
		# Need to handle different cases: intercept only vs random slopes
		phylo_formula_char <- deparse(randformula$phylo)
		species_formula_char <- deparse(randformula$species)
		
		# Check if phylo has random slopes (contains : or us() or idh())
		has_slopes <- grepl(":", phylo_formula_char) || grepl("us\\(", phylo_formula_char) || grepl("idh\\(", phylo_formula_char)
		
		if (has_slopes) {
			# Phylo has random slopes, species only intercept
			# Use original name for phylo, species2_name for non-phylo
			combined_formula <- stats::as.formula(paste(phylo_formula_char, "+", species2_name))
		} else {
			# Both are random intercepts only
			# Use original name for phylo, species2_name for non-phylo
			combined_formula <- stats::as.formula(paste("~", phylo_name, "+", species2_name))
		}
		
		# Set up ginverse with both matrices
		ginv_list <- list()
		ginv_list[[phylo_name]] <- A
		ginv_list[[species2_name]] <- I_species_sparse
		
		# Check if phylo has random slopes that need wider prior matrices
		# For us(1 + x):Species, we need a 2x2 matrix, for us(1 + x + y):Species, 3x3, etc.
		phylo_formula_char <- deparse(randformula$phylo)
		if (has_slopes) {
			# Extract the number of random effects from the formula
			# For us(1 + x):Species, we have intercept (1) + slope (x) = 2 dimensions
			# Extract variables inside us()
			us_match <- regexpr("us\\(([^)]+)\\)", phylo_formula_char, perl = TRUE)
			if (us_match > 0) {
				us_content <- regmatches(phylo_formula_char, us_match)
				# Extract content between us( and )
				us_vars <- gsub("us\\(|\\)", "", us_content)
				# Count terms: "1 + x" has 2 terms, "1 + x + y" has 3, etc.
				# Split by + and count
				terms <- strsplit(us_vars, "\\s*\\+\\s*")[[1]]
				n_phylo_dims <- length(terms)
			} else {
				# Fallback: assume 2 dimensions (intercept + 1 slope)
				n_phylo_dims <- 2
			}
			
			# Adjust the prior for the phylo random effect (first G element)
			# Need to expand V to n_phylo_dims x n_phylo_dims
			if (length(prior$G) >= 1 && nrow(prior$G[[1]]$V) == 1) {
				prior$G[[1]]$V <- diag(n_phylo_dims)
				if (!is.null(prior$G[[1]]$alpha.mu)) {
					# Parameter expansion case
					prior$G[[1]]$alpha.mu <- rep(0, n_phylo_dims)
					prior$G[[1]]$alpha.V <- 1e4 * diag(n_phylo_dims)
				}
			}
		}
		
		
	} else{
		# Single random effect (phylo only)
		combined_formula <- randformula
		phylo_name <- all.vars(randformula)[1]
		ginv_list <- setNames(list(A), phylo_name)
	}
	
	# Fit the model using MCMCglmm
  # slice = TRUE improves MCMC mixing for threshold/ordinal/categorical types
  use_slice <- type %in% c("threshold", "ordinal", "categorical")

  if(type != "categorical"){
  	model <- MCMCglmm::MCMCglmm(fixed = fixformula,
                               random = combined_formula,
                                 data = data,
                               family = type,
							               ginverse = ginv_list,
                              verbose = FALSE, pr = TRUE, pl = TRUE,
                                saveX = TRUE, saveZ = TRUE,
                                 nitt = nitt,
                                 thin = thin,
                               burnin = burnin,
							    prior = prior, singular.ok=TRUE,
							    slice = use_slice)
        } else {

      # Categorical model needs special treatment. Append -1 to the right side of ~ formula to remove intercept
      fixformula_cat <- as.formula(paste0(as.character(fixformula)[2], "~ trait - 1 + trait:(", as.character(fixformula)[3], ")"))
      
      # Handle random formula for categorical models
      # For categorical models, each random effect needs idh(trait): prefix
      if (is.list(randformula) && !inherits(randformula, "formula")) {
      	# Dual random effects: both need idh(trait) expansion
      	
      	# Check if phylo has random slopes - not supported for categorical with dual random effects
      	phylo_formula_char <- deparse(randformula$phylo)
      	has_slopes_cat <- grepl("us\\(", phylo_formula_char) || grepl("idh\\(", phylo_formula_char) || grepl("\\+", phylo_formula_char)
      	if (has_slopes_cat) {
      		stop("Categorical models with random slopes and dual random effects (species=TRUE) are not currently supported. Please use either:\n",
      		     "  1. Categorical model with phylo + species random intercepts (no random slopes), OR\n",
      		     "  2. Categorical model with phylo random slopes only (species=FALSE)")
      	}
      	
      	# Extract the random effect terms from combined_formula
      	combined_rhs <- as.character(combined_formula)[2]
      	
      	# Smart split: only split on + that are NOT inside parentheses
      	# Use a simple approach: identify the main grouping variables
      	# For "us(1 + x):Species + Species2", we want ["us(1 + x):Species", "Species2"]
      	# For "Species + Species2", we want ["Species", "Species2"]
      	
      	# Count parentheses to track depth
      	re_terms <- character()
      	current_term <- ""
      	paren_depth <- 0
      	
      	for (i in seq_len(nchar(combined_rhs))) {
      		char <- substr(combined_rhs, i, i)
      		if (char == "(") {
      			paren_depth <- paren_depth + 1
      			current_term <- paste0(current_term, char)
      		} else if (char == ")") {
      			paren_depth <- paren_depth - 1
      			current_term <- paste0(current_term, char)
      		} else if (char == "+" && paren_depth == 0) {
      			# This is a top-level +, so split here
      			re_terms <- c(re_terms, trimws(current_term))
      			current_term <- ""
      		} else {
      			current_term <- paste0(current_term, char)
      		}
      	}
      	# Add the last term
      	if (nchar(trimws(current_term)) > 0) {
      		re_terms <- c(re_terms, trimws(current_term))
      	}
      	
      	# Add idh(trait): to each term
      	re_terms_expanded <- paste0("idh(trait):", re_terms)
      	# Combine back
      	ranformula_cat <- as.formula(paste0("~", paste(re_terms_expanded, collapse = " + ")))
      } else {
      	# Single random effect: original behavior
      	ranformula_cat <- as.formula(paste0("~", "idh(trait):",as.character(combined_formula)[2]))
      }

      model <- MCMCglmm::MCMCglmm(fixed = fixformula_cat,
                                 random = ranformula_cat,
                                 data = data,
                               family = type,
                               rcov = ~us(trait):units,
							               ginverse = ginv_list,
                              verbose = FALSE, pr = TRUE, pl = TRUE,
                                saveX = TRUE, saveZ = TRUE,
                                 nitt = nitt,
                                 thin = thin,
                               burnin = burnin,
							    prior = prior, singular.ok=TRUE,
							    slice = use_slice)
                  }								
  	return(model)
}

#' @title .count_categorical_fixef
#' @description Helper function to count the number of fixed effect coefficients 
#'              in a categorical MCMCglmm model with trait expansion
#' @param fixform Formula for fixed effects (without trait expansion)
#' @param data Data frame containing predictor variables (but not 'trait')
#' @param n_levels Number of levels in the categorical response variable
#' @return Integer giving the total number of beta coefficients after trait expansion
#' @details For categorical models, MCMCglmm internally expands the formula to 
#'          J = n_levels - 1 traits. This function creates a temporary 'trait' variable,
#'          builds the expanded formula, and counts resulting coefficients.
#' @noRd
.count_categorical_fixef <- function(fixform, data, n_levels) {

  J <- n_levels - 1  # Number of non-baseline traits

  # Compute analytically: avoids the NA / missing-factor-level problem that
  # arises when model.matrix is called on a tiny subset of data that does not
  # include all factor levels.
  #
  # MCMCglmm categorical expansion:
  #   original:  response ~ x1 + x2 + ... (with intercept)
  #   expanded:  response ~ trait:(x1 + x2 + ...) - 1   (J traits, no overall intercept)
  #
  # Each trait gets:  1 (intercept) + sum(nlevels(factor) - 1 for factors, 1 for continuous)
  # Total = J * n_cols_per_trait

  # Predictor names only (drop the response, left-hand side)
  pred_vars <- all.vars(update(fixform, NULL ~ .))

  n_cols_per_trait <- 1L  # intercept term contributed by each trait level

  for (nm in pred_vars) {
    col <- data[[nm]]
    if (is.factor(col) || is.ordered(col)) {
      # Treatment / poly contrasts: nlevels - 1 columns
      n_cols_per_trait <- n_cols_per_trait + nlevels(col) - 1L
    } else {
      # Continuous or integer: 1 column
      n_cols_per_trait <- n_cols_per_trait + 1L
    }
  }

  return(J * n_cols_per_trait)
}

#' @title .list_of_G
#' @description Function creates a list of G priors for the MCMCglmm model
#' @param n_rand An integer specifying the number of random effects in the model.
#' @param nu A numeric specifying the nu parameter for the prior.
#' @param par_expand A logical indicating whether to use parameter expansion.
#' @param diag An integer specifying the dimension of the variance-covariance matrix.
#' @param alpha_V Scale of the parameter-expanded working-prior variance on the
#'   random-effect standard deviation (alpha.V = alpha_V * I). Default 1e4
#'   (identity-link scales); log-link callers (poisson) pass 1.
#' @return A list of G priors for the MCMCglmm model.
#' @noRd

.list_of_G <- function(n_rand, nu = NULL, par_expand = TRUE, diag = 1,
                       alpha_V = 1e4) {
  # par_expand defaults to TRUE so random-effect variances get Gelman's
  # 2006 parameter-expanded prior by default:
  #   list(V = I, nu = nu, alpha.mu = 0, alpha.V = alpha_V * I)
  # This is the weakly-informative prior Hadfield's MCMCglmm course notes
  # (Chapter 8) and Gelman 2006 (Bayesian Analysis 1:515) recommend.
  # The previous default (par_expand = FALSE -> list(V = I, nu = 0.002))
  # is the standard inverse-Wishart that Gelman specifically criticises
  # for being biased toward near-zero variances when data is scarce,
  # which artificially narrows the posterior and collapses coverage.
  #
  # alpha_V scales the working-prior variance of the half-t on the
  # random-effect SD. 1e4 (SD ~100) is appropriate for identity-link
  # scales; log-link (poisson) callers pass alpha_V = 1, since a log-scale
  # phylogenetic SD of 100 corresponds to rates spanning ~e^±200 and the
  # diffuse working prior permits variance excursions that exp() amplifies
  # into catastrophic counts.

  if(is.null(nu)) {nu <- 0.002}

  prior_G <- list()

  if (par_expand) {
    for (i in 1:n_rand) {
      prior_G[[i]] <- list(
        V = diag(diag), nu = nu,
        alpha.mu = rep(0, diag), alpha.V = alpha_V * diag(diag)
      )
    }
  } else {
    for (i in 1:n_rand) {
      prior_G[[i]] <- list(V = diag(diag), nu = nu)
    }
  }

  return(prior_G)
}

#' @title .make_prior
#' @description Function creates the prior for the MCMCglmm model
#' @param n_rand An integer specifying the number of random effects in the model (1 for phylo only, 2 for phylo + species).
#' @param type A string that specifies the type of model to fit.
#' @param nu A numeric specifying the nu parameter for the prior.
#' @param n_levels An integer specifying the number of levels for categorical or ordinal data.
#' @param par_expand A logical indicating whether to use parameter expansion.
#' @param fixform A formula object specifying the fixed effects structure (required for categorical models with Gelman prior).
#'    This is formula without trait expansion.
#' @param data A data frame containing the data (required for categorical models with Gelman prior).
#' @param gelman A logical indicating whether to use Gelman prior for fixed effects in categorical models. Default is TRUE.
#' @return A list of priors for the MCMCglmm model.
#' @importFrom stats complete.cases
#' @noRd

# TODO: Fix the gelamn prior definition for categorical models
.make_prior <- function(
    n_rand,
    type,
    nu = NULL,
    n_levels = NULL,
    par_expand = TRUE,
    fixform = NULL, # formula without trait expansion!
    data = NULL,
    gelman = 0) {
  # par_expand defaults to TRUE (see .list_of_G() for rationale).
  # Every caller in bace_imp / bace_final_imp / .fit_predict_ovr now
  # gets the Gelman 2006 parameter-expanded prior on random-effect
  # variances automatically.
  
  # Validate n_rand
  if (!n_rand %in% c(1, 2)) {
    stop("n_rand must be 1 (phylo only) or 2 (phylo + species)")
  }
  
  if (type == "gaussian") {
    if (is.null(nu)) {
      nu <- 0.002
    }

    prior_G <- .list_of_G(n_rand, nu, par_expand)
    # R-structure: Hadfield's standard weakly-informative residual prior
    # (V = 1, nu = 0.002). The 2026-04 excursion to nu = 2 was motivated by
    # a ~12x residual-variance underestimate in the then-current benchmark,
    # but the 2026-08 re-analysis showed that underestimate was caused by
    # the (since fixed) improper final-imputation phase and the K=3
    # median-of-draws guard, not by the prior. On z-scored data in a
    # high-phylogenetic-signal regime the true units variance is small
    # (~0.1); IW(V=1, nu=2) places essentially zero mass there
    # (P(v < 0.1) ~ 4.5e-5), inflating the residual variance ~3x and
    # deflating the phylogenetic variance / Pagel's lambda. With the
    # parameter-expanded G priors (which nu = 0.002 predated), the weak R
    # prior recovers both components without near-zero collapse.
    prior <- list(
      R = list(V = 1, nu = 0.002),
      G = prior_G
    )
  }

  if (type == "poisson") {
    if (is.null(nu)) {
      nu <- 0.02
    }
    # Log-link latent scale: the units variance is latent overdispersion,
    # typically ~0.1-0.5 on the log scale. The gaussian-copied IW(V=1, nu=2)
    # prior effectively forbade small values (P(v < 0.1) ~ 4.5e-5),
    # inflating the latent noise that exp() amplifies into the catastrophic
    # count tail. V = 0.1, nu = 1 centres the prior on a plausible
    # overdispersion scale while remaining weakly informative. The
    # parameter-expanded G working prior is likewise tightened to
    # alpha_V = 1 (half-normal SD 1 on the log scale) — SD ~100 makes no
    # sense for a log-link phylogenetic effect.
    prior_G <- .list_of_G(n_rand, nu, par_expand, alpha_V = 1)
    prior <- list(
      R = list(V = 0.1, nu = 1),
      G = prior_G
    )
  }

  if (type == "categorical") {
    stopifnot(!is.null(n_levels))

    

    J <- n_levels - 1

    J_matrix <- array(1, dim = c(J, J)) # matrix of ones
    I_matrix <- diag(J) # identity matrix
    IJ <- (I_matrix + J_matrix) / n_levels # see Hadfield's Course notes p. 97
    prior_G <- .list_of_G(n_rand, nu = nu, par_expand, diag = J)

    prior <- list(
      R = list(V = IJ, fix = 1),
      G = prior_G
    )

    if(gelman) {
      # Gelman prior for fixed effects
      # For categorical models, MCMCglmm expands the formula internally to J traits
      # So we need J times the number of fixed effects (including intercept terms per trait)
      stopifnot(!is.null(fixform) | !is.null(data))
      # Remove rows with NA in variables used in the formula
      formula_vars <- all.vars(fixform)

      complete_data <- data[complete.cases(data[, formula_vars, drop = FALSE]), ]
      
      # The pseudo-Gelman prior is the documented default (gelman = 2), so
      # taking it deserves no warning; only an unrequested fallback to it
      # (gelman = 1 without enough complete cases for gelman.prior()) does.
      if (nrow(complete_data) < J && gelman != 2) {
        warning("Not enough complete cases to compute the Gelman prior; using the pseudo-Gelman prior.")
      }
      if (nrow(complete_data) < J || gelman == 2) {
        n_fixef_total <- .count_categorical_fixef(fixform, data, n_levels)
        prior_B <- list(
          mu = rep(0, n_fixef_total),
          V = diag(n_fixef_total) * (1 + pi^2 / 3)
        )
        
      } else {
        # Compute Gelman prior with complete data
        # Note: gelman.prior returns only V (variance-covariance matrix), not mu
        # For categorical with J traits, we need to expand this
        complete_data$trait <- factor(rep(1:J, length.out = nrow(complete_data)))
        fixform_cat <- as.formula(paste0(
          as.character(fixform)[2], 
          "~ trait:(", 
          as.character(fixform)[3], 
          ") - 1"
        ))
        gelman_V <- MCMCglmm::gelman.prior(fixform_cat, data = complete_data, scale = 1 + pi^2 / 3)
        
        # Expand to J traits: block diagonal structure
        # Each trait gets the same prior structure
        gelman_size <- nrow(gelman_V)  # Number of coefficients per trait
        prior_B <- list(
          mu = rep(0, gelman_size),  # mu is always 0 (centered prior)
          V = gelman_V  # Block diagonal for J traits
        )
      }
      prior$B <- prior_B
    }
  }

  if (type == "threshold" || type == "ordinal") {
    # stopifnot(!is.null(n_levels)) # this check not needed for ordinal prior

    if (is.null(nu)) {
      nu <- 0.002
    }

    # Fix residual variance R at 1
    # cf. http://stats.stackexchange.com/questions/32994/what-are-r-structure-g-structure-in-a-glmm
    # priors from https://stat.ethz.ch/pipermail/r-sig-mixed-models/2012q2/018194.html
    # The residual variance has to be fixed, because the latent variable is without scale

    # J <- n_levels # number of categories not needed for ordinal prior

    prior_G <- .list_of_G(n_rand, nu = nu, par_expand)
    prior <- list(
      R = list(V = 1, fix = 1),
      G = prior_G
    )
  }

  return(prior)
}

#' @title .fit_predict_ovr
#' @description One-vs-rest binary fitting for categorical variables.
#'   Fits J binary threshold MCMCglmm models (one per category level) and
#'   aggregates predicted probabilities into a normalised probability matrix.
#'   Binary threshold models mix far better than the multinomial logit and are
#'   the recommended path when ovr_categorical = TRUE.
#' @param data_i Prepared data frame (output of .data_prep)
#' @param response_var Character name of the categorical response variable
#' @param fixformula Fixed-effects formula
#' @param phylo Phylogenetic tree (phylo object)
#' @param ran_phylo_form Random-effects formula
#' @param nitt MCMC iterations
#' @param thin MCMC thinning interval
#' @param burnin MCMC burn-in
#' @param n_rand_eff Number of random effects (1 or 2)
#' @param cluster_col Name of the phylogenetic grouping column
#' @param dat_prep Output of .data_prep (used to extract factor levels)
#' @param sample Logical; if TRUE sample from probability distribution, else argmax
#' @param prior_override NULL, or one element of the validated user 'priors'
#'   list (threshold-type blocks); reused for every per-level binary model.
#' @return Named list with full_prediction (n_obs x J probability matrix) and pred_values
#' @noRd
.fit_predict_ovr <- function(data_i, response_var, fixformula, phylo,
                              ran_phylo_form, nitt, thin, burnin,
                              n_rand_eff, cluster_col, dat_prep, sample = FALSE,
                              prior_override = NULL) {

  lv          <- dat_prep[[1]][[response_var]]
  level_names <- if (is.factor(lv)) levels(lv) else sort(unique(na.omit(as.character(lv))))
  n_obs       <- nrow(data_i)

  # Posterior-mean probability matrix (ALWAYS computed — used downstream
  # for prob_preds and as the argmax classifier when sample = FALSE).
  prob_mat    <- matrix(0.5, nrow = n_obs, ncol = length(level_names),
                        dimnames = list(NULL, level_names))

  # Keep the fitted binary models AND their binarised data frames so we
  # can do per-iteration posterior predictive draws below without
  # re-fitting.
  models_list <- vector("list", length(level_names))
  data_bin_list <- vector("list", length(level_names))

  for (j in seq_along(level_names)) {
    lv_j     <- level_names[j]
    data_bin <- data_i
    data_bin[[response_var]] <- factor(
      ifelse(is.na(data_i[[response_var]]), NA_character_,
             ifelse(as.character(data_i[[response_var]]) == lv_j, "yes", "no")),
      levels = c("no", "yes"))

    # One user prior per categorical variable, reused for each of the J
    # exchangeable binary threshold sub-models (validated as a threshold prior).
    prior_j <- .resolve_prior(
      .make_prior(n_rand = n_rand_eff, n_levels = 2L, type = "threshold",
                  fixform = fixformula, data = data_bin, gelman = 0),
      override = prior_override, type = "threshold", var = response_var)

    model_j <- .model_fit(data = data_bin, tree = phylo,
                          fixformula = fixformula, randformula = ran_phylo_form,
                          type = "threshold", prior = prior_j,
                          nitt = nitt, thin = thin, burnin = burnin)

    pred_j <- .pred_threshold_forward(model_j, fixformula, data_bin,
                                       cluster_col = cluster_col,
                                       level_names = c("no", "yes"))
    prob_mat[, j]      <- pred_j[, "yes"]
    models_list[[j]]   <- model_j
    data_bin_list[[j]] <- data_bin
  }

  rs            <- rowSums(prob_mat)
  rs[rs == 0]   <- 1L
  prob_mat      <- prob_mat / rs

  if (sample) {
    # Proper posterior-predictive draw under OVR. The J binary chains are
    # independent (Rubin 1987 proper-MI framing preserved by drawing an
    # independent iteration per chain). A SINGLE draw is used (K = 1): pick
    # iteration i_j for each binary model j, compute its "yes" probability,
    # row-normalise across j, and draw a class. The K-loop / .cat_mode below
    # are no-ops at K = 1, kept as a hook (an earlier median/majority-vote
    # guard shrank predictive variance; see benchmark_report_2026-04-19.md §3).
    K <- 1L
    draws_mat <- matrix(NA_character_, nrow = n_obs, ncol = K)
    for (k in seq_len(K)) {
      iter_probs <- matrix(0, nrow = n_obs, ncol = length(level_names))
      colnames(iter_probs) <- level_names
      for (j in seq_along(level_names)) {
        mdl_j  <- models_list[[j]]
        n_iter <- nrow(as.matrix(mdl_j$Sol))
        i_j    <- sample.int(n_iter, 1L)
        pred_j <- .pred_threshold_forward_iter(
          mdl_j, fixformula, data_bin_list[[j]],
          cluster_col = cluster_col, level_names = c("no", "yes"),
          iteration = i_j)
        iter_probs[, j] <- pred_j[, "yes"]
      }
      rs_k <- rowSums(iter_probs)
      rs_k[rs_k == 0] <- 1
      iter_probs <- iter_probs / rs_k
      draws_mat[, k] <- apply(iter_probs, 1, function(p) {
        if (any(!is.finite(p)) || sum(p) <= 0) NA_character_
        else sample(level_names, 1, prob = p)
      })
    }
    pred_values <- .cat_mode(draws_mat)
  } else {
    pred_values <- .impute_levels(prob_mat, level_names, sample = FALSE)
  }

  names(models_list) <- level_names
  list(full_prediction = prob_mat,
       pred_values     = pred_values,
       models          = models_list)
}


#' @title .predict_bace
#' @description Function creates a predcition from MCMCglmm model
#' @param model A MCMCglmm model object
#' @param dat_prep A list containing the prepared data frame and attributes for continuous variables.
#' @param response_var A string specifying the name of the response variable.
#' @param type A string that specifies the type of model to fit.
#' @param sample A logical indicating whether to sample from the distribution for categorical/ordinal variables.
#' @param formula Optional: the fixed-effects formula used to fit the model. When supplied together
#'   with data_full, enables forward prediction for categorical/threshold models that covers ALL
#'   rows (including those with NA response) rather than only the complete cases stored in model$Liab.
#' @param data_full Optional: the full data frame passed to MCMCglmm (all rows, including NA response).
#'   Required together with formula to activate forward prediction for categorical/threshold types.
#' @param cluster_col Name of the random-effect grouping column (default "animal").
#' @param ... Additional arguments (not used).
#' @return A vector of predicted values from the MCMCglmm model.
#' @noRd
.predict_bace <- function(model, dat_prep, response_var, type = NULL, sample = FALSE,
                           formula = NULL, data_full = NULL, cluster_col = "animal", ...) {

  # Initialise so return() is always valid even if a type branch is skipped
  pred_prob   <- NULL
  pred_values <- NULL

				if(type == "gaussian"){
					# z-transformed so need to back-transform
					mean_val <- dat_prep[[2]][[response_var]]$mean
					sd_val   <- dat_prep[[2]][[response_var]]$sd

					if (sample) {
					  # Proper posterior-PREDICTIVE draw (Rubin 1987; van Buuren 2018
					  # FIMD §3.2): pick one MCMC iteration i, compute
					  # eta_i = X beta_i + Z u_i, and add residual noise
					  # eps_i ~ N(0, sigma2_units_i) from that same iteration's VCV.
					  # A SINGLE draw is used (K = 1). An earlier median-of-3 excursion
					  # guard shrank the predictive variance and capped attainable
					  # coverage at ~84%; see dev/archive-2026/benchmark_report_2026-04-19.md §3.1.
					  # The K-loop / median below are no-ops at K = 1, kept as a hook.
					  X   <- as.matrix(model$X)
					  Sol <- as.matrix(model$Sol)
					  W   <- if (!is.null(model$Z)) cbind(X, as.matrix(model$Z)) else X
					  common  <- intersect(colnames(W), colnames(Sol))
					  Wcom    <- W[, common, drop = FALSE]
					  n_iter  <- nrow(Sol)
					  K <- 1L
					  i_samps <- sample.int(n_iter, K)

					  # Residual variance per iteration. MCMCglmm stores this in VCV
					  # under the "units" column for gaussian models.
					  VCV <- as.matrix(model$VCV)
					  if (!"units" %in% colnames(VCV)) {
					    stop(".predict_bace gaussian sample=TRUE: 'units' column not found in VCV. ",
					         "Expected a residual-variance column.")
					  }
					  sigma2_units <- VCV[i_samps, "units"]

					  n_obs <- ncol(t(Wcom))   # number of observations = ncol after transpose
					  draws <- matrix(NA_real_, nrow = K, ncol = n_obs)
					  for (k in seq_len(K)) {
					    eta_k <- as.numeric(Sol[i_samps[k], common, drop = FALSE] %*% t(Wcom))
					    eps_k <- rnorm(n_obs, mean = 0, sd = sqrt(sigma2_units[k]))
					    draws[k, ] <- eta_k + eps_k
					  }
					  pred_values <- apply(draws, 2L, stats::median) * sd_val + mean_val
					} else {
					  # Predict from model and back-transform
					  # Back-transform to the data scale, COLUMN BY COLUMN. A location shift
					  # applies to the posterior mean and to the credible-interval bounds, but
					  # never to a standard deviation: sd(a + b*X) = |b| * sd(X), with no `a`
					  # term. Transforming the whole data frame in one expression added mean_val
					  # to post_sd as well, so the reported posterior SD was (true SD + mean(y)):
					  # ~1000.003 instead of 0.0031 on a variable with mean 1000 and sd 0.01 (a
					  # factor of 3e5), and NEGATIVE for any variable with a negative mean. Only
					  # column 1 is consumed as pred_values, so imputed values were never
					  # affected -- but post_sd is returned to the user and nothing tested it.
					  pred_prob <- .pred_cont(model)
					  loc_cols  <- intersect(c("post_mean", "ci_lower", "ci_upper"), names(pred_prob))
					  pred_prob[loc_cols] <- pred_prob[loc_cols] * sd_val + mean_val
					  if ("post_sd" %in% names(pred_prob)) {
					    pred_prob[["post_sd"]] <- pred_prob[["post_sd"]] * abs(sd_val)
					  }
					  pred_values <- pred_prob[, 1]                        # Extract posterior mean
					}

					# Safety clip: rare factor levels or poorly-mixed chains can produce
					# physically impossible predictions (e.g. logTarsus = 27 for a
					# Scavenger species with only 2 representatives in the dataset).
					# Clip to mean ± 5 SD of the training data; this covers any
					# biologically plausible value while preventing extreme outliers.
					pred_values <- pmax(mean_val - 5 * sd_val,
					                    pmin(mean_val + 5 * sd_val, pred_values))
			     }

				 if(type == "poisson"){
					# Data-adaptive rate guard. Log-link extrapolation on high-leverage
					# cells (which MAR preferentially hides) plus rare chain excursions
					# can produce rates orders of magnitude above the observed support
					# (e.g. exp(20) with max observed count 2). Cap the RATE at a small
					# multiple of the maximum observed count rather than a fixed 1e6:
					# rpois() around the cap still allows counts above it, so genuine
					# (moderate) extrapolation survives while astronomical imputations
					# cannot occur.
					obs_counts <- suppressWarnings(as.numeric(dat_prep[[1]][[response_var]]))
					obs_counts <- obs_counts[is.finite(obs_counts)]
					cap_mult   <- getOption("BACE.poisson_rate_cap", bace_option_defaults()$poisson_rate_cap)
					rate_cap   <- .poisson_rate_cap(obs_counts, cap_mult)

					if (sample) {
					  # Proper posterior predictive for counts: pick one iteration i,
					  # rate_i = exp(Liab_i), then draw Y_i ~ Poisson(rate_i). Restores
					  # the Poisson sampling variance that round(exp(Liab)) dropped.
					  # A single draw (K = 1); the K-loop / median below is a no-op hook.
					  liab   <- as.matrix(model$Liab)
					  n_iter <- nrow(liab); n_obs <- ncol(liab)
					  K <- 1L
					  i_samps <- sample.int(n_iter, K)
					  draws   <- matrix(NA_integer_, nrow = K, ncol = n_obs)
					  n_capped <- 0L
					  for (k in seq_len(K)) {
					    rate_k   <- exp(as.numeric(liab[i_samps[k], ]))
					    n_capped <- n_capped + sum(rate_k > rate_cap, na.rm = TRUE)
					    rate_k   <- pmin(rate_k, rate_cap)
					    draws[k, ] <- rpois(n_obs, lambda = rate_k)
					  }
					  # Never truncate the posterior predictive in silence. The cap
					  # cannot tell a chain excursion (exp(20) with max observed 2)
					  # from legitimate extrapolation, and under MAR-on-high -- where
					  # the missing counts really are larger than the observed ones,
					  # the regime multiple imputation exists for -- it binds on real
					  # draws: measured at 8 per cent downward bias on the cell means
					  # and a between-imputation SD shrunk to 0.33x the uncapped value
					  # on the worst cells. Capping may still be the right trade, but
					  # the user has to be able to see that it happened.
					  .warn_rate_cap(n_capped, rate_cap, response_var, cap_mult)
					  pred_values <- apply(draws, 2L, stats::median)
					} else {
					  # Point estimate: median-based rate (exp of the median liability),
					  # NOT the mean of exp(Liab) — the lognormal mean is dominated by
					  # single chain excursions and produced catastrophic point
					  # imputations that the final phase then froze into every dataset.
					  pred_prob   <- .pred_count(model)                            # Full prediction
					  .warn_rate_cap(sum(pred_prob[, "post_median"] > rate_cap, na.rm = TRUE),
					                 rate_cap, response_var, cap_mult)
					  pred_values <- round(pmin(pred_prob[, "post_median"], rate_cap), digits = 0)
					}
				 }

				 if(type == "threshold" || type == "ordinal"){
					# Identify number of categories and their levels from the data
			      	     lv  <- dat_prep[[1]][[response_var]]
				  levels_var <- if (is.factor(lv)) levels(lv) else sort(unique(na.omit(as.character(lv))))

				   # Posterior-mean probability matrix (ALWAYS computed — used for
				   # prob_preds downstream, and as the argmax class when sample=FALSE).
				   if (!is.null(formula) && !is.null(data_full)) {
				     pred_prob <- .pred_threshold_forward(model, formula, data_full,
				                                          cluster_col = cluster_col,
				                                          level_names = levels_var)
				   } else {
				     pred_prob <- .pred_threshold(model, level_names = levels_var)
				   }

				   if (sample) {
				     # Proper posterior-predictive draw (Rubin 1987; Hadfield 2010 §3.7):
				     # pick one MCMC iteration, compute each cell's class-probability
				     # row from that iteration's Sol / CP / BLUPs, and draw a class.
				     # A single draw is used (K = 1), matching the continuous branches;
				     # .cat_mode over the resulting one-column matrix is a no-op hook.
				     n_iter <- nrow(as.matrix(model$Sol))
				     K <- 1L
				     i_samps <- sample.int(n_iter, K)
				     n_obs_i <- nrow(pred_prob)
				     draws  <- matrix(NA_character_, nrow = n_obs_i, ncol = K)
				     for (k in seq_len(K)) {
				       if (!is.null(formula) && !is.null(data_full)) {
				         probs_k <- .pred_threshold_forward_iter(
				           model, formula, data_full,
				           cluster_col = cluster_col, level_names = levels_var,
				           iteration = i_samps[k])
				       } else {
				         probs_k <- .pred_threshold_iter(
				           model, level_names = levels_var, iteration = i_samps[k])
				       }
				       # Align the sampling vocabulary with the prediction's column
				       # count. The threshold iterator can return ncol(probs_k) <
				       # length(levels_var) when the response factor declares more
				       # levels than the training data observed (e.g. heavy sub-
				       # sampling, presence-only binary indicators). The right
				       # vocabulary in that case is the OBSERVED levels in
				       # declaration order -- MCMCglmm internally re-indexes
				       # observed values to 1:K_eff in factor order.
				       lv_obs <- intersect(
				         levels_var,
				         as.character(unique(stats::na.omit(lv))))
				       sample_levels <- .align_levels_to_probs(
				         levels_var, ncol(probs_k),
				         levels_observed = lv_obs,
				         response_var = response_var)
				       draws[, k] <- apply(probs_k, 1, function(p) {
				         if (any(!is.finite(p)) || sum(p) <= 0) NA_character_
				         else sample(sample_levels, 1, prob = p)
				       })
				     }
				     pred_values <- .cat_mode(draws)
				   } else {
				     pred_values <- .impute_levels(
				       pred_prob, levels_var, sample = FALSE,
				       levels_observed = intersect(
				         levels_var, as.character(unique(stats::na.omit(lv)))),
				       response_var = response_var)
				   }
          }


				 if(type == "categorical"){
					# Identify number of categories and their levels from the data
			      	     lv  <- dat_prep[[1]][[response_var]]
				  levels_var <- if (is.factor(lv)) levels(lv) else sort(unique(na.omit(as.character(lv))))

					# Posterior-mean probability matrix (ALWAYS computed — used for
					# prob_preds downstream, and as the argmax class when sample=FALSE).
					if (!is.null(formula) && !is.null(data_full)) {
					  pred_prob <- .pred_cat_forward(model, formula, data_full,
					                                 cluster_col = cluster_col,
					                                 baseline_name = levels_var[1])
					} else {
					  pred_prob <- .pred_cat(model, baseline_name = levels_var[1])
					}

					if (sample) {
					  # Proper posterior-predictive draw for the multinomial logit (MCMCglmm's categorical family): one
					  # MCMC iteration -> per-cell softmax (Amemiya 1981 c^2 correction
					  # preserved) -> draw a class. A single draw (K = 1); .cat_mode
					  # over the one-column matrix is a no-op hook.
					  n_iter <- nrow(as.matrix(model$Sol))
					  K <- 1L
					  i_samps <- sample.int(n_iter, K)
					  n_obs_i <- nrow(pred_prob)
					  draws  <- matrix(NA_character_, nrow = n_obs_i, ncol = K)
					  for (k in seq_len(K)) {
					    if (!is.null(formula) && !is.null(data_full)) {
					      probs_k <- .pred_cat_forward_iter(
					        model, formula, data_full,
					        cluster_col = cluster_col,
					        baseline_name = levels_var[1],
					        iteration = i_samps[k])
					    } else {
					      probs_k <- .pred_cat_iter(
					        model, baseline_name = levels_var[1],
					        iteration = i_samps[k])
					    }
					    # Align column order of probs_k to levels_var for sampling.
					    # Categorical predictions carry the trained level names in
					    # colnames(probs_k), so we intersect by name; a declared level
					    # that the model never saw simply won't appear in probs_k.
					    #
					    # Tripwire: if a column of probs_k carries a name that is NOT a
					    # declared level, the labels have been mangled and this intersect
					    # would silently delete a real category from the sampling
					    # vocabulary (as a dotted level name once did). Never drop a
					    # column in silence.
					    sample_levels <- intersect(levels_var, colnames(probs_k))
					    unknown <- setdiff(colnames(probs_k), levels_var)
					    if (length(unknown) > 0L) {
					      warning(".predict_bace: the predicted-probability matrix has ",
					              "column(s) that are not declared levels of the response: ",
					              paste(unknown, collapse = ", "),
					              ". Those categories cannot be imputed. Declared levels: ",
					              paste(levels_var, collapse = ", "), ".", call. = FALSE)
					    }
					    probs_k <- probs_k[, sample_levels, drop = FALSE]
					    draws[, k] <- apply(probs_k, 1, function(p) {
					      if (any(!is.finite(p)) || sum(p) <= 0) NA_character_
					      else sample(sample_levels, 1, prob = p)
					    })
					  }
					  pred_values <- .cat_mode(draws)
					} else {
					  pred_values <- .impute_levels(
					    pred_prob, levels_var, sample = FALSE,
					    levels_observed = intersect(
					      levels_var, as.character(unique(stats::na.omit(lv)))),
					    response_var = response_var)
					}
				 }

	return(list(full_prediction = pred_prob,
                  pred_values = pred_values))
}

#' Reconcile a level vector with the column count of a probability matrix
#'
#' MCMCglmm threshold / categorical fits internally re-index the
#' response to consecutive integers \code{1:K_eff} where \code{K_eff}
#' is the number of distinct values actually observed in training.
#' When the response factor declares more levels than the model saw
#' (e.g. heavy subsampling, presence-only indicators), the prediction
#' matrix returned by the iterator has only \code{K_eff} columns.
#' MCMCglmm preserves factor declaration order, so column \code{j}
#' corresponds to the \code{j}-th observed level (in declaration
#' order). This helper enforces that contract.
#'
#' @param levels_declared Full declared factor level set (i.e. \code{levels(lv)}).
#' @param levels_observed Levels actually observed in the training response,
#'   in declaration order (i.e. \code{intersect(levels_declared, as.character(unique(na.omit(lv))))}).
#'   May be omitted when the caller knows it equals \code{levels_declared}.
#' @param n_cols Number of columns in the probability matrix.
#' @param response_var Name of the response, used in messages.
#' @return Level vector matching \code{n_cols} entries.
#' @keywords internal
#' @noRd
.align_levels_to_probs <- function(levels_declared, n_cols,
                                    levels_observed = levels_declared,
                                    response_var = "(unknown)") {
  if (n_cols == length(levels_declared)) return(levels_declared)
  if (n_cols == length(levels_observed)) return(levels_observed)
  if (n_cols < length(levels_declared)) {
    warning(sprintf(
      "Prediction for '%s' has %d columns; declared %d levels, observed %d. Falling back to first %d declared levels.",
      response_var, n_cols, length(levels_declared),
      length(levels_observed), n_cols), call. = FALSE)
    return(levels_declared[seq_len(n_cols)])
  }
  stop(sprintf(
    "Prediction matrix has %d columns but only %d declared levels for '%s'",
    n_cols, length(levels_declared), response_var))
}

#' @title .impute_levels
#' @description Function samples predicted levels for categorical or ordinal variables based on predicted probabilities
#' @param pred_prob A data frame of predicted probabilities for each category
#' @param levels_var A character vector specifying the names of the levels/categories
#' @param sample A logical indicating whether to sample from the distribution or take the maximum probability
#' @return A vector of predicted levels for each observation
#' @noRd
.impute_levels <- function(pred_prob, levels_var, sample = FALSE,
                           levels_observed = NULL,
                           response_var = "(unknown)") {
  # If pred_prob carries level names in its column order (categorical
  # case), align by name; else fall back to position-based alignment
  # (threshold case, where the iterator may return generic Level_*
  # names when ncol(pred_prob) < length(levels_var)).
  #
  # When a declared level was never OBSERVED in training, MCMCglmm re-indexes
  # the response to 1:K_eff in declaration order, so the prediction has fewer
  # columns than the factor has levels. The right vocabulary is then the
  # OBSERVED levels in declaration order. Until 1.0.2 this call passed no
  # `levels_observed`, so .align_levels_to_probs() fell back to "the first
  # n_cols DECLARED levels" -- correct only when the unobserved levels happen
  # to sit at the END. With declared 2|3|4 and only 3 and 4 observed it
  # returned 2|3, shifting every imputation one category down with nothing but
  # a warning that named no variable. The campaign's ordinal trait reaches
  # this: at low phylogenetic signal it realises 3 declared levels with the
  # top one observed once or not at all.
  if (!is.null(colnames(pred_prob)) &&
      all(colnames(pred_prob) %in% levels_var)) {
    levels_var <- colnames(pred_prob)
  } else {
    levels_var <- .align_levels_to_probs(
      levels_var, ncol(pred_prob),
      levels_observed = if (is.null(levels_observed)) levels_var
                        else levels_observed,
      response_var = response_var)
  }
  if (sample) {
    pred_values <- apply(pred_prob, 1, function(probs) {
      sample(levels_var, size = 1, prob = probs)
    })
  } else {
    pred_values <- levels_var[apply(pred_prob, 1, which.max)]
  }
  return(as.character(pred_values))
}

#' @title .cat_mode
#' @description Element-wise mode across a character matrix. For each row,
#'   returns the most frequent value; ties are broken at random. Used as
#'   the categorical analogue of median-of-K when combining per-iteration
#'   posterior-predictive class draws (see .predict_bace, sample = TRUE).
#' @param mat Character matrix (n rows, K columns of class draws).
#' @return Character vector of length n with the per-row mode.
#' @noRd
.cat_mode <- function(mat) {
  apply(mat, 1L, function(row) {
    row <- row[!is.na(row)]
    if (length(row) == 0L) return(NA_character_)
    tab <- table(row)
    top <- names(tab)[tab == max(tab)]
    if (length(top) == 1L) top else sample(top, 1L)
  })
}

#' @title .pred_cat
#' @description Function calculates predicted probabilities for each category from a categorical MCMCglmm model
#' @param model A MCMCglmm model object
#' @param baseline_name A string specifying the name of the baseline category
#' @return A data frame of predicted probabilities for each category
#' @noRd
.pred_cat <- function(model, baseline_name = "Baseline") {

  # 1. Basic Dimensions
     n_obs <- model$Residual$nrl
  n_traits <- (ncol(model$Sol) - model$Fixed$nll) / (model$Fixed$nfl / (ncol(model$Sol) / (ncol(model$Liab)/n_obs)))

  # Simpler way to get n_traits for categorical:
  n_traits <- ncol(model$Liab) / n_obs

  # 2. Calculate the c2 Scaling Factor
  # c = 16 * sqrt(3) / (15 * pi)
        c2 <- (16 * sqrt(3) / (15 * pi))^2

  # Get Total Variance (G + R) for each sample in the chain
  # We sum the Phylo and Units variances.
  # Note: MCMCglmm categorical models usually have fixed residual variance (e.g. 1)

  # since residual variance is fixed - we can use directly the IJ matrix
  IJ <- IJ <- 1 / (n_traits+1) * (diag(n_traits) + matrix(1, nrow = n_traits, ncol = n_traits))
  scaling_factor <- sqrt(1 + c2 * diag(IJ))

  # 3. Extract and Scale Liabilities
  exp_liab_list <- list()

  # Initialize exp_sum with 1 (which is exp(0) for the baseline)
  exp_sum <- 1

  for (i in 1:n_traits) {
    cols <- ((i - 1) * n_obs + 1):(i * n_obs)

    # Apply c2 scaling to the liabilities before exponentiating
    # We divide each sample's liabilities by that sample's scaling factor
    scaled_liab <- model$Liab[, cols] / scaling_factor[i]

    exp_liab_list[[i]] <- exp(scaled_liab)
    exp_sum <- exp_sum + exp_liab_list[[i]]
  }

  # 4. Calculate Mean Probabilities (%)
  prop_results <- list()
  for (i in 1:n_traits) {
    prop_results[[i]] <- colMeans(exp_liab_list[[i]] / exp_sum)
  }

  # Calculate Baseline level %
  prop_results[[n_traits + 1]] <- colMeans(1 / exp_sum)

  # 5. Extract Names Generically
  # Look at Fixed effects to get trait/variable names
  raw_names <- colnames(model$Sol)[1:n_traits]

  # Removes "trait", the variable name, and the following dot
  clean_names <- gsub("^trait.*?\\.", "", raw_names)

  # 6. Final Data Frame Assembly
  df_final <- as.data.frame(do.call(cbind, prop_results))
  colnames(df_final) <- c(clean_names, baseline_name)

  # Rearrange columns alphabetically (Aquatic, Insessorial, Terrestrial)
  df_ordered <- df_final[, order(colnames(df_final))]
  rownames(df_ordered) <- paste0("Obs_", 1:n_obs)

  return(df_ordered)
}


#' @title .pred_cat_iter
#' @description Per-iteration version of \code{.pred_cat}. Returns the
#'   categorical class probability matrix computed at a single MCMC
#'   iteration (no cross-iteration averaging). Used by \code{.predict_bace}
#'   when \code{sample = TRUE} so that n_final imputations are genuine
#'   posterior predictive draws rather than samples from the
#'   posterior-mean probability row (see Rubin 1987; van Buuren 2018 Section 3.2).
#'   Retains the Amemiya (1981) c^2 scaling factor used by \code{.pred_cat}.
#' @param model MCMCglmm categorical model object.
#' @param baseline_name String name for the baseline / reference category.
#' @param iteration Integer index of the MCMC iteration to use.
#' @return Data frame (n_obs x n_levels) of predicted probabilities at the
#'   chosen iteration, columns ordered alphabetically to match \code{.pred_cat}.
#' @keywords internal
#' @noRd
.pred_cat_iter <- function(model, baseline_name = "Baseline", iteration) {
  n_obs    <- model$Residual$nrl
  n_traits <- ncol(model$Liab) / n_obs

  c2             <- (16 * sqrt(3) / (15 * pi))^2
  IJ             <- 1 / (n_traits + 1) * (diag(n_traits) + matrix(1, n_traits, n_traits))
  scaling_factor <- sqrt(1 + c2 * diag(IJ))

  liab_i <- as.numeric(model$Liab[iteration, ])

  exp_liab_list <- vector("list", n_traits)
  exp_sum <- 1
  for (k in seq_len(n_traits)) {
    cols <- ((k - 1) * n_obs + 1):(k * n_obs)
    scaled <- liab_i[cols] / scaling_factor[k]
    exp_liab_list[[k]] <- exp(scaled)
    exp_sum <- exp_sum + exp_liab_list[[k]]
  }

  prop_results <- vector("list", n_traits + 1)
  for (k in seq_len(n_traits)) {
    prop_results[[k]] <- exp_liab_list[[k]] / exp_sum
  }
  prop_results[[n_traits + 1]] <- 1 / exp_sum

  raw_names   <- colnames(model$Sol)[seq_len(n_traits)]
  clean_names <- gsub("^trait.*?\\.", "", raw_names)

  df_final <- as.data.frame(do.call(cbind, prop_results))
  colnames(df_final) <- c(clean_names, baseline_name)
  df_ordered <- df_final[, order(colnames(df_final))]
  rownames(df_ordered) <- paste0("Obs_", seq_len(n_obs))
  df_ordered
}


#' @title .gather_blups
#' @description Gather random-effect (BLUP) posterior values for each data row
#'   from a named coefficient vector, by exact prefix + suffix match against
#'   MCMCglmm's Sol column naming ("<prefix><level>", where <level> is a tip
#'   label / grouping level). Rows whose level has no matching column get 0
#'   (e.g. node-effect columns from inverseA(nodes = "ALL") are never matched
#'   by a data row and are ignored). If matching columns exist but NO data row
#'   matches any of them, a warning is raised: that pattern indicates an
#'   internal naming mismatch between fitting and prediction (the silent
#'   failure mode fixed in 2026-10), not a legitimate zero.
#' @param beta Named numeric vector: one posterior draw or posterior means.
#' @param sol_names names(beta) (passed separately to avoid recomputing).
#' @param prefix Column-name prefix including the trailing dot, e.g.
#'   "Species." or "traity.B.Species.".
#' @param group_vals Character vector of each row's grouping level.
#' @param warn_context NULL to suppress the zero-match warning, or a short
#'   string naming the caller for the warning message.
#' @return Numeric vector, length(group_vals): summed BLUP per row (0 if none).
#' @noRd
.gather_blups <- function(beta, sol_names, prefix, group_vals,
                          warn_context = NULL) {
  re_cols <- sol_names[startsWith(sol_names, prefix)]
  if (length(re_cols) == 0L) {
    return(rep(0, length(group_vals)))
  }
  tips <- substring(re_cols, nchar(prefix) + 1L)
  idx  <- match(group_vals, tips)
  if (all(is.na(idx))) {
    if (!is.null(warn_context)) {
      warning("Model contains ", length(re_cols),
              " random-effect columns matching '", prefix,
              "*' but none of the data rows matched any of them (",
              warn_context, "). Species effects were set to 0 for ",
              "prediction. This indicates an internal naming mismatch - ",
              "please report it to the BACE maintainers.", call. = FALSE)
    }
    return(rep(0, length(group_vals)))
  }
  out <- unname(beta[re_cols][idx])
  out[is.na(out)] <- 0
  out
}


#' @title .gather_blups_mat
#' @description Matrix variant of \code{.gather_blups}: gathers the random-
#'   effect (BLUP) contribution for every requested posterior draw at once,
#'   by the same exact prefix + suffix match, returning a
#'   (length(iters) x length(group_vals)) matrix. Rows whose level has no
#'   matching column contribute 0; the same zero-match tripwire warning
#'   applies (RE columns exist but nothing matches = internal naming
#'   mismatch, the silent failure mode fixed in 2026-10).
#' @param Sol Numeric matrix of posterior draws (as.matrix(model$Sol)).
#' @param iters Integer vector of row indices into Sol.
#' @param sol_names colnames(Sol) (passed to avoid recomputing).
#' @param prefix Column-name prefix including the trailing dot.
#' @param group_vals Character vector (one per data row) of grouping levels.
#' @param warn_context NULL to suppress the warning, or a caller tag.
#' @return Numeric matrix, length(iters) x length(group_vals).
#' @noRd
.gather_blups_mat <- function(Sol, iters, sol_names, prefix, group_vals,
                              warn_context = NULL) {
  n_it  <- length(iters)
  n_obs <- length(group_vals)
  re_cols <- sol_names[startsWith(sol_names, prefix)]
  if (length(re_cols) == 0L) {
    return(matrix(0, n_it, n_obs))
  }
  tips <- substring(re_cols, nchar(prefix) + 1L)
  idx  <- match(group_vals, tips)
  if (all(is.na(idx))) {
    if (!is.null(warn_context)) {
      warning("Model contains ", length(re_cols),
              " random-effect columns matching '", prefix,
              "*' but none of the data rows matched any of them (",
              warn_context, "). Species effects were set to 0 for ",
              "prediction. This indicates an internal naming mismatch - ",
              "please report it to the BACE maintainers.", call. = FALSE)
    }
    return(matrix(0, n_it, n_obs))
  }
  M  <- matrix(0, n_it, n_obs)
  ok <- which(!is.na(idx))
  M[, ok] <- Sol[iters, re_cols[idx[ok]], drop = FALSE]
  M
}


#' @title .pred_cat_forward_core
#' @description Forward prediction of categorical class probabilities for ALL
#'   rows (including NA-response rows), from the fixed effects and species
#'   BLUPs in model$Sol. With \code{iterations = NULL}, the per-draw softmax
#'   probabilities are averaged over every stored posterior draw - the
#'   posterior-mean PROBABILITY, which is the honest uncertainty statement;
#'   evaluating the softmax at posterior-mean coefficients instead (the
#'   pre-2026-10 plug-in) is overconfident by Jensen's inequality. With a
#'   single iteration index it returns that draw's probabilities (used by
#'   .predict_bace for proper posterior-predictive class draws). The
#'   latent-scale c2 rescaling (Hadfield's course notes p. 97; residual
#'   (I+J)/K) is applied per draw in both cases.
#'
#' MCMCglmm Sol naming for categorical models:
#'   intercept for trait k : "trait{Response}.{Level}"               (no suffix)
#'   slope for predictor j : "trait{Response}.{Level}:{j}"           (colon)
#'   species BLUP          : "trait{Response}.{Level}.{REterm}.{tip}" (e.g.
#'                            "traity.B.Species.Accipiter_gentilis")
#' Trait identifiers are extracted from slope columns (those containing ":"),
#' which excludes BLUP entries (no colon) that also start with "trait".
#' @param model MCMCglmm categorical model object (fit with pr=TRUE).
#' @param formula Fixed-effects formula used when fitting \code{model}.
#' @param data_i Full data frame including rows with NA response.
#' @param cluster_col Name of the random-effect grouping column.
#' @param baseline_name Name for the baseline / reference category.
#' @param iterations NULL (average over all stored draws) or a single
#'   iteration index.
#' @return Data frame (n_obs x n_levels) of probabilities; columns ordered as
#'   (baseline, then non-baseline levels).
#' @noRd
.pred_cat_forward_core <- function(model, formula, data_i,
                                   cluster_col = "animal",
                                   baseline_name = "Baseline",
                                   iterations = NULL) {

  Sol       <- as.matrix(model$Sol)
  sol_names <- colnames(Sol)
  iters     <- if (is.null(iterations)) seq_len(nrow(Sol)) else iterations
  warn_tag  <- if (is.null(iterations)) ".pred_cat_forward"
               else ".pred_cat_forward_iter"

  trait_slope_cols <- sol_names[grep("^trait.*:", sol_names)]
  trait_names      <- unique(sub(":.*$", "", trait_slope_cols))
  n_traits         <- length(trait_names)
  n_obs            <- nrow(data_i)

  # c2 scaling (same as .pred_cat)
  c2             <- (16 * sqrt(3) / (15 * pi))^2
  IJ             <- 1 / (n_traits + 1) * (diag(n_traits) + matrix(1, n_traits, n_traits))
  scaling_factor <- sqrt(1 + c2 * diag(IJ))

  # Build fixed-effects design matrix for ALL rows
  # The response NAME is what the trait prefix is built from; see
  # .strip_trait_prefix(). Taken from the formula's LHS, which is present here.
  resp_name <- tryCatch(all.vars(formula[[2]])[1], error = function(e) NULL)
  rhs   <- formula[-2]   # drop LHS response
  X_all <- tryCatch(model.matrix(rhs, data_i), error = function(e) NULL)

  if (is.null(X_all)) {
    # Fallback: return uniform probabilities
    k  <- n_traits + 1
    df <- as.data.frame(matrix(1 / k, nrow = n_obs, ncol = k))
    # Strip the "trait<response>." PREFIX (non-greedy), never "everything up
    # to the LAST dot": a factor level that itself contains a dot, e.g.
    # "forest.edge", was otherwise truncated to "edge". See the note at the
    # all_level_names assignment below.
    non_base <- .strip_trait_prefix(trait_names, resp_name)
    colnames(df) <- c(baseline_name, non_base)
    rownames(df) <- paste0("Obs_", seq_len(n_obs))
    return(df)
  }

  x_cols <- colnames(X_all)

  # Per-trait linear predictors as (n_draws x n_obs) matrices; per-draw
  # softmax; then average over draws (colMeans of a 1-row matrix is that row,
  # so the single-iteration path is the same code).
  exp_list <- vector("list", n_traits)
  exp_sum  <- matrix(1, length(iters), n_obs)

  for (ki in seq_len(n_traits)) {
    tk        <- trait_names[ki]
    sol_fixed <- ifelse(x_cols == "(Intercept)", tk, paste0(tk, ":", x_cols))
    valid     <- sol_fixed %in% sol_names

    eta_mat <- Sol[iters, sol_fixed[valid], drop = FALSE] %*%
      t(X_all[, x_cols[valid], drop = FALSE])

    # Species BLUPs: phylogenetic effect plus, when present, the second
    # (non-phylogenetic) species effect (REterm "<cluster_col>2").
    if (cluster_col %in% colnames(data_i)) {
      species_vals <- as.character(data_i[[cluster_col]])
      eta_mat <- eta_mat +
        .gather_blups_mat(Sol, iters, sol_names,
                          paste0(tk, ".", cluster_col, "."), species_vals,
                          warn_context = paste0(warn_tag, ", ", tk)) +
        .gather_blups_mat(Sol, iters, sol_names,
                          paste0(tk, ".", cluster_col, "2."), species_vals)
    }

    exp_list[[ki]] <- exp(eta_mat / scaling_factor[ki])
    exp_sum        <- exp_sum + exp_list[[ki]]
  }

  prop_results <- vector("list", n_traits + 1)
  for (ki in seq_len(n_traits)) {
    prop_results[[ki]] <- colMeans(exp_list[[ki]] / exp_sum)
  }
  prop_results[[n_traits + 1]] <- colMeans(1 / exp_sum)

  # Category (level) names: strip the "trait<response>." PREFIX, non-greedily.
  #
  # This used to take "everything after the LAST dot", which silently mangles
  # any factor level containing a dot: with levels forest | forest.edge | open
  # MCMCglmm names the trait "traithabitat.forest.edge", and the old rule
  # labelled that column "edge". The probabilities themselves were right -- it
  # was purely the label -- but .predict_bace(sample = TRUE) then builds its
  # sampling vocabulary with intersect(levels_var, colnames(probs)), so the
  # mislabelled column was DROPPED and the remaining mass renormalised. That
  # level could never be imputed: in one 210-draw check "forest.edge" came up
  # 0 times although it was 35 per cent of the observed data. The sample=FALSE
  # path escaped because .impute_levels falls back to positional alignment.
  # The same non-greedy prefix rule is what .pred_cat / .pred_cat_iter use.
  non_baseline_names <- .strip_trait_prefix(trait_names, resp_name)
  all_level_names    <- c(baseline_name, non_baseline_names)

  df_final  <- as.data.frame(do.call(cbind, prop_results[c(n_traits + 1L, seq_len(n_traits))]))
  colnames(df_final)  <- all_level_names
  rownames(df_final)  <- paste0("Obs_", seq_len(n_obs))
  df_final
}


#' @title .pred_cat_forward
#' @description Posterior-averaged forward categorical probabilities: thin
#'   wrapper around \code{.pred_cat_forward_core(iterations = NULL)}. This is
#'   the sample = FALSE (argmax) and prob_preds path.
#' @return Data frame (n_obs x n_levels) of posterior-averaged probabilities.
#' @noRd
.pred_cat_forward <- function(model, formula, data_i, cluster_col = "animal",
                               baseline_name = "Baseline") {
  .pred_cat_forward_core(model, formula, data_i, cluster_col = cluster_col,
                         baseline_name = baseline_name, iterations = NULL)
}


#' @title .pred_cat_forward_iter
#' @description Single-draw forward categorical probabilities at one MCMC
#'   iteration: thin wrapper around \code{.pred_cat_forward_core}. Used by
#'   \code{.predict_bace} when \code{sample = TRUE} to produce proper
#'   posterior-predictive class draws.
#' @param iteration Integer index of the MCMC iteration to use.
#' @return Data frame (n_obs x n_levels) of that draw's probabilities.
#' @noRd
.pred_cat_forward_iter <- function(model, formula, data_i, cluster_col = "animal",
                                    baseline_name = "Baseline", iteration) {
  .pred_cat_forward_core(model, formula, data_i, cluster_col = cluster_col,
                         baseline_name = baseline_name, iterations = iteration)
}


#' @title .pred_threshold
#' @description Function calculates predicted probabilities for each category from a threshold MCMCglmm model
#' @param model A MCMCglmm model object
#' @param level_names A character vector specifying the names of the levels/categories
#' @return A data frame of predicted probabilities for each category
#' @noRd
.pred_threshold <- function(model, level_names = NULL) {

  n_obs <- model$Residual$nrl

  if (!is.null(model$CP)) {
    cp_samples <- cbind(0, model$CP)
    n_levels   <- ncol(cp_samples) + 1
  } else {
    cp_samples <- matrix(0, nrow = nrow(model$Sol), ncol = 1)
    n_levels   <- 2
  }

  liab <- as.matrix(model$Liab)

  all_probs <- vector("list", n_levels)
  for (j in seq_len(n_levels)) {
    t_low  <- if (j == 1)        -Inf else cp_samples[, j - 1]
    t_high <- if (j == n_levels)  Inf else cp_samples[, j]
    all_probs[[j]] <- colMeans(pnorm(t_high, mean = liab, sd = 1) -
                                 pnorm(t_low,  mean = liab, sd = 1))
  }

  df_final <- as.data.frame(do.call(cbind, all_probs))
  colnames(df_final) <- if (is.null(level_names)) paste0("Level_", seq_len(n_levels)) else level_names
  return(df_final)
}


#' @title .pred_threshold_iter
#' @description Per-iteration variant of \code{.pred_threshold}. Computes
#'   threshold/ordinal class probabilities using the latent liability and
#'   cut-points at a single MCMC iteration, without cross-iteration
#'   averaging. Per Hadfield's MCMCglmm course notes (Section 3.7), threshold-
#'   model probabilities are \code{Phi(CP_k - eta) - Phi(CP_{k-1} - eta)};
#'   here \code{eta} is the per-iteration liability.
#' @param model MCMCglmm threshold/ordinal model (fit with pl=TRUE).
#' @param level_names Character vector of ordered level names.
#' @param iteration Integer MCMC iteration index to use.
#' @return Data frame (n_obs x n_levels) of per-iteration probabilities.
#' @keywords internal
#' @noRd
.pred_threshold_iter <- function(model, level_names = NULL, iteration) {
  n_obs <- model$Residual$nrl
  if (!is.null(model$CP)) {
    cp_i     <- c(0, as.matrix(model$CP)[iteration, ])
    n_levels <- length(cp_i) + 1
  } else {
    cp_i     <- 0
    n_levels <- 2
  }
  liab_i <- as.numeric(as.matrix(model$Liab)[iteration, ])

  all_probs <- vector("list", n_levels)
  for (j in seq_len(n_levels)) {
    t_low  <- if (j == 1)       -Inf else cp_i[j - 1]
    t_high <- if (j == n_levels) Inf else cp_i[j]
    all_probs[[j]] <- pnorm(t_high, mean = liab_i, sd = 1) -
                      pnorm(t_low,  mean = liab_i, sd = 1)
  }
  df <- as.data.frame(do.call(cbind, all_probs))
  colnames(df) <- if (is.null(level_names))
    paste0("Level_", seq_len(n_levels)) else level_names
  df
}


#' @title .pred_threshold_forward_core
#' @description Forward prediction of ordinal/threshold/binary probabilities
#'   for ALL rows (including NA-response rows) from the fixed effects, species
#'   BLUPs and cut-points in the fitted model. Called instead of
#'   .pred_threshold() when the response variable has missing values (MCMCglmm
#'   drops NA-response rows from model$Liab). With \code{iterations = NULL}
#'   the per-draw probabilities are averaged over every stored posterior draw
#'   (posterior-mean probability; plugging posterior-mean coefficients into
#'   Phi instead - the pre-2026-10 behaviour - is overconfident by Jensen's
#'   inequality). With a single iteration index it returns that draw's
#'   probabilities, used for posterior-predictive class draws.
#' @param model MCMCglmm model object (fit with pr=TRUE)
#' @param formula The fixed-effects formula used to fit the model
#' @param iterations NULL (average over all stored draws) or a single
#'   iteration index.
#' @param data_i Full data frame including rows with NA response (all predictors complete)
#' @param cluster_col Name of the random-effect grouping column (e.g. "animal")
#' @param level_names Character vector of ordered level names
#' @return Data frame with nrow(data_i) rows of predicted probabilities per category
#' @noRd
.pred_threshold_forward_core <- function(model, formula, data_i,
                                         cluster_col = "animal",
                                         level_names = NULL,
                                         iterations = NULL) {

  Sol       <- as.matrix(model$Sol)
  sol_names <- colnames(Sol)
  n_obs     <- nrow(data_i)
  iters     <- if (is.null(iterations)) seq_len(nrow(Sol)) else iterations
  warn_tag  <- if (is.null(iterations)) ".pred_threshold_forward"
               else ".pred_threshold_forward_iter"

  # Build fixed-effects design matrix for ALL rows
  rhs   <- formula[-2]
  X_all <- tryCatch(model.matrix(rhs, data_i), error = function(e) NULL)

  if (is.null(X_all)) {
    n_lv <- if (!is.null(model$CP)) ncol(as.matrix(model$CP)) + 2 else 2
    df <- as.data.frame(matrix(1 / n_lv, nrow = n_obs, ncol = n_lv))
    colnames(df) <- if (!is.null(level_names) && length(level_names) == n_lv)
                      level_names else paste0("Level_", seq_len(n_lv))
    return(df)
  }

  # Fixed effect columns: X_all column names that exist in Sol (no cluster prefix)
  x_cols <- colnames(X_all)
  valid  <- x_cols %in% sol_names

  # (n_draws x n_obs) linear predictors
  eta_mat <- Sol[iters, x_cols[valid], drop = FALSE] %*%
    t(X_all[, x_cols[valid], drop = FALSE])

  # Species BLUPs: "{REterm}.{tip}", plus the optional second
  # (non-phylogenetic) species effect "{REterm}2.{tip}" (species = TRUE).
  if (cluster_col %in% colnames(data_i)) {
    species_vals <- as.character(data_i[[cluster_col]])
    eta_mat <- eta_mat +
      .gather_blups_mat(Sol, iters, sol_names, paste0(cluster_col, "."),
                        species_vals, warn_context = warn_tag) +
      .gather_blups_mat(Sol, iters, sol_names, paste0(cluster_col, "2."),
                        species_vals)
  }

  # Cut-points per draw: MCMCglmm fixes the first threshold at 0; additional
  # ones are in model$CP. cp_mat is (n_draws x (n_levels - 1)).
  if (!is.null(model$CP) && length(model$CP) > 0) {
    cp_mat   <- cbind(0, as.matrix(model$CP)[iters, , drop = FALSE])
    n_levels <- ncol(cp_mat) + 1
  } else {
    cp_mat   <- matrix(0, nrow = length(iters), ncol = 1)  # binary: one threshold
    n_levels <- 2
  }

  # P(category j | eta) = Phi(CP_j - eta) - Phi(CP_{j-1} - eta), computed per
  # draw (a cp column recycles down the (n_draws x n_obs) eta matrix) and then
  # averaged over the draws. Averaging the per-draw probabilities is the
  # posterior-mean probability; the pre-2026-10 code instead plugged the
  # posterior-MEAN eta and cutpoints into Phi, which is overconfident by
  # Jensen's inequality. colMeans of a 1-row matrix is that row, so the
  # single-iteration path is the same code.
  all_probs <- vector("list", n_levels)
  for (j in seq_len(n_levels)) {
    p_hi <- if (j == n_levels) 1 else pnorm(cp_mat[, j] - eta_mat)
    p_lo <- if (j == 1)        0 else pnorm(cp_mat[, j - 1] - eta_mat)
    pj <- p_hi - p_lo
    if (!is.matrix(pj)) pj <- matrix(pj, nrow = length(iters), ncol = n_obs)
    all_probs[[j]] <- colMeans(pj)
  }

  df_final <- as.data.frame(do.call(cbind, all_probs))
  if (!is.null(level_names) && length(level_names) == n_levels) {
    colnames(df_final) <- level_names
  } else {
    colnames(df_final) <- paste0("Level_", seq_len(n_levels))
  }
  df_final
}


#' @title .pred_threshold_forward
#' @description Posterior-averaged forward threshold/binary probabilities:
#'   thin wrapper around \code{.pred_threshold_forward_core(iterations =
#'   NULL)}. This is the sample = FALSE (argmax) and prob_preds path.
#' @return Data frame (n_obs x n_levels) of posterior-averaged probabilities.
#' @noRd
.pred_threshold_forward <- function(model, formula, data_i,
                                     cluster_col = "animal",
                                     level_names = NULL) {
  .pred_threshold_forward_core(model, formula, data_i,
                               cluster_col = cluster_col,
                               level_names = level_names, iterations = NULL)
}


#' @title .pred_threshold_forward_iter
#' @description Single-draw forward threshold/binary probabilities at one MCMC
#'   iteration: thin wrapper around \code{.pred_threshold_forward_core}. Used
#'   by \code{.predict_bace} for \code{sample = TRUE} to generate proper
#'   posterior-predictive class draws.
#' @param iteration Integer MCMC iteration index.
#' @return Data frame (n_obs x n_levels) of that draw's probabilities.
#' @noRd
.pred_threshold_forward_iter <- function(model, formula, data_i,
                                          cluster_col = "animal",
                                          level_names = NULL, iteration) {
  .pred_threshold_forward_core(model, formula, data_i,
                               cluster_col = cluster_col,
                               level_names = level_names,
                               iterations = iteration)
}


#' @title .pred_cont
#' @description Posterior mean, posterior SD, and 95% credible interval (2.5%, 97.5%)
#'              of fitted values for a Gaussian (identity-link) MCMCglmm model
#' @param model A MCMCglmm model object
#' @return A data frame with columns: post_mean, post_sd, ci_lower, ci_upper
#'         (one row per observation used in the fit)
#' @noRd
.pred_cont <- function(model) {

  # Need X and Sol (and Z if you want conditional fitted values)
  if (is.null(model$X))   stop("model$X is missing: fit with saveX=TRUE.")
  if (is.null(model$Sol)) stop("model$Sol is missing.")

  X   <- as.matrix(model$X)
  Sol <- as.matrix(model$Sol)

  # Use Z if present (pr=TRUE typically required to have RE columns in Sol)
  if (!is.null(model$Z)) {
    W <- cbind(X, as.matrix(model$Z))
  } else {
    W <- X
  }

  # Align columns (most robust)
  if (!is.null(colnames(W)) && !is.null(colnames(Sol))) {
    common <- intersect(colnames(W), colnames(Sol))
    if (length(common) == 0) {
      stop("No matching coefficient names between design matrix (X/Z) and Sol.")
    }
    W   <- W[, common, drop = FALSE]
    Sol <- Sol[, common, drop = FALSE]
  } else {
    # Fallback: assume ordering matches for first min columns
    p <- min(ncol(W), ncol(Sol))
    W   <- W[, seq_len(p), drop = FALSE]
    Sol <- Sol[, seq_len(p), drop = FALSE]
  }

  # eta draws: [n_iter x n_obs]
  eta <- Sol %*% t(W)

  ci <- t(apply(eta, 2, stats::quantile, probs = c(0.025, 0.975), na.rm = TRUE))

  out <- data.frame(
    post_mean = as.numeric(colMeans(eta, na.rm = TRUE)),
    post_sd   = as.numeric(apply(eta, 2, stats::sd, na.rm = TRUE)),
    ci_lower  = as.numeric(ci[, 1]),
    ci_upper  = as.numeric(ci[, 2])
  )

  rownames(out) <- paste0("Obs_", seq_len(nrow(out)))
  return(out)
}


#' @title .pred_count
#' @description Posterior mean, posterior SD, and 95% credible interval (2.5%, 97.5%)
#'              of fitted values for a Poisson (log-link) MCMCglmm model
#' @param model A MCMCglmm model object
#' @return A data frame with columns: post_mean, post_sd, ci_lower, ci_upper
#'         (one row per observation)
#' @noRd
.pred_count <- function(model) {

  if (is.null(model$Liab)) stop("model$Liab is missing.")
  liab <- as.matrix(model$Liab)

  mu <- exp(liab)

  ci <- t(apply(mu, 2, stats::quantile, probs = c(0.025, 0.975), na.rm = TRUE))

  # post_median: exp() of the per-cell median liability (equal to the median
  # of exp(liab) by monotonicity). The mean of exp(liab) is a mean of
  # lognormals and is dominated by single chain excursions — one exp(20) draw
  # out of 800 adds ~1e6 to the mean — so the median is the robust point
  # estimate for imputation; the mean is retained for posterior summaries.
  out <- data.frame(
    post_mean   = as.numeric(colMeans(mu, na.rm = TRUE)),
    post_median = as.numeric(exp(apply(liab, 2, stats::median, na.rm = TRUE))),
    post_sd     = as.numeric(apply(mu, 2, stats::sd, na.rm = TRUE)),
    ci_lower    = as.numeric(ci[, 1]),
    ci_upper    = as.numeric(ci[, 2])
  )

  rownames(out) <- paste0("Obs_", seq_len(nrow(out)))
  return(out)
}


#' @title .diagnose_one_model
#' @description Per-parameter single-chain MCMC diagnostics for one MCMCglmm
#'   fit: fixed effects (first nfl Sol columns, BLUPs excluded), variance
#'   components (VCV), and - since 2026-10 - threshold CUTPOINTS (CP), which
#'   are often the worst-mixing parameters of an ordinal model and were
#'   previously never checked. Computes ESS, Geweke z / p, lag-1
#'   autocorrelation, and a convergence label (Good / Acceptable / Check /
#'   Fixed); the fixed latent residual of threshold/categorical models is
#'   labelled "Fixed" and skipped.
#' @param model A fitted MCMCglmm object.
#' @param var_type The response variable's BACE type (for the fixed-residual
#'   rule).
#' @return Data frame, one row per parameter, with an effect_type column
#'   (Fixed / Variance / Cutpoint).
#' @noRd
.diagnose_one_model <- function(model, var_type) {
  # Fixed effects: first nfl columns of Sol (excludes BLUPs); variances: VCV;
  # cutpoints: CP (ordinal threshold models with > 2 categories only).
  n_fixed <- model$Fixed$nfl
  fixed_effects <- model$Sol[, 1:n_fixed, drop = FALSE]
  random_variances <- model$VCV
  cp <- if (!is.null(model$CP)) as.matrix(model$CP) else NULL
  n_cp <- if (is.null(cp)) 0L else ncol(cp)

  all_params <- cbind(as.matrix(fixed_effects), as.matrix(random_variances))
  if (n_cp > 0L) all_params <- cbind(all_params, cp)
  param_names <- colnames(all_params)

  effect_type <- c(rep("Fixed", n_fixed),
                   rep("Variance", ncol(as.matrix(random_variances))),
                   rep("Cutpoint", n_cp))

  var_diagnostics <- data.frame(
    parameter = param_names,
    mean = numeric(length(param_names)),
    sd = numeric(length(param_names)),
    ess = numeric(length(param_names)),
    geweke_z = numeric(length(param_names)),
    geweke_pval = numeric(length(param_names)),
    autocorr_lag1 = numeric(length(param_names)),
    convergence = character(length(param_names)),
    stringsAsFactors = FALSE
  )

  for (i in seq_along(param_names)) {
    param <- all_params[, i]
    param_name <- param_names[i]

    # The latent residual of threshold/categorical models is fixed by the
    # prior and needs no convergence testing.
    is_fixed_units <- (var_type %in% c("threshold", "categorical")) &&
                      effect_type[i] == "Variance" &&
                      grepl("units", param_name, ignore.case = TRUE)

    var_diagnostics$mean[i] <- mean(param)
    var_diagnostics$sd[i] <- sd(param)

    if (is_fixed_units) {
      var_diagnostics$ess[i] <- NA
      var_diagnostics$geweke_z[i] <- NA
      var_diagnostics$geweke_pval[i] <- NA
      var_diagnostics$autocorr_lag1[i] <- NA
      var_diagnostics$convergence[i] <- "Fixed"
    } else {
      # Each diagnostic is guarded on its own: one that cannot be computed is reported as NA and
      # never costs the run. A chain that never moved is the case that used to abort everything --
      # coda::geweke.diag() calls stats::ar(), which stops with "zero-variance series", and the
      # run died after the expensive fitting had already been paid for (GitHub #20). The same
      # call is already wrapped this way in R/phylo_signal_summary.R.
      #
      # The isTRUE() tests below treat NA as "not ok", so a parameter whose diagnostics could not
      # be computed is never reported as converged -- it is flagged, which is the right answer.
      var_diagnostics$ess[i] <- tryCatch(coda::effectiveSize(param),
                                         error = function(e) NA_real_)

      geweke_result <- tryCatch(coda::geweke.diag(param), error = function(e) NULL)
      var_diagnostics$geweke_z[i] <- if (is.null(geweke_result)) NA_real_ else geweke_result$z
      var_diagnostics$geweke_pval[i] <- if (is.null(geweke_result)) NA_real_ else
        2 * pnorm(-abs(geweke_result$z))

      acf_result <- tryCatch(stats::acf(param, lag.max = 1, plot = FALSE),
                             error = function(e) NULL)
      var_diagnostics$autocorr_lag1[i] <- if (is.null(acf_result)) NA_real_ else acf_result$acf[2]

      # ESS > 200 adequate; Geweke p > 0.05 suggests convergence; |lag-1
      # autocorrelation| < 0.4 suggests acceptable mixing.
      ess_ok <- var_diagnostics$ess[i] > 200
      geweke_ok <- var_diagnostics$geweke_pval[i] > 0.05
      autocorr_ok <- abs(var_diagnostics$autocorr_lag1[i]) < 0.4

      if (isTRUE(ess_ok) && isTRUE(geweke_ok) && isTRUE(autocorr_ok)) {
        var_diagnostics$convergence[i] <- "Good"
      } else if (isTRUE(ess_ok) && isTRUE(geweke_ok)) {
        var_diagnostics$convergence[i] <- "Acceptable"
      } else {
        var_diagnostics$convergence[i] <- "Check"
      }
    }
  }

  var_diagnostics$effect_type <- effect_type
  var_diagnostics
}


#' @title .check_final_diagnostics
#' @description Per-run single-chain diagnostics for EVERY final-phase model
#'   (the models actually pooled for inference - previously never diagnosed),
#'   including one-vs-rest per-level binary fits, aggregated per variable x
#'   parameter across the n_final runs: minimum ESS (and which run), maximum
#'   |Geweke z|, maximum |lag-1 autocorrelation|, and the share of runs whose
#'   label was "Check". Deliberately NO cross-run R-hat: the runs target
#'   different conditional posteriors (one per imputed dataset), so between-
#'   run spread is imputation uncertainty - the thing MI is supposed to have -
#'   not non-convergence, and a cross-run R-hat would flag healthy MI.
#' @param final_out A 'bace_final' list (before or after class assignment)
#'   with all_models, all_ovr_models, types.
#' @return Object of class 'bace_final_diagnostics': list(by_param = long
#'   data frame, flagged = subset with min_ess < 200 or > 25 percent of runs
#'   flagged, n_runs).
#' @noRd
.check_final_diagnostics <- function(final_out) {
  types <- final_out$types
  n_runs <- length(final_out$all_models)
  rows <- list()

  for (run in seq_len(n_runs)) {
    mods <- final_out$all_models[[run]]
    for (var_name in names(mods)) {
      if (is.null(mods[[var_name]])) next
      d <- .diagnose_one_model(mods[[var_name]], types[[var_name]])
      d$response_variable <- var_name
      d$run <- run
      rows[[length(rows) + 1L]] <- d
    }
    ovr <- final_out$all_ovr_models[[run]]
    for (var_name in names(ovr)) {
      lv_models <- ovr[[var_name]]
      for (lv in names(lv_models)) {
        d <- .diagnose_one_model(lv_models[[lv]], "threshold")
        d$response_variable <- paste0(var_name, " (", lv, ")")
        d$run <- run
        rows[[length(rows) + 1L]] <- d
      }
    }
  }

  if (length(rows) == 0L) {
    out <- list(by_param = NULL, flagged = NULL, n_runs = n_runs)
    class(out) <- c("bace_final_diagnostics", "list")
    return(out)
  }

  long <- do.call(rbind, rows)
  long <- long[long$convergence != "Fixed", , drop = FALSE]

  # Aggregate across runs per variable x parameter.
  key <- interaction(long$response_variable, long$parameter, drop = TRUE)
  agg_one <- function(df) {
    i_min <- which.min(df$ess)
    data.frame(
      response_variable = df$response_variable[1],
      parameter = df$parameter[1],
      effect_type = df$effect_type[1],
      min_ess = df$ess[i_min],
      min_ess_run = df$run[i_min],
      max_abs_geweke_z = max(abs(df$geweke_z), na.rm = TRUE),
      max_abs_autocorr1 = max(abs(df$autocorr_lag1), na.rm = TRUE),
      pct_runs_flagged = 100 * mean(df$convergence == "Check"),
      n_runs = nrow(df),
      stringsAsFactors = FALSE
    )
  }
  by_param <- do.call(rbind, lapply(split(long, key), agg_one))
  rownames(by_param) <- NULL
  by_param <- by_param[order(by_param$min_ess), , drop = FALSE]

  flagged <- by_param[by_param$min_ess < 200 | by_param$pct_runs_flagged > 25, ,
                      drop = FALSE]

  out <- list(by_param = by_param, flagged = flagged, n_runs = n_runs)
  class(out) <- c("bace_final_diagnostics", "list")
  out
}


#' @title print.bace_final_diagnostics
#' @description Compact printout of final-phase MCMC diagnostics: only flagged
#'   variable x parameter combinations are listed (min ESS < 200 across runs,
#'   or more than 25 percent of runs individually flagged); the full table is
#'   in \code{$by_param}.
#' @param x A bace_final_diagnostics object.
#' @param ... Ignored.
#' @return \code{x}, invisibly.
#' @export
print.bace_final_diagnostics <- function(x, ...) {
  cat("\n--- Final-phase MCMC diagnostics (", x$n_runs,
      " runs; worst case across runs) ---\n", sep = "")
  if (is.null(x$by_param)) {
    cat("No final-phase models to diagnose.\n")
    return(invisible(x))
  }
  if (nrow(x$flagged) == 0L) {
    cat("All ", nrow(x$by_param), " variable x parameter combinations look ",
        "healthy\n(min ESS ", round(min(x$by_param$min_ess)),
        "; no parameter flagged in > 25% of runs).\n", sep = "")
  } else {
    cat("Flagged parameters (min ESS < 200 or > 25% of runs flagged):\n")
    f <- x$flagged
    for (i in seq_len(nrow(f))) {
      cat(sprintf("  %-14s %-22s [%s] min ESS %6.0f (run %d), %3.0f%% runs flagged\n",
                  f$response_variable[i], f$parameter[i], f$effect_type[i],
                  f$min_ess[i], f$min_ess_run[i], f$pct_runs_flagged[i]))
    }
    cat("Consider longer chains (nitt/nitt_cat_mult) or a per-variable prior",
        "\n(see ?bace section 'Priors') for the variables above.\n")
  }
  cat("Full table: $diagnostics$by_param\n")
  invisible(x)
}


#' @title .check_mcmc_diagnostics
#' @description Function checks MCMC convergence and mixing for all parameters in MCMCglmm models
#' @param bace_output Output from bace_imp function containing models_last_run
#' @return A list containing diagnostic statistics and a summary data frame
#' @details This function performs the following diagnostics:
#' \itemize{
#'   \item Effective Sample Size (ESS) for all parameters
#'   \item Geweke convergence diagnostic
#'   \item Autocorrelation at lag 1
#'   \item Summary statistics for fixed, random and cutpoint parameters
#' }
#' @noRd
.check_mcmc_diagnostics <- function(bace_output) {

  if (!inherits(bace_output, "bace")) {
    stop("Input must be a 'bace' object from bace_imp()")
  }

  if (is.null(bace_output$models_last_run)) {
    stop("No models found in bace_output. Make sure models were saved during imputation.")
  }

  models <- bace_output$models_last_run
  var_types <- bace_output$types
  diagnostics <- list()

  for (var_name in names(models)) {
    diagnostics[[var_name]] <-
      .diagnose_one_model(models[[var_name]], var_types[[var_name]])
  }

  # Create overall summary
  all_diagnostics <- do.call(rbind, lapply(names(diagnostics), function(var) {
    df <- diagnostics[[var]]
    df$response_variable <- var
    df
  }))
  
  # Summary statistics (excluding Fixed units from convergence calculations)
  not_fixed <- all_diagnostics$convergence != "Fixed"
  summary_stats <- list(
    n_models = length(models),
    n_parameters_total = nrow(all_diagnostics),
    n_fixed_effects = sum(all_diagnostics$effect_type == "Fixed"),
    n_variance_components = sum(all_diagnostics$effect_type == "Variance"),
    n_cutpoints = sum(all_diagnostics$effect_type == "Cutpoint"),
    n_fixed_units = sum(all_diagnostics$convergence == "Fixed"),
    convergence_summary = table(all_diagnostics$convergence),
    mean_ess_fixed = mean(all_diagnostics$ess[all_diagnostics$effect_type == "Fixed" & not_fixed], na.rm = TRUE),
    mean_ess_variance = mean(all_diagnostics$ess[all_diagnostics$effect_type == "Variance" & not_fixed], na.rm = TRUE),
    prop_good_convergence = mean(all_diagnostics$convergence[not_fixed] == "Good"),
    prop_poor_convergence = mean(all_diagnostics$convergence[not_fixed] == "Check")
  )
  
  result <- list(
    diagnostics_by_model = diagnostics,
    all_diagnostics = all_diagnostics,
    summary = summary_stats
  )
  
  class(result) <- c("bace_diagnostics", "list")
  return(result)
}


#' @title print.bace_diagnostics
#' @description Print method for MCMC diagnostics from bace_imp models
#' @param x A bace_diagnostics object from .check_mcmc_diagnostics()
#' @param ... Additional arguments (not used)
#' @return The input \code{bace_diagnostics} object \code{x}, invisibly.
#'   Called for its side effect of printing a diagnostics summary to the console.
#' @export
print.bace_diagnostics <- function(x, ...) {
  
  cat("\n========================================\n")
  cat("BACE MCMC Diagnostics Summary\n")
  cat("========================================\n\n")
  
  # Overall summary
  cat("Number of models:", x$summary$n_models, "\n")
  cat("Total parameters:", x$summary$n_parameters_total, "\n")
  cat("  Fixed effects:", x$summary$n_fixed_effects, "\n")
  cat("  Variance components:", x$summary$n_variance_components, "\n")
  if (x$summary$n_fixed_units > 0) {
    cat("  Fixed units (threshold/categorical):", x$summary$n_fixed_units, "\n")
  }
  cat("\n")
  
  # Effective Sample Size
  cat("Mean Effective Sample Size:\n")
  cat(sprintf("  Fixed effects:      %.1f\n", x$summary$mean_ess_fixed))
  cat(sprintf("  Variance components: %.1f\n", x$summary$mean_ess_variance))
  cat("\n")
  
  # Convergence summary
  cat("Convergence Assessment:\n")
  conv_table <- x$summary$convergence_summary
  for (status in names(conv_table)) {
    prop <- conv_table[status] / sum(conv_table) * 100
    cat(sprintf("  %-12s: %3d parameters (%.1f%%)\n", 
                status, conv_table[status], prop))
  }
  cat("\n")
  
  # Overall assessment
  if (x$summary$prop_good_convergence >= 0.8) {
    cat("Overall: GOOD - Most parameters show good convergence\n")
  } else if (x$summary$prop_poor_convergence <= 0.2) {
    cat("Overall: ACCEPTABLE - Most parameters converged adequately\n")
  } else {
    cat("Overall: CHECK - Many parameters show convergence issues\n")
    cat("  Consider increasing nitt, adjusting priors, or checking model specification\n")
  }
  cat("\n")
  
  # Model-by-model summary
  cat("Convergence by Response Variable:\n")
  cat("----------------------------------------\n")
  
  for (var_name in names(x$diagnostics_by_model)) {
    diag <- x$diagnostics_by_model[[var_name]]
    
    # Exclude Fixed units from convergence counts
    not_fixed <- diag$convergence != "Fixed"
    n_good <- sum(diag$convergence == "Good")
    n_poor <- sum(diag$convergence == "Check")
    n_fixed_units <- sum(diag$convergence == "Fixed")
    n_total <- sum(not_fixed)  # Total excluding fixed units
    n_total_all <- nrow(diag)  # Including fixed units
    
    # Calculate status based on non-fixed parameters
    if (n_total > 0) {
      status_symbol <- if (n_good / n_total >= 0.8) "[OK]" else if (n_poor / n_total > 0.3) "[CH]" else "[~]"
    } else {
      status_symbol <- "[--]"  # No testable parameters
    }
    
    if (n_fixed_units > 0) {
      cat(sprintf("%s %-15s: %2d/%2d parameters good (%d fixed)\n", 
                  status_symbol, var_name, n_good, n_total, n_fixed_units))
    } else {
      cat(sprintf("%s %-15s: %2d/%2d parameters good\n", 
                  status_symbol, var_name, n_good, n_total))
    }
    
    # Highlight poorly converged parameters
    poor_params <- diag$parameter[diag$convergence == "Check"]
    if (length(poor_params) > 0) {
      cat(sprintf("    Check convergence: %s\n", 
                  paste(poor_params, collapse=", ")))
    }
  }
  
  cat("========================================\n\n")
  
  invisible(x)
}


#' @title summary.bace_diagnostics
#' @description Detailed summary method for MCMC diagnostics
#' @param object A bace_diagnostics object from .check_mcmc_diagnostics()
#' @param ... Additional arguments (not used)
#' @return The input \code{bace_diagnostics} object \code{object}, invisibly.
#'   Called for its side effect of printing per-variable diagnostic tables to the console.
#' @export
summary.bace_diagnostics <- function(object, ...) {
  
  cat("\n========================================\n")
  cat("Detailed MCMC Diagnostics\n")
  cat("========================================\n\n")
  
  for (var_name in names(object$diagnostics_by_model)) {
    cat("\nResponse Variable:", var_name, "\n")
    cat("----------------------------------------\n")
    
    diag <- object$diagnostics_by_model[[var_name]]
    
    # Print table
    print(diag[, c("parameter", "effect_type", "mean", "sd", "ess", 
                   "geweke_pval", "autocorr_lag1", "convergence")], 
          row.names = FALSE, digits = 3)
    
    cat("\n")
  }
  
  invisible(object)
}


#' @title .poisson_rate_cap
#' @description The ceiling on an imputed count's rate: mult * max(observed) + 5,
#'   with `mult` from bace_options("poisson_rate_cap") (default 3). `Inf` means
#'   "off", which still needs a finite ceiling for rpois(): 2^31 - 1, a count no
#'   dataset holds, so it never binds in practice.
#' @keywords internal
#' @noRd
.poisson_rate_cap <- function(obs_counts, mult) {
  if (!is.finite(mult)) return(.Machine$integer.max)
  if (length(obs_counts) > 0) mult * max(obs_counts) + 5 else 1e6
}

#' @title .warn_rate_cap
#' @description Warn when the poisson rate guard truncated predicted rates.
#'   The cap (mult * max(observed) + 5) exists to stop log-link chain excursions
#'   from producing astronomical counts, but under MAR-on-high it binds on real
#'   draws and biases the imputations downward. Truncating the posterior
#'   predictive in silence is never acceptable, so every bound is reported.
#' @param n_capped How many predicted rates exceeded the cap.
#' @param rate_cap The cap applied.
#' @param response_var The variable, for the message.
#' @param mult The multiplier the cap was built from (see bace_options).
#' @keywords internal
#' @noRd
.warn_rate_cap <- function(n_capped, rate_cap, response_var = "the response", mult = 3) {
  if (!is.finite(n_capped) || n_capped < 1L) return(invisible(NULL))
  cap_txt <- if (is.finite(mult)) sprintf("cap = %.4g = %g * max(observed) + 5", rate_cap, mult)
             else sprintf("cap = %.4g = the ceiling used when the cap is off", rate_cap)
  warning(sprintf(
    paste0("BACE: the poisson rate guard bound on %d predicted rate(s) for '%s' ",
           "(%s). Those draws were truncated, ",
           "which biases the imputed counts downward and understates ",
           "between-imputation variance. This is expected when the missing ",
           "counts are genuinely larger than the observed ones (MAR on high ",
           "values); treat the imputations for this variable with care. ",
           "The multiplier is bace_options(poisson_rate_cap = ...)."),
    as.integer(n_capped), response_var, cap_txt), call. = FALSE)
}


#' @title .strip_trait_prefix
#' @description Internal: recover factor-level labels from MCMCglmm trait
#'   identifiers, which are named \code{trait<response>.<level>}.
#'
#'   The ONLY correct rule is to strip the exact, regex-escaped
#'   \code{"^trait<response>."}. Both looser rules fail, in opposite
#'   directions, and BACE has shipped each of them:
#'
#'   \tabular{lllll}{
#'     trait name \tab want \tab greedy \tab non-greedy \tab exact \cr
#'     traithabtype.open \tab open \tab open \tab open \tab open \cr
#'     traithab.type.open \tab open \tab open \tab type.open (X) \tab open \cr
#'     traithabtype.forest.edge \tab forest.edge \tab edge (X) \tab forest.edge \tab forest.edge \cr
#'     traithab.type.forest.edge \tab forest.edge \tab edge (X) \tab type.forest.edge (X) \tab forest.edge
#'   }
#'
#'   Greedy ("everything after the last dot") loses a LEVEL containing a dot.
#'   Non-greedy ("up to the first dot after trait") loses a RESPONSE NAME
#'   containing a dot -- and those are common, because read.csv() and
#'   data.frame() turn every space in a column heading into a dot. Measured on
#'   a 3-level factor whose column was renamed from "diettype" to "diet.type":
#'   every imputed cell collapsed onto the baseline level (36/0/0 against a
#'   correct 11/18/7), accuracy against the hidden truth fell from 65 per cent
#'   to 2.5 per cent, and the between-imputation variance became exactly zero.
#' @param trait_names MCMCglmm trait identifiers.
#' @param response_var Name of the response, or NULL to fall back.
#' @return The level labels.
#' @noRd
.strip_trait_prefix <- function(trait_names, response_var = NULL) {
  if (!is.null(response_var) && length(response_var) == 1L &&
      nzchar(response_var)) {
    pat <- paste0("^trait", gsub("([^[:alnum:]])", "\\\\\\1", response_var), "\\.")
    out <- sub(pat, "", trait_names)
    # Only trust it if it actually stripped something from every name.
    if (!any(out == trait_names)) return(out)
  }
  # No usable response name: non-greedy is the better of the two loose rules,
  # because a dotted LEVEL is the case BACE's own tests cover.
  sub("^trait.*?\\.", "", trait_names)
}
