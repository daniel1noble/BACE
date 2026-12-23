# Three facts about the simulated data, measured from the campaign's own generator and seeds.
#
# 1. The accuracy of always guessing the commonest category (majority_baseline.csv). The campaign
#    scores binary, ordinal and categorical traits by how often BACE's most-imputed category is the
#    right one. "Chance" for that score is not 1/2, 1/4 or 1/3 when the categories are unbalanced:
#    the categorical trait has one class holding about half the species, so always guessing that
#    class already scores about 0.5, and strong phylogenetic signal makes the binary and ordinal
#    traits more unbalanced too. The manuscript draws this baseline as the reference line.
# 2. How overdispersed the count trait is (count_dispersion.csv): the variance-to-mean ratio and the
#    largest count in each dataset, by scenario.
# 3. What whole-clade masking leaves behind (clade_masking.csv): the share of species in the chosen
#    clades that still have one or two observed traits after the excess over 30% is un-hidden.
#
# All three use the same seeds as the campaign, so they describe the campaign's own datasets. The
# realised-lambda fits inside simulate_traits() are skipped (measure = FALSE): they are slow on a
# 500-tip tree and do not change the data.
#
# Usage:  Rscript design_baselines.R [seeds_n100] [seeds_n500]
#   seeds_n100  seeds per scenario at n = 50 and n = 100 (default 200)
#   seeds_n500  seeds per n = 500 scenario (default 50)
# Writes the three CSVs into BACE_campaign_results_2026-11/.

args       <- commandArgs(trailingOnly = TRUE)
seeds_n100 <- if (length(args) >= 1) as.integer(args[1]) else 200L
seeds_n500 <- if (length(args) >= 2) as.integer(args[2]) else 50L
out_dir    <- "BACE_campaign_results_2026-11"

## STEP 1. Same random-number generator as run_one.R, so seed k gives the campaign's dataset k.
suppressWarnings(RNGkind("Mersenne-Twister", "Inversion", "Rejection"))
suppressPackageStartupMessages(library(BACE))
source("R/01_scenarios.R")
source("R/02_simulate.R")

## STEP 2. One scenario per n x signal x regime: the complete data do not depend on the mechanism.
scen <- make_scenarios()
scen <- scen[scen$mechanism == "mcar", ]

## STEP 3. Simulate each dataset once and record the three facts.
share <- list(); disp <- list(); clade <- list()
for (i in seq_len(nrow(scen))) {
  s <- scen[i, ]
  n_seeds <- if (s$n_species == 500) seeds_n500 else seeds_n100
  for (seed in seq_len(n_seeds)) {
    sim   <- simulate_traits(s, seed, measure = FALSE)
    truth <- sim$truth

    # 1. the commonest category's share of the species, per category trait
    for (trait in c("bin", "ord", "cat3")) {
      share[[length(share) + 1]] <- data.frame(
        n_species = s$n_species, phylo_signal = s$phylo_signal, regime = s$regime, trait = trait,
        seed = seed, majority_share = max(table(truth[[trait]])) / nrow(truth))
    }

    # 2. how overdispersed the count trait is
    cnt <- truth$cnt
    disp[[length(disp) + 1]] <- data.frame(
      n_species = s$n_species, phylo_signal = s$phylo_signal, regime = s$regime, seed = seed,
      var_to_mean = var(cnt) / mean(cnt), max_count = max(cnt), share_zero = mean(cnt == 0))

    # 3. whole-clade masking depends only on the tree and the seed (the tree is the same for every
    #    signal and regime of a seed), so measure it once per seed and tree size
    if (s$phylo_signal == 0.3 && s$regime == "floor") {
      mask     <- apply_missingness(truth, sim$tree, "clade", s$miss_frac, seed)$mask
      n_hidden <- rowSums(mask)             # hidden traits per species, 0 to 6
      touched  <- n_hidden > 0              # species in a chosen clade
      clade[[length(clade) + 1]] <- data.frame(
        n_species = s$n_species, seed = seed, species_touched = sum(touched),
        share_fully_hidden        = mean(n_hidden[touched] == 6),
        share_one_or_two_observed = mean(n_hidden[touched] %in% c(4, 5)),
        share_partly_observed     = mean(n_hidden[touched] < 6))
    }
  }
  message(s$id, ": done")
}
share <- do.call(rbind, share); disp <- do.call(rbind, disp); clade <- do.call(rbind, clade)

## STEP 4. Average over seeds and write the three tables.
by_cell <- c("n_species", "phylo_signal", "regime")
se <- function(v) sd(v) / sqrt(length(v))

baseline <- merge(aggregate(majority_share ~ n_species + phylo_signal + regime + trait, share, mean),
                  setNames(aggregate(majority_share ~ n_species + phylo_signal + regime + trait, share, se),
                           c("n_species", "phylo_signal", "regime", "trait", "majority_share_se")))
baseline$n_seeds <- ifelse(baseline$n_species == 500, seeds_n500, seeds_n100)
baseline <- baseline[order(baseline$n_species, baseline$phylo_signal, baseline$regime, baseline$trait), ]
write.csv(baseline, file.path(out_dir, "majority_baseline.csv"), row.names = FALSE)

dispersion <- Reduce(function(a, b) merge(a, b, by = by_cell), list(
  setNames(aggregate(var_to_mean ~ n_species + phylo_signal + regime, disp, median),           c(by_cell, "var_to_mean_median")),
  setNames(aggregate(var_to_mean ~ n_species + phylo_signal + regime, disp, function(v) mean(v > 10)), c(by_cell, "share_var_to_mean_over_10")),
  setNames(aggregate(max_count ~ n_species + phylo_signal + regime, disp, median),             c(by_cell, "max_count_median")),
  setNames(aggregate(max_count ~ n_species + phylo_signal + regime, disp, max),                c(by_cell, "max_count_largest")),
  setNames(aggregate(share_zero ~ n_species + phylo_signal + regime, disp, mean),              c(by_cell, "share_zero_mean"))))
dispersion$n_seeds <- ifelse(dispersion$n_species == 500, seeds_n500, seeds_n100)
dispersion <- dispersion[order(dispersion$n_species, dispersion$phylo_signal, dispersion$regime), ]
write.csv(dispersion, file.path(out_dir, "count_dispersion.csv"), row.names = FALSE)

masking <- Reduce(function(a, b) merge(a, b, by = "n_species"), list(
  setNames(aggregate(species_touched ~ n_species, clade, mean),                 c("n_species", "species_touched_mean")),
  setNames(aggregate(share_fully_hidden ~ n_species, clade, mean),              c("n_species", "share_fully_hidden_mean")),
  setNames(aggregate(share_one_or_two_observed ~ n_species, clade, mean),       c("n_species", "share_one_or_two_observed_mean")),
  setNames(aggregate(share_one_or_two_observed ~ n_species, clade, min),        c("n_species", "share_one_or_two_observed_min")),
  setNames(aggregate(share_one_or_two_observed ~ n_species, clade, max),        c("n_species", "share_one_or_two_observed_max")),
  setNames(aggregate(share_partly_observed ~ n_species, clade, mean),           c("n_species", "share_partly_observed_mean"))))
masking$n_seeds <- ifelse(masking$n_species == 500, seeds_n500, seeds_n100)
write.csv(masking, file.path(out_dir, "clade_masking.csv"), row.names = FALSE)

cat("wrote majority_baseline.csv, count_dispersion.csv and clade_masking.csv into", out_dir, "\n")
print(masking, row.names = FALSE); print(dispersion, row.names = FALSE, digits = 3)
