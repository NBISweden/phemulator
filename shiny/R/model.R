# Phenotype model used by the Phemulator parameter explorer.
#
# Plain base R (no Shiny, no tidyverse) so it can be unit-tested on its own. It mirrors the
# Python tool (src/phemulator/simulate.py):
#
#   y = sum_k(beta_k * g_k) + e,   beta_k ~ N(mean, sd) by variant class (rare / common)
#
# * protective fraction: a drawn effect has its sign reversed with this probability, per class
# * default noise:  e ~ N(err_mean, err_sd), drawn per individual
# * with h2:        genetic value standardised and scaled to variance h2, noise variance 1 - h2
# * with alpha:     each effect is multiplied by (2p(1-p))^(alpha/2); here p is the class MAF
# * with prevalence: the top `prevalence` fraction of y become cases (liability threshold)
#
# The explorer draws *typical* genotypes (binomial, i.e. Hardy-Weinberg, at one MAF per class),
# whereas the CLI uses the real variants of a region. Parameter names match the CLI settings.

default_params <- function() {
  list(
    N = 5000L,                       # individuals (explorer only)
    num_rare = 2L, num_common = 1L,
    maf_rare = 0.01, maf_common = 0.3,  # typical MAF per class (explorer only)
    threshold = 0.05,                # MAF threshold rare vs common
    rare_eff_mean = 2, rare_eff_std_dev = 0.3,
    common_eff_mean = 0.3, common_eff_std_dev = 0.01,
    rare_protective_fraction = 0, common_protective_fraction = 0,  # P(sign reversed), per class
    err_mean = 0.05, err_sd = 0.01,
    use_h2 = FALSE, h2 = 0.3,
    use_prevalence = FALSE, prevalence = 0.1,
    use_alpha = FALSE, alpha = -1,   # effect * (2p(1-p))^(alpha/2), as in the CLI
    num_sim = 30L,                   # replicate phenotypes
    seed = 1L                        # fixes the preview only; not exported
  )
}

# Problems that make the parameter set meaningless; character(0) when fine.
check_params <- function(p) {
  problems <- character(0)
  if (p$num_rare + p$num_common < 1) {
    problems <- c(problems, "Choose at least one causal variant (rare or common).")
  }
  if (p$maf_rare > p$threshold) {
    problems <- c(problems, "Rare MAF must not exceed the MAF threshold.")
  }
  if (p$maf_common <= p$threshold) {
    problems <- c(problems, "Common MAF must be above the MAF threshold.")
  }
  problems
}

# One simulated cohort. Returns genotypes, effects, noise, phenotype and the liability.
simulate_once <- function(p) {
  m <- p$num_rare + p$num_common
  type <- c(rep("rare", p$num_rare), rep("common", p$num_common))
  maf <- ifelse(type == "rare", p$maf_rare, p$maf_common)

  G <- matrix(rbinom(p$N * m, size = 2, prob = rep(maf, each = p$N)), nrow = p$N)
  beta <- rnorm(m,
                mean = ifelse(type == "rare", p$rare_eff_mean, p$common_eff_mean),
                sd = ifelse(type == "rare", p$rare_eff_std_dev, p$common_eff_std_dev))
  frac <- ifelse(type == "rare", p$rare_protective_fraction, p$common_protective_fraction)
  if (any(frac > 0)) beta <- ifelse(runif(m) < frac, -beta, beta)  # no draw when off, as in the CLI
  if (isTRUE(p$use_alpha)) beta <- beta * (2 * maf * (1 - maf))^(p$alpha / 2)
  g <- as.numeric(G %*% beta)

  beta_scaled <- NULL
  if (isTRUE(p$use_h2)) {
    sd_g <- sqrt(mean((g - mean(g))^2))
    if (!is.finite(sd_g) || sd_g == 0) {
      stop("The genetic value has zero variance (too few variants, MAF too low or effects zero); ",
           "cannot scale to the requested h2.")
    }
    scale <- sqrt(p$h2) / sd_g
    beta_scaled <- beta * scale
    errors <- rnorm(p$N, mean = 0, sd = sqrt(1 - p$h2))
    y <- (g - mean(g)) * scale + errors
  } else {
    errors <- rnorm(p$N, mean = p$err_mean, sd = p$err_sd)
    y <- g + errors
  }

  liability <- y
  if (isTRUE(p$use_prevalence)) {
    y <- as.integer(y > quantile(y, 1 - p$prevalence, names = FALSE))
  }
  list(G = G, beta = beta, beta_scaled = beta_scaled, type = type, maf = maf,
       errors = errors, y = y, liability = liability)
}

# Proportion of the liability variance explained by a linear model on the genotypes.
variance_explained <- function(sim) {
  y <- sim$liability
  ss_tot <- sum((y - mean(y))^2)
  if (ss_tot == 0) return(NA_real_)
  fit <- lm.fit(cbind(1, sim$G), y)
  1 - sum(fit$residuals^2) / ss_tot
}

# `num_sim` replicate cohorts: the first is shown in detail, all contribute effects and R^2.
simulate_replicates <- function(p) {
  set.seed(p$seed)
  first <- simulate_once(p)
  effects <- data.frame(type = first$type, beta = first$beta)
  varexp <- variance_explained(first)
  for (i in seq_len(p$num_sim - 1L)) {
    s <- simulate_once(p)
    effects <- rbind(effects, data.frame(type = s$type, beta = s$beta))
    varexp <- c(varexp, variance_explained(s))
  }
  list(first = first, effects = effects, varexp = varexp)
}

# Settings understood by `phemulator --config` (same names as the CLI / Python Settings class).
# Only options the user switched on are included; everything else keeps the CLI default.
make_config <- function(p) {
  cfg <- list(
    threshold = p$threshold,
    num_common = as.integer(p$num_common),
    num_rare = as.integer(p$num_rare),
    rare_eff_mean = p$rare_eff_mean,
    rare_eff_std_dev = p$rare_eff_std_dev,
    common_eff_mean = p$common_eff_mean,
    common_eff_std_dev = p$common_eff_std_dev,
    err_mean = p$err_mean,
    err_sd = p$err_sd,
    num_sim = as.integer(p$num_sim)
  )
  if (p$rare_protective_fraction > 0) cfg$rare_protective_fraction <- p$rare_protective_fraction
  if (p$common_protective_fraction > 0) cfg$common_protective_fraction <- p$common_protective_fraction
  if (isTRUE(p$use_h2)) cfg$h2 <- p$h2
  if (isTRUE(p$use_prevalence)) cfg$prevalence <- p$prevalence
  if (isTRUE(p$use_alpha)) cfg$alpha <- p$alpha
  cfg
}

config_json <- function(p) {
  as.character(jsonlite::toJSON(make_config(p), auto_unbox = TRUE, pretty = TRUE, digits = NA))
}

cli_command <- function(config_file = "phemulator_config.json") {
  paste0("phemulator --config ", config_file, " \\\n",
         "           --bgen_file_path <genotypes.bgen> --bed_regions_path <regions.bed> \\\n",
         "           --my_chr <chromosome|all> --out results/")
}
