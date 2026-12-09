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
# * coding:  genotypes enter the genetic value as additive (0/1/2), dominant (>0), recessive (==2) or
#            any three values for genotypes 0/1/2 written 0:1:0 (custom classes; epistasis is only in the CLI)
# * with prevalence: the top `prevalence` fraction of y become cases (liability threshold)
# * Mendelian:   carriers of any causal allele are cases with probability `penetrance`, the others
#                with probability `phenocopy` (no h2, no prevalence)
# * classes:     any number of variant classes (name, number, MAF range, effect distribution, protective
#                fraction, coding), one per line in the CLI's `--class` syntax, replace the rare/common
#                pair; the typical MAF of a class is the middle of its MAF range
# * ascertainment: for a binary trait keep n_cases cases and n_controls controls, the rest are NA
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
    rare_coding = "additive", common_coding = "additive",         # additive, dominant or recessive
    err_mean = 0.05, err_sd = 0.01,
    use_h2 = FALSE, h2 = 0.3,
    use_prevalence = FALSE, prevalence = 0.1,
    use_alpha = FALSE, alpha = -1,   # effect * (2p(1-p))^(alpha/2), as in the CLI
    use_penetrance = FALSE, penetrance = 0.8, phenocopy = 0.01,   # Mendelian binary trait
    use_classes = FALSE, classes_text = paste(                       # replaces the rare/common pair
      "name=rare,num=2,maf_max=0.05,eff_mean=2,eff_std_dev=0.3",
      "name=common,num=1,maf_min=0.05,eff_mean=0.3,eff_std_dev=0.01", sep = "\n"),
    use_ascertainment = FALSE, n_cases = 500L, n_controls = 500L,
    n_null = 0L, mask_causal = FALSE,  # extra files written by the CLI (export only)
    num_sim = 30L,                   # replicate phenotypes
    seed = 1L                        # fixes the preview only; not exported
  )
}

# Values of genotypes 0, 1, 2 for a coding (name or "a:b:c"); NULL when invalid.
coding_values <- function(coding) {
  named <- list(additive = c(0, 1, 2), dominant = c(0, 1, 1), recessive = c(0, 0, 1))
  if (coding %in% names(named)) return(named[[coding]])
  v <- suppressWarnings(as.numeric(strsplit(coding, ":", fixed = TRUE)[[1]]))
  if (length(v) != 3 || anyNA(v) || !all(is.finite(v)) || length(unique(v)) == 1) return(NULL)
  v
}

# Class definitions typed as one `--class` per line: name=lof,num=2,label=lof,maf_max=0.05,eff_mean=1.5
parse_classes <- function(text) {
  fields <- c("name", "num", "label", "maf_min", "maf_max", "eff_mean", "eff_std_dev",
              "protective_fraction", "coding")
  lines <- trimws(strsplit(text, "\n", fixed = TRUE)[[1]])
  lines <- lines[nzchar(lines) & !startsWith(lines, "#")]
  if (length(lines) == 0) stop("Define at least one class.")
  out <- lapply(lines, function(line) {
    kv <- strsplit(strsplit(line, ",", fixed = TRUE)[[1]], "=", fixed = TRUE)
    if (any(lengths(kv) != 2)) stop("Class '", line, "': expected key=value pairs.")
    cl <- setNames(lapply(kv, function(x) trimws(x[2])), sub("^eff_sd$", "eff_std_dev", trimws(sapply(kv, `[`, 1))))
    bad <- setdiff(names(cl), fields)
    if (length(bad)) stop("Class '", line, "': unknown field ", paste(bad, collapse = ", "), ".")
    num <- function(k, d) if (is.null(cl[[k]])) d else suppressWarnings(as.numeric(cl[[k]]))
    spec <- list(name = cl$name, num = num("num", 1), maf_min = num("maf_min", 0), maf_max = num("maf_max", 0.5),
                 eff_mean = num("eff_mean", 1), eff_std_dev = num("eff_std_dev", 0.1),
                 protective_fraction = num("protective_fraction", 0),
                 coding = if (is.null(cl$coding)) "additive" else cl$coding, label = cl$label)
    if (is.null(spec$name) || !nzchar(spec$name)) stop("Class '", line, "': name is required.")
    nums <- unlist(spec[c("num", "maf_min", "maf_max", "eff_mean", "eff_std_dev", "protective_fraction")])
    if (anyNA(nums)) stop("Class '", spec$name, "': numeric fields must be numbers.")
    if (spec$num < 0 || spec$num != round(spec$num)) stop("Class '", spec$name, "': num must be a whole number >= 0.")
    if (!(spec$maf_min >= 0 && spec$maf_min < spec$maf_max && spec$maf_max <= 0.5))
      stop("Class '", spec$name, "': need 0 <= maf_min < maf_max <= 0.5.")
    if (spec$protective_fraction < 0 || spec$protective_fraction > 1)
      stop("Class '", spec$name, "': protective_fraction must be between 0 and 1.")
    if (is.null(coding_values(spec$coding)))
      stop("Class '", spec$name, "': coding must be additive, dominant, recessive or three values like 0:1:0.")
    spec
  })
  if (anyDuplicated(sapply(out, `[[`, "name"))) stop("Class names must be unique.")
  if (sum(sapply(out, `[[`, "num")) < 1) stop("Choose at least one causal variant.")
  out
}

# Per-variant class vectors: from the rare/common pair or from the custom classes.
class_vectors <- function(p) {
  if (isTRUE(p$use_classes)) {
    cl <- parse_classes(p$classes_text)
    rep_by <- function(f) unlist(lapply(cl, function(c) rep(f(c), c$num)))
    return(list(type = rep_by(function(c) c$name), maf = rep_by(function(c) (c$maf_min + c$maf_max) / 2),
                mean = rep_by(function(c) c$eff_mean), sd = rep_by(function(c) c$eff_std_dev),
                frac = rep_by(function(c) c$protective_fraction), coding = rep_by(function(c) c$coding)))
  }
  type <- c(rep("rare", p$num_rare), rep("common", p$num_common))
  is_rare <- type == "rare"
  list(type = type, maf = ifelse(is_rare, p$maf_rare, p$maf_common),
       mean = ifelse(is_rare, p$rare_eff_mean, p$common_eff_mean),
       sd = ifelse(is_rare, p$rare_eff_std_dev, p$common_eff_std_dev),
       frac = ifelse(is_rare, p$rare_protective_fraction, p$common_protective_fraction),
       coding = ifelse(is_rare, p$rare_coding, p$common_coding))
}

# Problems that make the parameter set meaningless; character(0) when fine.
check_params <- function(p) {
  problems <- character(0)
  if (isTRUE(p$use_classes)) {
    err <- tryCatch({ parse_classes(p$classes_text); character(0) }, error = function(e) conditionMessage(e))
    problems <- c(problems, err)
  } else if (p$num_rare + p$num_common < 1) {
    problems <- c(problems, "Choose at least one causal variant (rare or common).")
  }
  if (!isTRUE(p$use_classes) && p$maf_rare > p$threshold) {
    problems <- c(problems, "Rare MAF must not exceed the MAF threshold.")
  }
  if (!isTRUE(p$use_classes) && p$maf_common <= p$threshold) {
    problems <- c(problems, "Common MAF must be above the MAF threshold.")
  }
  if (isTRUE(p$use_penetrance) && (isTRUE(p$use_h2) || isTRUE(p$use_prevalence))) {
    problems <- c(problems, "A Mendelian trait cannot be combined with h2 or the liability threshold.")
  }
  if (isTRUE(p$use_ascertainment) && !(isTRUE(p$use_prevalence) || isTRUE(p$use_penetrance))) {
    problems <- c(problems, "Ascertainment needs a binary trait.")
  }
  problems
}

# Genotypes as they enter the genetic value.
code_genotypes <- function(G, type, p, coding = NULL) {
  if (is.null(coding)) coding <- ifelse(type == "rare", p$rare_coding, p$common_coding)
  for (j in seq_len(ncol(G))) {
    if (coding[j] != "additive") G[, j] <- coding_values(coding[j])[G[, j] + 1]
  }
  G
}

# One simulated cohort. Returns genotypes, effects, noise, phenotype and the liability.
simulate_once <- function(p) {
  cv <- class_vectors(p)
  type <- cv$type; maf <- cv$maf; m <- length(type)

  G <- matrix(rbinom(p$N * m, size = 2, prob = rep(maf, each = p$N)), nrow = p$N)
  beta <- rnorm(m, mean = cv$mean, sd = cv$sd)
  frac <- cv$frac
  if (any(frac > 0)) beta <- ifelse(runif(m) < frac, -beta, beta)  # no draw when off, as in the CLI
  if (isTRUE(p$use_alpha)) beta <- beta * (2 * maf * (1 - maf))^(p$alpha / 2)
  g <- as.numeric(code_genotypes(G, type, p, cv$coding) %*% beta)

  beta_scaled <- NULL
  if (isTRUE(p$use_penetrance)) {
    carrier <- rowSums(G > 0) > 0
    errors <- NULL
    y <- rbinom(p$N, 1, ifelse(carrier, p$penetrance, p$phenocopy))
  } else if (isTRUE(p$use_h2)) {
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
  if (isTRUE(p$use_ascertainment)) {
    cases <- which(y == 1); controls <- which(y == 0)
    if (length(cases) < p$n_cases || length(controls) < p$n_controls) {
      stop(sprintf("Cannot ascertain %d cases and %d controls: the cohort has %d cases and %d controls.",
                   p$n_cases, p$n_controls, length(cases), length(controls)))
    }
    keep <- c(sample(cases, p$n_cases), sample(controls, p$n_controls))
    y_all <- y
    y <- rep(NA_integer_, length(y_all)); y[keep] <- y_all[keep]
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
  if (isTRUE(p$use_classes)) {
    cfg$classes <- lapply(parse_classes(p$classes_text), function(c) {
      out <- c[c("name", "num", "maf_min", "maf_max", "eff_mean", "eff_std_dev")]
      out$num <- as.integer(out$num)
      if (c$protective_fraction > 0) out$protective_fraction <- c$protective_fraction
      if (c$coding != "additive") out$coding <- c$coding
      if (!is.null(c$label)) out$label <- c$label
      out
    })
  }
  if (p$rare_protective_fraction > 0) cfg$rare_protective_fraction <- p$rare_protective_fraction
  if (p$common_protective_fraction > 0) cfg$common_protective_fraction <- p$common_protective_fraction
  if (isTRUE(p$use_h2)) cfg$h2 <- p$h2
  if (isTRUE(p$use_prevalence)) cfg$prevalence <- p$prevalence
  if (isTRUE(p$use_alpha)) cfg$alpha <- p$alpha
  if (p$rare_coding != "additive") cfg$rare_coding <- p$rare_coding
  if (p$common_coding != "additive") cfg$common_coding <- p$common_coding
  if (isTRUE(p$use_penetrance)) {
    cfg$penetrance <- p$penetrance
    if (p$phenocopy > 0) cfg$phenocopy <- p$phenocopy
  }
  if (isTRUE(p$use_ascertainment)) {
    cfg$n_cases <- as.integer(p$n_cases)
    cfg$n_controls <- as.integer(p$n_controls)
  }
  if (p$n_null > 0) cfg$n_null <- as.integer(p$n_null)
  if (isTRUE(p$mask_causal)) cfg$mask_causal <- TRUE
  cfg
}

config_json <- function(p) {
  as.character(jsonlite::toJSON(make_config(p), auto_unbox = TRUE, pretty = TRUE, digits = NA))
}

# Class labels need an annotation table that only the real cohort has; `annotation` adds the option.
cli_command <- function(config_file = "phemulator_config.json", annotation = FALSE) {
  paste0("phemulator --config ", config_file, " \\\n",
         if (annotation) "           --annotation_file <annotation.tsv> \\\n" else "",
         "           --bgen_file_path <genotypes.bgen> --bed_regions_path <regions.bed> \\\n",
         "           --my_chr <chromosome|all> --out results/")
}
