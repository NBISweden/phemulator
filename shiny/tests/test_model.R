# Tests for the explorer's model (shiny/R/model.R) and, when the Shiny stack is installed, the app.
# Run from anywhere:  Rscript shiny/tests/test_model.R
# Needs only jsonlite; the app-level checks are skipped if shiny/ggplot2/kableExtra are missing.

args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
shiny_dir <- normalizePath(file.path(here, ".."))
golden <- file.path(shiny_dir, "..", "tests", "data", "shiny_default_config.json")
source(file.path(shiny_dir, "R", "model.R"))

n_ok <- 0L
expect <- function(cond, msg) {
  if (!isTRUE(cond)) stop("FAILED: ", msg, call. = FALSE)
  n_ok <<- n_ok + 1L
}
close_to <- function(a, b, tol) isTRUE(abs(a - b) <= tol)

p <- default_params()

# --- contract with the Python CLI -------------------------------------------------------------
# The same file is loaded by tests/test_config.py and run through `phemulator --config`.
expect(file.exists(golden), "golden config tests/data/shiny_default_config.json exists")
expect(isTRUE(all.equal(jsonlite::fromJSON(config_json(p)), jsonlite::fromJSON(golden))),
       "default config equals tests/data/shiny_default_config.json")
cfg <- jsonlite::fromJSON(config_json(modifyList(p, list(use_h2 = TRUE, h2 = 0.4,
                                                          use_prevalence = TRUE, prevalence = 0.2))))
expect(identical(c(cfg$h2, cfg$prevalence), c(0.4, 0.2)), "h2 and prevalence exported when enabled")
expect(!any(c("h2", "prevalence") %in% names(jsonlite::fromJSON(config_json(p)))),
       "h2 and prevalence omitted when disabled")
expect(grepl("--config", cli_command(), fixed = TRUE), "cli_command mentions --config")
expect(isTRUE(jsonlite::fromJSON(config_json(modifyList(p, list(use_alpha = TRUE, alpha = -1))))$alpha == -1),
       "alpha exported when enabled")
expect(!"alpha" %in% names(jsonlite::fromJSON(config_json(p))), "alpha omitted when disabled")

# --- genotypes: regression for the old prob = c(p^2, p*q, q^2) bug ------------------------------
set.seed(1)
big <- simulate_once(modifyList(p, list(N = 50000L, num_rare = 0L, num_common = 1L, maf_common = 0.33)))
expect(close_to(mean(big$G) / 2, 0.33, 0.01), "observed MAF matches the requested MAF")
expect(close_to(mean(big$G == 1), 2 * 0.33 * 0.67, 0.01), "heterozygote frequency is 2pq (Hardy-Weinberg)")

# --- effects and noise --------------------------------------------------------------------------
set.seed(2)
neg <- simulate_once(modifyList(p, list(rare_eff_mean = -5, rare_eff_std_dev = 0.1, num_rare = 4L)))
expect(all(neg$beta[neg$type == "rare"] < 0), "negative effects are kept (no abs())")
noisy <- simulate_once(modifyList(p, list(err_mean = 0, err_sd = 1)))
expect(length(unique(noisy$errors)) == p$N && close_to(sd(noisy$errors), 1, 0.1),
       "noise is drawn per individual")
expect(max(abs(noisy$y - (as.numeric(noisy$G %*% noisy$beta) + noisy$errors))) < 1e-9,
       "y = G beta + noise")

# --- h2 and prevalence mirror the CLI -----------------------------------------------------------
set.seed(3)
h <- simulate_once(modifyList(p, list(use_h2 = TRUE, h2 = 0.4, num_rare = 3L, num_common = 3L,
                                       maf_rare = 0.04, maf_common = 0.3)))
g_scaled <- as.numeric(h$G %*% h$beta_scaled)
expect(close_to(mean((g_scaled - mean(g_scaled))^2), 0.4, 1e-9), "scaled genetic component has variance h2")
expect(close_to(var(h$errors), 0.6, 0.05), "noise variance is 1 - h2")
# --- alpha: same seed, effects scaled by (2p(1-p))^(alpha/2) as in the CLI ----------------------
set.seed(9); a0 <- simulate_once(modifyList(p, list(num_rare = 2L, num_common = 2L)))
set.seed(9); a1 <- simulate_once(modifyList(p, list(num_rare = 2L, num_common = 2L, use_alpha = TRUE, alpha = -1)))
expect(all(abs(a1$beta / a0$beta - (2 * a0$maf * (1 - a0$maf))^-0.5) < 1e-12), "alpha scales effects by (2p(1-p))^(alpha/2)")
expect(min((a1$beta / a0$beta)[a0$type == "rare"]) > max((a1$beta / a0$beta)[a0$type == "common"]),
       "alpha = -1 boosts rare variants more than common ones")
bin <- simulate_once(modifyList(p, list(use_prevalence = TRUE, prevalence = 0.2)))
expect(setequal(unique(bin$y), 0:1) && close_to(mean(bin$y), 0.2, 0.001), "prevalence gives 0/1 trait")
expect(length(unique(bin$liability)) > 2, "liability is kept for the variance explained")
r <- try(simulate_once(modifyList(p, list(use_h2 = TRUE, rare_eff_mean = 0, rare_eff_std_dev = 0,
                                           common_eff_mean = 0, common_eff_std_dev = 0))), silent = TRUE)
expect(inherits(r, "try-error") && grepl("zero variance", conditionMessage(attr(r, "condition"))),
       "h2 with zero genetic variance gives a clear error")

# --- replicates, validation ---------------------------------------------------------------------
a <- simulate_replicates(modifyList(p, list(num_sim = 5L)))
b <- simulate_replicates(modifyList(p, list(num_sim = 5L)))
expect(identical(a$varexp, b$varexp) && identical(a$first$y, b$first$y), "same seed -> identical results")
expect(length(a$varexp) == 5 && all(a$varexp >= 0 & a$varexp <= 1), "one R^2 in [0,1] per simulation")
expect(nrow(a$effects) == 5 * (p$num_rare + p$num_common), "effects collected from every simulation")
expect(length(simulate_replicates(modifyList(p, list(num_sim = 1L)))$varexp) == 1, "num_sim = 1 works")
expect(length(check_params(p)) == 0, "default parameters are valid")
expect(length(check_params(modifyList(p, list(maf_rare = 0.1)))) == 1, "rare MAF above threshold is flagged")
expect(length(check_params(modifyList(p, list(maf_common = 0.04)))) == 1, "common MAF below threshold is flagged")
expect(length(check_params(modifyList(p, list(num_rare = 0L, num_common = 0L)))) == 1, "no variants is flagged")

# --- the app itself (needs the Shiny stack) -----------------------------------------------------
if (all(vapply(c("shiny", "bslib", "ggplot2", "kableExtra"), requireNamespace, logical(1), quietly = TRUE))) {
  suppressMessages(library(shiny))
  app <- shinyAppDir(shiny_dir)
  testServer(app, {
    session$setInputs(num_rare = 3, num_common = 2, threshold = 0.05, maf_rare = 0.01, maf_common = 0.3,
                      rare_eff_mean = 2, rare_eff_std_dev = 0.3, common_eff_mean = 0.3,
                      common_eff_std_dev = 0.01, use_h2 = TRUE, h2 = 0.4, use_prevalence = FALSE,
                      N = 2000, num_sim = 4, seed = 5)
    expect(params()$num_rare == 3 && params()$h2 == 0.4, "app collects the inputs")
    expect(length(sim()$varexp) == 4, "app runs num_sim replicates")
    cfg <- jsonlite::fromJSON(output$config)
    expect(cfg$num_rare == 3 && cfg$h2 == 0.4 && cfg$num_sim == 4, "app exports the chosen settings")
    expect(grepl("^[0-9]+%$", output$varexp_value), "app reports the variance explained")
    expect(grepl("4 simulation", output$varexp_detail), "value box says how many simulations")
    expect(output$variants_value == "3 rare + 2 common", "value box lists the causal variants")
    expect(grepl("h2 = 0.40", output$trait_detail, fixed = TRUE), "value box shows the noise model")
    expect(grepl("SNP1", output$genos$html, fixed = TRUE), "genotype table renders")
    # kableExtra writes the hex colours as rgba(): #D55E00 (rare) and #0072B2 (common)
    expect(grepl("rgba(213, 94, 0", output$genos$html, fixed = TRUE) &&
             grepl("rgba(0, 114, 178", output$genos$html, fixed = TRUE),
           "genotype table colours variants by class (rare and common)")
    expect(!is.null(output$phenos) && !is.null(output$effects), "plots render")
    session$setInputs(maf_rare = 0.2)  # above the threshold -> clear validation message, not a crash
    session$elapse(500)                # params() is debounced by 250 ms
    expect(inherits(try(sim(), silent = TRUE), "try-error"), "invalid parameters are rejected")
  })
} else {
  message("Shiny stack not installed: skipped the app-level tests.")
}

# --- protective fraction: sign reversed with the given probability, per class ----------------------
pf <- modifyList(p, list(num_rare = 3L, num_common = 2L, N = 200L))
set.seed(3); s0 <- simulate_once(pf)
set.seed(3); s1 <- simulate_once(modifyList(pf, list(rare_protective_fraction = 1)))
expect(all(s1$beta[s1$type == "rare"] < 0) && all(s1$beta[s1$type == "common"] > 0),
       "protective_fraction = 1 reverses only the chosen class")
set.seed(3); s2 <- simulate_once(modifyList(pf, list(rare_protective_fraction = 0, common_protective_fraction = 0)))
expect(identical(s0$beta, s2$beta), "fraction 0 draws nothing: same seed, same effects")
cfg0 <- jsonlite::fromJSON(config_json(p))
expect(!any(c("rare_protective_fraction", "common_protective_fraction") %in% names(cfg0)),
       "protective fractions omitted from the config when 0 (golden config unchanged)")
cfg1 <- jsonlite::fromJSON(config_json(modifyList(p, list(rare_protective_fraction = 0.25))))
expect(isTRUE(cfg1$rare_protective_fraction == 0.25) && is.null(cfg1$common_protective_fraction),
       "protective fraction exported when > 0")

cat(sprintf("All %d R checks passed.\n", n_ok))
