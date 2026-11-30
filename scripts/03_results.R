# Step 3: the results on the slides ("Key Results & Next Steps") from the fitted chains.
#
#   Rscript scripts/03_results.R [rookie csv folder] [later csv folder]
#     defaults: models/csv_rookie, models/csv_later (scripts/02_fit_translation.R)
#
# For a fit whose chain CSVs are not on disk, the script uses the compact draws saved in
# results/draws_<fit>.csv.gz (the Level 2 parameters and sampler diagnostics of the fits
# behind the slides), so the tables can be reproduced without the ~10 h fits.
#
# Writes results/
#   draws_<fit>.csv.gz       per-draw lambda, rho, tau_C, tau_G, lam3c, lp__ and sampler columns
#   mcmc_diagnostics.csv     slide table "MCMC Convergence" (divergences, max R-hat, min bulk ESS, min E-BFMI)
#   translation_<fit>.csv    rho_k per ability: mean, 90% interval, P(rho > 0), rho^2, verdict
#                            (rookie = slide table "Rookie Year Abilities")

suppressPackageStartupMessages({library(dplyr); library(data.table); library(posterior); library(here)})
options(width = 120)
source(here("R", "translation_model.R"))     # ABILITY, COMP, verdict()

args <- commandArgs(trailingOnly = TRUE)
csv_dirs <- c(rookie = if (length(args) >= 1) args[1] else here("models", "csv_rookie"),
              later  = if (length(args) >= 2) args[2] else here("models", "csv_later"))
res_dir <- here("results")
dir.create(res_dir, showWarnings = FALSE)

# Columns kept per draw: the Level 2 translation parameters (lambda, tau_C, tau_G, lam3c are
# indexed 1..8 in COMP order; rho is indexed by k = 1..9 and rho.4 is NaN) and the sampler
# columns needed for the diagnostics.
PAR_RE <- "^(lambda|rho|tau_C|tau_G|lam3c)\\.[0-9]+$"
SAMPLER <- c("lp__", "energy__", "divergent__", "treedepth__")

#' Read one fit's chain CSVs (sampling draws only) into one table with chain / iteration.
read_chains <- function(dir) {
  fs <- sort(list.files(dir, pattern = CSV_PATTERN, full.names = TRUE))
  rbindlist(lapply(fs, function(f) {
    hdr <- names(fread(cmd = paste("grep -v '^#'", shQuote(f)), nrows = 0))
    d <- fread(cmd = paste("grep -v '^#'", shQuote(f)), select = c(SAMPLER, grep(PAR_RE, hdr, value = TRUE)),
               showProgress = FALSE)
    d[, `:=`(chain = as.integer(sub(".*-([0-9]+)-[^-]+\\.csv$", "\\1", f)), iteration = seq_len(.N))]
    setcolorder(d, c("chain", "iteration"))
  }))
}

#' Draws for one fit: from its chain CSVs when present (and refresh the saved copy),
#' otherwise from results/draws_<fit>.csv.gz.
get_draws <- function(fit) {
  saved <- file.path(res_dir, sprintf("draws_%s.csv.gz", fit))
  if (dir.exists(csv_dirs[[fit]]) && length(list.files(csv_dirs[[fit]], pattern = CSV_PATTERN))) {
    d <- read_chains(csv_dirs[[fit]])
    fwrite(d, saved)
    message(fit, ": read ", uniqueN(d$chain), " chains from ", csv_dirs[[fit]], "; saved ", basename(saved))
    d
  } else if (file.exists(saved)) {
    message(fit, ": no chain CSVs in ", csv_dirs[[fit]], "; using ", basename(saved))
    fread(saved)
  } else stop("No chain CSVs in ", csv_dirs[[fit]], " and no ", saved, ". Run scripts/02_fit_translation.R ", fit)
}

#' The slide's convergence table for one fit.
#'   divergent transitions: sum over all chains' sampling draws
#'   R-hat / bulk ESS: rank-normalized (posterior package) over the translation parameters
#'     and lp__; rho.4 (not estimated, NaN) is left out
#'   E-BFMI: per chain, mean squared energy change / variance of the energy (the formula
#'     cmdstanr reports); the table reports the smallest chain
diagnostics <- function(d) {
  pars <- c(grep(PAR_RE, names(d), value = TRUE), "lp__")
  pars <- pars[sapply(pars, function(p) all(is.finite(d[[p]])) && sd(d[[p]]) > 0)]
  arr <- simplify2array(lapply(split(d, by = "chain"), function(x) as.matrix(x[, ..pars])))
  s <- summarise_draws(as_draws_array(aperm(arr, c(1, 3, 2))), rhat, ess_bulk)
  ebfmi <- d[, .(e = (sum(diff(energy__)^2) / .N) / var(energy__)), by = chain]$e
  list(table = tibble(divergent_transitions = sum(d$divergent__), max_rhat = max(s$rhat),
                      min_bulk_ess = min(s$ess_bulk), min_ebfmi = min(ebfmi)),
       per_param = s)
}

#' rho_k per ability (correlation between combine and game ability across WRs).
#' rho^2 = share of the game ability's between-player variance explained by the combine
#' ability. Verdict (verdict()): "translates" if the 90% interval is above 0, "does not
#' translate" if it lies inside (-0.1, 0.1), otherwise "inconclusive".
translation_table <- function(d) {
  ABILITY %>% filter(k %in% COMP) %>% rowwise() %>%
    mutate(x = list(d[[paste0("rho.", k)]]),
           rho_mean = mean(x), rho_q05 = quantile(x, 0.05), rho_q95 = quantile(x, 0.95),
           p_rho_gt_0 = mean(x > 0), rho_sq = rho_mean^2, verdict = verdict(x)) %>%
    ungroup() %>% select(k, ability = label, rho_mean, rho_q05, rho_q95, p_rho_gt_0, rho_sq, verdict) %>%
    arrange(desc(p_rho_gt_0))
}

out <- lapply(c(rookie = "rookie", later = "later"), function(fit) {
  d <- get_draws(fit)
  list(diag = diagnostics(d), rho = translation_table(d))
})

# --- Slide table: MCMC Convergence (targets: 0 divergences, R-hat < 1.01, ESS > 400, E-BFMI > 0.3)
diag_tab <- bind_rows(lapply(names(out), function(f) mutate(out[[f]]$diag$table, fit = f, .before = 1)))
fwrite(diag_tab, file.path(res_dir, "mcmc_diagnostics.csv"))
cat("\n== MCMC convergence (slide: Key Results & Next Steps)\n")
print(as.data.frame(diag_tab %>% mutate(across(where(is.double), ~ signif(.x, 4)))), row.names = FALSE)

# --- Slide table: Rookie Year Abilities (rho, 90% interval), and the same for later seasons
for (f in names(out)) {
  fwrite(out[[f]]$rho, file.path(res_dir, sprintf("translation_%s.csv", f)))
  cat(sprintf("\n== Translation, combine -> %s-season game ability (rho_k, 90%% interval)\n", f))
  print(as.data.frame(out[[f]]$rho %>%
                        transmute(k, ability, `rho (90% interval)` = sprintf("%.2f (%.2f, %.2f)", rho_mean, rho_q05, rho_q95),
                                  `P(rho > 0)` = sprintf("%.2f", p_rho_gt_0), `rho^2` = sprintf("%.1f%%", 100 * rho_sq),
                                  verdict)), row.names = FALSE)
}
cat("\nSlides: the four rookie abilities with P(rho > 0) > 0.9 (stem and break step variability,",
    "break speed, break turn control); rho^2 of about 4-7% each; no later-season rho credibly above 0.\n")
