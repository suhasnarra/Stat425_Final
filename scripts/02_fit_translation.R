# Step 2: fit the joint step-and-turn + translation model (stan/translation.stan).
#
#   Rscript scripts/02_fit_translation.R rookie [threads per chain]   -> the slides' "Rookie" fit
#   Rscript scripts/02_fit_translation.R later  [threads per chain]   -> the slides' "Career" (post-rookie) fit
#
# rookie: game routes from the season equal to the player's draft year only (combine ->
#         rookie-season game ability; the translation results on the slides).
# later:  game routes from the seasons after the draft year only (combine -> later games;
#         used for "post-rookie ability is not stable").
#
# Reads  data/processed/model/ (scripts/01_build_model_data.R)
# Writes models/csv_<rookie|later>/translation-*.csv  (4 chain CSVs, ~90 MB each)
#        models/fit_<rookie|later>.rds (+ _meta.rds with the run time and player list)
#
# Settings used for the slides: 4 chains, 1,000 warmup + 2,000 sampling draws each,
# seed 2027, adapt_delta 0.85, max_treedepth 10, starting values from make_inits().
# Run time: ~10-11 h per fit on a 12-core Mac with 4 chains x 3 threads (threads x 4 should
# not exceed the machine's cores). reduce_sum() sums the likelihood in parallel, so draws are
# not bit-identical across machines or thread counts; summaries agree to Monte Carlo error.

suppressPackageStartupMessages({library(dplyr); library(here)})
args <- commandArgs(trailingOnly = TRUE)
seasons <- if (length(args) >= 1) args[1] else "rookie"
threads <- if (length(args) >= 2) as.integer(args[2]) else 3L
stopifnot(seasons %in% c("rookie", "later"), threads >= 1)
Sys.setenv(GAME_SEASONS = seasons)          # read by R/translation_model.R
source(here("R", "translation_model.R"))

# Stan data: eligible WRs, their combine frames (route drills + 3-cone) and their game
# frames from the chosen seasons; predictors centered within unit x phase.
sdata <- build_stan_data(load_design())
cat(sprintf("GAME_SEASONS = %s: %d frames, %d WRs (%d with combine data, %d with game data, %d in both)\n",
            seasons, sdata$N, sdata$J, sdata$JC, sdata$JG, length(intersect(sdata$idxC_obs, sdata$idxG_obs))))

out_dir <- here("models", paste0("csv_", seasons))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
if (length(list.files(out_dir, pattern = CSV_PATTERN)))
  stop(out_dir, " already has chain CSVs. Move them away to refit.")

mod <- compile_translation()                 # needs CmdStan with threading (cmdstanr)
fit <- fit_translation(mod, sdata, here("models", paste0("fit_", seasons, ".rds")),
                       chains = 4, threads = threads, iter_warmup = 1000, iter_sampling = 2000,
                       seed = 2027, adapt_delta = 0.85, max_treedepth = 10,
                       init = make_inits(sdata, 4), chain_ids = 1:4, output_dir = out_dir)
print(attr(fit, "runtime"))
print(fit$diagnostic_summary())              # divergences, max tree depth hits, E-BFMI per chain
cat("\nDone. Chain CSVs:\n"); cat(fit$output_files(), sep = "\n")
