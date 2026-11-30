library(dplyr)
library(tidyr)
library(here)

# The combine-to-game translation model (stan/translation.stan): data, starting values
# and fitting.
#
#   load_design()        -> eligible WRs' modeled frames (combine incl. 3-cone, game) + players
#   build_stan_data()    -> the Stan data list
#   compile_translation() / fit_translation()
#   make_inits()         -> jittered starting values
#   ABILITY, COMP        -> the ability components (k = 1..9) and the 8 in the model
#   verdict()            -> translates / does not translate / inconclusive, from rho draws

source(here("R", "route_config.R"))

ABILITY <- tibble::tribble(
  ~k, ~component,   ~phase,  ~kind,         ~label,
  1,  "u_stem",     "stem",  "speed",       "stem speed",
  2,  "u_break",    "break", "speed",       "break speed",
  3,  "u_exit",     "exit",  "speed",       "exit speed",
  4,  "c_break",    "break", "turn",        "break turn sharpness",   # tested and dropped: not in the model
  5,  "w_break",    "break", "control",     "break turn control",
  6,  "w_exit",     "exit",  "control",     "exit line control",
  7,  "s_stem",     "stem",  "variability", "stem step variability",
  8,  "s_break",    "break", "variability", "break step variability",
  9,  "s_exit",     "exit",  "variability", "exit step variability"
)
#' Components in the model, in the order of the Level 2 parameters (tau_C, tau_G, lambda, lam3c).
#' Same as `comp` in stan/translation.stan.
COMP <- c(1L, 2L, 3L, 5L, 6L, 7L, 8L, 9L)

X_SHARED <- c("time_in_phase_z", "entry_speed_z", "turn_remaining_deg_z", "stem_depth_yd_z",
              "dist_to_break_z", "height_in_z", "weight_lb_z")
X_GAME   <- c("cushion_z", "sideline_dist_yd_z", "play_action", "yards_to_go_z")
PHASES   <- c("stem", "break", "exit")

#' Chain CSV file names written by cmdstanr for stan/translation.stan.
CSV_PATTERN <- "^translation-.*\\.csv$"

#' Game routes used for the game abilities: "rookie" = only the season equal to the player's
#' draft year (all season types), so the 2023 combine class is paired with its 2023 season
#' and combine ability is linked to rookie game ability (the slides' "Rookie" fit);
#' "later" = only the seasons after the draft year (the 2023 class's 2024-25, the 2024
#' class's 2025; the slides' "Career" / post-rookie fit); "all" = every tracking season.
#' Default "rookie"; set the environment variable GAME_SEASONS to run or read the other fits.
GAME_SEASONS <- Sys.getenv("GAME_SEASONS", "rookie")

#' Positions in the model (players.parquet nfl_position): wide receivers only.
POSITIONS <- "WR"

#' Break cells (setting x unit) that get the cut-frame mixture: those whose breaks contain
#' frames turning more than 20 degrees (combine curl 97% and comeback 52% of breaks; game
#' hitch 23%, in 11%, out 14%; combine slant, dagger, speed out and game slant ~0%, where the
#' mixture degenerates).
CUT_CELLS <- c("combine curl", "combine comeback", "game hitch", "game in", "game out")

#' Position jitter (yd, per axis) behind the turn-angle noise term: the SD of
#' frame-to-frame displacement of WRs standing still (speed < 0.05 yd/s on both frames),
#' divided by 2 (white noise of SD sigma gives displacement variance 2 sigma^2 per axis).
#' Games: 81,249 pre-snap frame pairs from 2023 (positions rounded to 0.01 yd; the lag-2 /
#' lag-1 variance ratio is 2.1, so part of this is real sway and it is an upper bound).
#' Combine: 57 pairs (ratio 1.02, white). 3-cone frames use the combine value.
SIGMA_POS <- c(combine = 0.0087, game = 0.0047)
STEP_FLOOR <- 0.02                          # yd per frame (0.2 yd/s): floor for the noise term

#' Modeled frames for the players who meet the sample-size rules: combine frames (incl.
#' 3-cone) for combine-eligible players, game frames for game-eligible players. Game frames
#' and the game-side counts and eligibility flags are restricted by `game_seasons` (the
#' flags in players.parquet count every season, so they are recomputed here). Missing
#' covariates (3-cone stem depth, distance to a break that never came, missing cushion) are
#' 0 on the standardized scale; game covariates are 0 on combine frames.
load_design <- function(md = here("data", "processed", "model"), game_seasons = GAME_SEASONS,
                        rules = SAMPLE_RULES, positions = POSITIONS) {
  game_seasons <- match.arg(game_seasons, c("rookie", "later", "all"))
  pl <- arrow::read_parquet(file.path(md, "players.parquet")) %>% filter(nfl_position %in% positions)
  rg <- arrow::read_parquet(file.path(md, "routes_game.parquet"), col_select = c("route_id", "nfl_id", "season", "has_break")) %>%
    left_join(pl %>% select(nfl_id, draft_year), by = "nfl_id")
  if (game_seasons == "rookie") rg <- rg %>% filter(season == draft_year)
  if (game_seasons == "later") rg <- rg %>% filter(season > draft_year)
  g_cnt <- rg %>% group_by(nfl_id) %>% summarise(game_routes = n(), game_routes_with_break = sum(has_break), .groups = "drop")
  pl <- pl %>% select(-starts_with("game_routes")) %>%   # all-season counts; recomputed below
    left_join(g_cnt, by = "nfl_id") %>%
    mutate(across(c(game_routes, game_routes_with_break), ~ coalesce(as.integer(.x), 0L)),
           elig_game = game_routes_with_break >= rules$min_game_routes,
           in_translation_sample = elig_combine & elig_game,
           in_model = elig_combine | elig_game) %>%
    filter(in_model)
  fc <- arrow::read_parquet(file.path(md, "model_frames_combine.parquet")) %>%
    filter(nfl_id %in% pl$nfl_id[pl$elig_combine]) %>% rename(rep_id = event_id)
  fg <- arrow::read_parquet(file.path(md, "model_frames_game.parquet")) %>%
    filter(nfl_id %in% pl$nfl_id[pl$elig_game], route_id %in% rg$route_id) %>% rename(rep_id = route_id)
  fr <- bind_rows(fc, fg) %>%
    mutate(play_action = as.numeric(coalesce(play_action, FALSE)),
           across(all_of(c(X_SHARED, X_GAME)), ~ coalesce(.x, 0)),
           across(all_of(X_GAME), ~ ifelse(setting == "game", .x, 0)))
  list(frames = fr, players = pl)
}

#' Log variance of a turn angle from position jitter: the turn at frame t uses positions
#' t-2, t-1, t; with independent jitter of SD sigma per axis and steps l_{t-1}, l_t, the
#' perpendicular errors give variance sigma^2 (1/l_t^2 + (1/l_t + 1/l_{t-1})^2 + 1/l_{t-1}^2)
#' (6 sigma^2 / l^2 for equal steps). Steps are floored at STEP_FLOOR.
log_turn_noise <- function(l, l_lag, sigma) {
  l <- pmax(l, STEP_FLOOR); l_lag <- pmax(l_lag, STEP_FLOOR)
  log(sigma^2 * (1 / l^2 + (1 / l + 1 / l_lag)^2 + 1 / l_lag^2))
}

#' Stan data.
build_stan_data <- function(design, grainsize = 500) {
  fr <- design$frames
  pl <- design$players %>% filter(nfl_id %in% fr$nfl_id) %>% arrange(nfl_id)
  ug <- fr %>% distinct(setting, unit, phase) %>% arrange(setting, unit, match(phase, PHASES)) %>%
    mutate(up = row_number())
  fr <- fr %>% left_join(ug, by = c("setting", "unit", "phase")) %>%
    mutate(jj = match(nfl_id, pl$nfl_id),
           setg = ifelse(setting == "combine", 1L, 2L),
           phn = match(phase, PHASES),
           sp = (setg - 1L) * 3L + phn)
  # Center every predictor within its unit x phase group (the level the intercepts live
  # at): an exact reparameterization that removes intercept-slope ridges.
  gc <- function(x) ave(x, fr$up, FUN = function(v) v - mean(v))
  gcm <- function(m) { m <- as.matrix(m); for (j in seq_len(ncol(m))) m[, j] <- gc(m[, j]); m }
  jc <- sort(unique(fr$jj[fr$setting == "combine"]))
  jg <- sort(unique(fr$jj[fr$setting == "game"]))
  list(
    N = nrow(fr), J = nrow(pl), U = nrow(ug), Ps = length(X_SHARED), Pg = length(X_GAME),
    jj = fr$jj, setg = fr$setg, tc = as.integer(fr$unit == "three_cone"), ph = fr$phn,
    up = fr$up, sp = fr$sp,
    y_step = fr$step_tr, y_turn = fr$turn, lag_step = gc(fr$step_tr_lag), lag_turn = gc(fr$turn_lag),
    log_vnoise = log_turn_noise(fr$step_len, 1.25 * sin(fr$step_tr_lag)^2, SIGMA_POS[ifelse(fr$setg == 1L, "combine", "game")]),
    Xs = gcm(fr[, X_SHARED]), Xg = gcm(fr[, X_GAME]),
    JC = length(jc), idxC_obs = jc, JG = length(jg), idxG_obs = jg,
    idxG_mis = setdiff(seq_len(nrow(pl)), jg), tr_col = match("turn_remaining_deg_z", X_SHARED),
    cut_cell = as.integer(ug$phase == "break" & paste(ug$setting, ug$unit) %in% CUT_CELLS), grainsize = grainsize
  ) %>% structure(players = pl, groups = ug, frames = fr %>% select(rep_id, nfl_id, setting, unit, phase, jj, up, step_len))
}

compile_translation <- function(dir = NULL, ...) {
  cmdstanr::cmdstan_model(here("stan", "translation.stan"), dir = dir,
                          cpp_options = list(stan_threads = TRUE), quiet = TRUE, ...)
}

#' MCMC fit; the cmdstanr fit object is saved to `file` (+ _meta.rds with the run time).
fit_translation <- function(mod, sdata, file, chains = 4, threads = 2, iter_warmup = 1000,
                            iter_sampling = 1000, seed = 2027, adapt_delta = 0.85,
                            max_treedepth = 10, ...) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  t0 <- Sys.time()
  fit <- mod$sample(data = sdata, chains = chains, parallel_chains = chains,
                    threads_per_chain = threads, iter_warmup = iter_warmup,
                    iter_sampling = iter_sampling, seed = seed, adapt_delta = adapt_delta,
                    max_treedepth = max_treedepth, refresh = 10, ...)
  fit$save_object(file)
  attr(fit, "runtime") <- Sys.time() - t0
  saveRDS(list(runtime = attr(fit, "runtime"), players = attributes(sdata)$players,
               groups = attributes(sdata)$groups), sub("\\.rds$", "_meta.rds", file))
  fit
}

#' Starting values: player effects near 0 with small spreads, intercepts near the prior
#' means (random Stan inits put log-SD effects near +-7 and fail on the first step), with a
#' small jitter per chain.
make_inits <- function(sdata, chains = 4, seed = 1) {
  set.seed(seed)
  KA <- length(COMP); J <- sdata$J; U <- sdata$U; JG <- sdata$JG
  lapply(seq_len(chains), function(ch) {
    j <- function(n, s = 0.01) rnorm(n, 0, s)
    init <- list(a_step = 0.6 + j(U), a_turn = j(U), g_kappa = 4 + j(U, 0.1), zeta = -2.8 + j(U, 0.05),
                 rho_step = rep(0.8, 6) + j(6), rho_turn = rep(0.3, 6) + j(6),
                 b_step = matrix(j(6 * sdata$Ps), 6), b_turn = matrix(j(6 * sdata$Ps), 6),
                 b_game_step = matrix(j(3 * sdata$Pg), 3), b_game_turn = matrix(j(3 * sdata$Pg), 3),
                 e_cut = -3 + j(U, 0.1), d_cut = 0.3 + abs(j(U, 0.05)), lk_cut = 1 + j(U, 0.1), eta_cut = j(2, 0.05),
                 tau_G = rep(0.05, KA), thetaG_raw = matrix(j(JG * KA, 0.005), JG),
                 zG_mis = matrix(j(KA * (J - JG), 0.1), KA),
                 tau_C = rep(0.05, KA), zC = matrix(j(KA * J, 0.1), KA), lambda = j(KA, 0.05),
                 lam3c = rep(1, KA) + j(KA, 0.05))
    init[lengths(init) > 0]   # zero-size blocks don't survive the JSON round trip
  })
}

#' Verdict per component from a vector of draws (correlation scale).
verdict <- function(draws, rope = 0.1, level = 0.9) {
  q <- quantile(draws, c((1 - level) / 2, 1 - (1 - level) / 2))
  if (q[1] > 0) "translates" else if (q[1] >= -rope && q[2] <= rope) "does not translate" else "inconclusive"
}
