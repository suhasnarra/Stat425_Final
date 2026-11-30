# Step 1: raw Big Data Bowl files -> model-ready Level 1 design.
#
#   Rscript scripts/01_build_model_data.R          (run from the repo root; ~15-30 min)
#
# Reads  data/raw/*.csv  (see README: Data)
# Writes data/processed/model/
#   players.parquet               one row per WR: size, draft, combine tests, sample-size eligibility
#   routes_game.parquet           one row per game route: context, shape, season, has_break
#   model_frames_combine.parquet  one row per modeled combine frame (route drills + 3-cone)
#   model_frames_game.parquet     one row per modeled game frame
#   covariate_scaling.csv         mean / SD used to standardize the shared covariates
#
# The steps follow the slides: (1) keep the combine route drills and the WR / SLOT_WR game
# routes of the four mapped families in man coverage, (2) put every route in one frame
# (+x downfield, break toward -y), (3) split every route into stem / break / exit (+ extra,
# dropped), (4) turn each frame into a step length and a turn angle with covariates.

suppressPackageStartupMessages({library(dplyr); library(tidyr); library(here)})
source(here("R", "segmenting_routes.R"))   # also loads extract_throw_time.R, standardizing_data.R
source(here("R", "model_data.R"))          # also loads route_config.R

raw_dir <- here("data", "raw")
combine_tracking <- readr::read_csv(file.path(raw_dir, "combine_tracking.csv"), show_col_types = FALSE)
games            <- readr::read_csv(file.path(raw_dir, "games.csv"), show_col_types = FALSE)
combine_results  <- readr::read_csv(file.path(raw_dir, "combine_results.csv"), show_col_types = FALSE)

# ---------------------------------------------------------------------------
# 1. Combine route reps (slant, speed out, dagger, curl, comeback)
# ---------------------------------------------------------------------------
# Window: first movement through the throw + 1.5 s. The throw comes from the ball when it
# is tracked; slant reps without a ball use a calibrated kinematic cutoff; other drills
# without a ball keep the whole rep and the exit-end rules chop the catch into "extra".
# _RIGHT drills are mirrored so inside = -y for every drill, and features are computed in
# the break-side frame (break toward -y) so one set of phase rules works for every family.
combine_feat <- combine_tracking %>%
  filter(drill_name %in% COMBINE_ROUTE_DRILLS) %>%
  combine_route_windows(post_secs = 1.5) %>%
  standardize_combine() %>%
  orient_features()

# Phase rules. The combine sets only noise tolerances (how much a straight exit wobbles,
# how much speed dips during an exit, the smallest turn that counts as a break), never
# route shape. Slant / out / in learn from their own drill; the hitch's noise rules are
# pooled from those three drills (curl and comeback end in a settle, not a sprint).
rules <- learn_family_rules(combine_feat)
print(attr(rules, "table"))

seg_c <- segment_by_family(combine_feat, rules)
stopifnot(!any(is.na(seg_c$phase)))

# ---------------------------------------------------------------------------
# 2. Game routes (WR / SLOT_WR, man coverage, slant / out / in / hitch)
# ---------------------------------------------------------------------------
# Window: snap through pass_forward + 1.0 s, stopping early at ball arrival or contact.
# Routes with no throw, or a fumble / handoff / lateral, are dropped. Mirrored by alignment
# so inside = -y. Break side: slant and in break inside, out breaks outside, the hitch is
# measured from its own path (which way it comes back).
g <- load_game_routes(raw_dir)
game_std <- extend_game_window(g$tracking, post_secs = 1.0) %>% standardize_game_routes()

hitch_side <- game_std %>% filter(route_family == "hitch") %>% turn_back_side(group_cols = "route_id")
game_std <- game_std %>%
  left_join(hitch_side %>% select(route_id, hitch_dir = break_dir), by = "route_id") %>%
  mutate(break_side = case_when(route_family %in% c("slant", "in") ~ "inside",
                                route_family == "out" ~ "outside",
                                TRUE ~ hitch_dir)) %>%
  select(-hitch_dir)

# Out / in / hitch routes with no valid cut toward their side are re-run toward the other
# side (likely option routes or label mismatches); slant is never re-oriented.
seg_g <- segment_with_side_check(game_std, rules, "route_id")
stopifnot(!any(is.na(seg_g$phase)))

# ---------------------------------------------------------------------------
# 3. 3-cone (extra combine data for WRs who ran it; enters through loadings lam3c)
# ---------------------------------------------------------------------------
# Reps are rotated so the first move points along +x and segmented as stem, then
# (break, exit) repeated: a break is a deceleration into a speed trough that changes
# direction by >= 30 degrees and ends when re-acceleration begins.
wr_ids <- combine_results$nfl_id[combine_results$combine_position == "WR"]
seg3 <- combine_tracking %>%
  filter(drill_name == THREE_CONE_DRILL, nfl_id %in% wr_ids) %>%
  three_cone_windows() %>%
  add_route_features() %>%
  segment_multi_break(rules$hitch)
three_cone_reps <- three_cone_table(seg3)

# ---------------------------------------------------------------------------
# 4. Route tables, players and the Level 1 design
# ---------------------------------------------------------------------------
# Route-level context needed by the game covariates (play action, sideline distance).
window_info <- seg_g %>% group_by(route_id) %>% arrange(t_rel, .by_group = TRUE) %>%
  summarise(play_action = first(play_action),
            throw_time_s = as.numeric(difftime(first(pass_time), first(snap_time), units = "secs")),
            window_end = ifelse(max(time) < first(pass_time) + 0.95, "ball / contact event", "pass + 1.0 s"),
            sideline_dist_yd = { y0 <- first(y); pmin(y0, 160 / 3 - y0) },
            .groups = "drop")

# Which side each route broke to, and whether the side check flipped it.
side_tbl <- hitch_side %>% select(route_id, break_dir_measured = break_dir, break_dir_clear, break_lat_yds) %>%
  right_join(seg_g %>% distinct(route_id, route_family, break_side_used = break_side, side_flipped = break_dir_conflict),
             by = "route_id") %>%
  mutate(break_dir = break_side_used,
         # a hitch whose turn direction was unclear isn't a conflict when the other side fits
         break_dir_conflict = side_flipped & (route_family != "hitch" | coalesce(break_dir_clear, FALSE))) %>%
  select(-route_family)

routes_game    <- game_route_table(seg_g, g$context, games, side_tbl, window_info)
routes_combine <- combine_route_table(seg_c)
players        <- build_players(raw_dir, routes_combine, routes_game, three_cone_reps)

# One row per modeled frame: step length (arcsine scale), turn angle, their lags, and the
# covariates x_n (both settings) and z_n (games only). Extra frames are dropped.
mf_c <- model_frames(seg_c, "event_id", "combine", routes_combine, players)
mf_3 <- model_frames(seg3 %>% mutate(dy_brk = dy, heading_rel = 0, break_apex_t = NA_real_, brk_flip = 1,
                                     drill_unit = "three_cone", pre_throw = NA),
                     "event_id", "combine",
                     three_cone_reps %>% transmute(event_id, turn_deg = NA_real_, stem_depth_yd = NA_real_),
                     players) %>% mutate(unit = "three_cone")
mf_g <- model_frames(seg_g, "route_id", "game", routes_game, players)
# One scaling for both settings, so a covariate means the same thing at the combine and in games.
mf <- standardize_design(list(combine = bind_rows(mf_c, mf_3), game = mf_g))

# Sample-size rules (SAMPLE_RULES, R/route_config.R): combine >= 3 route reps from >= 2
# drills; game >= 10 man routes with a labeled break (all seasons here; the rookie / later
# restriction is applied when the model data are built, R/translation_model.R).
players %>%
  filter(nfl_position == "WR") %>%
  summarise(WRs = n(), combine_side = sum(elig_combine), game_side_all_seasons = sum(elig_game),
            with_3cone_tracking = sum(three_cone_tracked_reps > 0)) %>%
  print()

# ---------------------------------------------------------------------------
# 5. Write
# ---------------------------------------------------------------------------
files <- write_model_data(list(players = players, routes_game = routes_game,
                               model_frames_combine = mf$combine, model_frames_game = mf$game))
readr::write_csv(attr(mf, "scaling"), here("data", "processed", "model", "covariate_scaling.csv"))
print(files)
