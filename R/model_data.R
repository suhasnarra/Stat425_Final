library(dplyr)
library(tidyr)
library(here)

# Model-ready tables built from the segmented routes.
#
#   load_game_routes()      -> tracking frames + pre-snap context for WR man routes (4 families)
#   route_shape()           -> one row per route: shape (what the design / defense dictated)
#   game_route_table()      -> routes_game (context, shape, out_* outcomes)
#   combine_route_table()   -> routes_combine
#   three_cone_table()      -> three_cone_reps
#   model_frames()          -> Level 1 design: step length, turn angle, lags, covariates
#   build_players()         -> one row per WR: size, baseline tests, counts, eligibility
#   write_model_data()      -> Parquet files in data/processed/model/
#
# Separation at the throw is an outcome (out_ prefix) and is never a covariate.

source(here("R", "route_config.R"))

L_MAX <- 1.25   # yd per 0.1 s (12.5 yd/s): step-length normalizer for the arcsine transform

# ---------------------------------------------------------------------------
# Game data
# ---------------------------------------------------------------------------

#' Read WR / SLOT_WR man-coverage routes of the 4 families: context from
#' player_play, frames from the season tracking files (read once each with
#' data.table::fread and filtered to the needed routes right away).
load_game_routes <- function(data_dir = here("data"), seasons = 2023:2025) {
  ctx <- readr::read_csv(file.path(data_dir, "player_play.csv"), show_col_types = FALSE, guess_max = 1e5) %>%
    filter(lined_up_position %in% c("WR", "SLOT_WR"),
           route_ran %in% GAME_ROUTES,
           team_coverage_man_zone == "MAN_COVERAGE") %>%
    mutate(route_id = paste(game_id, play_id, nfl_id, sep = "_"),
           route_family = game_family(route_ran))
  keys <- data.table::as.data.table(ctx %>% distinct(game_id, play_id, nfl_id))
  trk <- lapply(seasons, function(yr) {
    f <- file.path(data_dir, sprintf("game_tracking_%d.csv", yr))
    dt <- data.table::fread(f, select = c("game_id", "play_id", "nfl_id", "time", "x", "y",
                                          "s", "a", "dis", "o", "dir", "event"),
                            colClasses = list(character = c("time", "event")), showProgress = FALSE)
    dt <- dt[keys, on = c("game_id", "play_id", "nfl_id"), nomatch = 0L]
    tibble::as_tibble(dt)
  })
  trk <- bind_rows(trk) %>%
    mutate(time = as.POSIXct(time, format = "%Y-%m-%dT%H:%M:%OS", tz = "UTC"),
           event = na_if(event, ""),
           route_id = paste(game_id, play_id, nfl_id, sep = "_")) %>%
    left_join(ctx %>% select(route_id, route_ran, route_family, play_direction), by = "route_id")
  message(sprintf("Game routes: %d in context, %d with tracking (%s frames).",
                  nrow(ctx), n_distinct(trk$route_id), format(nrow(trk), big.mark = ",")))
  list(context = ctx, tracking = trk)
}

# ---------------------------------------------------------------------------
# Route-level shape (shared by combine and game)
# ---------------------------------------------------------------------------

#' Shape: what the play design / defense dictated (never scored).
#' Standard frame: +x downfield, inside = -y. heading_std < 0 = inside.
route_shape <- function(seg, group_col) {
  seg %>%
    group_by(.data[[group_col]]) %>%
    arrange(t_rel, .by_group = TRUE) %>%
    summarise(
      route_family = first(route_family),
      break_type   = first(break_type),
      extra_reason = first(extra_reason),
      n_stem_jabs  = first(n_stem_jabs),
      turn_deg     = first(break_turn_deg),         # + = toward the break side
      .stem_end    = suppressWarnings(max(which(phase == "stem"))),
      .apex        = which.min(abs(t_rel - coalesce(first(break_apex_t), Inf))),
      stem_depth_yd = dx[.stem_end],
      stem_lat_yd   = dy[.stem_end],
      stem_drift_deg = atan2(dy[.stem_end], pmax(dx[.stem_end], 1e-6)) * 180 / pi,
      break_depth_yd = if (is.na(first(break_apex_t))) NA_real_ else dx[.apex],
      break_lat_yd   = if (is.na(first(break_apex_t))) NA_real_ else dy[.apex],
      exit_heading_deg = if (any(phase == "exit")) median((heading * brk_flip)[phase == "exit"]) else NA_real_,
      route_depth_throw_yd = if (any(pre_throw %in% TRUE)) max(dx[pre_throw %in% TRUE]) else NA_real_,
      t_break_start = if (any(phase == "break")) min(t_rel[phase == "break"]) else NA_real_,
      t_exit_start  = if (any(phase == "exit")) min(t_rel[phase == "exit"]) else NA_real_,
      t_core_end    = max(t_rel[phase != "extra"]),
      has_break = any(phase == "break"),
      has_exit  = any(phase == "exit"),
      n_frames  = n(),
      n_core_frames = sum(phase != "extra"),
      .groups = "drop") %>%
    select(-starts_with("."))
}

# ---------------------------------------------------------------------------
# Route tables
# ---------------------------------------------------------------------------

#' routes_game: identity + pre-snap context, shape, outcomes.
game_route_table <- function(seg_g, context, games, side_tbl, window_info) {
  ctx <- context %>%
    left_join(games %>% select(game_id, season, week, home_team_abbr, visitor_team_abbr), by = "game_id") %>%
    transmute(
      route_id, game_id, play_id, nfl_id, season, week, route_family, route_ran,
      off_team = possession_team,
      def_team = ifelse(possession_team == home_team_abbr, visitor_team_abbr, home_team_abbr),
      lined_up_position, slot = lined_up_position == "SLOT_WR",
      receiver_alignment, offense_formation, in_motion_at_ball_snap,
      cushion, team_coverage_type,
      down, yards_to_go, quarter, game_clock,
      yards_to_endzone = ifelse(yardline_side == possession_team, 100 - yardline_number, yardline_number),
      score_diff = ifelse(possession_team == home_team_abbr,
                          pre_snap_home_score - pre_snap_visitor_score,
                          pre_snap_visitor_score - pre_snap_home_score),
      dropback_duration,
      # outcomes: production stage only, never covariates
      out_target = target == 1, out_pass_result = pass_result,
      out_separation_at_throw = separation_at_pass_forward,
      out_rec_yards = rec_yards, out_yac = yards_after_catch,
      out_xyac = expected_yards_after_catch, out_epa = expected_points_added)

  route_shape(seg_g, "route_id") %>% select(-route_family) %>%
    left_join(side_tbl, by = "route_id") %>%
    left_join(window_info, by = "route_id") %>%
    inner_join(ctx, ., by = "route_id")
}

#' routes_combine: identity, drill, cutoff, shape.
combine_route_table <- function(seg_c) {
  ids <- seg_c %>%
    group_by(event_id) %>%
    summarise(nfl_id = first(nfl_id), draft_year = first(draft_year), drill_name = first(drill_name),
              drill_unit = first(drill_unit), attempt = first(attempt), drill_side = first(drill_side),
              break_dir = first(break_side), cutoff_method = first(cutoff_method),
              throw_detected = !all(is.na(pre_throw)), .groups = "drop")
  ids %>%
    left_join(route_shape(seg_c, "event_id"), by = "event_id")
}

#' three_cone_reps: one row per rep, per-break summaries in long-ish wide form.
three_cone_table <- function(seg3) {
  reps <- seg3 %>% group_by(event_id) %>% arrange(t_rel, .by_group = TRUE) %>%
    summarise(nfl_id = first(nfl_id), draft_year = first(draft_year), attempt = first(attempt),
              total_time = max(t_rel[phase != "extra"]) + 0.1,
              n_breaks = max(segment_idx), path_yd = max(dist), .groups = "drop")
  brk <- seg3 %>% filter(phase %in% c("break", "exit"), segment_idx > 0) %>%
    group_by(event_id, segment_idx) %>% arrange(t_rel, .by_group = TRUE) %>%
    summarise(turn_deg = first(break_turn_deg),
              s_in = first(s_smooth[phase == "break"]), s_min = min(s_smooth[phase == "break"]),
              s_out = if (any(phase == "exit")) max(s_smooth[phase == "exit"]) else NA_real_,
              break_dur = sum(phase == "break") * 0.1, exit_dur = sum(phase == "exit") * 0.1,
              .groups = "drop") %>%
    pivot_wider(id_cols = event_id, names_from = segment_idx,
                values_from = c(turn_deg, s_in, s_min, s_out, break_dur, exit_dur),
                names_glue = "b{segment_idx}_{.value}")
  reps %>% left_join(brk, by = "event_id")
}

# ---------------------------------------------------------------------------
# Level 1 design: one row per modeled frame
# ---------------------------------------------------------------------------

wrap_pi <- function(a) atan2(sin(a), cos(a))

#' Step length / turn angle per frame (paper: Nguyen & Yurko 2026), from the
#' unsmoothed standardized positions in the break-side frame (break toward -y).
#'   step_len   = distance from the previous frame (yd / 0.1 s)
#'   step_tr    = arcsin(sqrt(step_len / L_MAX))
#'   turn       = change in bearing, wrapped to (-pi, pi], + = toward the break side
#'   *_lag      = previous frame's value (frames without a lag are dropped)
#' Covariates: phase, unit, time in phase, entry speed, turn still to make,
#' stem depth, distance to the break start, size; game adds pre-snap context.
#' Extra frames are dropped. Raw covariates are kept; *_z are standardized with
#' the scaling in attr(, "scaling") (shared by combine and game).
model_frames <- function(seg, group_col, setting, route_tab, players) {
  fr <- seg %>%
    group_by(.data[[group_col]]) %>% arrange(t_rel, .by_group = TRUE) %>%
    mutate(
      .sx = dx - lag(dx), .sy = dy_brk - lag(dy_brk),
      step_len = sqrt(.sx^2 + .sy^2),
      .b = atan2(.sy, .sx),
      turn = -wrap_pi(.b - lag(.b)),                 # + = toward the break side (-y)
      step_tr = asin(sqrt(pmin(step_len / L_MAX, 0.999))),
      step_tr_lag = lag(step_tr), turn_lag = lag(turn),
      .grp = cumsum(phase != lag(phase, default = first(phase))),
      dist_to_break = if (any(phase == "break")) min(dist[phase == "break"]) - dist else NA_real_,
      turned_so_far = coalesce(heading_rel, 0)) %>%
    group_by(.data[[group_col]], .grp) %>%
    mutate(time_in_phase = t_rel - first(t_rel), entry_speed = first(s_smooth)) %>%
    ungroup() %>%
    filter(phase %in% CORE_PHASES, !is.na(turn), !is.na(turn_lag), !is.na(step_tr_lag)) %>%
    select(-starts_with("."))

  shape_cols <- route_tab %>% select(all_of(group_col), turn_deg, stem_depth_yd)
  fr <- fr %>% left_join(shape_cols, by = group_col) %>%
    mutate(turn_remaining_deg = pmax(0, abs(coalesce(turn_deg, 0)) - turned_so_far))

  keep <- c(group_col, "nfl_id", "frame_idx", "t_rel", "phase", "unit", "route_family",
            "step_len", "step_tr", "turn", "step_tr_lag", "turn_lag",
            "time_in_phase", "entry_speed", "turn_remaining_deg", "stem_depth_yd", "dist_to_break",
            "height_in", "weight_lb")
  fr <- fr %>%
    group_by(.data[[group_col]]) %>% mutate(frame_idx = row_number()) %>% ungroup() %>%
    mutate(unit = if (!!setting == "game") route_family else drill_unit, setting = !!setting) %>%
    left_join(players %>% select(nfl_id, height_in, weight_lb), by = "nfl_id")
  if (setting == "game") {
    ctx <- route_tab %>% select(route_id, season, off_team, def_team, slot, cushion,
                                sideline_dist_yd, play_action, down, yards_to_go)
    fr <- fr %>% select(-any_of(setdiff(names(ctx), "route_id"))) %>% left_join(ctx, by = "route_id")
    keep <- c(keep, "season", "off_team", "def_team", "slot", "cushion", "sideline_dist_yd",
              "play_action", "down", "yards_to_go")
  }
  fr %>% select(setting, all_of(keep)) %>% mutate(phase = as.character(phase))
}

#' Standardize shared continuous covariates with one scaling for both settings.
standardize_design <- function(frames_list,
                               cols = c("time_in_phase", "entry_speed", "turn_remaining_deg",
                                        "stem_depth_yd", "dist_to_break", "height_in", "weight_lb",
                                        "cushion", "sideline_dist_yd", "yards_to_go")) {
  all <- bind_rows(frames_list)
  sc <- tibble(var = intersect(cols, names(all))) %>%
    mutate(mean = sapply(var, function(v) mean(all[[v]], na.rm = TRUE)),
           sd   = sapply(var, function(v) sd(all[[v]], na.rm = TRUE)))
  out <- lapply(frames_list, function(f) {
    for (i in seq_len(nrow(sc))) {
      v <- sc$var[i]
      if (v %in% names(f)) f[[paste0(v, "_z")]] <- (f[[v]] - sc$mean[i]) / sc$sd[i]
    }
    f
  })
  attr(out, "scaling") <- sc
  out
}

# ---------------------------------------------------------------------------
# Players
# ---------------------------------------------------------------------------

#' One row per WR (combine WR, or a WR / SLOT_WR in the game routes):
#' identity, size, combine tests (forty, ten-yard split, 3-cone, short shuttle), careers, counts,
#' and the sample-size eligibility flags.
build_players <- function(data_dir, routes_combine, routes_game, three_cone_reps,
                          rules = SAMPLE_RULES) {
  pl  <- readr::read_csv(file.path(data_dir, "players.csv"), show_col_types = FALSE)
  cr  <- readr::read_csv(file.path(data_dir, "combine_results.csv"), show_col_types = FALSE)
  car <- readr::read_csv(file.path(data_dir, "player_career_successes.csv"), show_col_types = FALSE)

  c_cnt <- routes_combine %>% count(nfl_id, drill_unit) %>%
    pivot_wider(names_from = drill_unit, values_from = n, values_fill = 0, names_prefix = "combine_reps_")
  c_tot <- routes_combine %>% group_by(nfl_id) %>%
    summarise(combine_reps = n(), combine_units = n_distinct(drill_unit), .groups = "drop")
  g_cnt <- routes_game %>% filter(has_break) %>% count(nfl_id, route_family) %>%
    pivot_wider(names_from = route_family, values_from = n, values_fill = 0, names_prefix = "game_routes_")
  g_tot <- routes_game %>% group_by(nfl_id) %>%
    summarise(game_routes = n(), game_routes_with_break = sum(has_break), .groups = "drop")
  t_cnt <- three_cone_reps %>% count(nfl_id, name = "three_cone_tracked_reps")

  ids <- unique(c(cr$nfl_id[cr$combine_position == "WR"], routes_game$nfl_id, routes_combine$nfl_id))
  tibble(nfl_id = ids) %>%
    left_join(pl %>% select(nfl_id, display_name, nfl_position, draft_year, draft_round,
                            draft_overall_pick, college_name), by = "nfl_id") %>%
    left_join(cr %>% transmute(nfl_id, combine_position,
                               height_in = combine_height, weight_lb = combine_weight,
                               hand_size, arm_length, wing_span,
                               forty, ten_yd_split, three_cone, short_shuttle, vertical, broad_jump,
                               ngs_athleticism_score, ngs_final_score), by = "nfl_id") %>%
    left_join(car, by = "nfl_id") %>%
    left_join(c_tot, by = "nfl_id") %>% left_join(c_cnt, by = "nfl_id") %>%
    left_join(g_tot, by = "nfl_id") %>% left_join(g_cnt, by = "nfl_id") %>%
    left_join(t_cnt, by = "nfl_id") %>%
    mutate(across(c(starts_with("combine_reps"), combine_units, starts_with("game_routes"),
                    three_cone_tracked_reps), ~ coalesce(as.integer(.x), 0L)),
           elig_combine = combine_reps >= rules$min_combine_reps & combine_units >= rules$min_combine_units,
           elig_game = game_routes_with_break >= rules$min_game_routes,
           in_translation_sample = elig_combine & elig_game,
           in_model = elig_combine | elig_game) %>%
    arrange(desc(in_translation_sample), desc(game_routes_with_break))
}

# ---------------------------------------------------------------------------
# Writers
# ---------------------------------------------------------------------------

write_model_data <- function(tables, out_dir = here("data", "processed", "model")) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  for (nm in names(tables)) {
    x <- tables[[nm]]
    f <- file.path(out_dir, paste0(nm, ".parquet"))
    arrow::write_parquet(x %>% mutate(across(where(is.factor), as.character)), f, compression = "zstd")
  }
  tibble(file = paste0(names(tables), ".parquet"),
         rows = sapply(tables, nrow), cols = sapply(tables, ncol),
         mb = round(file.size(file.path(out_dir, paste0(names(tables), ".parquet"))) / 1e6, 2))
}
