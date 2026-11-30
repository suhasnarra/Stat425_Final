library(dplyr)

# Combine rep timing: where each rep starts and when the ball was thrown.
#   trim_pre_snap_stance()     -> drop stationary frames before first movement
#   get_last_pre_throw_frame() -> throw time from the ball's speed jump (reps with a tracked ball)
#   filter_pre_pass()          -> calibrated kinematic cutoff for slant reps without a tracked ball
# Used by combine_route_windows() and three_cone_windows() (R/segmenting_routes.R).

#' Trim stationary pre-snap stance frames so each rep begins at initial movement
trim_pre_snap_stance <- function(tracking_df, group_cols = "event_id", min_start_speed = 1.0) {
  tracking_df %>%
    group_by(across(all_of(group_cols))) %>%
    arrange(time, .by_group = TRUE) %>%
    mutate(has_started = cumany(s >= min_start_speed)) %>%
    filter(has_started) %>%
    select(-has_started) %>%
    ungroup()
}

#' Identify the last pre-throw timestamp for each event based on ball acceleration
get_last_pre_throw_frame <- function(tracking_df, min_speed_jump = 3.0, verbose = TRUE) {
  all_events <- tracking_df %>%
    distinct(event_id)
  
  detected_throws <- tracking_df %>%
    filter(entity_type == "BALL") %>%
    group_by(event_id) %>%
    arrange(time, .by_group = TRUE) %>%
    mutate(
      speed_jump = s - lag(s),
      next_jump = lead(speed_jump)
    ) %>%
    slice_max(order_by = next_jump, n = 1, with_ties = FALSE) %>%
    filter(next_jump >= min_speed_jump) %>%
    ungroup() %>%
    select(event_id, release_time = time)
  
  result <- all_events %>%
    left_join(detected_throws, by = "event_id")
  
  if (verbose) {
    missing_events <- result %>%
      filter(is.na(release_time)) %>%
      pull(event_id)
    
    cat(sprintf(
      "Throw Detection Summary (min_speed_jump = %.1f):\n  Identified: %d / %d events\n  Missing:    %d events\n",
      min_speed_jump,
      nrow(result) - length(missing_events),
      nrow(result),
      length(missing_events)
    ))
  }
  
  return(result)
}

#' Impute pre-pass frames for events missing BALL telemetry using calibrated kinematics
filter_pre_pass <- function(tracking_df,
                            min_dx = 6.2,
                            max_dx = 7.8,
                            break_angle_cutoff = -32,
                            max_duration = 2.0,
                            min_start_speed = 1.0) {
  tracking_df %>%
    filter(entity_type == "PLAYER") %>%
    trim_pre_snap_stance(group_cols = "event_id", min_start_speed = min_start_speed) %>%
    group_by(event_id) %>%
    arrange(time, .by_group = TRUE) %>%
    mutate(
      elapsed = as.numeric(time - first(time), units = "secs"),
      dx = x - first(x),
      dy = y - first(y),
      step_dx = x - lag(x),
      step_dy = y - lag(y),
      move_angle = atan2(step_dy, step_dx) * 180 / pi,
      reached_cutoff = (dx >= min_dx & move_angle <= break_angle_cutoff) |
        (dx >= max_dx) |
        (elapsed >= max_duration),
      post_throw = cumany(replace(reached_cutoff, is.na(reached_cutoff), FALSE))
    ) %>%
    filter(!lag(post_throw, default = FALSE)) %>%
    mutate(release_time = max(time)) %>%
    ungroup() %>%
    select(-elapsed, -dx, -dy, -step_dx, -step_dy, -move_angle, -reached_cutoff, -post_throw)
}