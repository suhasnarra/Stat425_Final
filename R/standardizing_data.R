library(dplyr)

# Put every route in one coordinate frame: +x downfield, anchored at t = 0 and
# (x_std, y_std) = (25, 44), with inside breaks toward -y.
#   standardize_routes()      -> combine reps (mirroring by drill side happens in standardize_combine())
#   standardize_game_routes() -> game routes (play direction normalized, mirrored by alignment)

#' Standardize combine route coordinates (used through standardize_combine())
standardize_routes <- function(tracking_df,
                               group_cols = NULL,       # NULL = auto-detect
                               play_dir_col = NULL,     # NULL = auto-detect
                               mirror_inside = FALSE,
                               min_start_speed = 1.0,
                               anchor_x = 25,
                               anchor_y = 44) {
  df <- tracking_df
  
  # 0. Resolve grouping column(s) -------------------------------------------
  if (is.null(group_cols)) {
    if ("event_id" %in% names(df)) {
      group_cols <- "event_id"                       # combine data
    } else if ("route_id" %in% names(df)) {
      group_cols <- "route_id"                       # game data
    } else if (all(c("game_id", "play_id", "nfl_id") %in% names(df))) {
      group_cols <- c("game_id", "play_id", "nfl_id")
    } else {
      stop("Couldn't auto-detect a route identifier. Pass group_cols explicitly.")
    }
  }
  missing_cols <- setdiff(group_cols, names(df))
  if (length(missing_cols) > 0) {
    stop("group_cols not found in data: ", paste(missing_cols, collapse = ", "))
  }
  
  # Resolve play direction column (if present)
  if (is.null(play_dir_col)) {
    candidates <- c("play_direction", "playDirection", "play_dir")
    hit <- candidates[candidates %in% names(df)]
    play_dir_col <- if (length(hit)) hit[1] else NULL
  }
  
  # 1. Normalize offensive direction so +x is ALWAYS downfield ---------------
  has_dir <- "dir" %in% names(df)
  has_o   <- "o"   %in% names(df)
  
  if (!is.null(play_dir_col) && play_dir_col %in% names(df)) {
    is_left <- tolower(as.character(df[[play_dir_col]])) == "left"
    df <- df %>%
      mutate(
        x_norm   = ifelse(is_left, 120 - x, x),
        y_norm   = ifelse(is_left, 53.3 - y, y),
        dir_norm = if (has_dir) ifelse(is_left, (dir + 180) %% 360, dir) else NA_real_,
        o_norm   = if (has_o)   ifelse(is_left, (o + 180) %% 360, o)     else NA_real_
      )
  } else {
    df <- df %>%
      mutate(
        x_norm   = x,
        y_norm   = y,
        dir_norm = if (has_dir) dir else NA_real_,
        o_norm   = if (has_o)   o   else NA_real_
      )
  }
  
  # 2. Trim pre-movement frames and anchor route at t = 0 --------------------
  df <- df %>%
    group_by(across(all_of(group_cols))) %>%
    arrange(time, .by_group = TRUE)
  
  if ("s" %in% names(df) && !is.null(min_start_speed)) {
    df <- df %>%
      mutate(has_started = cumany(!is.na(s) & s >= min_start_speed)) %>%
      filter(has_started) %>%
      select(-has_started)
  }
  
  # time may be POSIXct (game data) or numeric seconds (combine data)
  time_to_secs <- function(t) {
    if (inherits(t, "POSIXt")) as.numeric(difftime(t, first(t), units = "secs"))
    else as.numeric(t - first(t))
  }
  
  df <- df %>%
    mutate(
      t_rel = time_to_secs(time),
      dx = x_norm - first(x_norm),
      dy = y_norm - first(y_norm)
    )
  
  # 3. Optional: mirror so inside breaks always move in -y -------------------
  if (mirror_inside) {
    df <- df %>%
      mutate(
        flip_y   = last(dy) > 0,
        dy       = ifelse(flip_y, -dy, dy),
        dir_norm = ifelse(!is.na(dir_norm) & flip_y, (180 - dir_norm) %% 360, dir_norm),
        o_norm   = ifelse(!is.na(o_norm)   & flip_y, (180 - o_norm)   %% 360, o_norm)
      ) %>%
      select(-flip_y)
  }
  
  # 4. Velocities and standardized plotting coordinates ----------------------
  df <- df %>%
    mutate(
      dt = t_rel - lag(t_rel),
      vx = ifelse(is.na(dt) | dt == 0, 0, (dx - lag(dx)) / dt),
      vy = ifelse(is.na(dt) | dt == 0, 0, (dy - lag(dy)) / dt),
      x_std = anchor_x + dx,
      y_std = anchor_y + dy
    ) %>%
    select(-x_norm, -y_norm, -dt) %>%
    ungroup()
  
  df
}

standardize_game_routes <- function(tracking_df,
                                    group_cols = "route_id",
                                    play_dir_col = NULL,            # NULL = auto-detect
                                    direction_source = c("auto", "column", "infer"),
                                    mirror = TRUE,                  # all inside breaks go -y
                                    min_start_speed = NULL,         # NULL = anchor at snap
                                    anchor_x = 25,
                                    anchor_y = 44,
                                    field_width = 160 / 3) {  # exact: 53 1/3 yd
  
  direction_source <- match.arg(direction_source)
  df <- tracking_df
  center_y <- field_width / 2
  
  need <- c("x", "y", "time", group_cols)
  if (length(setdiff(need, names(df))) > 0) {
    stop("Missing columns: ", paste(setdiff(need, names(df)), collapse = ", "))
  }
  
  # time may be POSIXct or numeric seconds
  time_to_secs <- function(t) {
    if (inherits(t, "POSIXt")) as.numeric(difftime(t, first(t), units = "secs"))
    else as.numeric(t - first(t))
  }
  
  # 1. Work out which way each play is going -------------------------------
  if (is.null(play_dir_col)) {
    cand <- c("play_direction", "playDirection", "play_dir")
    hit  <- cand[cand %in% names(df)]
    play_dir_col <- if (length(hit)) hit[1] else NA_character_
  }
  have_col <- !is.na(play_dir_col)
  if (direction_source == "column" && !have_col) {
    stop("direction_source = 'column' but no play direction column found.")
  }
  
  # inferred: a slant always travels downfield, so net x movement gives direction
  df <- df %>%
    group_by(across(all_of(group_cols))) %>%
    arrange(time, .by_group = TRUE) %>%
    mutate(.left_infer = (last(x) - first(x)) < 0) %>%
    ungroup()
  
  use_col <- FALSE
  if (have_col) {
    df$.left_col <- tolower(trimws(as.character(df[[play_dir_col]]))) == "left"
    chk <- df %>% distinct(across(all_of(group_cols)), .left_col, .left_infer)
    mismatch <- mean(chk$.left_col != chk$.left_infer, na.rm = TRUE)
    message(sprintf("Play direction column '%s' disagrees with inferred direction on %.1f%% of routes.",
                    play_dir_col, 100 * mismatch))
    use_col <- direction_source == "column" ||
      (direction_source == "auto" && mismatch <= 0.05)
    if (!use_col) message("Mismatch is large; using inferred direction instead.")
  } else {
    message("No play direction column found; using inferred direction.")
  }
  
  df$.is_left <- if (use_col) dplyr::coalesce(df$.left_col, df$.left_infer) else df$.left_infer
  
  # 2. Normalize so +x is downfield ----------------------------------------
  has_dir <- "dir" %in% names(df)
  has_o   <- "o"   %in% names(df)
  
  df <- df %>%
    mutate(
      x_norm   = ifelse(.is_left, 120 - x, x),
      y_norm   = ifelse(.is_left, field_width - y, y),
      dir_norm = if (has_dir) ifelse(.is_left, (dir + 180) %% 360, dir) else NA_real_,
      o_norm   = if (has_o)   ifelse(.is_left, (o + 180) %% 360, o)     else NA_real_
    )
  
  # 3. Order, optionally trim, anchor at t = 0 ------------------------------
  df <- df %>%
    group_by(across(all_of(group_cols))) %>%
    arrange(time, .by_group = TRUE)
  
  if (!is.null(min_start_speed) && "s" %in% names(df)) {
    df <- df %>%
      mutate(.started = cumany(!is.na(s) & s >= min_start_speed)) %>%
      filter(.started) %>%
      select(-.started)
  }
  
  df <- df %>%
    mutate(
      t_rel = time_to_secs(time),
      dx    = x_norm - first(x_norm),
      dy    = y_norm - first(y_norm),
      # which side did the receiver line up on? (fallback: net lateral movement)
      .flip = if (abs(first(y_norm) - center_y) > 2) first(y_norm) < center_y else last(dy) > 0
    )
  
  # 4. Mirror so every inside break goes toward -y --------------------------
  if (mirror) {
    df <- df %>%
      mutate(
        dy       = ifelse(.flip, -dy, dy),
        dir_norm = ifelse(!is.na(dir_norm) & .flip, (180 - dir_norm) %% 360, dir_norm),
        o_norm   = ifelse(!is.na(o_norm)   & .flip, (180 - o_norm)   %% 360, o_norm)
      )
  }
  
  # 5. Velocities and plotting coordinates ----------------------------------
  df <- df %>%
    mutate(
      dt    = t_rel - lag(t_rel),
      vx    = ifelse(is.na(dt) | dt == 0, 0, (dx - lag(dx)) / dt),
      vy    = ifelse(is.na(dt) | dt == 0, 0, (dy - lag(dy)) / dt),
      x_std = anchor_x + dx,
      y_std = anchor_y + dy
    ) %>%
    ungroup() %>%
    select(-any_of(c("x_norm", "y_norm", "dt", ".flip", ".is_left",
                     ".left_col", ".left_infer")))
  
  # 6. Sanity check ---------------------------------------------------------
  ends <- df %>%
    group_by(across(all_of(group_cols))) %>%
    summarise(end_dx = last(dx), end_dy = last(dy), .groups = "drop")
  message(sprintf("Sanity check: %.1f%% of routes end downfield (+x)%s.",
                  100 * mean(ends$end_dx > 0),
                  if (mirror) sprintf("; %.1f%% end inside (-y)", 100 * mean(ends$end_dy < 0)) else ""))
  
  df
}
