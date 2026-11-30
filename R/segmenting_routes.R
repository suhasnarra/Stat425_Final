library(dplyr)
library(here)

# Route phase segmentation: label every frame of a route (combine rep or game
# route) as stem / break / exit / extra.
#
#   stem  = release + first acceleration and drive downfield
#   break = deceleration and turn toward the new direction
#   exit  = re-acceleration out of the break toward top speed
#   extra = anything after the route is over (second move, drift, slowing for
#           the ball, running after the catch) -> dropped before modeling
#
# Order of use (scripts/01_build_model_data.R):
#   1. combine_route_windows() / extend_game_window()  -> frames to keep per rep / route
#   2. standardize_combine() / standardize_game_routes() (R/standardizing_data.R)
#                                                       -> +x downfield, inside = -y
#   3. orient_features() -> add_route_features()        -> smoothed kinematics, break toward -y
#   4. learn_family_rules(combine)                      -> noise tolerances learned from the combine
#   5. segment_by_family() / segment_with_side_check()  -> mark_extra() finds the break and
#                                                          where the route ends; segment_routes()
#                                                          places the stem / break / exit cuts
#   6. three_cone_windows() + segment_multi_break()     -> the 3-cone (stem, then break / exit x k)
# Every frame gets exactly one label.

source(here("R", "extract_throw_time.R"))   # trim_pre_snap_stance(), throw detection
source(here("R", "standardizing_data.R"))

CORE_PHASES  <- c("stem", "break", "exit")
PHASE_LEVELS <- c(CORE_PHASES, "extra")   # extra = movement after the route (dropped)

# ---------------------------------------------------------------------------
# 1. Windows that extend past the throw
# ---------------------------------------------------------------------------

#' Game routes from ball_snap through pass_forward + post_secs, stopping early
#' at the first ball-arrival / contact / dead-ball event after the pass.
extend_game_window <- function(merged_routes,
                               post_secs = 1.0,
                               stop_buffer_secs = 0,   # extra time kept after the stop event
                               bad_events = c("fumble", "fumble_offense_recovered", "qb_strip_sack",
                                              "handoff", "lateral", "autoevent_passinterrupted",
                                              "first_contact"),
                               stop_events = c("pass_arrived", "pass_outcome", "pass_tipped",
                                               "dropped_pass", "tackle", "first_contact",
                                               "out_of_bounds", "touchdown",
                                               "autoevent_passinterrupted")) {
  first_time <- function(t) if (length(t)) min(t) else t[NA_integer_]
  bad_pat  <- paste(bad_events, collapse = "|")
  stop_pat <- paste(stop_events, collapse = "|")

  bounds <- merged_routes %>%
    group_by(route_id) %>%
    summarise(
      snap_time = first_time(time[which(event == "ball_snap")]),
      pass_time = first_time(time[which(event == "pass_forward" & time > snap_time)]),
      stop_time = first_time(time[which(grepl(stop_pat, event) & time > pass_time)]),
      bad       = any(grepl(bad_pat, event[which(time > snap_time & time < pass_time)])),
      play_action = any(grepl("play_action|playaction", event[which(time > snap_time & time < pass_time)])),
      .groups = "drop"
    )

  n_all     <- nrow(bounds)
  no_pass   <- sum(is.na(bounds$snap_time) | is.na(bounds$pass_time))
  bounds    <- bounds %>% filter(!is.na(snap_time), !is.na(pass_time))
  n_bad     <- sum(bounds$bad)
  bounds    <- bounds %>%
    filter(!bad) %>%
    mutate(end_time = pmin(pass_time + post_secs,
                           coalesce(stop_time + stop_buffer_secs, pass_time + post_secs)))

  message(sprintf("Game window: %d routes in; %d dropped (no snap -> pass_forward), %d dropped (bad event); %d kept. %.0f%% stopped early by a ball/contact event.",
                  n_all, no_pass, n_bad, nrow(bounds),
                  100 * mean(!is.na(bounds$stop_time) & bounds$stop_time < bounds$pass_time + post_secs)))

  merged_routes %>%
    inner_join(bounds %>% select(route_id, snap_time, pass_time, end_time, play_action),
               by = "route_id") %>%
    filter(time >= snap_time, time <= end_time) %>%
    mutate(pre_throw = time <= pass_time) %>%
    select(-end_time)
}

# ---------------------------------------------------------------------------
# 2. Kinematic features (computed from standardized dx / dy, not raw `dir`)
# ---------------------------------------------------------------------------

roll_mean <- function(x, k = 3) {
  if (length(x) < 2) return(x)
  zoo::rollapply(x, width = k, FUN = mean, partial = TRUE, align = "center", na.rm = TRUE)
}

# central difference (one-sided at the ends)
cdiff <- function(x, t) {
  n <- length(x)
  if (n < 2) return(rep(0, n))
  i_lo <- c(1, seq_len(n - 2), n - 1)
  i_hi <- c(2, seq_len(n - 2) + 2, n)
  (x[i_hi] - x[i_lo]) / (t[i_hi] - t[i_lo])
}

#' Add smoothed speed, tangential/normal accel, heading, turn rate, path distance
#'
#' Needs standardized columns dx, dy, t_rel (and `s` if present).
#' heading is in degrees, 0 = straight downfield. Routes must be mirrored so
#' the break goes toward -y (mirror_inside = TRUE / standardize_game_routes()),
#' which `a_in` relies on; heading_rel / turn_rate / a_norm are unsigned.
add_route_features <- function(df, group_cols = NULL,
                               smooth_k = 3,
                               min_heading_speed = 1.0,   # heading undefined below this (yd/s)
                               stem_ref_dist = c(1, 4),   # yards used for stem direction
                               turn_back = FALSE) {       # TRUE: hitch-type routes (see below)
  group_cols <- group_cols %||% intersect(c("event_id", "route_id"), names(df))[1]
  has_s <- "s" %in% names(df)
  # Heading is unwrapped frame to frame. A receiver who plants and comes back
  # reverses direction (~180 deg) while nearly stopped, and the unwrap has to
  # guess which way he rotated. For turn-back routes (in the break-side frame,
  # break toward -y) heading is instead read on a fixed range (-270, 90]: a
  # turn-back is always a rotation toward the break side, which is the only
  # physically possible one for a route that breaks to that side.
  # Hitches never legitimately turn > 90 deg toward the non-break side.
  unwrap <- if (turn_back) {
    function(h) ifelse(h > 90, h - 360, h)
  } else {
    function(h) h[1] + c(0, cumsum(((diff(h) + 180) %% 360) - 180))
  }

  df %>%
    group_by(across(all_of(group_cols))) %>%
    arrange(t_rel, .by_group = TRUE) %>%
    mutate(
      dx_s   = roll_mean(dx, smooth_k),
      dy_s   = roll_mean(dy, smooth_k),
      vx_s   = cdiff(dx_s, t_rel),
      vy_s   = cdiff(dy_s, t_rel),
      s_raw  = if (has_s) s else sqrt(vx_s^2 + vy_s^2),
      s_smooth = roll_mean(s_raw, smooth_k),
      s_norm = s_smooth / max(s_smooth, na.rm = TRUE),
      a_tan  = roll_mean(cdiff(s_smooth, t_rel), smooth_k),
      dist   = c(0, cumsum(sqrt(diff(dx_s)^2 + diff(dy_s)^2))),
      # heading: mask slow frames, fill, then unwrap so it is continuous
      .h_raw = ifelse(s_smooth >= min_heading_speed, atan2(vy_s, vx_s) * 180 / pi, NA_real_),
      .h_fill = zoo::na.locf(zoo::na.locf(.h_raw, na.rm = FALSE), fromLast = TRUE, na.rm = FALSE),
      .h_fill = coalesce(.h_fill, 0),
      heading = unwrap(.h_fill),
      heading = roll_mean(heading, smooth_k),
      .stem_ref = {
        ref <- heading[dist >= stem_ref_dist[1] & dist <= stem_ref_dist[2]]
        if (length(ref)) median(ref) else heading[1]
      },
      heading_rel = abs(heading - .stem_ref),
      .dh  = ifelse(s_smooth >= min_heading_speed, roll_mean(cdiff(heading, t_rel), smooth_k), 0),
      turn_rate = abs(.dh),
      # normal (centripetal) acceleration = how hard the player is cutting.
      # Unlike raw turn rate it ignores heading wobble at low speed.
      a_norm = s_smooth * turn_rate * pi / 180,
      # same, counting only turns toward the inside (-y after mirroring), so
      # outside release jabs / counter moves don't look like the break
      a_in = s_smooth * pmax(-.dh, 0) * pi / 180,
      t_norm = t_rel / max(t_rel)
    ) %>%
    ungroup() %>%
    select(-starts_with("."))
}

#' Which way a turn-back route (hitch / curl / comeback) breaks, measured from
#' its own path in the standardized frame (inside = -y).
#' From the deepest point reached before `max_t` (throw + a little), take the
#' lateral movement over the next `look_secs`: toward -y = inside (curl-type),
#' toward +y = outside (comeback-type). Movements under `min_lat` yards are
#' unclear and default to inside, flagged by break_dir_clear = FALSE.
turn_back_side <- function(df, group_cols = NULL, look_secs = 0.8, min_lat = 0.3,
                           max_t_col = NULL) {
  group_cols <- group_cols %||% intersect(c("event_id", "route_id"), names(df))[1]
  df %>%
    group_by(across(all_of(group_cols))) %>%
    arrange(t_rel, .by_group = TRUE) %>%
    summarise(
      .lat = {
        ok <- if (!is.null(max_t_col)) t_rel <= first(.data[[max_t_col]]) else rep(TRUE, n())
        ok[is.na(ok)] <- TRUE
        i <- which.max(ifelse(ok, dx, -Inf))
        j <- which(t_rel >= t_rel[i] + look_secs)[1]
        if (is.na(j)) j <- n()
        dy[j] - dy[i]
      },
      .groups = "drop") %>%
    mutate(break_dir = ifelse(.lat > 0 & abs(.lat) >= min_lat, "outside", "inside"),
           break_dir_clear = abs(.lat) >= min_lat,
           break_lat_yds = .lat) %>%
    select(-.lat)
}

# ---------------------------------------------------------------------------
# 3. Break apex
# ---------------------------------------------------------------------------

#' Index of the main break apex: the FIRST strong peak of inside cutting
#' intensity (a_in, >= first_peak_frac of the route max) once the receiver is
#' `min_dist` yards into the route (and, optionally, before `max_t`).
#' Taking the first strong peak, not the global max, ignores later cuts made
#' while adjusting to the ball or turning upfield after the catch.
find_break_apex <- function(a_in, dist, t = NULL, min_dist = 2, max_t = Inf,
                            first_peak_frac = 0.6) {
  ok <- dist > min_dist
  if (!is.null(t)) ok <- ok & t <= max_t
  if (!any(ok & a_in > 0)) return(NA_integer_)
  v <- ifelse(ok, a_in, -Inf)
  n <- length(v)
  is_peak <- v >= c(-Inf, v[-n]) & v >= c(v[-1], -Inf) & v >= first_peak_frac * max(v)
  which(is_peak)[1]
}

# ---------------------------------------------------------------------------
# 4. Segmentation formula: returns cut points (c1, c2) for one route
#    stem = 1..c1, break = (c1+1)..c2, exit = (c2+1)..n
# ---------------------------------------------------------------------------

#' Formula: decel / cut onset -> apex of cut -> cut settled + accelerating
#'
#' The cut is measured by inside normal acceleration a_in (speed x inside turn rate).
#' Physics: stem = initial acceleration and drive forward; break = deceleration
#' and turning; exit = acceleration after the turn.
#'   cutting     = a_in >= turn_frac x apex AND inside turn rate > w_settle
#'   break start = the receiver starts cutting inside
#'                 or starts slowing down (speed peak / a_tan < 0), but not
#'                 while still heading outside_tol outside of downfield
#'   exit start  = no longer cutting AND a_tan > 0
#' Thresholds are relative to each route's own peak cut, because rounded
#' combine slants cut far more gently than sharp game breaks.
cuts_formula <- function(d, apex = NULL, turn_frac = 0.5, min_dist = 2, peak_frac = 0.9,
                         decel_frames = 2, outside_tol = 15, min_heading_speed = 1,
                         w_settle = 0) {
  s <- d$s_smooth; tr <- d$a_in; a <- d$a_tan; n <- length(s)
  if (is.null(apex) || is.na(apex)) apex <- find_break_apex(tr, d$dist, min_dist = min_dist)
  if (is.na(apex) || apex < 3 || apex > n - 2) return(c(NA, NA))
  thr <- turn_frac * tr[apex]
  # "cutting" = a_in above turn_frac of the apex AND actually turning faster
  # than straight-line noise (w_settle, learned from combine exits). Without
  # the second part a gently curving route never leaves the break.
  w <- inside_turn_rate(d, min_heading_speed)
  cutting <- tr >= thr & w > w_settle

  # cut onset: start of the contiguous run of strong cutting ending at the apex
  low_before <- which(!cutting[1:apex])
  turn_on <- if (length(low_before)) max(low_before) + 1 else 2

  # decel onset: the receiver actually slows down. Last significant speed
  # peak before the apex, or a_tan < 0 for `decel_frames` frames in a row
  # after the stem's acceleration peak.
  pre <- 2:(apex - 1)
  loc_max <- pre[s[pre] >= s[pre - 1] & s[pre] >= s[pre + 1] &
                   s[pre] >= peak_frac * max(s[1:apex]) & d$dist[pre] > min_dist]
  a_peak_i <- which.max(a[1:apex])
  neg <- a[1:apex] < 0 & seq_len(apex) > a_peak_i & d$dist[1:apex] > min_dist
  run <- stats::filter(as.numeric(neg), rep(1, decel_frames), sides = 1)   # run[i] = neg[i-k+1..i]
  slow <- which(run >= decel_frames)
  decel_on <- min(c(if (length(loc_max)) max(loc_max) + 1, if (length(slow)) slow[1] - decel_frames + 1, Inf))

  # a lateral / outside release step and the turn back upfield are stem
  gate <- last_outside_frame(d$heading, s, apex, outside_tol, min_heading_speed) + 1

  c1 <- max(min(turn_on, decel_on), gate) - 1

  # break ends once the cut has settled AND the receiver is re-accelerating
  post <- (apex + 1):n
  done <- post[!cutting[post] & a[post] > 0]
  c2 <- if (length(done)) done[1] - 1 else apex - 1 + which.min(s[apex:n])
  c1 <- max(1, min(c1, apex - 1))
  c(c1, min(max(c2, c1 + 1), n - 1))
}
# ---------------------------------------------------------------------------
# 5. Apply the formula to every route, then finalize labels
# ---------------------------------------------------------------------------

#' Segment all routes. Every returned frame has exactly one phase.
#'
#' Needs mark_extra() output. The formula (cuts_formula()) finds stem / break /
#' exit in the frames up to the exit limit (drift / slowing / window end); the
#' break must contain the accepted break apex from mark_extra(). The exit is the
#' post-turn acceleration: it ends when a_tan falls below
#' rules$accel_end_frac of its peak (at least rules$min_exit_frames from the
#' exit start). Frames after it are "extra"; in_core, extra_reason and
#' core_end_t are updated to match. Routes that can't be segmented are dropped
#' and listed in attr(result, "failed").
segment_routes <- function(feat, group_cols = NULL, rules = default_phase_rules()) {
  group_cols <- group_cols %||% intersect(c("event_id", "route_id"), names(feat))[1]
  stopifnot(c("in_core", "break_apex_t", "exit_limit_t") %in% names(feat))

  feat <- feat %>% arrange(across(all_of(group_cols)), t_rel)
  cut_fun <- function(d, apex) cuts_formula(d, apex = apex, outside_tol = rules$outside_tol,
                                            min_heading_speed = rules$min_heading_speed,
                                            w_settle = rules$w_settle)

  out <- feat %>%
    group_by(across(all_of(group_cols))) %>%
    group_modify(function(d, key) {
      i <- seq_len(nrow(d))
      # routes without an observed exit / break: use mark_extra's boundaries
      if (d$break_type[1] %in% c("no exit", "none")) {
        on <- if (is.na(d$ref_break_start_t[1])) Inf else d$ref_break_start_t[1]
        return(d %>% mutate(phase = ifelse(t_rel < on - 1e-6, "stem", "break")))
      }
      # deceleration-only break: no cut apex for the formula to work from, so
      # use mark_extra's boundaries (decel onset -> re-acceleration -> exit end)
      if (d$break_type[1] == "decel") {
        on <- d$ref_break_start_t[1]
        ex <- coalesce(d$ref_exit_start_t[1], Inf)
        ce <- coalesce(d$core_end_t[1], Inf)
        return(d %>% mutate(phase = case_when(t_rel > ce + 1e-6 ~ "extra",
                                              t_rel < on - 1e-6 ~ "stem",
                                              t_rel < ex - 1e-6 ~ "break",
                                              TRUE ~ "exit")))
      }
      # the slant can run up to the exit limit (last frame before a drift /
      # slowing, or the window end); the exit end is set from the formula's
      # own exit start
      lim <- sum(d$t_rel <= d$exit_limit_t[1] + 1e-6)
      core <- d[seq_len(lim), , drop = FALSE]
      n <- nrow(core)
      apex <- which.min(abs(core$t_rel - core$break_apex_t[1]))
      cuts <- if (n >= 7) cut_fun(core, apex) else c(NA, NA)
      if (anyNA(cuts)) return(d %>% mutate(phase = NA_character_))
      c1 <- cuts[1]; c2 <- min(max(cuts[2], c1 + 1), n - 1)
      end <- exit_end_index(core$a_tan, c2 + 1, n, rules$accel_end_frac, rules$min_exit_frames)
      d %>% mutate(in_core = i <= end,
                   extra_reason = if (end >= nrow(d)) NA_character_
                                  else if (end < n) "acceleration ended" else limit_reason[1],
                   core_end_t = t_rel[end],
                   phase = case_when(!in_core ~ "extra",
                                     i <= c1  ~ "stem",
                                     i <= c2  ~ "break",
                                     TRUE     ~ "exit"))
    }) %>%
    ungroup() %>%
    mutate(phase = factor(phase, levels = PHASE_LEVELS), method = "formula")

  # validate: every frame labeled and phases in order (stem -> break -> exit
  # -> extra). A phase may be missing (no exit observed, no break at all).
  # Routes with a break must have a stem before it.
  check <- out %>%
    group_by(across(all_of(group_cols))) %>%
    summarise(ok = !any(is.na(phase)) &&
                !is.unsorted(as.integer(phase)) &&
                "stem" %in% phase,
              .groups = "drop")
  failed <- check %>% filter(!ok) %>% pull(1)
  out <- out %>% filter(!.data[[group_cols]] %in% failed)

  stopifnot(!any(is.na(out$phase)))
  message(sprintf("[formula] %d routes segmented, %d failed and dropped; %d frames labeled (%.0f%% extra).",
                  nrow(check) - length(failed), length(failed), nrow(out),
                  100 * mean(out$phase == "extra")))
  attr(out, "failed") <- failed
  out
}

# ---------------------------------------------------------------------------
# 6. The slant core: where does the slant end? (everything after = "extra")
#
#    default_phase_rules() -> starting values
#    learn_phase_rules()   -> noise / tolerance levels measured on the combine
#    mark_extra()          -> per route: accepted break, exit, extra frames
#
#    The combine only sets how much wobble counts as noise (turn rate while
#    "straight", heading drift, speed dips during an exit) and a small floor
#    that separates a real break from a jab. It does NOT set break angle,
#    distances, durations or overall route shape.
# ---------------------------------------------------------------------------

default_phase_rules <- function() {
  list(
    min_dist        = 2,     # yd: cuts closer to the line than this are release footwork
    cand_frac       = 0.3,   # candidate cut = local a_in peak >= this x the route's max
    turn_frac       = 0.4,   # a cut starts where a_in climbs above this x its own peak
    settle_secs     = 0.3,   # heading must stay steady this long to count as "settled"
    ref_secs        = 0.3,   # frames used for the before / after headings
    w_settle        = 25,    # deg/s: turn rate below this = going straight (learned)
    head_tol        = 15,    # deg: exit drift allowed before it is extra (learned)
    slow_frac       = 0.85,  # exit speed may dip to this x its running peak (learned)
    min_turn        = 10,    # deg: smallest turn that counts as the break (learned floor)
    accel_end_frac  = 0.25,  # exit ends once a_tan falls below this x its peak exit acceleration
    min_exit_frames = 5,     # ...but lasts at least this many frames (from its start) when the data allows
    outside_tol     = 15,    # deg: no break while still heading this far outside of downfield
    release_min_heading = 38,# deg: off the line already this far inside = break was at the release (learned)
    min_heading_speed = 1,   # yd/s: heading is noise below this
    release_rule    = TRUE,  # break-at-the-line rules (straight-across / quick slant); slant only
    outside_gate    = TRUE,  # no break while heading > outside_tol away from the break side
    one_sided_settle = FALSE,# TRUE (turn-back routes): the break is over once turning TOWARD the
                             # break side stops; curling back the other way is exit drift, not break
    decel_fallback  = FALSE, # TRUE (out / in / hitch): no cut but a real slowdown = break started
    decel_frac      = 0.7    # ... "real" = speed falls below this x the stem's top speed
  )
}

# inside turn rate (deg/s, + = turning inside), zero while slow
inside_turn_rate <- function(d, min_heading_speed = 1) {
  ifelse(d$s_smooth >= min_heading_speed, roll_mean(cdiff(-d$heading, d$t_rel), 3), 0)
}

#' Last frame before `p` where the receiver is still heading more than `tol`
#' degrees outside of straight downfield (a lateral / outside release step),
#' or 0. The break can't start before the receiver has come back upfield.
last_outside_frame <- function(heading, s, p, tol = 15, min_heading_speed = 1) {
  i <- which(seq_along(heading) < p & heading > tol & s >= min_heading_speed)
  if (length(i)) max(i) else 0L
}

#' Last exit frame: the exit is the post-turn acceleration, so it ends when
#' a_tan falls below accel_end_frac of its peak over [from, lim], but lasts
#' at least min_exit_frames (counted from `from`) unless `lim` comes first.
exit_end_index <- function(a_tan, from, lim, accel_end_frac = 0.25, min_exit_frames = 5) {
  if (from > lim) return(lim)
  seg <- from:lim
  ap  <- which.max(a_tan[seg])
  end <- if (a_tan[seg][ap] <= 0) from else {
    j <- which(seq_along(seg) > ap & a_tan[seg] < accel_end_frac * a_tan[seg][ap])[1]
    if (is.na(j)) lim else seg[j] - 1L
  }
  min(lim, max(end, from + min_exit_frames - 1L))
}

#' Find one route's break and where its slant ends.
#'
#' Candidate cuts are local peaks of inside cutting (a_in). In time order, a
#' candidate is accepted as THE break only if an exit follows it:
#'   * the turn settles (turn rate < w_settle for settle_secs), and
#'   * the settled heading is turned inside from the heading before the cut by
#'     at least min_turn.
#' A candidate that settles without really changing direction (a jab /
#' hesitation that snaps back upfield) is not the break: its frames stay labeled stem.
#'
#' After an accepted break, the exit (post-turn acceleration) runs until the first of
#'   * a second turn / drift: heading leaves the exit direction by > head_tol,
#'   * slowing: speed drops below slow_frac x its running peak,
#'   * acceleration ended: a_tan falls below accel_end_frac of its exit peak
#'     (at least min_exit_frames), or the window ends.
#' Frames after that are extra. The last frame before a drift / slowing is
#' returned as exit_limit; segment_routes() recomputes the exit end from the
#' formula's own exit start within that limit.
#' A cut can't start while the receiver is still heading more than outside_tol
#' outside of downfield: a lateral release and the turn back upfield are stem.
#'
#' Quick slants that angle inside right off the line have their cut in the
#' release (before min_dist), so the break is the first steps
#' (break_type = "release") when either
#'   * the receiver comes off the line already >= release_min_heading inside
#'     (straight across the field), holds it for a real exit, and any later
#'     cut is a separate turn that starts after the throw, or
#'   * no later cut qualifies and the route settles >= min_turn inside.
#'
#' If the ball arrives while the receiver is still turning (no settle), the
#' break ends where a_in falls back below turn_frac of its peak, the rest is
#' the exit, and exit_settled = FALSE (break_type = "unsettled"). If it is
#' still cutting at the window end there is no exit (break_type = "no exit":
#' stem + break only); with no qualifying cut at all the route is all stem
#' (break_type = "none"). Not every route has every phase.
#'
#' Indices are rows of `d` (sorted by t_rel).
find_slant_core <- function(d, rules = default_phase_rules()) {
  r <- rules
  n <- nrow(d); s <- d$s_smooth; a <- d$a_in; dist <- d$dist
  h <- -d$heading                                    # + = inside
  w <- inside_turn_rate(d, r$min_heading_speed)
  dt <- median(diff(d$t_rel)); fr <- function(sec) max(1L, as.integer(round(sec / dt)))
  kh <- fr(r$settle_secs)

  result <- function(...) modifyList(list(
    status = NA_character_, apex = NA_integer_, turn_on = NA_integer_, turn_end = NA_integer_,
    core_end = NA_integer_, exit_limit = NA_integer_, limit_reason = NA_character_,
    exit_settled = NA, extra_reason = NA_character_,
    turn_deg = NA_real_, break_type = NA_character_, rejected = integer(0)), list(...))
  if (n < 8) return(result(status = "too few frames"))

  onset <- function(p) {
    lo <- which(a[seq_len(p)] < r$turn_frac * a[p])
    on <- if (length(lo)) max(lo) + 1L else 1L
    # a lateral / outside release step and the turn back upfield are stem
    max(on, last_outside_frame(d$heading, s, p, r$outside_tol, r$min_heading_speed) + 1L)
  }
  pre_heading <- function(on) {
    i <- max(1, on - fr(r$ref_secs)):max(1, on - 1)
    i <- i[s[i] >= r$min_heading_speed]
    median(h[if (length(i)) i else max(1, on - 1)])
  }
  settled_from <- function(i) {          # first j >= i with |w| < w_settle for kh frames
    if (i > n) return(NA_integer_)
    for (j in i:n) {
      jj <- j:min(n, j + kh - 1)
      if (length(jj) < min(kh, 2)) return(NA_integer_)
      ok <- if (isTRUE(r$one_sided_settle)) w[jj] <= r$w_settle else abs(w[jj]) <= r$w_settle
      if (all(ok)) return(j)
    }
    NA_integer_
  }

  # exit + extra after a break that settles at frame st with exit heading ref
  finish <- function(p, on, st, ref, turn, type, rejected) {
    en <- st - 1L
    post <- st:n
    bad_h <- abs(h[post] - ref) > r$head_tol
    bad_s <- s[post] < r$slow_frac * cummax(s[post])
    viol  <- which(bad_h | bad_s)[1]
    lim   <- if (is.na(viol)) n else max(st, st + viol - 2L)   # last frame before the violation
    lim_why <- if (is.na(viol)) NA_character_ else if (bad_h[viol]) "second turn / drift" else "slowing"
    core_end <- exit_end_index(d$a_tan, st, lim, r$accel_end_frac, r$min_exit_frames)
    why <- if (core_end >= n) NA_character_ else if (core_end < lim) "acceleration ended" else lim_why
    result(status = "ok", apex = p, turn_on = on, turn_end = en, core_end = core_end,
           exit_limit = lim, limit_reason = lim_why,
           exit_settled = TRUE, extra_reason = why, turn_deg = turn, break_type = type,
           rejected = rejected)
  }

  # quick slant: the receiver angles inside off the line, so the cut is in the
  # release (before min_dist). Stem = frames before reaching heading speed,
  # break = the first steps until the heading settles; it must still be turned
  # inside from straight downfield (heading 0) by at least min_turn.
  # The break = the first steps, until inside turning drops to straight-line
  # noise (turning back outside / upfield later is left to the drift rule).
  release_break <- function(rejected, min_heading) {
    on <- max(3L, which(s >= r$min_heading_speed)[1], na.rm = TRUE)
    if (on + 3L > n) return(NULL)
    st <- which(seq_len(n) >= on + 2L & w <= r$w_settle)[1]
    if (is.na(st) || st > n - 2L) return(NULL)
    ref <- median(h[st:min(n, st + kh - 1)])
    if (ref < min_heading) return(NULL)       # h = 0 is straight downfield
    p <- on - 1L + which.max(a[on:st])
    finish(p, on, st, ref, ref, "release", rejected)
  }

  # Deceleration-only break (out / in / hitch; not slant): no cut toward the
  # break side was accepted, but after the stem's top speed the receiver
  # slows below decel_frac x that peak. The break starts at the deceleration
  # onset. If he re-accelerates out of the slowdown on a settled heading, that
  # is the exit; otherwise the break runs to the window end (no exit).
  decel_break <- function(rejected) {
    okp <- which(dist > r$min_dist)
    if (length(okp) < 3) return(NULL)
    pk <- okp[which.max(s[okp])]
    if (pk >= n - 2L) return(NULL)
    tr <- pk + which.min(s[(pk + 1):n])
    if (s[tr] > r$decel_frac * s[pk]) return(NULL)
    on <- pk + 1L
    st <- if (tr < n - 2L) which(seq_len(n) > tr & d$a_tan > 0 & abs(w) <= r$w_settle)[1] else NA_integer_
    if (is.na(st) || st > n - 2L) {
      return(result(status = "ok", apex = tr, turn_on = on, turn_end = n, core_end = n, exit_limit = n,
                    turn_deg = h[n] - pre_heading(on), break_type = "decel", rejected = rejected))
    }
    ref <- median(h[st:min(n, st + kh - 1)])
    out <- finish(tr, on, st, ref, ref - pre_heading(on), "decel", rejected)
    out
  }

  ok <- dist > r$min_dist
  v <- ifelse(ok, a, -Inf)
  pk <- if (any(ok & a > 0)) which(v >= c(-Inf, v[-n]) & v >= c(v[-1], -Inf) & v >= r$cand_frac * max(v) & v > 0) else integer(0)

  # Straight-across slants: the receiver comes off the line already heading at
  # least release_min_heading inside (as far as the smallest combine break)
  # and holds that line until any later cut -> the cut was at the line and
  # the run across is the exit; later cuts (catch, spin, turn upfield) are extra.
  use_release <- isTRUE(r$release_rule %||% TRUE)
  if (!isTRUE(r$outside_gate %||% TRUE)) r$outside_tol <- Inf
  rb <- if (use_release) release_break(integer(0), r$release_min_heading) else NULL
  if (!is.null(rb)) {
    held  <- rb$exit_limit - rb$turn_end >= r$min_exit_frames    # a real exit along the inside line
    later <- pk[pk > rb$turn_end]
    # a later cut whose turn reaches back into the release turn is the same
    # (rounded) break -> handled by the candidate loop below
    # the release turn itself has no cut after min_dist, and any later cut
    # starts after the throw (ball adjustment / after the catch, not the route)
    thrown <- if ("pre_throw" %in% names(d)) !d$pre_throw else rep(FALSE, n)
    separate <- !any(pk <= rb$turn_end) &&
      (!length(later) || (onset(later[1]) > rb$turn_end + 1L && thrown[onset(later[1])]))
    if (held && separate) return(rb)
  }

  rejected <- integer(0); covered <- 0L; unsettled <- NA_integer_
  for (p in pk) {
    if (p <= covered) next                            # same turn as an earlier candidate
    if (d$heading[p] > r$outside_tol) {
      # peak cut while still heading outside: the turn back upfield is stem.
      # If the same turn carries on inside past the downfield line, the break
      # is that part (apex = strongest cut after crossing the line).
      g <- which(seq_len(n) > p & d$heading <= r$outside_tol)[1]
      if (is.na(g) || a[g] <= 0) next
      stop_i <- which(seq_len(n) >= g & a <= 0)[1]
      run <- g:(if (is.na(stop_i)) n else stop_i - 1L)
      p <- run[which.max(a[run])]
      if (p <= covered || dist[p] <= r$min_dist) next
    }
    on <- onset(p)
    st <- settled_from(p + 1L)
    if (is.na(st)) { unsettled <- p; break }          # still turning when the window ends
    ref  <- median(h[st:min(n, st + kh - 1)])
    turn <- ref - pre_heading(on)
    if (turn < r$min_turn) {                          # jab / hesitation -> its frames stay stem
      rejected <- c(rejected, p); covered <- st + kh - 1L; next
    }
    return(finish(p, on, st, ref, turn, "cut", rejected))
  }

  # no cut after min_dist with an exit: was the break in the release?
  if (is.na(unsettled)) {
    rb <- if (use_release) release_break(rejected, r$min_turn) else NULL
    if (!is.null(rb)) return(rb)
    # no turn yet, but a real deceleration: the break has started (break =
    # deceleration + turning; the window ended before the turn)
    db <- if (isTRUE(r$decel_fallback)) decel_break(rejected) else NULL
    if (!is.null(db)) return(db)
    # no break at all: the whole route is stem
    return(result(status = "ok", core_end = n, exit_limit = n, break_type = "none", rejected = rejected))
  }

  # the ball arrived mid-turn (no settle): use the cut's own a_in decay
  p <- unsettled; on <- onset(p)
  hi <- which(a[p:n] < r$turn_frac * a[p])
  en <- if (length(hi)) p + hi[1] - 2L else n
  if (en > n - 2L) {                                # still cutting at the window end: no exit
    return(result(status = "ok", apex = p, turn_on = on, turn_end = n, core_end = n, exit_limit = n,
                  turn_deg = h[n] - pre_heading(on), break_type = "no exit", rejected = rejected))
  }
  result(status = "ok", apex = p, turn_on = on, turn_end = en, core_end = n, exit_limit = n,
         exit_settled = FALSE, turn_deg = h[n] - pre_heading(on), break_type = "unsettled",
         rejected = rejected)
}

#' Measure combine noise / tolerance levels and turn them into rules.
#'
#' Each combine rep's break is taken from its strongest early cut and its own
#' a_in decay (independent of the settle rule being learned). Over the first
#' `exit_secs` of each rep's exit:
#'   w_settle  = 95th pct of the max |turn rate| + w_margin
#'   head_tol  = 99th pct of the heading drift   + head_margin
#'   slow_frac = 1st pct of speed / running peak  - slow_margin
#'   min_turn  = turn_floor_frac x 1st pct of combine break turns
#' Returns the rules, with the per-rep measurements in attr(, "evidence")
#' and a summary table in attr(, "table").
learn_phase_rules <- function(combine_feat, base = default_phase_rules(),
                              exit_secs = 0.5, w_margin = 5, head_margin = 10,
                              slow_margin = 0.1, turn_floor_frac = 0.3) {
  r <- base
  ev <- combine_feat %>%
    group_by(event_id) %>% arrange(t_rel, .by_group = TRUE) %>%
    group_modify(function(d, key) {
      n <- nrow(d); a <- d$a_in; s <- d$s_smooth; h <- -d$heading
      w <- inside_turn_rate(d, r$min_heading_speed)
      p <- find_break_apex(a, d$dist, min_dist = r$min_dist)
      if (is.na(p)) return(tibble())
      lo <- which(a[seq_len(p)] < r$turn_frac * a[p]); on <- if (length(lo)) max(lo) + 1 else 1
      hi <- which(a[p:n] < r$turn_frac * a[p]); en <- if (length(hi)) p + hi[1] - 2 else n
      ex <- (en + 1):min(n, en + round(exit_secs / 0.1))
      if (en >= n - 2) return(tibble())
      ref <- median(h[ex[1:min(3, length(ex))]])
      pre <- max(1, on - 3):max(1, on - 1)
      tibble(exit_max_turn_rate = max(abs(w[ex])),
             exit_heading_drift = max(abs(h[ex] - ref)),
             exit_speed_ratio   = min(s[ex] / cummax(s[ex])),
             break_turn         = ref - median(h[pre]),
             exit_accel_secs = (exit_end_index(d$a_tan, en + 1, n, r$accel_end_frac, 1) - en) * 0.1)
    }) %>% ungroup()

  q <- function(x, p) unname(quantile(x, p, na.rm = TRUE))
  r$w_settle  <- q(ev$exit_max_turn_rate, 0.95) + w_margin
  r$head_tol  <- q(ev$exit_heading_drift, 0.99) + head_margin
  r$slow_frac <- q(ev$exit_speed_ratio, 0.01) - slow_margin
  r$min_turn  <- turn_floor_frac * q(ev$break_turn, 0.01)
  r$release_min_heading <- q(ev$break_turn, 0.01)

  tab <- tibble(
    rule = c("w_settle (deg/s)", "head_tol (deg)", "slow_frac", "min_turn (deg)", "release_min_heading (deg)"),
    combine_measure = c("max |turn rate| in first 0.5 s of exit",
                        "heading drift in first 0.5 s of exit",
                        "speed / running peak in first 0.5 s of exit",
                        "break turn", "break turn"),
    combine_value = c(q(ev$exit_max_turn_rate, 0.95), q(ev$exit_heading_drift, 0.99),
                      q(ev$exit_speed_ratio, 0.01), q(ev$break_turn, 0.01), q(ev$break_turn, 0.01)),
    percentile = c("95th", "99th", "1st", "1st", "1st"),
    adjustment = c(sprintf("+ %g", w_margin), sprintf("+ %g", head_margin),
                   sprintf("- %g", slow_margin), sprintf("x %g", turn_floor_frac), "none"),
    rule_value = c(r$w_settle, r$head_tol, r$slow_frac, r$min_turn, r$release_min_heading))

  message(sprintf("Learned from %d combine reps: w_settle %.1f deg/s, head_tol %.1f deg, slow_frac %.2f, min_turn %.1f deg.",
                  nrow(ev), r$w_settle, r$head_tol, r$slow_frac, r$min_turn))
  attr(r, "evidence") <- ev
  attr(r, "table") <- tab
  r
}

#' Mark the slant core of every route; frames after it are extra.
#'
#' Adds per frame: in_core, stem_jab (an inside cut with no exit after it, so it stays in the stem),
#' and per route: break_apex_t, ref_break_start_t, ref_exit_start_t,
#' core_end_t, exit_limit_t (last frame before a drift / slowing), exit_settled, break_type (cut / release / unsettled / no exit / none),
#' extra_reason, n_stem_jabs, break_turn_deg.
#' heading_rel is re-referenced to the stem direction just before the
#' accepted break, so an early jab doesn't skew it.
#' Only routes too short to measure (< 8 frames) are removed; they are
#' listed in attr(result, "failed").
mark_extra <- function(feat, rules = default_phase_rules(), group_cols = NULL) {
  group_cols <- group_cols %||% intersect(c("event_id", "route_id"), names(feat))[1]

  out <- feat %>%
    group_by(across(all_of(group_cols))) %>%
    arrange(t_rel, .by_group = TRUE) %>%
    group_modify(function(d, key) {
      fc <- find_slant_core(d, rules)
      i <- seq_len(nrow(d))
      tt <- function(k) if (is.na(k)) NA_real_ else d$t_rel[k]
      stem_ref <- if (is.na(fc$turn_on)) NA_real_ else {
        j <- i[i < fc$turn_on & d$s_smooth >= rules$min_heading_speed]
        j <- tail(j, round(rules$ref_secs / 0.1) * 2)
        if (length(j)) median(d$heading[j]) else d$heading[max(1, fc$turn_on - 1)]
      }
      d %>% mutate(
        core_status = fc$status,
        in_core = !is.na(fc$core_end) & i <= coalesce(fc$core_end, 0L),
        stem_jab = i %in% fc$rejected & i < coalesce(fc$turn_on, Inf),
        heading_rel = if (is.na(stem_ref)) heading_rel else abs(heading - stem_ref),
        break_apex_t = tt(fc$apex),
        ref_break_start_t = tt(fc$turn_on),
        ref_exit_start_t = tt(fc$turn_end + 1L),
        core_end_t = tt(fc$core_end),
        exit_limit_t = tt(fc$exit_limit),
        limit_reason = fc$limit_reason,
        exit_settled = fc$exit_settled,
        break_type = fc$break_type,
        extra_reason = fc$extra_reason,
        n_stem_jabs = sum(fc$rejected < coalesce(fc$turn_on, Inf)),
        break_turn_deg = fc$turn_deg)
    }) %>% ungroup()

  routes <- out %>% group_by(across(all_of(group_cols))) %>%
    summarise(core_status = first(core_status), n_frames = n(),
              pct_extra = 100 * mean(!in_core), .groups = "drop")
  failed <- routes %>% filter(core_status != "ok") %>%
    transmute(across(all_of(group_cols)), reason = core_status, n_frames)
  out <- out %>% filter(core_status == "ok") %>% select(-core_status)

  ok <- routes %>% filter(core_status == "ok")
  message(sprintf("Slant core: %d of %d routes kept (%d failed: %s); %.0f%% of kept routes have extra, median %.0f%% of frames.",
                  nrow(ok), nrow(routes), nrow(failed),
                  if (nrow(failed)) paste(sprintf("%s %d", names(table(failed$reason)), table(failed$reason)), collapse = ", ") else "none",
                  100 * mean(ok$pct_extra > 0), median(ok$pct_extra)))
  attr(out, "failed") <- failed
  out
}

#' Multi-break segmentation (3-cone): stem -> (break -> exit) x k -> extra.
#'
#' Same physics as the route formula, applied to every change of direction:
#'   * a break is a deceleration into a speed trough that changes direction by
#'     at least `min_turn_multi` degrees (heading over the 0.3 s before the
#'     decel vs. the first settled heading after the trough);
#'   * break start = decel onset (frame after the preceding speed peak);
#'   * break end   = the frame before re-acceleration starts after the trough
#'     (a_tan > 0). The 3-cone weave curves continuously, so the receiver
#'     accelerates out of each cone while still turning: that acceleration is
#'     the exit (it is never a straight line);
#'   * exit        = from break end to the next break's decel onset. The last
#'     exit ends when its acceleration ends (exit_end_index); after = extra.
#' Troughs must drop at least `min_drop` yd/s below the preceding peak, so
#' stride-to-stride speed wobble is not a break.
#' Adds phase, segment_idx (1 = first break / exit pair), break_turn_deg per break.
segment_multi_break <- function(feat, rules = default_phase_rules(), group_cols = NULL,
                                min_turn_multi = 30, min_drop = 1.0, min_dist = 1.0) {
  group_cols <- group_cols %||% intersect(c("event_id", "route_id"), names(feat))[1]
  feat %>%
    group_by(across(all_of(group_cols))) %>%
    arrange(t_rel, .by_group = TRUE) %>%
    group_modify(function(d, key) {
      n <- nrow(d); s <- d$s_smooth; a <- d$a_tan; h <- d$heading
      w <- ifelse(s >= rules$min_heading_speed, roll_mean(cdiff(h, d$t_rel), 3), 0)
      dt <- median(diff(d$t_rel)); kref <- max(1L, round(rules$ref_secs / dt))
      phase <- rep("stem", n); seg <- rep(0L, n); turn_deg <- rep(NA_real_, n)
      if (n < 8) return(d %>% mutate(phase = "stem", segment_idx = 0L, break_turn_deg = NA_real_))

      # speed troughs with a real drop from the preceding peak
      i <- 2:(n - 1)
      tr <- i[s[i] <= s[i - 1] & s[i] < s[i + 1] & d$dist[i] > min_dist]
      breaks <- list(); last_end <- 0L
      for (p in tr) {
        if (p <= last_end) next
        pk <- last_end + which.max(s[(last_end + 1):p])           # preceding peak
        if (s[pk] - s[p] < min_drop) next
        on <- pk + 1L
        post <- (p + 1):n
        en <- post[a[post] > 0][1] - 1L
        if (is.na(en)) en <- n
        en <- max(en, p)
        before <- h[max(1, on - kref):max(1, on - 1)]
        after  <- h[min(n, en + 1L):min(n, en + kref)]
        turn <- abs(median(after) - median(before))
        if (turn < min_turn_multi) next
        breaks[[length(breaks) + 1]] <- c(on = on, apex = p, end = en, turn = turn)
        last_end <- en
      }
      if (!length(breaks)) return(d %>% mutate(phase = "stem", segment_idx = 0L, break_turn_deg = NA_real_))
      B <- do.call(rbind, breaks)
      for (k in seq_len(nrow(B))) {
        on <- B[k, "on"]; en <- min(B[k, "end"], n)
        nxt <- if (k < nrow(B)) B[k + 1, "on"] - 1L else n
        en <- min(en, nxt)
        phase[on:en] <- "break"; seg[on:en] <- k; turn_deg[on:en] <- B[k, "turn"]
        if (en < nxt) {
          ex_end <- if (k < nrow(B)) nxt else
            exit_end_index(a, en + 1L, n, rules$accel_end_frac, rules$min_exit_frames)
          phase[(en + 1):ex_end] <- "exit"; seg[(en + 1):ex_end] <- k
          turn_deg[(en + 1):ex_end] <- B[k, "turn"]
          if (k == nrow(B) && ex_end < n) phase[(ex_end + 1):n] <- "extra"
        } else if (k == nrow(B) && en < n) phase[(en + 1):n] <- "extra"
      }
      d %>% mutate(phase = phase, segment_idx = seg, break_turn_deg = turn_deg,
                   break_apex = seq_len(n) %in% B[, "apex"])
    }) %>%
    ungroup() %>%
    mutate(phase = factor(phase, levels = PHASE_LEVELS))
}

# ---------------------------------------------------------------------------
# 7. Multi-family pipeline (slant / out / in / hitch + 3-cone)
#
#    combine_route_windows()   -> PLAYER frames, release_time, pre_throw
#    standardize_combine()     -> +x downfield, inside = -y (mirrored by drill side)
#    orient_features()         -> features in the break-side frame
#    learn_family_rules()      -> per-family rules (noise learned from combine)
#    segment_by_family()       -> stem / break / exit / extra for every route
#    three_cone_windows()      -> 3-cone reps rotated so the first move is +x
# ---------------------------------------------------------------------------

#' Combine route reps: first movement through release + post_secs.
#' Release comes from the ball when it is tracked. Slant reps without a ball
#' keep the calibrated kinematic cutoff (filter_pre_pass); other drills
#' without a ball keep the whole rep (pre_throw = NA), and the exit-end rules
#' chop the catch and run after it into extra.
combine_route_windows <- function(raw, post_secs = 1.5, min_start_speed = 1.0) {
  ball_ev <- unique(raw$event_id[raw$entity_type == "BALL"])
  rel <- get_last_pre_throw_frame(raw %>% filter(event_id %in% ball_ev), verbose = FALSE) %>%
    filter(!is.na(release_time)) %>% mutate(cutoff_method = "ball_release")
  slant_noball <- raw %>% filter(drill_name == "SLANT_ROUTE_LEFT", !event_id %in% rel$event_id)
  if (nrow(slant_noball)) {
    rel <- bind_rows(rel, filter_pre_pass(slant_noball) %>% distinct(event_id, release_time) %>%
                       mutate(cutoff_method = "kinematic_cutoff"))
  }
  raw %>%
    filter(entity_type == "PLAYER") %>%
    left_join(rel, by = "event_id") %>%
    mutate(cutoff_method = coalesce(cutoff_method, "none")) %>%
    trim_pre_snap_stance(group_cols = "event_id", min_start_speed = min_start_speed) %>%
    filter(is.na(release_time) | time <= release_time + post_secs) %>%
    mutate(pre_throw = time <= release_time)
}

#' Standardize combine reps: +x downfield, anchored at first movement, and
#' mirrored by the drill's side so inside = -y for every drill
#' (_RIGHT drills are flipped). Adds route_family / drill_unit / break_side.
standardize_combine <- function(w, anchor_y = 44) {
  standardize_routes(w, group_cols = "event_id", mirror_inside = FALSE) %>%
    left_join(drill_family(unique(w$drill_name)), by = "drill_name") %>%
    mutate(dy = ifelse(drill_side == "right", -dy, dy),
           vy = ifelse(drill_side == "right", -vy, vy),
           y_std = anchor_y + dy)
}

#' Kinematic features in the break-side frame.
#' `break_side` (inside / outside, per row) says which way the route breaks;
#' features are computed with the break toward -y, so a_in = cut toward the
#' break side (a_dir) and heading > 0 = away from it. dx / dy / x_std / y_std
#' stay in the standard frame (inside = -y) for plotting and shape.
#' Hitch-type routes use the turn-back heading range.
orient_features <- function(std, group_cols = NULL) {
  group_cols <- group_cols %||% intersect(c("event_id", "route_id"), names(std))[1]
  std <- std %>% mutate(brk_flip = ifelse(break_side == "outside", -1, 1))
  parts <- split(std, std$route_family == "hitch")
  bind_rows(lapply(parts, function(d) {
    d %>% mutate(dy_std_tmp = dy, dy = dy * brk_flip) %>%
      add_route_features(group_cols = group_cols, turn_back = d$route_family[1] == "hitch") %>%
      mutate(dy_brk = dy, dy = dy_std_tmp) %>%
      select(-dy_std_tmp)
  }))
}

#' Rules per family. Noise tolerances are learned from each sprint-exit
#' family's own combine drill (slant, speed out, dagger); the hitch drills'
#' post-turn movement is a settle / catch, not a sprint, so the hitch uses the
#' tolerances pooled over the three sprint-exit drills. Family switches come
#' from FAMILY_RULES; the hitch also uses the one-sided settle.
learn_family_rules <- function(combine_feat, ...) {
  sprint <- c("slant", "out", "in")
  rl <- lapply(setNames(sprint, sprint), function(f)
    learn_phase_rules(combine_feat %>% filter(route_family == f), ...))
  rl$hitch <- learn_phase_rules(combine_feat %>% filter(route_family %in% sprint), ...)
  for (f in names(rl)) {
    sw <- FAMILY_RULES %>% filter(route_family == f)
    rl[[f]]$release_rule <- sw$release_rule
    rl[[f]]$outside_gate <- sw$outside_gate
    rl[[f]]$one_sided_settle <- f == "hitch"
    rl[[f]]$decel_fallback <- f != "slant"
  }
  # The hitch's jab floor comes from its own drills (curl, comeback), like the
  # other families. Their turns can only be measured after segmenting them, so
  # segment the combine hitch reps once with the provisional floor, then set
  # min_turn = turn_floor_frac x the 1st pct of their accepted turns.
  hd <- combine_feat %>% filter(route_family == "hitch")
  if (nrow(hd)) {
    hs <- suppressMessages(segment_by_family(hd, rl["hitch"]))
    ht <- hs %>% filter(break_type == "cut") %>% distinct(event_id, break_turn_deg) %>% pull(break_turn_deg)
    frac <- list(...)$turn_floor_frac %||% 0.3
    rl$hitch$min_turn <- frac * unname(quantile(ht, 0.01, na.rm = TRUE))
  }
  attr(rl, "table") <- bind_rows(lapply(names(rl), function(f) {
    r <- rl[[f]]
    tibble(route_family = f, w_settle = r$w_settle, head_tol = r$head_tol, slow_frac = r$slow_frac,
           min_turn = r$min_turn, release_min_heading = if (r$release_rule) r$release_min_heading else NA_real_,
           learned_from = if (f == "hitch") "noise: slant + speed_out + dagger exits; min_turn: curl + comeback turns" else paste(f, "drill"))
  }))
  rl
}

#' Segment every route with its family's rules. Returns all frames with
#' phase (stem / break / exit / extra) plus mark_extra's route columns.
segment_by_family <- function(feat, rules_list, group_cols = NULL) {
  group_cols <- group_cols %||% intersect(c("event_id", "route_id"), names(feat))[1]
  out <- lapply(intersect(names(rules_list), unique(feat$route_family)), function(f) {
    r <- rules_list[[f]]
    m <- mark_extra(feat %>% filter(route_family == f), r, group_cols)
    s <- segment_routes(m, group_cols = group_cols, rules = r)
    attr(s, "failed") <- bind_rows(attr(m, "failed"), tibble(!!group_cols := attr(s, "failed"), reason = "segmentation"))
    s
  })
  failed <- bind_rows(lapply(out, attr, "failed"))
  res <- bind_rows(out)
  attr(res, "failed") <- failed
  res
}

#' Segment game routes with a check on the break side.
#' Each route is first oriented to its labeled side (slant / in: inside, out:
#' outside, hitch: measured, default inside). For out / in / hitch routes that
#' find no valid cut that way (break_type none / decel / no exit), the route is
#' re-run oriented to the other side; if that finds a real cut, the other side
#' is kept and break_dir_conflict = TRUE (likely an option route or a label /
#' alignment mismatch; the ball's position isn't tracked). Slant is never
#' re-oriented (its labels were reviewed and approved).
#' `std` = standardized frames (inside = -y) with route_family and break_side.
segment_with_side_check <- function(std, rules_list, group_cols = "route_id",
                                    retry_types = c("none", "decel", "no exit")) {
  f1 <- orient_features(std, group_cols)
  s1 <- segment_by_family(f1, rules_list, group_cols)
  bt <- s1 %>% distinct(across(all_of(group_cols)), route_family, break_type)
  retry <- bt %>% filter(route_family != "slant", break_type %in% retry_types) %>% pull(1)
  if (!length(retry)) return(s1 %>% mutate(break_dir_conflict = FALSE))
  std2 <- std %>% filter(.data[[group_cols]] %in% retry) %>%
    mutate(break_side = ifelse(break_side == "outside", "inside", "outside"))
  s2 <- segment_by_family(orient_features(std2, group_cols), rules_list, group_cols)
  take <- s2 %>% distinct(across(all_of(group_cols)), break_type) %>%
    filter(break_type == "cut") %>% pull(1)
  message(sprintf("Side check: %d routes re-tried on the other side, %d had a real cut there (break_dir_conflict).",
                  length(retry), length(take)))
  out <- bind_rows(s1 %>% filter(!.data[[group_cols]] %in% take) %>% mutate(break_dir_conflict = FALSE),
                   s2 %>% filter(.data[[group_cols]] %in% take) %>% mutate(break_dir_conflict = TRUE))
  attr(out, "failed") <- attr(s1, "failed")
  out
}

#' 3-cone reps: first movement onward, rotated so the first 4 yards point
#' along +x (the drill is run in different directions on the field).
three_cone_windows <- function(raw, min_start_speed = 1.0, rot_dist = 4,
                               anchor_x = 25, anchor_y = 44) {
  raw %>%
    filter(entity_type == "PLAYER") %>%
    trim_pre_snap_stance(group_cols = "event_id", min_start_speed = min_start_speed) %>%
    group_by(event_id) %>% arrange(time, .by_group = TRUE) %>%
    mutate(t_rel = as.numeric(difftime(time, first(time), units = "secs")),
           path_tmp = c(0, cumsum(sqrt(diff(x)^2 + diff(y)^2))),   # (not ".d": partial-matches .data)
           i_tmp = coalesce(which(path_tmp >= rot_dist)[1], n()),
           ang_tmp = atan2(y[i_tmp] - y[1], x[i_tmp] - x[1]),
           dx = (x - x[1]) * cos(-ang_tmp) - (y - y[1]) * sin(-ang_tmp),
           dy = (x - x[1]) * sin(-ang_tmp) + (y - y[1]) * cos(-ang_tmp),
           x_std = anchor_x + dx, y_std = anchor_y + dy,
           route_family = "three_cone", drill_unit = "three_cone") %>%
    ungroup() %>% select(-path_tmp, -i_tmp, -ang_tmp)
}
