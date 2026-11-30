library(dplyr)
library(tibble)

# Route families, the game <-> combine mapping, and per-family phase rules.
#
# Game route_ran (WR / SLOT_WR, man coverage) -> combine drill(s), 1-to-1 by family.
# The hitch has two combine drills (curl, comeback). They stay separate units
# (own drill_unit, own intercepts later) but both inform the game hitch.

ROUTE_MAP <- tribble(
  ~route_family, ~game_route, ~drill_name,              ~drill_unit,  ~drill_side, ~break_side,
  "slant",       "SLANT",     "SLANT_ROUTE_LEFT",       "slant",      "left",      "inside",
  "out",         "OUT",       "SPEED_OUT_ROUTE_LEFT",   "speed_out",  "left",      "outside",
  "out",         "OUT",       "SPEED_OUT_LEFT",         "speed_out",  "left",      "outside",  # same drill, renamed in 2024
  "in",          "IN",        "DAGGER_ROUTE_LEFT",      "dagger",     "left",      "inside",
  "hitch",       "HITCH",     "CURL_ROUTE_RIGHT",       "curl",       "right",     "inside",
  "hitch",       "HITCH",     "COMEBACK_ROUTE_RIGHT",   "comeback",   "right",     "outside"
)

GAME_ROUTES    <- unique(ROUTE_MAP$game_route)
COMBINE_ROUTE_DRILLS <- ROUTE_MAP$drill_name
THREE_CONE_DRILL <- "THREE_CONE_DRILL"

#' Per-family switches for the phase formula. Everything else (noise
#' tolerances) is shared and learned from the pooled combine exits.
#'   release_rule     straight-across "break at the line" rule (slant only)
#'   outside_gate     no break while still heading away from the break side
FAMILY_RULES <- tribble(
  ~route_family, ~release_rule, ~outside_gate,
  "slant",       TRUE,          TRUE,
  "out",         FALSE,         TRUE,
  "in",          FALSE,         TRUE,
  "hitch",       FALSE,         TRUE
)

#' Map combine drill names to family / unit / sides.
drill_family <- function(drill_name) {
  tibble(drill_name = drill_name) %>%
    left_join(ROUTE_MAP %>% select(drill_name, route_family, drill_unit, drill_side, break_side),
              by = "drill_name")
}

#' Map game route_ran to family.
game_family <- function(route_ran) {
  m <- distinct(ROUTE_MAP, game_route, route_family)
  m$route_family[match(route_ran, m$game_route)]
}

#' Sample-size rules for the joint model (applied in build_players(), R/model_data.R).
SAMPLE_RULES <- list(
  min_combine_reps   = 3,   # combine route reps ...
  min_combine_units  = 2,   # ... from at least this many drill units (slant, speed_out, dagger, curl, comeback)
  min_game_routes    = 10   # man-coverage game routes in the 4 families with a labeled break
)
