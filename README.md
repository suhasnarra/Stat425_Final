# STAT 425 Final Project: Appendix / Executable Code

**Route Artists: Projecting NFL Route Running Ability via Combine Performance**
Suhas Narra, Max Basurto · STAT 425 · NFL Big Data Bowl 2027

## Project summary

We test whether a wide receiver's combine route-running ability predicts his rookie-season game
ability. Each route is split into stem, break and exit. A Bayesian step-and-turn model (adapted from
Nguyen and Yurko 2026) estimates 8 movement abilities per receiver at the combine and in games. A
translation model, θ⁽ᴳ⁾ = λ θ⁽ᶜ⁾ + ε, links the two, and each link is reported as a correlation ρ.

## Contents

| File | Purpose |
|---|---|
| `scripts/01_build_model_data.R` | Raw data → phase labels and model design |
| `scripts/02_fit_translation.R` | Fit the joint model (`rookie` or `later`) |
| `scripts/03_results.R` | Convergence and ρ tables |
| `stan/translation.stan` | Joint step-and-turn + translation model |
| `R/` | Helper functions sourced by the scripts |
| `results/` | Saved draws from our fits and the output tables |

## Software requirements

* R ≥ 4.4
* R packages: `dplyr`, `tidyr`, `tibble`, `readr`, `here`, `arrow`, `data.table`, `zoo`, `posterior`, `cmdstanr`
* CmdStan 2.40.0

## Reproducibility instructions

Run every command from the repository root.

1. Download the NFL Big Data Bowl 2027 files from Kaggle into `data/raw/`:
   `combine_results.csv`, `combine_tracking.csv`, `games.csv`, `game_tracking_2023.csv`,
   `game_tracking_2024.csv`, `game_tracking_2025.csv`, `player_play.csv`, `players.csv`,
   `player_career_successes.csv`.

   You may need to combine weekly game tracking data into seasonal data independently. 

3. Build the model data:

   ```bash
   Rscript scripts/01_build_model_data.R
   ```

4. Fit the rookie-season and later-season models (the last argument is threads per chain, this step may take upwards of 20 hours):

   ```bash
   Rscript scripts/02_fit_translation.R rookie 3
   ```

   ```bash
   Rscript scripts/02_fit_translation.R later 3
   ```

5. Make the results tables (written to `results/`):

   ```bash
   Rscript scripts/03_results.R
   ```

   Without the fits from step 3, this uses the saved draws in `results/`.
