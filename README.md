# STAT 425 Final Project: Appendix / Executable Code

**Project title:** Route Artists: Projecting NFL Route Running Ability via Combine Performance
**Authors:** Suhas Narra, Max Basurto
**Course:** STAT 425
**Data source:** NFL Big Data Bowl 2027

This appendix holds the R and Stan code, and the instructions, needed to reproduce every model and
result in the project slides. It starts from the raw Big Data Bowl files and ends with the two results
tables. Every script and function is commented in place.

---

## 1. Project summary

**Research question.** Does a wide receiver's route-running ability at the NFL combine carry over to
his rookie-season games?

**Method.**
1. Split every combine drill rep and game route into **stem, break and exit** (plus "extra", dropped).
2. Model each 10 Hz frame as a step length and a turn angle. This is a Bayesian step-and-turn model
   adapted from Nguyen and Yurko (2026). It gives each receiver 8 movement abilities in each setting:
   θ⁽ᶜ⁾ from the combine and θ⁽ᴳ⁾ from games.
3. Link the two in the same joint model with a translation model, θ⁽ᴳ⁾ = λ θ⁽ᶜ⁾ + ε. Report each
   ability's link as the correlation ρ = λ τ_C / √(λ² τ²_C + τ²_G).
4. Fit the model twice. The rookie fit uses game routes from the draft-year season. The later fit
   uses game routes from the seasons after it.

**Main result.** Four rookie-year abilities have P(ρ > 0) > 0.9: stem step variability, break step
variability, break speed and break turn control. Each explains about 4–7% of the rookie game ability.
No ability translates to the later seasons.

---

## 2. Contents of the submission

| File | Purpose |
|---|---|
| `scripts/01_build_model_data.R` | Step 1: raw CSVs → model-ready data (route windows, phase labels, Level 1 design) |
| `scripts/02_fit_translation.R` | Step 2: fit the joint model (`rookie` or `later` game seasons) |
| `scripts/03_results.R` | Step 3: MCMC convergence table and ρ tables |
| `stan/translation.stan` | The joint step-and-turn + translation model |
| `R/route_config.R` | Game route ↔ combine drill mapping, sample-size rules |
| `R/extract_throw_time.R` | Combine rep start and throw time |
| `R/standardizing_data.R` | Common coordinate frame for combine reps and game routes |
| `R/segmenting_routes.R` | Stem / break / exit / extra labels (phase formula, rules learned from the combine) |
| `R/model_data.R` | Route tables, players, Level 1 design (step length, turn angle, covariates) |
| `R/translation_model.R` | Stan data, starting values, fitting, verdicts |
| `results/` | Saved draws of the two fits behind the slides, and the output tables |

### Where each slide's result comes from

| Slide | Produced by | Output |
|---|---|---|
| Data: 2027 Big Data Bowl | `scripts/01_build_model_data.R` | `data/processed/model/` |
| Splitting Every Route Into Stem, Break, and Exit | `R/segmenting_routes.R` (called by step 1) | `model_frames_*.parquet` |
| Eight Player Abilities; Step-and-Turn Framework; Prior Distributions | `stan/translation.stan`, `R/translation_model.R` | — |
| Linking Combine and Game Ability: The Translation Model | `scripts/02_fit_translation.R` | `models/csv_rookie/`, `models/csv_later/` |
| Key Results: MCMC Convergence | `scripts/03_results.R` | `results/mcmc_diagnostics.csv` |
| Key Results: Rookie Year Abilities | `scripts/03_results.R` | `results/translation_rookie.csv` |
| Key Results: "Post-rookie ability is not stable" | `scripts/03_results.R` | `results/translation_later.csv` |

---

## 3. Software requirements

* **R ≥ 4.4** (the code uses base R's `%||%`). Tested with R 4.4.1.
* **R packages:** `dplyr`, `tidyr`, `tibble`, `readr`, `here`, `arrow`, `data.table`, `zoo`,
  `posterior`, `cmdstanr`.
* **CmdStan 2.40.0**, run through cmdstanr 0.9.0. It needs a C++ toolchain; see the cmdstanr
  documentation.

```r
install.packages(c("dplyr", "tidyr", "tibble", "readr", "here", "arrow", "data.table", "zoo", "posterior"))
install.packages("cmdstanr", repos = c("https://stan-dev.r-universe.dev", getOption("repos")))
cmdstanr::install_cmdstan(version = "2.40.0")
```

**Run time.** Step 1 takes about 2 minutes. Step 2 takes about 10–11 hours **per fit** on a 12-core
Mac (4 chains × 3 threads). Step 3 takes a few seconds.

Run every command from the repository root. The empty `.here` file marks the root for `here()`.

---

## 4. Data

The data are the NFL Big Data Bowl 2027 competition files on Kaggle. They are not included in this
repository, which is not licensed to redistribute them. Download the files and put these in
`data/raw/`:

```
data/raw/
  combine_results.csv        combine_tracking.csv       games.csv
  game_tracking_2023.csv     game_tracking_2024.csv     game_tracking_2025.csv
  player_play.csv            players.csv                player_career_successes.csv
```

| File | Used for |
|---|---|
| `combine_tracking.csv` | 10 Hz tracking of the 5 combine route drills and the 3-cone |
| `combine_results.csv` | Height, weight and combine positions |
| `game_tracking_20XX.csv` | 10 Hz tracking of game routes, 2023–2025 |
| `player_play.csv` | Route labels, alignment, coverage, cushion, down and distance |
| `games.csv`, `players.csv`, `player_career_successes.csv` | Season, draft year, player information |

`data/` and `models/` are ignored by git.

---

## 5. Instructions for reproducing the results

### Step 1. Build the model data (about 2 minutes)

```bash
Rscript scripts/01_build_model_data.R
```

This keeps two sets of routes. From the combine: the route drills (slant, speed out, dagger, curl,
comeback) and the 3-cone. From games: the WR / SLOT_WR routes of the four matching families (slant,
out, in, hitch) in man coverage. It then does three things:
* puts every route in one frame (+x downfield, break toward −y);
* labels every frame stem, break, exit or extra;
* turns each frame into a step length (arcsine scale) and a turn angle, with their lags and covariates.

Output goes to `data/processed/model/`.

### Step 2. Fit the two models (about 10–11 hours each)

The second argument is threads per chain; keep 4 × threads ≤ the number of cores.

```bash
Rscript scripts/02_fit_translation.R rookie 3
```

```bash
Rscript scripts/02_fit_translation.R later 3
```

* `rookie` uses game routes from each player's draft-year season only, so the 2023 class is paired
  with the 2023 season. This is the translation result on the slides.
* `later` uses game routes from the seasons after the draft year. This is the slides' post-rookie /
  "Career" fit.

Both fits use 106 WRs. 59 have rookie game data and 46 have later-season game data. Settings: 4 chains,
1,000 warmup + 2,000 sampling draws, seed 2027, adapt_delta 0.85, max_treedepth 10.

### Step 3. Make the results tables (seconds)

```bash
Rscript scripts/03_results.R
```

This prints and saves the convergence table and the ρ tables in `results/`. If the fits from step 2
are missing, step 3 uses the draws saved in `results/draws_<fit>.csv.gz`. Those are the Level 2
parameters and sampler diagnostics of the exact fits behind the slides. **So you can check the tables
right after cloning, without the data or the 10-hour fits.**

---

## 6. Expected results

**MCMC convergence**

| Diagnostic | Target | Rookie | Later seasons |
|---|---|---|---|
| Divergent transitions | 0 | 0 | 0 |
| Max R-hat | < 1.01 | 1.009 | 1.006 |
| Min bulk ESS | > 400 | 618 | 446 |
| Min E-BFMI | > 0.3 | 0.75 | 0.77 |

R-hat and bulk ESS are taken over λ, ρ, τ_C, τ_G, the 3-cone loadings and lp__.

**Translation, combine → rookie-season game ability**

| Ability | ρ (90% interval) | P(ρ > 0) | ρ² |
|---|---|---|---|
| Break step variability | 0.24 (0.03, 0.43) | 0.97 | 5.6% |
| Stem step variability | 0.24 (0.02, 0.45) | 0.96 | 5.9% |
| Break speed | 0.27 (−0.05, 0.55) | 0.92 | 7.2% |
| Break turn control | 0.21 (−0.04, 0.45) | 0.91 | 4.5% |

The other four rookie abilities, and all eight later-season abilities, have P(ρ > 0) below 0.67.
The full tables are in `results/translation_rookie.csv` and `results/translation_later.csv`.

---

## 7. Model specification

For receiver *j*, frame *n*, setting *s* ∈ {combine, game} and phase *p* ∈ {stem, break, exit}:

* **Step:** y_step ~ N(μ, σ). μ = a + φ·(lagged step) + x′β (+ z′β in games) + θ_speed,p, and
  log σ = ζ + θ_variability,p.
* **Turn:** y_turn ~ von Mises(m, κ). tan(m/2) = a + φ·(lagged turn) + x′β (+ z′β in games), and
  1/κ = 1/κ_body + v_noise, with log κ_body = c + θ_control on break and exit frames. v_noise is the
  turn-angle variance from tracking jitter. Break frames of the curl, comeback, hitch, in and out get a
  population-level cut-frame mixture.
* **Covariates:** x_n (both settings) are time in phase, entry speed, turn remaining, stem depth,
  distance to the break, height and weight. z_n (games only) are cushion, sideline distance, play action
  and yards to go. All are centered within unit × phase.
* **Abilities:** 8 per setting. Stem / break / exit speed (k = 1–3), break turn / exit line control
  (k = 5–6), stem / break / exit step variability (k = 7–9). k = 4 (break turn sharpness) was tested
  and dropped. 3-cone frames load on the combine abilities through λ³ᶜ.
* **Translation:** θ⁽ᶜ⁾ ~ N(0, τ²_C) and θ⁽ᴳ⁾ = λ θ⁽ᶜ⁾ + ε with ε ~ N(0, τ²_G). A component
  *translates* when its 90% interval for ρ is above 0.

Priors are in the `model` block of `stan/translation.stan` and on the slides' Prior Distributions page.
The phase rules are documented in the comments of `R/segmenting_routes.R`.

---

## 8. Notes on reproducibility

* Steps 1 and 3 are deterministic.
* Step 2 sums the likelihood in parallel with `reduce_sum()`, so a refit gives draws that are not
  bit-identical to ours, even with the same seed. Summaries agree up to Monte Carlo error, which is
  about ±0.01 for the posterior means of ρ.

## Reference

Nguyen and Yurko (2026). NFL Step-and-Turn: A Generative Framework for Evaluating Player
Movement in American Football.
