# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project goals

The repo's purpose is unchanged: build a **mechanistic, dynamic species distribution model (SDM) for the invasive malaria vector *Anopheles stephensi* in Africa**, updating Sinka et al. 2020.

What is changing is the model that does it:

- **Keep (inherit) from this repo:**
  - the **microclimatic model**: the NicheMapR-based mechanistic climatic suitability, driven by the estimated life-history functions;
  - the **detection process model**: how we observe the mosquito. It is adapted: only recorded searches count as data (#22, #32).
- **Port in:** the **stochastic metapopulation model** from the sister repo [idem-lab/wolbachia-stephensi-sim](https://github.com/idem-lab/wolbachia-stephensi-sim). It replaces the deterministic Beverton–Holt dynamic range model currently written in greta/greta.dynamics.
  - **Monthly steps here.** The sister model takes one step per generation. This repo runs it on monthly time steps and converts quantities defined per generation to the month (#18; the shared clock is discussed in #21).
- **Rebuild here:** **dispersal**, as **creep** and **jump** (issue #9). This replaces both the legacy dispersal and the sister repo's dispersal matrices. Once it works here, it is ported back to the sister repo, so the two repos share one model again.
- **Inference (later objective):** the new model is stochastic, so HMC (greta `mcmc()`) can no longer be used to fit it. The plan is to fit the model and make predictions with **amortised simulation-based inference (SBI) using BayesFlow**.

Work happens in this order:

1. Port the stochastic metapopulation model, rebuild its dispersal as creep and jump, and connect it to the inherited microclimate and detection components.
2. Later, set up amortised SBI with BayesFlow for fitting and prediction.
3. At some point, port the rebuilt dispersal back to the sister repo.

### Dispersal: creep and jump

Use these two terms when writing about dispersal. They are defined by **what the human mobility data can resolve**, not by distance. The full design and its open decisions are in issue #9.

- **Jump:** movement by people between admin level 1 units within a country, and between countries.
  - **Volumes:** from models fitted to the mobility data at the data's own level. No human mobility is predicted below admin level 1.
  - **Departure:** every mated female in a unit has the same hazard of being carried. Juveniles are not carried in this repo: the adult jump rate absorbs their carriage (#9).
  - **Arrival:** random within the destination unit, or within the whole country for cross-border jumps, weighted by larval habitat.
- **Creep:** all movement below that resolution: adult flight, plus local human movement that carries mosquitoes by accident.
  - **The model:** one continuous distance kernel with an inferred scale. It is not fitted to mobility data and not split into flight and human parts.
  - **Borders:** creep ignores unit and country borders on purpose.
  - **Adults only, for now.** This is a stated limitation: the juvenile share of creep is not identifiable, not absent.

The aim is to run the model with each pixel as its own patch. Pixels are equal-area squares of 25/7 km, about the size of TerraClimate's cells, and climate is reprojected onto them (`R/equal_area_pixels.R`, #34). There are to be two versions: a readable reference version in R, and a faster version for GPUs (#29). Coarser grids, such as the sister repo's 50 km grid, are for quick tests only.

### What this means when working here

- New population-dynamics work goes into the ported stochastic metapopulation model. Do not extend or tune the greta model in `an_stephensi_suitability_spread.R`; it is legacy. Keep it only as a reference for data handling and the detection process.
- When porting, the sister repo is the source of truth for the metapopulation model's structure. Adapt its inputs to what this repo produces, instead of reshaping the model.
  - **The exception is dispersal.** Follow the creep-and-jump design in #9, not the sister repo's dispersal matrices (its `flux_routes()` and flight share ν).
  - **Keep it portable.** Write the new dispersal so it can be ported back to the sister repo.
- Anything that only exists to support HMC in greta does not carry over to the new model:
  - gradient-friendly reformulations;
  - `generate_valid_inits()`;
  - the greta.dynamics workarounds such as `greta_pmin()`.
- The stochastic model will later be the forward simulator for amortised SBI. Write it so it can be run as a function from parameters to simulated detection data.
- **Code that translates the README's maths follows the style of `R/functions/simulator_functions.R`,** so that a maintainer can check it line by line:
  - each line that computes a quantity carries its equation number (`# Eq 16`);
  - variables are named after the README's symbols;
  - one function per step of the model, in the README's order;
  - above each function: what it does, its arguments with their units, and what it returns;
  - rules that are interim or still open are listed in one place (`provisional_rules()`), each with its issue number.

### Status of existing components

| Component | Scripts | Status |
|---|---|---|
| Microclimate / mechanistic suitability | `estimate_lifehistory_parameters.R`, `map_mechanistic_suitability.R`, `functions/micro_functions.R`, `functions/lifehistory_estimation_functions.R` | **Inherited** |
| Detection process | `data_preparation.R` and the observation model in `an_stephensi_suitability_spread.R` | **Adapted**: only recorded searches count (#22). The new version is in `functions/simulator_functions.R` |
| Detection covariates | `gbif_bg.R`, `prep_detection_covariates.R` | **Legacy**: the new model uses no background points and no detection density (#22) |
| Population dynamics + inference | `an_stephensi_suitability_spread.R` (greta dynamics + HMC), `generate_valid_inits.R`, `functions/greta_pmin.R`, `toy_spread_model.R` | **To be replaced** by the ported stochastic metapopulation model, then BayesFlow SBI |
| Larval habitat covariates | `covariates.R`, `prep_larval_covariates.R` | **Replaced** by built volume alone (`R/built_volume.R`), with a smallest habitat that has room for 30 adults (#38; README Eqs 1 and 1a). The legacy model used `~ -1 + built_volume + tcb + tcw` |
| Spatial units | `prepare_hexes.R` (H3 hexes) | **Replaced** by one patch per pixel (#29), with admin-1 units for jumps (#9) |
| Movement | `quick movement model for h3.R` (radiation, gravity and distance matrices) | **Replaced** by creep and jump (#9) |

## Git and GitHub workflow

### Branches

- `discrete_stochastic` is the long-lived working branch for the whole model update. Every task branch starts from it and merges back into it.
- `main` stays as it is until the end. `discrete_stochastic` is merged into `main` by a single PR, opened only once every goal above has been achieved and we are satisfied with it.

### Steps for every task

1. **Issue.** Open a GitHub issue that states what the task should achieve and what done looks like.
2. **Branch.** Create a branch from `discrete_stochastic` for that issue, named after it (e.g. `12-port-metapop-model`).
3. **Work.** Do the work on that branch.
4. **PR.** Open a PR into `discrete_stochastic` that links the issue.

### PRs: where work is presented for review

- The PR is the main place where work is presented to a human for review.
- Keep PR descriptions short: what changed, why, and what the reviewer should check. Do not narrate the process.
- **Whenever the user says "make a PR":**
  1. Open the PR.
  2. Ask the user whether a review agent should be run on it. Do not run one without a yes.
  3. If they say yes, launch a new agent to review it. The review covers both what the PR delivers against its issue and the code diff. Post the review on the PR as a comment, kept short so a human can take it in quickly.
- `Closes #n` will not close the issue automatically. GitHub only acts on closing keywords in PRs into the default branch (`main`). Close the issue by hand once its PR is merged into `discrete_stochastic`.

### Issues: where progress is tracked

- GitHub issues are the main place where humans and future agents check progress and decide what to do next.
- Read the open issues before starting work.
- Keep issues up to date: comment on progress and decisions, and close them when done.
- Work found along the way that we mean to do becomes a new issue.

### Label what Claude writes on GitHub

Claude posts with a maintainer's GitHub account, so its text would otherwise look like the maintainer wrote it. Start every issue, PR description and comment that Claude writes with this notice as its first line. Fill in the model you are and the account you are posting from (`gh auth status`):

```
> 🤖 **Posted by Claude (<model>)**, an AI coding agent, from the **@<account>** account — not written by a human.
```

- This applies only to text Claude writes. Never add it to a maintainer's own text.
- Commits are labelled with the `Co-Authored-By` trailer instead.

### Maths on GitHub

GitHub renders maths with MathJax in issues, PRs, comments and `.md` files, including `README.md`. Inline `$...$` passes through markdown first. Display blocks (```` ```math ````) are passed through unchanged. Checked with GitHub's markdown API and on a live issue (11 Dec 2026).

- **A backslash before punctuation is dropped in inline maths.** Markdown reads `\,` `\;` `\!` `\{` `\}` `\\` `\|` as escapes. So `$s_J^{\,g}$` renders as $s_J^{,g}$, and `$\{x\}$` loses its braces. A backslash before letters (`\lambda`, `\mathrm`) is safe.
  - In inline maths, leave thin spaces out, or use the backtick form $`...`$, which passes its contents through unchanged.
  - Put anything that needs `\,`, `\{`, `\\` or alignment in a ```` ```math ```` block.
- **No space just inside the dollars.** `$ x $` is not rendered as maths.
- **A `|` inside inline maths splits a table cell.** In tables, write `\mid` or `\lvert x \rvert`.
- **An `_` after `}` or `)` can start italics.** In `$\bar F^{+}_{k,t}$ ... $J_{k,t}$`, the two underscores pair up as italics and neither formula renders. Use the backtick form $`...`$ for such a formula.
- **Inline maths inside `*...*` or `_..._` italics is not rendered.** Inside bold it is.
- **Inline maths ending in `)` just before a `)` is not rendered.** `($b(T)$)` stays raw text, while `($b$)` and `$b(T)$,` render. Reword, or use the backtick form.
- **Check before posting.** Render the text with `gh api -X POST /markdown -f mode=gfm -F text=@file.md`. The text inside each `<math-renderer>` element is what MathJax receives.

### `notes.md`: findings we chose not to address

- `notes.md` (repo root) is separate from the issues. It records findings and problems we came across but decided not to address. Anything we intend to do goes in an issue instead.
- Add an entry when that decision is made, using the format at the top of the file.

---

## Current codebase (reference)

Everything below describes the repo as it is now. It is still accurate, but read it in the light of the goals above.

### How code is organised and run

- This is a collection of standalone R analysis scripts in an RStudio project. It is not a package: there is no DESCRIPTION, renv, test suite, linter or build step. Scripts are meant to be run interactively, top to bottom, and many end with `plot()`/`ggsave()` calls.
- All paths are relative to the project root, so run scripts with the working directory set there, e.g. `Rscript R/data_preparation.R` or `source("R/data_preparation.R")`. Quote `"R/quick movement model for h3.R"` because the filename contains spaces.
- `R/functions/` holds the shared helpers. Most scripts source the whole directory (`list.files("R/functions", full.names = TRUE)` then `source`).
- `R/checks/` holds check scripts that compare the model or its fits with data, published values or earlier fits. It is an interim home: the repo has no formal tests yet, and these scripts are not good candidates for tests.
- Some scripts also source `R/bounding_box.R`, which defines the study region (`region_countries()`, `region_shape`, `region_shape_buffer` = region + 1000 km). It downloads country shapes via `geodata::world(path = "~/build")`.
- The country-list functions (`africa_countries()`, `emro_countries()`, etc.) are duplicated in `bounding_box.R`, `gbif_bg.R`, `vector_seasonality.R` and `functions/micro_functions.R`. Keep the copies in sync if you change them.
- `data/` (inputs) and `output/` (intermediate and final products) are gitignored apart from placeholder `.gitignore` files. The raw inputs (MAP covariate rasters under `data/MAP_covariates/`, the WHO MTM `.xlsx`, life-history datasets, GBIF downloads) are not in the repo, so the pipeline cannot be rerun from a fresh clone without them.
- Two coordinate reference systems are used. Rasters are in EPSG:4326, and distance or nearest-land operations use ESRI:102022 (Africa Albers Equal Area). Hexes are H3 resolution 1.

### Pipeline (scripts communicate only through files in `output/` and `data/`)

1. `estimate_lifehistory_parameters.R` (rjags, mgcv) *[microclimate, inherited]*: fits temperature/humidity/density-dependent life-history functions (MDR, EFD, DAS, PEA, adult survival) for *An. stephensi* (`_As`) and *An. gambiae* (`_Ag`). It "dehydrates" them to `*.RDS` files.
   - **Where the fits go:**
     - The saved fits that other scripts load are in `data/life_history_params/dehydrated/`.
     - A refit writes to `output/life_history_params/dehydrated_refit/` by default, together with the JAGS MCMC samples.
     - `R/checks/check_lifehistory_refit.R` compares a refit with the saved fits.
     - To replace the saved fits, switch `storage_path` at the top of the script.
   - **Seeds:** the refit is seeded (`seed` at the top), and each JAGS chain gets its own seed.
   - **Software:** it needs JAGS 5 for the current CRAN rjags, and `mgcViz` for DHARMa's residual checks.
   - `rehydrate_lifehistory_function()` / `get_lifehistory_functions()` in `functions/micro_functions.R` reload them.
   - The dehydrate/rehydrate mechanism is fragile. `dehydrate_lifehistory_function()` (in `functions/lifehistory_estimation_functions.R`) hard-codes dummy function bodies per argument signature, so it has to be updated whenever an estimated function changes form.
2. `map_mechanistic_suitability.R` (NicheMapR + snowfall, 8 CPUs, takes hours) *[microclimate, inherited]*: runs a microclimate model, a cone larval-habitat model and a population simulation for every climate-grid cell. Writes monthly `output/rasters/derived/An_{stephensi,gambiae}_mechanistic_abundance.tif`.
   - Functions used on the workers must be listed explicitly in `sfExport()`.
   - NicheMapR only works with the sequential/snowfall backend, not `future`.
3. `covariates.R`: processes the MAP covariates into `output/rasters/covariates/*.grd` (and `covmask.grd`) using `writereadrast()`.
4. `prep_larval_covariates.R`: aggregates the covariates to the mechanistic-model resolution. Writes:
   - `derived/mask.tif`;
   - `larval_habitat_covariates.tif` (scaled continuous layers plus modal `smod`/`landcover`);
   - `populated_areas.tif` (from GHSL SMOD classes);
   - `climatic_rel_abund.tif` (annual mean, rescaled to 0–1).
5. `prepare_hexes.R`: builds H3 hexes over the buffered region and keeps those containing populated areas. Writes `output/hexes.RDS`, `derived/hex_raster_lookup.tif` and `hex_raster_populated_lookup.tif`.
6. `quick movement model for h3.R` (SEEG `movement` package): writes the hex-to-hex `output/tabular/{radiation,gravity,distance}_matrix.RDS`.
7. `data_preparation.R` *[detection]*: turns the WHO MTM invasive-species `.xlsx` into `output/tabular/first_detection.RDS` (one row per location, with `year_first_detected`, `ever_detected` and `native`).
8. `gbif_bg.R` *[legacy detection]*: produces GBIF background points (`output/tabular/bg_moz_many_<date>.RDS`). These feed `prep_detection_covariates.R` → `derived/an_stephensi_detection_density.tif`. The date in the filename is hard-coded where the file is read.
9. `an_stephensi_suitability_spread.R` *[legacy model, to be replaced]*: writes `derived/predicted_potential_distribution.tif`, `predicted_occupancy.tif` (one layer per year), `carrying_capacity.tif`, `larval_habitat.tif` and `relative_abundance.tif`.
10. `plot_predictions.R`: makes presentation figures from those rasters.

The other scripts are earlier or exploratory work and are not part of the pipeline:

- `toy_spread_model.R`: a prototype on fake data; it does not run.
- `stephensi_points.R`: superseded by `data_preparation.R`.
- `refit_villena_lifehistory.R`: superseded by `estimate_lifehistory_parameters.R`.
- `nichemapr_stephensi_sim.R`, `patchify.R`, `map_seasonality.R`, `vector_seasonality.R`, `unzip_util.R`.

### Detection process model

**In the new model** (README, "Detection"; `R/functions/simulator_functions.R`):

- **The data are the recorded searches** in Africa: each site and year with a WHO MTM record, and whether it found the mosquito. `read_searches()` in `R/functions/landscape_functions.R` reads them. A non-detection means that someone looked and did not find it.
- **The simulator draws one outcome per search,** found with probability 1 − exp(−ρ × the year's mean adults at the site). There is no likelihood: this is the observation step for SBI.
- **Do not bring back** background points, the detection density or its slope. They stood in for where people search.
- **Read the WHO file only through `read_mtm_records()`** (`R/functions/detection_records.R`, #36). It corrects 20 misplaced sites, and stops if the file no longer matches the corrections. Never edit the file itself: WHO's terms do not allow it.
- **Open:** Sudan and Djibouti report no failed searches (#22; README open question 14).

**In the legacy model** (inside `an_stephensi_suitability_spread.R`; for reference only):

- The data are **right-censored times to first detection** per location, from `first_detection.RDS`. Points within 50 km of land are moved onto it with `nearest_land()`; the rest are dropped. Points outside the climatically suitable area are also dropped.
- Background points (from `dismo::randomPoints` over populated hexes) are added as non-detections.
- The annual detection probability at a point is 1 − exp(−relative abundance × p_detect), where logit(p_detect) = intercept + positive slope × log1p(detection density). The detection density comes from `an_stephensi_detection_density.tif`.
- The cumulative detection probability up to `year_first_detected` gives a Bernoulli likelihood on `ever_detected`.

### Legacy dynamic range model (`an_stephensi_suitability_spread.R`, to be replaced)

Kept for reference only. It is built in **greta** + **greta.dynamics** and fitted by HMC:

- **Carrying capacity**: log K = log(climatic relative abundance) + larval-habitat linear predictor (`~ -1 + built_volume + tcb + tcw`) + log(area). It is computed at pixel scale and at hex scale; the hex values use covariates aggregated with `terra::zonal`.
- **Dynamics**: a deterministic Beverton–Holt growth step on hexes in log space, followed by dispersal through a matrix and capping at K. It runs via `iterate_dynamic_function()`.
- **Dispersal**: a mixture of radiation, gravity and exponential distance-decay kernels with `imultilogit` weights, scaled by `dispersal_fraction`.
- **Initial state**: K inside a hard-coded list of native-range hex ids (`hex_native`). Hex `id`s are assigned in `prepare_hexes.R` by order of appearance, so regenerating hexes invalidates `hex_native`.
- **greta.dynamics quirks** (`greta_pmin()`, log-space formulation, no new data greta arrays or literal `1` inside the transition function) apply only to this legacy model.

### Environment setup notes (from script comments)

- **rjags on Apple silicon**: `brew install jags`, then install rjags pointing at the Homebrew JAGS include/lib paths (see the header of `estimate_lifehistory_parameters.R`).
- **NicheMapR on Apple silicon**:
  - Needs gfortran, with `~/.R/Makevars` set to `FC`/`F77 = /opt/homebrew/bin/gfortran` and `FLIBS = -L/opt/homebrew/lib`.
  - The version used is `remotes::install_github("goldingn/NicheMapR@patch-rainy-NAs")`.
  - Its global climate data location is read from `gcfolder.rda` in `.libPaths()[1]`.
- **Other GitHub-only packages**: `h3` (`crazycapivara/h3-r`) and `movement` (`SEEG-Oxford/movement`).
