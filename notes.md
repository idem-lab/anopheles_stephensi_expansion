# Notes

This file records findings and problems we came across but decided **not** to address. Work we intend to do goes in a GitHub issue instead.

Add the newest entry at the top, in this format:

```
## YYYY-MM-DD: short title
- **Where:** file:line, script, data source, etc.
- **Finding:** what we noticed.
- **Why not addressed:** the reason, and anything that would make it worth revisiting.
```

---

## 2026-12-07: adult survival GAM coefficients are not unique
- **Where:** `adult_mortality_model` in `R/estimate_lifehistory_parameters.R`, saved as `model` in `data/life_history_params/dehydrated/ds_temp_humid.RDS`.
- **Finding:** `mgcv::gam.check()` reports model rank 22 of 23. Each study has a single species, so `species` is confounded with `study`, and the species intercept is not separately identified. A refit with mgcv 1.9-4 on Windows (#4) gives coefficients that differ from the saved model by up to 0.89. Its fitted values and predictions, which are all that `ds_temp_humid()` uses, agree to about 1e-13.
- **Why not addressed:** Predictions are only made for species–study pairs that are in the data (*An. gambiae* with Krajacich, *An. stephensi* with Miazgowicz), so they are well defined. Don't compare or interpret the coefficients one by one. Revisit if posterior draws are taken from the model's covariance (the posterior-draws issue that follows #4), or if a species effect is needed on its own.

## 2026-12-07: life-history MCMC burn-in uses `n_samps`, not `n_burn`
- **Where:** `fit_mdr_temp()` and `fit_efd_temp()` in `R/functions/lifehistory_estimation_functions.R`, which call `update(model, mcmc_params$n_samps)`.
- **Finding:** `mcmc_params` sets `n_burn = 10000`, but it is never used. The burn-in is `n_samps` (20,000) iterations, after 10,000 adaptation iterations.
- **Why not addressed:** It is harmless: the fits get more burn-in than intended, and the *An. stephensi* chains converge (Rhat ≤ 1.004 in #4). Revisit if fitting time matters, or when this code is next changed.

## 2026-12-03: WHO MTM coordinates have no stated uncertainty
- **Where:** `data/MTM_INVASIVE_VECTOR_SPECIES_20230913.xlsx`, read by `R/data_preparation.R`. Concerns the detection weights $w_{i,t}$ in issue #5.
- **Finding:**
  - **No uncertainty field.** The file has no column for coordinate precision or uncertainty. The glossary only says "Latitude of the site where the mosquitoes were collected". Coordinates are stored as text padded to 6 decimals.
  - **What the 251 non-native rows suggest:**
    - most are specific places, such as Djibouti City quarters or Camp Lemonnier (about 100 m);
    - some are named towns, probably the town centre (about 1–10 km);
    - a few lump several sites together, such as "Arta & Rad".
  - **Converted coordinates.** Twelve rows sit on a whole-arcminute grid (about 1.8 km).
  - **Our own pipeline adds error.** The legacy `nearest_land()` step moves offshore points up to 50 km.
  - **The upshot:** points are about as precise as one or two TerraClimate pixels, and far finer than a 50 km patch.
- **Why not addressed:**
  - **Precise enough.** The data are more precise than expected, so the maintainer decided to keep the detection weights as they are in #5, read at the pixel each point falls in.
  - **No smoothing for now.** Averaging $f \times h$ over a small neighbourhood of pixels, about 3 × 3, was considered and set aside.
  - **When to revisit:** if town-centre points turn out to fall on pixels with little habitat, or if many records are moved onto land.

## 2026-12-03: saved PEA functions cannot be reloaded
- **Where:** `data/life_history_params/dehydrated/pea_temp_As.RDS` and `pea_temp_Ag.RDS`, written at `R/estimate_lifehistory_parameters.R:811-812`.
- **Finding:** `rehydrate_lifehistory_function()` on either file fails with "attempt to apply non-function", because the saved `temperature_function_raw` is `NULL`. `pea_temp_*` is built by `make_pea_temp()`, which closes over `das_temp` and `mdr_temp` and has no `function_raw` for the single-temperature branch of `dehydrate_lifehistory_function()` to save. The other dehydrated functions reload and evaluate correctly.
- **Why not addressed:** Not needed. PEA can be computed directly as `das_temp(T)^(1 / mdr_temp(T))` from the saved DAS and MDR functions, which is exactly what `make_pea_temp()` does. Fix it if something needs to load the PEA files themselves.
