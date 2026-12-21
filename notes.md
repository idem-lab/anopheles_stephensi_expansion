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

## 2026-12-21: buffered microclimate is not modelled
- **Where:** effective growth $f$, evaluated at TerraClimate's monthly mean air temperature, with months outside 16–36 °C clamped to the nearer edge (`README.md`, "Months outside 16–36 °C"; #18).
- **Finding:** *An. stephensi* persists at sites whose hottest months are hotter than the lab life table's range. It was not detected in those months.
  - **What the records show.** On Sudan's Red Sea coast, larvae were found in 2016 and again in late 2017 or early 2018, in cool-season sampling. Which sample came from which year was lost, but both years were confirmed (Ahmed et al. 2021, [doi:10.3201/eid2711.210040](https://doi.org/10.3201/eid2711.210040)). Between the two, the July and August means reached 37.7 °C at Tokar and 36.2 °C at Port Sudan (#22, hot-site check of 17 Dec). So the population survived that summer, or was brought back.
  - **Buffered habitat is the likely mechanism.** The larvae came from septic tanks, manholes and construction water tanks (same paper). Covered or underground water stays nearer the annual mean, about 31 °C at Tokar, than the summer air. Resting indoors may buffer adults the same way.
  - **But the records do not require it.**
    - **The clamp carries them through.** A month above 36 °C is a dip, not an extinction. At Tokar in 2017, July and August each have $\Lambda = 0.33$ at $s_J = 1$, and the year still multiplies the population by $10^{20.6}$ ($10^{4.4}$ at $s_J = 0.2$).
    - **The excess is small.** It is at most 1.7 °C over the range, and growth stops 0.2 °C below the edge at $s_J = 1$ (1.2 °C below at $s_J = 0.2$). How the month's mean is taken moves it by as much: NicheMapR's hourly air at 2 m averages 2.0 °C below the daily (max + min)/2 it is given, at Tokar in July 2017 (#7).
  - **Open-air shade is not the mechanism.** NicheMapR's shaded wet surface, the nearest thing to a shaded container, cools by evaporation towards the wet-bulb temperature. In dry air that proves too much.
    - At Tokar in July–August 2017 it is at 21–22 °C.
    - At Khartoum, where adults were caught in August–September 2018 (WHO MTM file), it is below 16 °C in 7 months of 2017. A population living only there would die out at $s_J = 0.2$: the year's growth is $10^{-1.5}$.
    - Buffering towards the annual mean fits both seasons. NicheMapR's open surface does not represent it.
  - **Source of the NicheMapR values:** `R/checks/check_microclimate_spotcheck.R`, run for 2017 on the `records` sites. It uses mosmicrosim's `create_micro()` (commit 2dfbeeb) and NicheMapR 3.3.3, driven by TerraClimate v1.1.
    - **The container:** rock (NicheMapR's soil type 0), surface wet or dry, air at 5 cm, in full or half shade.
    - **Settings borrowed:** the wetness and the 5 cm height come from the legacy `model_climatic_conditions()`.
    - **The legacy tank was sand, not rock:** it sets soil type 1, which is sand in NicheMapR, though its comment says rock.
- **Why not addressed:** the model does not need it yet. With the clamp at 36 °C, every detected site holds a population in every year at $s_J = 1$ (#22).
  - **What would make it worth revisiting:** the clamp proving to be a problem, for example a fit or validation that fails at hot sites.
  - **Where to start then:** water buffered towards the annual mean (covered or underground water), and indoor resting. Not an open shaded surface.
    - **One way in:** NicheMapR's soil temperatures at depth.
    - **Habitat share matters.** Water near the annual mean grows almost as fast as anything in the lab range. At Tokar, $\Lambda$ is about 390 a month at $s_J = 1$. $\lambda$ is a habitat-weighted mean of $f$, so even a small share of buffered habitat would dominate it and largely remove heat as a limit.

## 2026-12-17: climate adaptation is not modelled
- **Where:** the temperature-dependent life-history curves behind effective growth $f$ (`docs/effective_growth/life_table_functions.R`, fitted in `R/estimate_lifehistory_parameters.R`). They are fixed in space and time.
- **Finding:** no study yet shows *An. stephensi* in Africa adapting to climate.
  - **Genomics:**
    - Environmental association in Ethiopia was no better than chance, and drift from repeated founder events dominates (Samake et al. 2023, [doi:10.1111/mec.17136](https://doi.org/10.1111/mec.17136)).
    - The clear selective sweeps are at insecticide-resistance genes, brought in from Asia, and the populations are strongly bottlenecked (Dennis et al. 2025, bioRxiv, [doi:10.1101/2025.03.24.644828](https://doi.org/10.1101/2025.03.24.644828)).
    - Sweeps in Ethiopia and Yemen were not tested against climate ([doi:10.1186/s12864-026-13079-x](https://doi.org/10.1186/s12864-026-13079-x)).
  - **Phenotype:**
    - First-generation offspring of mosquitoes from Hawassa, Ethiopia, survived and developed better at 19–34 °C than pooled lab-colony data, which include the Paaijmans 2013 data behind our DAS fit.
    - The authors say this does not show genetic adaptation: colony history, protocol, humidity or maternal effects could explain it (bioRxiv 2026, [doi:10.64898/2026.07.21.739549](https://doi.org/10.64898/2026.07.21.739549)).
  - **Lab:** a variant of the clock gene *timeless* rose to high frequency after 3 years of rearing at high temperature (Wang et al. 2026, [doi:10.1016/j.cell.2026.10.049](https://doi.org/10.1016/j.cell.2026.10.049); only the abstract was read). This is selection in a colony, not evidence from the field.
- **Why not addressed:** climate adaptation is out of scope for this work. The model uses one fixed set of life-history curves.
  - **The *Aedes* evidence does not translate to *An. stephensi*:**
    - **A different trait.** The best field case, *Ae. albopictus* in the US, is the evolution of the diapause program under winter selection (Urbanski et al. 2012, [doi:10.1086/664709](https://doi.org/10.1086/664709); Batz et al. 2020, [doi:10.1111/evo.14029](https://doi.org/10.1111/evo.14029)). We have no evidence of a comparable trait under selection in *An. stephensi*.
    - **A different starting population.** The lab result, higher heat tolerance in *Ae. aegypti* after 10 generations at 31 vs 27 °C, started from one field-derived population (Dennington et al. 2024, [doi:10.1111/gcb.17041](https://doi.org/10.1111/gcb.17041)). African *An. stephensi* went through founder events and strong bottlenecks (above), which may have left less variation to select on.
    - **Not consistent even within *Aedes*.** *Ae. aegypti* spreading into temperate Argentina did not differ from subtropical populations in survival or development time at 14, 18.5 or 24 °C (De Majo et al. 2021, [doi:10.1093/jme/tjab017](https://doi.org/10.1093/jme/tjab017)).
    - **No rates.** In 2021 there were no heritability estimates for thermal tolerance in any mosquito (Couper et al. 2021, [doi:10.7554/eLife.69630](https://doi.org/10.7554/eLife.69630)), and we found none for *An. stephensi*.
  - **What would make it worth revisiting:** common-garden or selection data showing heritable thermal differences in African *An. stephensi*.
  - **One lever, not two.** A fixed shift in the upper thermal limit would do the same job as microclimate buffering (#6, #7), and detection data cannot tell the two apart. If hot months need to be made milder, the lever is buffered microclimate (entry of 2026-12-21), not a raised lab curve. Don't add a trait that evolves during a run.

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
