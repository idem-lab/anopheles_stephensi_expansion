# Check a refit of the life-history functions against the saved fits (issue #4)

# Run R/estimate_lifehistory_parameters.R first. It writes the refitted
# functions, and the MCMC samples from the JAGS fits (mcmc_samples_*.RDS), to
# refit_path. This script then:
#  1. checks MCMC convergence of the JAGS fits (MDR and EFD) numerically, with
#     the Gelman-Rubin statistic (Rhat) and the effective sample size (ESS);
#  2. compares the posterior-mean curves saved by the JAGS fits (both the refit
#     and the saved fit) with the posterior mean over all the refit's draws. This
#     measures their Monte Carlo error, and tests directly whether the saved
#     curves are consistent with the code and data;
#  3. compares each refitted function with its saved version in saved_path, over
#     a grid of temperatures (and of densities or humidities, for the functions
#     that take them), and reports the largest differences.

# Run from the project root, optionally giving the two folders to compare:
#   Rscript R/checks/check_lifehistory_refit.R [saved_path] [refit_path]
# The tables are printed, and also written as CSVs to refit_path.

library(tidyverse)
library(coda)
# mgcv is needed to predict from the saved adult survival model
library(mgcv)

# rehydrate_lifehistory_function()
source("R/functions/micro_functions.R")

args <- commandArgs(trailingOnly = TRUE)
saved_path <- if (length(args) >= 1) args[1] else "data/life_history_params/dehydrated"
refit_path <- if (length(args) >= 2) args[2] else "output/life_history_params/dehydrated_refit"

cat("Saved fits:  ", saved_path, "\n")
cat("Refitted:    ", refit_path, "\n\n")


# helpers

rehydrate <- function(path, name) {
  rehydrate_lifehistory_function(file.path(path, paste0(name, ".RDS")))
}

# the temperature response curves fitted with JAGS, vectorised versions of
# briere() and quad.2() in R/functions/lifehistory_estimation_functions.R
briere_curve <- function(temperature, T0, Tm, c) {
  inside <- temperature > T0 & temperature < Tm
  ifelse(inside,
         c * temperature * (temperature - T0) * sqrt(pmax(Tm - temperature, 0)),
         0)
}

quad_curve <- function(temperature, T0, Tm, qd) {
  inside <- temperature > T0 & temperature < Tm
  pmax(0, ifelse(inside, -qd * (temperature - T0) * (temperature - Tm), 0))
}

# posterior mean of the temperature response curve, over draws spread evenly
# across all chains
posterior_mean_all_chains <- function(samples, temperature, n_draws = 10000) {
  draws <- as.matrix(samples)
  draws <- draws[round(seq(1, nrow(draws), length.out = n_draws)), ]
  curves <- vapply(
    seq_len(nrow(draws)),
    function(i) {
      if ("c" %in% colnames(draws)) {
        briere_curve(temperature,
                     T0 = draws[i, "T0"],
                     Tm = draws[i, "Tm"],
                     c = draws[i, "c"])
      } else {
        quad_curve(temperature,
                   T0 = draws[i, "T0"],
                   Tm = draws[i, "Tm"],
                   qd = draws[i, "qd"])
      }
    },
    FUN.VALUE = numeric(length(temperature))
  )
  rowMeans(curves)
}

# summarise the differences between two sets of predictions on the same grid.
# Relative differences are only computed where the reference value is at least
# 10% of its maximum, so that the near-zero edges of the curves don't dominate.
# For daily survival probabilities, also compare the daily mortality (1 - p):
# its relative difference is the relative difference in expected lifespan.
compare_predictions <- function(grid, reference, other, daily_survival = FALSE) {

  describe_point <- function(i) {
    if (length(i) == 0) {
      return(NA_character_)
    }
    point <- grid[i, , drop = FALSE]
    paste(names(point),
          signif(unlist(point), 3),
          sep = " = ",
          collapse = ", ")
  }

  relative_difference <- function(reference, other) {
    keep <- !is.na(reference) &
      abs(reference) >= 0.1 * max(abs(reference), na.rm = TRUE)
    ifelse(keep, abs(other - reference) / abs(reference), NA)
  }

  abs_diff <- abs(other - reference)
  rel_diff <- relative_difference(reference, other)

  result <- tibble(
    max_value = max(reference, na.rm = TRUE),
    max_abs_diff = max(abs_diff, na.rm = TRUE),
    at_max_abs_diff = describe_point(which.max(abs_diff)),
    max_rel_diff = max(rel_diff, na.rm = TRUE),
    at_max_rel_diff = describe_point(which.max(rel_diff))
  )

  if (daily_survival) {
    mort_rel_diff <- relative_difference(1 - reference, 1 - other)
    result <- result %>%
      mutate(
        max_rel_diff_mortality = max(mort_rel_diff, na.rm = TRUE),
        at_max_rel_diff_mortality = describe_point(which.max(mort_rel_diff))
      )
  }

  result
}

temperature_grid <- tibble(temperature = seq(0, 50, by = 0.1))
density_grid <- expand_grid(temperature = seq(0, 50, by = 0.5),
                            density = seq(0, 7, by = 0.1))
humidity_grid <- expand_grid(temperature = seq(0, 50, by = 0.5),
                             humidity = seq(0, 100, by = 1))


# 1. MCMC convergence of the JAGS fits

jags_fits <- c("mdr_temp_As", "mdr_temp_Ag", "efd_temp_As", "efd_temp_Ag")
mcmc_samples <- map(
  set_names(jags_fits),
  function(name) {
    readRDS(file.path(refit_path, paste0("mcmc_samples_", name, ".RDS")))
  }
)

# make_function_jags() reads the parameters by column position, assuming this
# order, so check it
expected_columns <- list(
  mdr = c("T0", "Tm", "c", "sigma"),
  efd = c("T0", "Tm", "qd", "sigma")
)
for (name in names(mcmc_samples)) {
  expected <- expected_columns[[substr(name, 1, 3)]]
  if (!identical(varnames(mcmc_samples[[name]]), expected)) {
    stop("MCMC samples for ", name, " have columns ",
         paste(varnames(mcmc_samples[[name]]), collapse = ", "),
         ", but make_function_jags() assumes ",
         paste(expected, collapse = ", "))
  }
}

convergence <- imap(
  mcmc_samples,
  function(samples, name) {
    psrf <- gelman.diag(samples,
                        autoburnin = FALSE,
                        multivariate = FALSE)$psrf
    tibble(
      fun = name,
      parameter = rownames(psrf),
      rhat = psrf[, "Point est."],
      rhat_upper_ci = psrf[, "Upper C.I."],
      ess_all_chains = effectiveSize(samples)[rownames(psrf)],
      # make_function_jags() only uses draws from the first chain (see section 2)
      ess_chain_1 = effectiveSize(samples[[1]])[rownames(psrf)],
      n_chains = nchain(samples),
      n_draws_per_chain = niter(samples)
    )
  }
) %>%
  bind_rows()

cat("== 1. MCMC convergence (JAGS fits) ==\n")
print(convergence, n = Inf, width = Inf)
cat("\nLargest Rhat: ", signif(max(convergence$rhat), 4),
    "; smallest ESS over all chains: ", round(min(convergence$ess_all_chains)),
    "\n\n", sep = "")


# 2. Monte Carlo error of the posterior-mean curves

# make_function_jags() computes the posterior-mean curve from 1000 draws, but
# make.sims.temp.resp() indexes the draws within the first chain only: thinned
# draws from chain 1 for the Briere model (MDR), and the first 1000 consecutive
# draws of chain 1 for the quadratic model (EFD). Compare the refitted and the
# saved curves with the posterior mean over draws from all chains of the refit.
# If the saved curve is about as close to it as the refitted curve is, the
# saved curve is consistent with the code and data.

monte_carlo_error <- imap(
  mcmc_samples,
  function(samples, name) {
    all_chains <- posterior_mean_all_chains(samples,
                                            temperature_grid$temperature)
    in_data_range <- temperature_grid$temperature >= 16 &
      temperature_grid$temperature <= 36
    map(
      c(refit = refit_path, saved = saved_path),
      function(path) {
        curve <- rehydrate(path, name)(temperature_grid$temperature)
        bind_rows(
          "0-50" = compare_predictions(temperature_grid,
                                       reference = all_chains,
                                       other = curve),
          "16-36" = compare_predictions(temperature_grid[in_data_range, ],
                                        reference = all_chains[in_data_range],
                                        other = curve[in_data_range]),
          .id = "temperature_range_C"
        )
      }
    ) %>%
      bind_rows(.id = "curve") %>%
      mutate(fun = name, .before = 1)
  }
) %>%
  bind_rows()

cat("== 2. Refitted and saved posterior-mean curves vs mean over all chains of the refit ==\n")
print(monte_carlo_error, n = Inf, width = Inf)
cat("\n")


# 3. Differences between the refitted and the saved functions

# PEA cannot be rehydrated from its saved file (see notes.md), so compute it from
# DAS and MDR, as make_pea_temp() does. Not defined where MDR is zero.
load_pea <- function(species_suffix) {
  function(path) {
    das <- rehydrate(path, paste0("das_temp_", species_suffix))
    mdr <- rehydrate(path, paste0("mdr_temp_", species_suffix))
    function(temperature) {
      mdr_values <- mdr(temperature)
      pea <- das(temperature) ^ (1 / mdr_values)
      ifelse(mdr_values > 0, pea, NA)
    }
  }
}

load_ds <- function(species) {
  function(path) {
    ds_temp_humid <- rehydrate(path, "ds_temp_humid")
    function(temperature, humidity) {
      ds_temp_humid(temperature, humidity, species = species)
    }
  }
}

# each function to compare: how to load it, the grid to compare it on, how to
# predict on that grid, and whether it returns a daily survival probability
temperature_function <- function(load, daily_survival = FALSE) {
  list(load = load,
       grid = temperature_grid,
       predict = function(f, grid) f(grid$temperature),
       daily_survival = daily_survival)
}

density_function <- function(name) {
  list(load = function(path) rehydrate(path, name),
       grid = density_grid,
       predict = function(f, grid) f(grid$temperature, grid$density),
       daily_survival = TRUE)
}

humidity_function <- function(species) {
  list(load = load_ds(species),
       grid = humidity_grid,
       predict = function(f, grid) f(grid$temperature, grid$humidity),
       daily_survival = TRUE)
}

functions_to_check <- list(
  mdr_temp_As = temperature_function(function(path) rehydrate(path, "mdr_temp_As")),
  efd_temp_As = temperature_function(function(path) rehydrate(path, "efd_temp_As")),
  das_temp_As = temperature_function(function(path) rehydrate(path, "das_temp_As"),
                                     daily_survival = TRUE),
  pea_temp_As = temperature_function(load_pea("As")),
  das_temp_dens_As = density_function("das_temp_dens_As"),
  ds_temp_humid_As = humidity_function("An. stephensi"),
  mdr_temp_Ag = temperature_function(function(path) rehydrate(path, "mdr_temp_Ag")),
  efd_temp_Ag = temperature_function(function(path) rehydrate(path, "efd_temp_Ag")),
  das_temp_Ag = temperature_function(function(path) rehydrate(path, "das_temp_Ag"),
                                     daily_survival = TRUE),
  pea_temp_Ag = temperature_function(load_pea("Ag")),
  das_temp_dens_Ag = density_function("das_temp_dens_Ag"),
  ds_temp_humid_Ag = humidity_function("An. gambiae")
)

# compare over the whole grid (0-50 C), and over roughly the range of
# temperatures in the data (16-36 C)
differences <- imap(
  functions_to_check,
  function(spec, name) {
    saved <- spec$predict(spec$load(saved_path), spec$grid)
    refit <- spec$predict(spec$load(refit_path), spec$grid)
    in_data_range <- spec$grid$temperature >= 16 & spec$grid$temperature <= 36
    bind_rows(
      "0-50" = compare_predictions(spec$grid,
                                   reference = saved,
                                   other = refit,
                                   daily_survival = spec$daily_survival),
      "16-36" = compare_predictions(spec$grid[in_data_range, ],
                                    reference = saved[in_data_range],
                                    other = refit[in_data_range],
                                    daily_survival = spec$daily_survival),
      .id = "temperature_range_C"
    ) %>%
      mutate(fun = name, .before = 1)
  }
) %>%
  bind_rows()

cat("== 3. Refitted vs saved functions ==\n")
print(differences, n = Inf, width = Inf)
cat("\n")

# fitted constants stored alongside the functions
saved_object <- function(path, name) readRDS(file.path(path, paste0(name, ".RDS")))

constants <- tribble(
  ~quantity, ~saved, ~refit,
  "density effect on aquatic log hazard, An. stephensi (dd_effect)",
  saved_object(saved_path, "das_temp_dens_As")$dd_effect,
  saved_object(refit_path, "das_temp_dens_As")$dd_effect,
  "density effect on aquatic logit survival, An. gambiae (dd_effect)",
  saved_object(saved_path, "das_temp_dens_Ag")$dd_effect,
  saved_object(refit_path, "das_temp_dens_Ag")$dd_effect,
  "adult survival lab-to-field log-hazard correction",
  saved_object(saved_path, "ds_temp_humid")$log_hazard_correction,
  saved_object(refit_path, "ds_temp_humid")$log_hazard_correction,
  "adult survival GAM negative binomial theta",
  saved_object(saved_path, "ds_temp_humid")$model$family$getTheta(TRUE),
  saved_object(refit_path, "ds_temp_humid")$model$family$getTheta(TRUE)
) %>%
  mutate(abs_diff = abs(refit - saved))

cat("== Fitted constants ==\n")
print(constants, width = Inf)

# the adult survival GAM is rank deficient (see mgcv::gam.check()), so its
# coefficients are not unique; compare its fitted values instead
fitted_diff <- max(abs(
  saved_object(saved_path, "ds_temp_humid")$model$linear.predictors -
    saved_object(refit_path, "ds_temp_humid")$model$linear.predictors
))
cat("\nAdult survival GAM: largest absolute difference between fitted values (log scale): ",
    signif(fitted_diff, 3), "\n", sep = "")

write_csv(convergence, file.path(refit_path, "check_convergence.csv"))
write_csv(monte_carlo_error, file.path(refit_path, "check_monte_carlo_error.csv"))
write_csv(differences, file.path(refit_path, "check_differences.csv"))
write_csv(constants, file.path(refit_path, "check_constants.csv"))
