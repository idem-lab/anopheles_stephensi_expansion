# Placeholder inputs for the simulator pipeline (#32).
#
# EVERYTHING IN THIS FILE IS MADE UP, or stands in for an input we do not have yet. It is
# here so that the whole workflow runs, from parameter values to first-detection data.
# Nothing simulated with it is a result.
#
# One function per input. Each returns exactly the structure the real input will have. To
# swap in a real input, write a function with the same arguments and the same return value,
# and put it in the list:
#   inputs <- placeholder_inputs()
#   inputs$habitat_covariates <- read_habitat_covariates
# A function wrapped in make_placeholder() is reported by placeholder_table(inputs), which
# every run prints and saves. A real input is not wrapped, so it drops off that list.
#
# Nothing is read when this file is sourced. with_seed() is in landscape_functions.R.

# ------------------------------------------------------------------ labels

# Mark a function as a placeholder.
#   made_up:     what is invented
#   replaced_by: the real input that takes its place
#   issue:       where that is tracked
make_placeholder <- function(f, made_up, replaced_by, issue) {
  structure(f, placeholder = data.frame(made_up = made_up, replaced_by = replaced_by,
                                        issue = issue))
}

# The placeholders in a list of inputs: one row for each.
placeholder_table <- function(inputs) {
  labels <- lapply(inputs, attr, "placeholder")
  labels <- labels[!vapply(labels, is.null, logical(1))]
  if (length(labels) == 0) {
    return(data.frame(input = character(0), made_up = character(0),
                      replaced_by = character(0), issue = character(0)))
  }
  data.frame(input = names(labels), do.call(rbind, labels), row.names = NULL)
}

print_placeholders <- function(table) {
  if (nrow(table) == 0) return(cat("No placeholder inputs.\n"))
  cat("PLACEHOLDER INPUTS. The output of this run is not a result.\n")
  cat(sprintf("  %-20s %s\n  %-20s   waits for: %s (%s)\n", table$input, table$made_up, "",
              table$replaced_by, table$issue), sep = "")
}

# ------------------------------------------------------------------ helper

# A smooth random surface with mean 0 and variance about 1: a sum of cosine waves with
# random directions, so it is a function of position alone. A pixel gets the same value on
# any grid and in any region.
#   x, y:     position, km
#   range_km: distance over which the surface changes
smooth_surface <- function(x, y, range_km, seed, n_waves = 60) {
  waves <- with_seed(seed, list(x = rnorm(n_waves) / range_km, y = rnorm(n_waves) / range_km,
                                phase = runif(n_waves, 0, 2 * pi)))
  total <- numeric(length(x))
  for (w in seq_len(n_waves)) {
    total <- total + cos(waves$x[w] * x + waves$y[w] * y + waves$phase[w])
  }
  total * sqrt(2 / n_waves)
}

# ------------------------------------------------------------------ habitat covariates

# MADE UP: three random smooth surfaces that have the names and roles of the real
# covariates and nothing else to do with them. built_volume has a flat rural background
# with "towns" of about 50 km that match no real town.
# REPLACED BY: GHSL built volume (log1p) and MODIS tasselled-cap brightness and wetness from
# MAP, aggregated to the TerraClimate pixels and scaled, as in R/prep_larval_covariates.R.
# WAITS FOR: the MAP covariates (#32).
#   pixels: data frame with x and y, in m, in the grid's projection
# Returns a matrix, pixels x covariates, each scaled to mean 0 and sd 1 over Africa.
placeholder_habitat_covariates <- make_placeholder(
  function(pixels) {
    x <- pixels$x / 1e3
    y <- pixels$y / 1e3
    towns <- pmax(smooth_surface(x, y, range_km = 50, seed = 101), 0)
    # mean and sd of a standard normal cut off below at 0
    towns <- (towns - 1 / sqrt(2 * pi)) / sqrt(1 / 2 - 1 / (2 * pi))
    cbind(built_volume = towns,
          tcb = smooth_surface(x, y, range_km = 300, seed = 102),
          tcw = smooth_surface(x, y, range_km = 300, seed = 103))
  },
  made_up = "built_volume, tcb, tcw: random smooth surfaces",
  replaced_by = "MAP covariates (GHSL, MODIS) on the TerraClimate pixels",
  issue = "#32"
)

# ------------------------------------------------------------------ climate

# MADE UP: every simulated year has the climate of 2025. The 2025 temperatures are real.
# REPLACED BY: TerraClimate monthly means for each simulated year.
# WAITS FOR: #6.
#   pixels: data frame with cell, the pixel's cell number in the TerraClimate raster
#   years:  the simulated years
# Returns a list:
#   source_year: the climate years read, one per element of temperature
#   temperature: list of matrices, pixels x 12 months, C
#   index:       for each simulated year, which element of temperature it uses. The real
#                input has one element per year, and index 1, 2, 3, ...
placeholder_climate <- make_placeholder(
  function(pixels, years) {
    raster <- terra::rast("output/rasters/climate/terraclimate_v1.1_tmean_2025.tif")
    temperature <- vapply(1:12, function(m) {
      terra::values(raster[[m]], mat = FALSE)[pixels$cell]
    }, numeric(nrow(pixels)))
    list(source_year = 2025, temperature = list(temperature), index = rep(1L, length(years)))
  },
  made_up = "the climate of 2025 in every simulated year",
  replaced_by = "TerraClimate for each year",
  issue = "#6"
)

# ------------------------------------------------------------------ admin units

# MADE UP: each country is cut into 250 km blocks, which stand in for its admin-1 units.
# Countries are real.
# REPLACED BY: the admin-1 unit of each pixel, from admin-1 boundaries.
# WAITS FOR: #9.
#   pixels: data frame with x, y and country (ISO3)
# Returns the name of each pixel's unit. A unit lies in one country.
placeholder_admin_units <- make_placeholder(
  function(pixels) {
    paste(pixels$country, floor(pixels$x / 250e3), floor(pixels$y / 250e3), sep = "_")
  },
  made_up = "250 km blocks within countries",
  replaced_by = "admin-1 boundaries",
  issue = "#9"
)

# ------------------------------------------------------------------ journeys

# MADE UP: a gravity rule, land area x land area / (distance^2 + 100^2), with a tenth of the
# journeys when a border is crossed. The constant 0.1 puts V_u at around 1 journey per km2
# of land. So eps_A reads roughly as the chance of being carried per generation in an
# average unit, and its prior holds only for these volumes.
# REPLACED BY: volumes from models fitted to human mobility data: Meta Activity Space within
# countries, Meta Travel Patterns between them.
# WAITS FOR: #9.
#   units: data frame with unit, country, x, y (centre, m) and land_km2
# Returns a data frame with one row per route: from (a unit), to (another unit of the same
# country, or the ISO3 code of another country) and volume (journeys).
placeholder_journeys <- make_placeholder(
  function(units) {
    distance2 <- outer(units$x, units$x, "-")^2 + outer(units$y, units$y, "-")^2
    volume <- 0.1 * outer(units$land_km2, units$land_km2) / (distance2 / 1e6 + 100^2)
    abroad <- outer(units$country, units$country, "!=")
    volume[abroad] <- 0.1 * volume[abroad]
    diag(volume) <- 0

    within <- which(!abroad & volume > 0, arr.ind = TRUE)
    to_country <- t(rowsum(t(volume * abroad), units$country))   # units x countries
    across <- which(to_country > 0, arr.ind = TRUE)
    rbind(
      data.frame(from = units$unit[within[, 1]], to = units$unit[within[, 2]],
                 volume = volume[within]),
      data.frame(from = units$unit[across[, 1]], to = colnames(to_country)[across[, 2]],
                 volume = to_country[across])
    )
  },
  made_up = "a gravity rule on land area and distance",
  replaced_by = "volumes from the fitted mobility models",
  issue = "#9"
)

# ------------------------------------------------------------------ background points

# MADE UP: where the background points are. They are drawn at random over land, not over
# populated places. Their number, 500, is the legacy model's.
# REPLACED BY: random points over populated areas, as in the legacy model
# (R/an_stephensi_suitability_spread.R), once populated_areas.tif can be made.
# WAITS FOR: the MAP covariates (#32).
#   pixels: data frame with lon, lat and area_km2, over the whole of Africa
# Returns a data frame with x and y (longitude and latitude).
placeholder_background_points <- make_placeholder(
  function(pixels, n = 500) {
    chosen <- with_seed(104, sample.int(nrow(pixels), n, prob = pixels$area_km2))
    data.frame(x = pixels$lon[chosen], y = pixels$lat[chosen])
  },
  made_up = "500 random points over land, not over populated places",
  replaced_by = "random points over populated areas",
  issue = "#32"
)

# ------------------------------------------------------------------ detection density

# MADE UP: e_i = 0 at every point, so the detection rate is the same everywhere and delta_1
# HAS NO EFFECT on the output.
# REPLACED BY: the definition of e that is still to be decided. #22 argues for building it
# inside the simulator from simulated detections; then it is no longer a fixed input.
# WAITS FOR: #22, decision 1.
#   points: data frame of detection points
# Returns e_i for each point, 0 or more.
placeholder_detection_density <- make_placeholder(
  function(points) numeric(nrow(points)),
  made_up = "e_i = 0 everywhere, so delta_1 has no effect",
  replaced_by = "a definition of e_i",
  issue = "#22 decision 1"
)

# ------------------------------------------------------------------ introductions

# MADE UP: one introduction, at the city of Djibouti. When it happens and how many arrive
# are parameters, intro_year and intro_females.
# REPLACED BY: the introduction model still to be decided.
# WAITS FOR: #3.
# Returns longitude and latitude.
placeholder_introduction_site <- make_placeholder(
  function() c(lon = 43.15, lat = 11.59),
  made_up = "a single introduction, at Djibouti",
  replaced_by = "a model of introductions",
  issue = "#3"
)

# ------------------------------------------------------------------ simulated years

# MADE UP: the first year, 2000, the earliest introduction the prior allows. The last year,
# 2022, is the last year in the WHO MTM file, where detections are censored.
# REPLACED BY: a first year that follows from the introduction model.
# WAITS FOR: #3.
placeholder_years <- make_placeholder(
  function() 2000:2022,
  made_up = "the simulation starts in 2000",
  replaced_by = "a first year from the model of introductions",
  issue = "#3"
)

# ------------------------------------------------------------------ fixed parameters

# ASSUMED: carried females move in groups of 30 (README Eqs 10 and 12). The value was
# chosen for the model, but no data stand behind it.
# REPLACED BY: nothing. A sensitivity analysis is to try other values.
# Returns a named vector of the parameters that are not inferred.
placeholder_fixed_parameters <- make_placeholder(
  function() c(group_size = 30),
  made_up = "group_size: carried females move in groups of 30, an assumed value",
  replaced_by = "nothing; other values are to be tried in a sensitivity analysis",
  issue = "#30"
)

# ------------------------------------------------------------------ priors

# MADE UP: xi, eps_A, intro_year and intro_females. The others take values already in this
# repository, for want of better; they were not chosen for this model.
# REPLACED BY: priors that are argued for, and checked against the observed data.
# WAITS FOR: #22 (kappa, s_J, zeta), #3 (introductions), #9 (dispersal).
# Returns one row per inferred parameter:
#   distribution, a, b: uniform(a, b), loguniform(a, b), normal(mean a, sd b) or
#                       halfnormal(sd a)
#   transform: to an unbounded scale for training (#22): logit (between a and b), log or none
#   basis:     where the numbers come from
placeholder_priors <- make_placeholder(
  function() {
    prior <- function(name, distribution, a, b, transform, basis) {
      data.frame(name, distribution, a, b, transform, basis)
    }
    rbind(
      prior("s_J", "uniform", 0.1, 1, "logit",
            "lower end from the hot-site check (#22); shape made up"),
      prior("zeta_built_volume", "normal", 0, 1, "none", "legacy model's prior"),
      prior("zeta_tcb", "normal", 0, 1, "none", "legacy model's prior"),
      prior("zeta_tcw", "normal", 0, 1, "none", "legacy model's prior"),
      prior("xi", "loguniform", 1, 30, "log", "made up; km per generation"),
      prior("eps_A", "loguniform", 1e-6, 1e-2, "log", "made up; tied to the made-up journeys"),
      prior("kappa", "loguniform", 0.03125, 31.25, "log",
            "the range tried in R/coarse_growth_test.R (#27); km2 of habitat per adult"),
      prior("intro_year", "uniform", 2000, 2012 + 8 / 12, "logit",
            "made up; any month before the first detection in Djibouti, September 2012"),
      prior("intro_females", "loguniform", 5, 500, "log", "made up; as many males arrive"),
      prior("delta_0", "normal", qlogis(0.01), 1, "none", "legacy model's prior"),
      prior("delta_1", "halfnormal", 1, NA, "log", "legacy model's prior; no effect while e_i = 0")
    )
  },
  made_up = "priors: ranges of xi, eps_A and the introduction; the rest borrowed",
  replaced_by = "priors that are argued for",
  issue = "#22, #3, #9"
)

# ------------------------------------------------------------------ all inputs

# The inputs of a run, by name. Replace an element to swap in a real input.
placeholder_inputs <- function() {
  list(habitat_covariates = placeholder_habitat_covariates,
       climate = placeholder_climate,
       admin_units = placeholder_admin_units,
       journeys = placeholder_journeys,
       background_points = placeholder_background_points,
       detection_density = placeholder_detection_density,
       introduction_site = placeholder_introduction_site,
       years = placeholder_years,
       fixed_parameters = placeholder_fixed_parameters,
       priors = placeholder_priors)
}
