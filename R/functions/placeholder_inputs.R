# Placeholder inputs for the simulator pipeline (#32).
#
# EVERYTHING DEFINED IN THIS FILE IS MADE UP, or stands in for an input we do not have yet.
# It is here so that the whole workflow runs, from parameter values to first-detection data.
# Nothing simulated with it is a result.
#
# One function per input. Each returns exactly the structure the real input will have. To
# swap in a real input, write a function with the same arguments and the same return value,
# and put it in the list:
#   inputs <- placeholder_inputs()
#   inputs$journeys <- read_journeys
# A function wrapped in make_placeholder() is reported by placeholder_table(inputs), which
# every run prints and saves. A real input is not wrapped, so it drops off that list. Built
# volume is the first real one: read_built_volume(), in landscape_functions.R.
#
# Nothing is read when this file is sourced.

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

# ------------------------------------------------------------------ climate

# MADE UP: every simulated year has the climate of 2025. The 2025 temperatures are real.
# REPLACED BY: TerraClimate monthly means for each simulated year, on the same pixels.
# WAITS FOR: #6.
#   pixels: data frame with cell, the pixel's cell number in the raster of pixels
#   years:  the simulated years
# Returns a list:
#   source_year: the climate years read, one per element of temperature
#   temperature: list of matrices, pixels x 12 months, C
#   index:       for each simulated year, which element of temperature it uses. The real
#                input has one element per year, and index 1, 2, 3, ...
placeholder_climate <- make_placeholder(
  function(pixels, years) {
    raster <- terra::rast("output/rasters/climate/pixel_tmean_2025.tif")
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
# of land. eps_A and its prior hold only for these volumes.
# Land is a poor stand-in for people. V_u / L_u, which sets the chance of being carried (Eq 7),
# is about 0.02 per km2 of habitat on average at zeta = 0.8, but thousands in blocks of desert
# with hardly any buildings.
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
# 2025, is the last year with a search in the WHO MTM file.
# REPLACED BY: a first year that follows from the introduction model.
# WAITS FOR: #3.
placeholder_years <- make_placeholder(
  function() 2000:2025,
  made_up = "the simulation starts in 2000",
  replaced_by = "a first year from the model of introductions",
  issue = "#3"
)

# ------------------------------------------------------------------ fixed parameters

# ASSUMED: carried females move in groups of 30 (README Eqs 10 and 12), and the smallest
# habitat has room for 30 adults (Eq 1a; docs/smallest_habitat/smallest_habitat.md). The values
# were chosen for the model, but no data settle them.
# REPLACED BY: nothing. A sensitivity analysis is to try other values: 15 or 60 for C_min.
# creep_searches switches the rule for creep that leads to no habitat: 0, she stays in her
# patch; 1, she searches until she finds habitat.
# Returns a named vector of the parameters that are not inferred.
placeholder_fixed_parameters <- make_placeholder(
  function() c(C_min = 30, group_size = 30, creep_searches = 0),
  made_up = "C_min and group_size: 30 adults in the smallest habitat, 30 females a group, both assumed",
  replaced_by = "nothing; other values are to be tried in a sensitivity analysis",
  issue = "#38, #30"
)

# ------------------------------------------------------------------ priors

# MADE UP: xi, eps_A, intro_year and intro_females. s_J and rho take values already in this
# repository, for want of better; they were not chosen for this model. Only zeta's prior has
# been argued for (docs/smallest_habitat/smallest_habitat.md).
# REPLACED BY: priors that are argued for, and checked against the observed data.
# WAITS FOR: #22 (s_J, rho), #3 (introductions), #9 (dispersal).
# Returns one row per inferred parameter:
#   distribution, a, b: uniform(a, b), loguniform(a, b), normal(mean a, sd b), positivenormal
#                       (the same, cut off at zero) or logitnormal (between 0 and 1; mean a
#                       and sd b on the logit scale)
#   transform: to an unbounded scale for training (#22): logit (between a and b if uniform,
#              or else between 0 and 1), log or none
#   basis:     where the numbers come from
placeholder_priors <- make_placeholder(
  function() {
    prior <- function(name, distribution, a, b, transform, basis) {
      data.frame(name, distribution, a, b, transform, basis)
    }
    rbind(
      prior("s_J", "uniform", 0.1, 1, "logit",
            "lower end from the hot-site check (#22); shape made up"),
      prior("zeta", "positivenormal", 0.8, 0.3, "log",
            "docs/smallest_habitat/smallest_habitat.md (#38)"),
      prior("xi", "loguniform", 1, 30, "log", "made up; km per generation"),
      prior("eps_A", "loguniform", 1e-6, 1e-2, "log", "made up; tied to the made-up journeys"),
      prior("intro_year", "uniform", 2000, 2012 + 8 / 12, "logit",
            "made up; any month before the first detection in Djibouti, September 2012"),
      prior("intro_females", "loguniform", 5, 500, "log", "made up; as many males arrive"),
      prior("rho", "logitnormal", qlogis(0.01), 1, "logit",
            "legacy model's prior on a yearly rate, not on a rate per search")
    )
  },
  made_up = "priors: ranges of xi, eps_A and the introduction; s_J and rho borrowed",
  replaced_by = "priors that are argued for",
  issue = "#22, #3, #9"
)

# ------------------------------------------------------------------ all inputs

# The inputs of a run, by name. Replace an element to swap in a real input. built_volume is
# real; the others are placeholders.
placeholder_inputs <- function() {
  list(built_volume = read_built_volume,
       climate = placeholder_climate,
       admin_units = placeholder_admin_units,
       journeys = placeholder_journeys,
       introduction_site = placeholder_introduction_site,
       years = placeholder_years,
       fixed_parameters = placeholder_fixed_parameters,
       priors = placeholder_priors)
}
