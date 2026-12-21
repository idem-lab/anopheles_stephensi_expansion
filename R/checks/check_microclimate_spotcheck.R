# Spot check of microclimate against TerraClimate (notes.md, entry of 2026-12-21).
# At a few sites, compares TerraClimate's monthly mean air temperature, (tmax + tmin) / 2
# as in R/terraclimate_monthly_temperature.R, with container microclimate simulated by
# mosmicrosim's create_micro() and NicheMapR::microclimate(). Then it shows what each
# temperature means for the life table's monthly growth factor Lambda.
#
# Two site sets:
#   records: the WHO MTM records on Sudan's Red Sea coast (Port Sudan and Tokar; larvae
#            collected in 2016 and in late 2017 or early 2018) and Khartoum. Run for 2017,
#            the summer between the two collections.
#   domain:  eight sites across the domain. Run for 2025, the stand-in climate year (#27).
#
# Usage, from the project root, with a local clone of github.com/goldingn/mosmicrosim
# (checked at commit 2dfbeeb):
#   MOSMICROSIM=/path/to/mosmicrosim Rscript R/checks/check_microclimate_spotcheck.R 2017 records
#   MOSMICROSIM=/path/to/mosmicrosim Rscript R/checks/check_microclimate_spotcheck.R 2025 domain
# Each site takes about 30 s. TerraClimate v1.1 is read over OPeNDAP: 6 variables x 3 years
# at each site's cell. Needs output/tabular/effective_growth_lookup.RDS
# (R/compute_effective_growth.R). Writes
# output/tabular/microclimate_spotcheck_<year>_<set>.csv.
#
# Weather: mosmicrosim's own path from TerraClimate (process_terraclimate_pixel_vars(),
# daily_from_monthly_climate(), clear_sky_radiation_12mo(), altitude_m()). It is fed the
# TerraClimate v1.1 yearly files at the site's 1/30 degree cell: the target year, the
# year before as burn-in, and one more year to pad the daily spline. January of the next
# year is padded with pad_last_month().
#
# Surfaces, each in 50% shade (metout, soil) and 100% shade (shadmet, shadsoil):
#   container:     NicheMapR's rock (micro_global() soiltype 0: bulk density = mineral
#                  density, no organic cap, soil moisture model off), surface 100% wet
#   dry_container: the same rock, surface dry
#   ground:        create_micro() as shipped (organic cap, soil moisture model on)
# Air is taken at 5 cm. The wetness and the 5 cm height come from the legacy
# model_climatic_conditions() in R/functions/micro_functions.R. That function sets
# soiltype 1, which is sand in NicheMapR, though its comment says rock.
#
# Two workarounds, without changing mosmicrosim's code:
#   - mosmicrosim lists furrr in Imports but names it only in a comment. If furrr is not
#     installed, mosmicrosim is loaded from a temporary copy with that import removed.
#   - create_micro() builds the control vector of an older NicheMapR. NicheMapR 3.3.3's
#     microclimate() expects one more entry at the end: ndmax, iterations of each day to
#     reach a steady periodic. micro_global()'s default, 3, is appended.

suppressPackageStartupMessages({
  library(RNetCDF)
  library(dplyr)
})
source("R/functions/effective_growth_functions.R")

args <- commandArgs(trailingOnly = TRUE)
target_year <- if (length(args) >= 1) as.integer(args[1]) else 2017L
site_set <- if (length(args) >= 2) args[2] else "records"


# ---------------------------------------------------------- mosmicrosim

mosmicrosim_dir <- Sys.getenv("MOSMICROSIM")
if (!nzchar(mosmicrosim_dir) || !file.exists(file.path(mosmicrosim_dir, "DESCRIPTION"))) {
  stop("set MOSMICROSIM to a local clone of https://github.com/goldingn/mosmicrosim")
}
if (!requireNamespace("furrr", quietly = TRUE)) {
  copy_dir <- file.path(tempdir(), "mosmicrosim")
  dir.create(copy_dir, showWarnings = FALSE)
  file.copy(list.files(mosmicrosim_dir, full.names = TRUE, all.files = FALSE),
            copy_dir, recursive = TRUE)
  description <- readLines(file.path(copy_dir, "DESCRIPTION"))
  writeLines(description[!grepl("^\\s*furrr,?\\s*$", description)],
             file.path(copy_dir, "DESCRIPTION"))
  mosmicrosim_dir <- copy_dir
}
suppressMessages(pkgload::load_all(mosmicrosim_dir, export_all = TRUE, quiet = TRUE,
                                   helpers = FALSE))


# ---------------------------------------------------------- sites

sites <- switch(
  site_set,
  records = tribble(
    ~site,        ~lon,     ~lat,
    "Port Sudan", 37.13224, 19.61054,   # WHO MTM record, larvae 2016 to 2018
    "Tokar",      37.71873, 18.42601,   # WHO MTM record, larvae 2016 to 2018
    "Khartoum",   32.53,    15.55       # adults caught August-September 2018 (WHO MTM)
  ),
  domain = tribble(
    ~site,          ~lon,  ~lat,
    "Port Sudan",   37.22, 19.62,
    "Khartoum",     32.53, 15.55,
    "Djibouti",     43.15, 11.59,
    "Addis Ababa",  38.74,  9.03,
    "Lagos",         3.38,  6.52,
    "Bandar Abbas", 56.27, 27.18,
    "Delhi",        77.21, 28.61,
    "Kabul",        69.17, 34.53
  ),
  stop("site set must be 'records' or 'domain'")
)


# ---------------------------------------------------------- TerraClimate at the sites

thredds <- "http://thredds.northwestknowledge.net:8080/thredds/dodsC/TERRACLIMATE_ALL/data"
variables <- c("tmax", "tmin", "ppt", "ws", "vpd", "srad")
years <- (target_year - 2):target_year

open_tc <- function(variable, year) {
  nc <- open.nc(sprintf("%s/TerraClimate_%s_%d.nc", thredds, variable, year))
  stopifnot(att.get.nc(nc, "NC_GLOBAL", "version") == "v1.1",
            dim.inq.nc(nc, "time")$length == 12)
  nc
}

# each site's cell: the nearest cell centre with data, searched in a 7 x 7 window,
# because a coastal site may fall in a sea cell
nc <- open_tc("tmax", target_year)
lon_all <- var.get.nc(nc, "lon")
lat_all <- var.get.nc(nc, "lat")
cells <- lapply(seq_len(nrow(sites)), function(k) {
  i <- which.min(abs(lon_all - sites$lon[k])) + -3:3
  j <- which.min(abs(lat_all - sites$lat[k])) + -3:3
  v <- var.get.nc(nc, "tmax", start = c(min(i), min(j), 1), count = c(7, 7, 1),
                  unpack = TRUE, collapse = FALSE)[, , 1]
  grid <- expand.grid(ii = seq_along(i), jj = seq_along(j))
  grid$has_data <- !is.na(v[cbind(grid$ii, grid$jj)])
  grid$dist <- sqrt(((lon_all[i[grid$ii]] - sites$lon[k]) * cos(sites$lat[k] * pi / 180))^2 +
                      (lat_all[j[grid$jj]] - sites$lat[k])^2)
  best <- grid[grid$has_data, ][which.min(grid$dist[grid$has_data]), ]
  data.frame(i = i[best$ii], j = j[best$jj], lon_cell = lon_all[i[best$ii]],
             lat_cell = lat_all[j[best$jj]], km_from_site = best$dist * 111.32)
})
close.nc(nc)
sites <- bind_cols(sites, bind_rows(cells))

tc <- list()
for (variable in variables) for (year in years) {
  nc <- open_tc(variable, year)
  for (k in seq_len(nrow(sites))) {
    v <- var.get.nc(nc, variable, start = c(sites$i[k], sites$j[k], 1), count = c(1, 1, 12),
                    unpack = TRUE, collapse = FALSE)[1, 1, ]
    stopifnot(!anyNA(v))
    tc[[length(tc) + 1]] <- data.frame(site = sites$site[k], variable, year,
                                       month = 1:12, value = v)
  }
  close.nc(nc)
}
tc <- bind_rows(tc) |>
  tidyr::pivot_wider(names_from = variable, values_from = value) |>
  mutate(start = as.Date(sprintf("%d-%02d-01", year, month)),
         end = lubridate::ceiling_date(start, "month") - 1)

# for 2025, the values must match the stand-in raster that the patch values use
stand_in <- "output/rasters/climate/terraclimate_v1.1_tmean_2025.tif"
if (target_year == 2025 && file.exists(stand_in)) {
  from_raster <- terra::extract(terra::rast(stand_in), as.matrix(sites[, c("lon_cell", "lat_cell")]))
  from_here <- tc |> filter(year == 2025) |> mutate(tmean = (tmax + tmin) / 2) |>
    select(site, month, tmean) |>
    tidyr::pivot_wider(names_from = month, values_from = tmean)
  stopifnot(max(abs(as.matrix(from_raster) -
                      as.matrix(from_here[match(sites$site, from_here$site), -1]))) < 0.0051)
}


# ---------------------------------------------------------- microclimate

tc_elev <- terra::unwrap(tc_elev_wrapped)
dates <- seq(as.Date(sprintf("%d-01-01", target_year - 1)),
             as.Date(sprintf("%d-12-31", target_year)), by = 1)

run_site <- function(k) {
  s <- sites[k, ]
  monthly <- tc |> filter(site == s$site) |>
    select(start, end, tmax, tmin, ppt, ws, vpd, srad) |>
    pad_last_month(n_previous = 3)
  clearsky <- data.frame(latitude = s$lat_cell, longitude = s$lon_cell, month_id = 1:12,
                         clear_sky_SOLR = clear_sky_radiation_12mo(s$lat_cell, s$lon_cell))
  monthly_climate <- process_terraclimate_pixel_vars(monthly, s$lat_cell, s$lon_cell, clearsky)
  daily <- daily_from_monthly_climate(monthly_climate, dates_predict = dates)
  altitude <- altitude_m(s$lon_cell, s$lat_cell, altitude_raster = tc_elev)

  make <- function() {
    micro <- create_micro(latitude = s$lat_cell, longitude = s$lon_cell, altitude_m = altitude,
                          dates = daily$date,
                          daily_temp_max_c = daily$tmax, daily_temp_min_c = daily$tmin,
                          daily_rh_max_perc = daily$rhmax, daily_rh_min_perc = daily$rhmin,
                          daily_cloud_max_perc = daily$ccmax, daily_cloud_min_perc = daily$ccmin,
                          daily_wind_max_ms = daily$wsmax, daily_wind_min_ms = daily$wsmin,
                          daily_rainfall_mm = daily$rainfall_daily,
                          adult_height_m = 0.05, shade_prop = 0.5)
    micro$microinput <- c(micro$microinput, ndmax = 3)
    stopifnot(length(micro$microinput) == 75)
    micro
  }

  rock_container <- function(wet_pct) {
    micro <- make()
    rock <- make_soil_data(length(dates), mean(c(daily$tmax, daily$tmin)),
                           organic_cap = FALSE, bulk_density = 2.56)
    micro$soilprops <- rock$soil_properties
    micro$moists <- rock$soil_moisture
    micro$BD <- rock$BD
    micro$PCTWET <- rep(wet_pct, length(dates))
    micro$microinput["runmoist"] <- 0
    micro
  }

  hourly <- function(micro, surface) {
    sim <- NicheMapR::microclimate(micro)
    data.frame(site = s$site, surface,
               date = rep(daily$date, each = 24), hour = rep(0:23, length(dates)),
               air_ref = sim$metout[, "TAREF"],
               air_5cm_shade50 = sim$metout[, "TALOC"],
               air_5cm_shade100 = sim$shadmet[, "TALOC"],
               surface_shade50 = sim$soil[, "D0cm"],
               surface_shade100 = sim$shadsoil[, "D0cm"],
               rh_ref = sim$metout[, "RH"],
               wet_pct_shade100 = sim$shadmet[, "PCTWET"])
  }

  t0 <- Sys.time()
  out <- bind_rows(hourly(rock_container(100), "container"),
                   hourly(rock_container(0), "dry_container"),
                   hourly(make(), "ground"))
  cat(sprintf("%-12s cell %.3fE %.3fN (%.1f km from site), altitude %.0f m, %.0f s\n",
              s$site, s$lon_cell, s$lat_cell, s$km_from_site, altitude,
              as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  attr(out, "daily") <- mutate(daily, site = s$site)
  out
}

runs <- lapply(seq_len(nrow(sites)), run_site)
hourly_all <- bind_rows(runs) |> filter(lubridate::year(date) == target_year)
stopifnot(!anyNA(hourly_all))

# monthly means of hourly values
monthly_micro <- hourly_all |>
  mutate(month = lubridate::month(date)) |>
  group_by(site, surface, month) |>
  summarise(across(air_ref:wet_pct_shade100, mean), .groups = "drop")

# the daily weather mosmicrosim fed in, by month: its mean of (tmax + tmin) / 2
daily_inputs <- bind_rows(lapply(runs, attr, "daily")) |>
  filter(lubridate::year(date) == target_year) |>
  group_by(site, month = lubridate::month(date)) |>
  summarise(input_tmean = mean((tmax + tmin) / 2), .groups = "drop")

result <- monthly_micro |>
  left_join(tc |> filter(year == target_year) |>
              transmute(site, month, tc_tmean = (tmax + tmin) / 2),
            by = c("site", "month")) |>
  left_join(daily_inputs, by = c("site", "month"))

dir.create("output/tabular", recursive = TRUE, showWarnings = FALSE)
out_file <- sprintf("output/tabular/microclimate_spotcheck_%d_%s.csv", target_year, site_set)
write.csv(result, out_file, row.names = FALSE)


# ---------------------------------------------------------- report

lookup <- readRDS("output/tabular/effective_growth_lookup.RDS")
sigma <- attr(lookup, "levers")$sigma
d_m <- sapply(1:12, function(m) days_in_month(target_year, m))
lambda <- function(temperature, days, s_J) {
  e <- effective_growth_month(temperature, days, lookup)
  (1 - sigma) * effective_growth_at(e$f_1, e$g, s_J)
}

cat("\nThe warm temperature above which Lambda falls below 1, for a 31-day month:\n")
warm <- lookup$T[lookup$T > 25]
for (s_J in c(1, 0.5, 0.2)) {
  cat(sprintf("  s_J = %.1f: %.2f C\n", s_J, warm[which(lambda(warm, 31, s_J) < 1)[1]]))
}

cat("\nEach site's coldest and warmest month of", target_year, "(C):\n")
pick <- result |> filter(surface == "container") |> group_by(site) |>
  filter(tc_tmean %in% range(tc_tmean)) |> ungroup() |> select(site, month)
wide <- result |> semi_join(pick, by = c("site", "month")) |>
  tidyr::pivot_wider(id_cols = c(site, month, tc_tmean, input_tmean, air_ref, rh_ref),
                     names_from = surface,
                     values_from = c(surface_shade100, surface_shade50, air_5cm_shade100,
                                     wet_pct_shade100)) |>
  arrange(match(site, sites$site), tc_tmean)
print(as.data.frame(wide |> transmute(
  site, month = month.abb[month],
  TerraClimate = tc_tmean, input_daily = input_tmean, air_2m = air_ref, rh_2m = rh_ref,
  wet_full_shade = surface_shade100_container, air_5cm_full_shade = air_5cm_shade100_container,
  dry_full_shade = surface_shade100_dry_container, wet_half_shade = surface_shade50_container,
  dry_half_shade = surface_shade50_dry_container, ground_full_shade = surface_shade100_ground,
  ground_wet_pct = wet_pct_shade100_ground) |>
  mutate(across(where(is.numeric), ~ round(.x, 1)))), row.names = FALSE)

cat("\nOffsets over all site-months (C): min, median, max\n")
container <- filter(result, surface == "container")
dry <- filter(result, surface == "dry_container")
offset <- function(label, x) cat(sprintf("  %-40s %6.1f %6.1f %6.1f\n", label,
                                         min(x), median(x), max(x)))
offset("daily input mean - TerraClimate", container$input_tmean - container$tc_tmean)
offset("NicheMapR air at 2 m - daily input mean", container$air_ref - container$input_tmean)
offset("wet surface, full shade - TerraClimate", container$surface_shade100 - container$tc_tmean)
offset("wet surface, half shade - TerraClimate", container$surface_shade50 - container$tc_tmean)
offset("dry surface, full shade - TerraClimate", dry$surface_shade100 - dry$tc_tmean)
offset("dry surface, half shade - TerraClimate", dry$surface_shade50 - dry$tc_tmean)

cat("\nLambda in each setting, July and August, and the year's growth:\n")
for (one_site in sites$site) {
  w <- filter(container, site == one_site) |> arrange(month)
  d <- filter(dry, site == one_site) |> arrange(month)
  settings <- list(
    "TerraClimate (max + min)/2" = w$tc_tmean,
    "NicheMapR air at 2 m" = w$air_ref,
    "dry surface, full shade" = d$surface_shade100,
    "air 5 cm over water, full shade" = w$air_5cm_shade100,
    "wet surface, half shade" = w$surface_shade50,
    "wet surface, full shade" = w$surface_shade100,
    "annual mean, all year" = rep(mean(w$tc_tmean), 12)
  )
  cat("\n ", one_site, target_year, "\n")
  print(bind_rows(lapply(names(settings), function(setting) {
    temperature <- settings[[setting]]
    data.frame(setting, Jul = round(temperature[7], 1), Aug = round(temperature[8], 1),
               months_below_16 = sum(temperature < 16), months_above_36 = sum(temperature > 36),
               Lambda_Jul_Aug_sJ1 = sprintf("%.2f, %.2f", lambda(temperature, d_m, 1)[7],
                                            lambda(temperature, d_m, 1)[8]),
               log10_year_sJ1 = round(sum(log10(lambda(temperature, d_m, 1))), 1),
               log10_year_sJ0.5 = round(sum(log10(lambda(temperature, d_m, 0.5))), 1),
               log10_year_sJ0.2 = round(sum(log10(lambda(temperature, d_m, 0.2))), 1))
  })), row.names = FALSE)
}
cat("\nWritten:", out_file, "\n")
