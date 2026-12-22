# Patch values on the 250 km grid of the coarse test ground (#27), for each
# month of the stand-in climate (TerraClimate 2025): temperature, the effective
# growth quantities that are computed once, and those that depend on s_J.

# Habitat is proportional to pixel area for now (#27), so every patch value is
# an area-weighted mean over the patch's pixels:
#   - T_mean: the monthly mean air temperature, (tmax + tmin) / 2, unclamped;
#   - f_1, g, R_1, p1, theta: each pixel's values from the effective growth
#     lookup (#18), which clamps temperatures to 16-36 C. These area-weighted
#     means of g and R_1 are for the maps: the patch's g and R are defined in
#     README Eq 6a (g_sJ below). How to aggregate p1 and theta is open (#25);
#     the area-weighted mean is used for now;
#   - for each s_J in s_J_values:
#       lambda = sum_c a_c s_J^g_c f_1,c / sum_c a_c, README Eq 6 with h_c = a_c;
#       g_sJ = sum_c a_c f_c g_c / sum_c a_c f_c, with f_c = s_J^g_c f_1,c: the mean of g
#         weighted by growth. It equals d log(lambda) / d log(s_J), the patch's effective
#         generations in the month. The simulator takes the patch's R as Lambda^(1/g_sJ)
#         (R/functions/growth_simulation_functions.R);
#       R = s_J R_1, exact, since R is linear in s_J (README Eq 3). This is the area-weighted
#         mean of the pixels' R, not the R the simulator uses;
#       Lambda = (1 - sigma) lambda, the monthly growth factor (README Eq 18);
#       f_at_T: f at the patch's mean temperature, s_J^g f_1 evaluated at T_mean.
#       Comparing it with lambda shows the effect of averaging f over the patch.
# Per patch over the year:
#   - the annual mean, minimum and maximum of the patch's monthly T_mean (the
#     mean is the plain mean of the 12 months);
#   - for each s_J, the year's growth, log10 of prod_t Lambda_t (README Eq 19:
#     the patch can hold a population if it is above 0), and the number of
#     months with Lambda > 1.

# Inputs:
#   output/rasters/climate/terraclimate_v1.1_tmean_2025.tif (R/terraclimate_monthly_temperature.R)
#   output/tabular/coarse_grid_patches.csv, coarse_grid_pixels.RDS (R/coarse_grid.R)
#   output/tabular/effective_growth_lookup.RDS (R/compute_effective_growth.R)
# Outputs:
#   output/tabular/coarse_patch_monthly_2025.csv: one row per patch and month
#   output/tabular/coarse_patch_annual_2025.csv: one row per patch
#
# Run from the project root: Rscript R/coarse_patch_values.R

library(terra)
source("R/functions/effective_growth_functions.R")

year <- 2025
s_J_values <- c(0.2, 0.5, 1)

temperature <- rast(sprintf("output/rasters/climate/terraclimate_v1.1_tmean_%d.tif", year))
patches <- read.csv("output/tabular/coarse_grid_patches.csv")
pixels <- readRDS("output/tabular/coarse_grid_pixels.RDS")
lookup <- readRDS("output/tabular/effective_growth_lookup.RDS")
sigma <- attr(lookup, "levers")$sigma
cat("Lookup levers:", paste(names(attr(lookup, "levers")), unlist(attr(lookup, "levers")),
                            sep = " = ", collapse = ", "), "\n")

# monthly mean temperature of every pixel, pixels x months
pixel_T <- values(temperature)[pixels$cell, , drop = FALSE]
stopifnot(!anyNA(pixel_T), ncol(pixel_T) == 12)

weights <- pixels$area_km2
patch_weight <- as.numeric(rowsum(weights, pixels$patch))
stopifnot(identical(as.integer(rownames(rowsum(weights, pixels$patch))), patches$patch))

# area-weighted mean over each patch's pixels
patch_mean <- function(v) as.numeric(rowsum(weights * v, pixels$patch)) / patch_weight

monthly <- vector("list", 12)
for (m in 1:12) {
  d_m <- days_in_month(year, m)
  T_m <- pixel_T[, m]
  em <- effective_growth_month(T_m, d_m, lookup)

  out <- data.frame(
    patch = patches$patch, month = m, days = d_m,
    T_mean = patch_mean(T_m),
    clamped_share = patch_mean(as.numeric(T_m < 16 | T_m > 36)),
    f_1 = patch_mean(em$f_1),
    g = patch_mean(em$g),
    R_1 = patch_mean(em$R_1),
    p1 = patch_mean(em$p1),
    theta = patch_mean(em$theta)
  )

  # the life table at the patch's mean temperature, for f_at_T
  at_mean <- effective_growth_month(out$T_mean, d_m, lookup)

  for (s_J in s_J_values) {
    f <- effective_growth_at(em$f_1, em$g, s_J)
    lambda <- patch_mean(f)
    out[[paste0("lambda_sJ", s_J)]] <- lambda
    out[[paste0("g_sJ", s_J)]] <- patch_mean(f * em$g) / lambda
    # check: g_sJ is the slope of log(lambda) in log(s_J), by a central difference
    step <- 1e-4
    slope <- (log(patch_mean(effective_growth_at(em$f_1, em$g, s_J * exp(step)))) -
                log(patch_mean(effective_growth_at(em$f_1, em$g, s_J * exp(-step))))) / (2 * step)
    stopifnot(max(abs(slope / out[[paste0("g_sJ", s_J)]] - 1)) < 1e-6)
    out[[paste0("R_sJ", s_J)]] <- s_J * out$R_1
    out[[paste0("Lambda_sJ", s_J)]] <- (1 - sigma) * lambda
    out[[paste0("f_at_T_sJ", s_J)]] <- effective_growth_at(at_mean$f_1, at_mean$g, s_J)
  }
  monthly[[m]] <- out
}
monthly <- do.call(rbind, monthly)
monthly <- monthly[order(monthly$patch, monthly$month), ]

# ------------------------------------------------------------------ annual

annual <- data.frame(patch = patches$patch)
T_by_patch <- matrix(monthly$T_mean, ncol = 12, byrow = TRUE)
annual$T_annual_mean <- rowMeans(T_by_patch)
annual$T_coldest_month <- apply(T_by_patch, 1, min)
annual$T_warmest_month <- apply(T_by_patch, 1, max)
for (s_J in s_J_values) {
  Lambda <- matrix(monthly[[paste0("Lambda_sJ", s_J)]], ncol = 12, byrow = TRUE)
  annual[[paste0("log10_annual_growth_sJ", s_J)]] <- rowSums(log10(Lambda))
  annual[[paste0("months_growing_sJ", s_J)]] <- rowSums(Lambda > 1)
}

# ------------------------------------------------------------------ checks

stopifnot(
  nrow(monthly) == 12 * nrow(patches),
  !anyNA(monthly), !anyNA(annual),
  # at s_J = 1, lambda is the patch's mean f_1
  max(abs(monthly$lambda_sJ1 / monthly$f_1 - 1)) < 1e-12,
  # a smaller s_J never raises growth
  all(monthly$lambda_sJ0.2 <= monthly$lambda_sJ0.5),
  all(monthly$lambda_sJ0.5 <= monthly$lambda_sJ1),
  # the growth-weighted g is positive, so the simulator's R = Lambda^(1/g) is defined
  all(sapply(s_J_values, function(s) all(monthly[[paste0("g_sJ", s)]] > 0)))
)

# ------------------------------------------------------------------ save

write.csv(monthly, sprintf("output/tabular/coarse_patch_monthly_%d.csv", year), row.names = FALSE)
write.csv(annual, sprintf("output/tabular/coarse_patch_annual_%d.csv", year), row.names = FALSE)

cat("Saved", nrow(monthly), "patch-months and", nrow(annual), "patches\n")
for (s_J in s_J_values) {
  growth <- annual[[paste0("log10_annual_growth_sJ", s_J)]]
  cat(sprintf("s_J = %.1f: %d of %d patches persist (prod Lambda > 1); median months with Lambda > 1: %g\n",
              s_J, sum(growth > 0), nrow(annual), median(annual[[paste0("months_growing_sJ", s_J)]])))
}
