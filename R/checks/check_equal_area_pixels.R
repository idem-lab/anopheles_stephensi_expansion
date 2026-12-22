# What does reprojecting TerraClimate onto equal-area pixels change (#34)?
#
#   1. Land area by country, against the TerraClimate cells
#   2. Temperature: each pixel against the TerraClimate cell that holds its centre, and how
#      many TerraClimate cells are used
#   3. Monthly growth (Lambda, README Eq 18) averaged over 250 km squares, against the same
#      average over the TerraClimate cells
#   4. How far off distances are in the projection
#
# Checks 1 to 3 stop if the change is larger than stated; 4 only reports.
#
# Inputs: output/tabular/pixels.RDS and output/rasters/climate/pixel_tmean_2025.tif
#   (R/equal_area_pixels.R); output/tabular/coarse_grid_pixels.RDS (R/coarse_grid.R);
#   output/tabular/effective_growth_lookup.RDS (R/compute_effective_growth.R);
#   output/rasters/climate/terraclimate_v1.1_tmean_2025.tif
# Run from the project root: Rscript R/checks/check_equal_area_pixels.R   (about 1 minute)

library(terra)
source("R/functions/pixel_functions.R")
source("R/functions/effective_growth_functions.R")

pixels <- readRDS("output/tabular/pixels.RDS")
source_cells <- readRDS("output/tabular/coarse_grid_pixels.RDS")
source_cells <- source_cells[source_cells$country %in% africa_iso3, ]
terraclimate <- rast("output/rasters/climate/terraclimate_v1.1_tmean_2025.tif")
new <- values(rast("output/rasters/climate/pixel_tmean_2025.tif"))[pixels$cell, ]
old <- values(terraclimate)[source_cells$cell, ]

# ------------------------------------------------------------------ 1. land area

area_new <- table(pixels$country) * pixel_km^2
area_old <- tapply(source_cells$area_km2, source_cells$country, sum)
ratio <- area_new[names(area_old)] / area_old
big <- area_old > 10000
cat(sprintf("1. Land: %.3f million km2 on pixels, %.3f in TerraClimate cells\n", sum(area_new) / 1e6,
            sum(area_old) / 1e6))
cat(sprintf("   countries over 10,000 km2: ratio %.3f to %.3f\n", min(ratio[big]), max(ratio[big])))
cat("   only on the new pixels:", setdiff(names(area_new), names(area_old)), "\n")
stopifnot(abs(ratio[big] - 1) < 0.02)

# ------------------------------------------------------------------ 2. temperature

holds_centre <- cellFromXY(terraclimate, as.matrix(pixels[c("lon", "lat")]))
same <- rowSums(abs(new - values(terraclimate)[holds_centre, ]) > 1e-4) == 0
used <- table(factor(holds_centre, levels = source_cells$cell))
cat(sprintf("2. %.3f%% of pixels have the temperatures of the TerraClimate cell at their centre\n",
            100 * mean(same, na.rm = TRUE)))
cat(sprintf("   TerraClimate cells used never: %.1f%%, once: %.1f%%, more than once: %.1f%%\n",
            100 * mean(used == 0), 100 * mean(used == 1), 100 * mean(used > 1)))
stopifnot(mean(same, na.rm = TRUE) > 0.999)

# ------------------------------------------------------------------ 3. growth

lookup <- readRDS("output/tabular/effective_growth_lookup.RDS")
sigma <- attr(lookup, "levers")$sigma
growth <- function(temperature, month, s_J) {
  e <- effective_growth_month(temperature, days_in_month(2025, month), lookup)
  (1 - sigma) * effective_growth_at(e$f_1, e$g, s_J)                     # Eq 18
}
square <- function(x, y) paste(floor((x - lattice_x) / 250e3), floor((y - lattice_y) / 250e3))
new_square <- square(pixels$x, pixels$y)
old_square <- square(source_cells$x, source_cells$y)
whole <- names(which(table(new_square) > 0.5 * 70^2))      # squares that are mostly land
cat(sprintf("3. Mean Lambda over %d squares of 250 km, pixels / TerraClimate cells\n", length(whole)))
for (s_J in c(0.2, 1)) {
  ratio <- sapply(1:12, function(m) {
    a <- tapply(growth(new[, m], m, s_J), new_square, mean)[whole]
    b <- growth(old[, m], m, s_J)
    b <- tapply(b * source_cells$area_km2, old_square, sum) / tapply(source_cells$area_km2, old_square, sum)
    a / b[whole]
  })
  cat(sprintf("   s_J = %.1f: %.3f to %.3f; within 1%% for %.1f%% of squares and months\n", s_J,
              min(ratio), max(ratio), 100 * mean(abs(ratio - 1) < 0.01)))
  stopifnot(abs(ratio - 1) < 0.05)
}

# ------------------------------------------------------------------ 4. distance

# On a sphere, the projection shortens distances by cos(c / 2) in the direction away from its
# centre, c radians away, and stretches them by the inverse across that direction.
radians <- pi / 180
c_away <- acos(pmin(1, sin(5 * radians) * sin(pixels$lat * radians) +
                      cos(5 * radians) * cos(pixels$lat * radians) * cos((pixels$lon - 20) * radians)))
off <- 1 / cos(c_away / 2) - 1
cat(sprintf("4. Distances are off by up to %.1f%% for half the land, %.1f%% for 95%%, %.1f%% at worst\n",
            100 * median(off), 100 * quantile(off, 0.95), 100 * max(off)))
horn <- pixels$country %in% c("DJI", "ERI", "ETH", "KEN", "SDN", "SOM", "SSD")
cat(sprintf("   in the Horn of Africa: %.1f%% at worst\n", 100 * max(off[horn])))
cat("Checks 1 to 3 passed\n")
