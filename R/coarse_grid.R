# The 250 km grid of the coarse test ground (#27), over Africa and the native
# range of An. stephensi, and the TerraClimate pixels in each of its patches.

# The grid uses the sister repository's projection and lattice
# (idem-lab/wolbachia-stephensi-sim, R/africa_grid.R and africa_landscape.R):
# a Lambert azimuthal equal-area projection centred on Africa, so every whole
# cell has the same area, with cell edges on the lattice of its 50 km grid. So
# each 250 km cell is exactly 5 x 5 of the sister repository's 50 km cells.
# That repository is private, so its lattice is copied here: the edges of its
# 50 km cells sit at x = 34715.9527 m and y = 28901.1185 m, modulo 50 km
# (outputs/africa_patches.csv, commit 1b4e677, 17 Nov 2026).

# Patches are the 250 km cells with at least 1% land in the domain, the
# sister repository's threshold for its 50 km cells. The domain is:
#  - its 55 African countries (the 54 UN member states and Western Sahara);
#  - the countries with native records of An. stephensi in the WHO MTM data.
# Land is measured by the TerraClimate pixels (1/30 degree) whose centre lies
# in a domain country and that hold a temperature in every month. Each pixel
# belongs to the patch that contains its centre.

# Inputs:
#   output/rasters/climate/terraclimate_v1.1_tmean_2025.tif (R/terraclimate_monthly_temperature.R)
#   data/MTM_INVASIVE_VECTOR_SPECIES_20230913.xlsx
#   country boundaries from geodata::world(path = "~/build") (cached)
# Outputs:
#   output/tabular/coarse_grid_patches.csv: one row per patch
#   output/tabular/coarse_grid_pixels.RDS: one row per pixel in the domain
#   output/vector/coarse_grid_patches.gpkg: the patch squares, in grid_crs
#
# Run from the project root: Rscript R/coarse_grid.R

library(terra)
library(readxl)

# ------------------------------------------------------------------ settings

# the sister repository's projection (R/africa_grid.R)
grid_crs <- "+proj=laea +lat_0=5 +lon_0=20 +datum=WGS84 +units=m +no_defs"

# side of a cell, m, and an edge of the sister repository's 50 km lattice
cell_m <- 250e3
lattice_x <- 34715.9527
lattice_y <- 28901.1185
stopifnot(cell_m %% 50e3 == 0)

min_land_share <- 0.01

# the sister repository's African countries (R/africa_grid.R)
africa_iso3 <- c(
  "DZA", "EGY", "LBY", "MAR", "SDN", "TUN", "ESH",
  "BEN", "BFA", "CPV", "CIV", "GMB", "GHA", "GIN", "GNB", "LBR", "MLI", "MRT",
  "NER", "NGA", "SEN", "SLE", "TGO",
  "AGO", "CMR", "CAF", "TCD", "COG", "COD", "GNQ", "GAB", "STP",
  "BDI", "COM", "DJI", "ERI", "ETH", "KEN", "MDG", "MWI", "MUS", "MOZ", "RWA",
  "SYC", "SOM", "SSD", "TZA", "UGA", "ZMB", "ZWE",
  "BWA", "SWZ", "LSO", "NAM", "ZAF"
)

# the countries with native records in the WHO MTM data
mtm <- read_xlsx("data/MTM_INVASIVE_VECTOR_SPECIES_20230913.xlsx", sheet = "Data")
codes <- geodata::country_codes()
native_iso3 <- codes$ISO3[match(unique(mtm$ISO2[mtm$INVASIVE_STATUS == "native"]), codes$ISO2)]
stopifnot(!anyNA(native_iso3))

domain_iso3 <- c(africa_iso3, native_iso3)
world <- geodata::world(level = 0, path = "~/build")
stopifnot(all(domain_iso3 %in% world$GID_0))
domain <- world[world$GID_0 %in% domain_iso3, ]

# ------------------------------------------------------------------ pixels

temperature <- rast("output/rasters/climate/terraclimate_v1.1_tmean_2025.tif")

# the domain country of each pixel, by its centre
country_index <- rasterize(domain, temperature[[1]], field = seq_len(nrow(domain)))
country_of_cell <- values(country_index, mat = FALSE)

# pixels with a temperature in every month
has_data <- values(app(temperature, function(x) all(!is.na(x))), mat = FALSE) == 1

cells <- which(!is.na(country_of_cell) & has_data)
lonlat <- xyFromCell(temperature, cells)
pixel_area <- values(cellSize(temperature[[1]], unit = "km"), mat = FALSE)[cells]
xy <- project(lonlat, from = "EPSG:4326", to = grid_crs)

pixels <- data.frame(
  cell = cells,
  lon = lonlat[, 1], lat = lonlat[, 2],
  x = xy[, 1], y = xy[, 2],
  area_km2 = pixel_area,
  country = domain$GID_0[country_of_cell[cells]]
)

# the 250 km cell of each pixel, as column and row indices on the lattice
pixels$col <- floor((pixels$x - lattice_x) / cell_m)
pixels$row <- floor((pixels$y - lattice_y) / cell_m)

# ------------------------------------------------------------------ patches

cell_key <- paste(pixels$col, pixels$row)
land_km2 <- tapply(pixels$area_km2, cell_key, sum)
land_share <- land_km2 / (cell_m / 1e3)^2
kept <- names(land_share)[land_share >= min_land_share]

# number the patches from north to south, then west to east
kept_col <- as.integer(sub(" .*", "", kept))
kept_row <- as.integer(sub(".* ", "", kept))
order_kept <- order(-kept_row, kept_col)
kept <- kept[order_kept]

patches <- data.frame(
  patch = seq_along(kept),
  col = kept_col[order_kept],
  row = kept_row[order_kept]
)
patches$x <- lattice_x + (patches$col + 0.5) * cell_m
patches$y <- lattice_y + (patches$row + 0.5) * cell_m
centre_lonlat <- project(cbind(patches$x, patches$y), from = grid_crs, to = "EPSG:4326")
patches$lon <- centre_lonlat[, 1]
patches$lat <- centre_lonlat[, 2]
patches$land_km2 <- as.numeric(land_km2[kept])
patches$land_share <- as.numeric(land_share[kept])
patches$n_pixels <- as.integer(table(factor(cell_key, levels = kept)))

# the country holding most of the patch's land
country_area <- tapply(pixels$area_km2, list(cell_key, pixels$country), sum)
country_area[is.na(country_area)] <- 0
patches$main_country <- colnames(country_area)[max.col(country_area[kept, , drop = FALSE], ties.method = "first")]

pixels$patch <- match(cell_key, kept)
dropped <- is.na(pixels$patch)
cat("Pixels in the domain:", nrow(pixels), "; in cells with under",
    100 * min_land_share, "% land, dropped:", sum(dropped), "\n")
pixels <- pixels[!dropped, c("cell", "lon", "lat", "x", "y", "area_km2", "country", "patch")]

# ------------------------------------------------------------------ checks

stopifnot(
  !anyDuplicated(paste(patches$col, patches$row)),
  all(abs(tapply(pixels$area_km2, pixels$patch, sum) - patches$land_km2) < 1e-6),
  all(patches$land_share <= 1.05)
)

# ------------------------------------------------------------------ save

dir.create("output/tabular", recursive = TRUE, showWarnings = FALSE)
dir.create("output/vector", recursive = TRUE, showWarnings = FALSE)
write.csv(patches, "output/tabular/coarse_grid_patches.csv", row.names = FALSE)
saveRDS(pixels, "output/tabular/coarse_grid_pixels.RDS")

half <- cell_m / 2
squares <- vect(lapply(seq_len(nrow(patches)), function(k) {
  cbind(patches$x[k] + c(-half, half, half, -half, -half),
        patches$y[k] + c(-half, -half, half, half, -half))
}), type = "polygons", crs = grid_crs)
values(squares) <- patches
writeVector(squares, "output/vector/coarse_grid_patches.gpkg", overwrite = TRUE)

cat("Saved", nrow(patches), "patches of", cell_m / 1e3, "km, holding", nrow(pixels),
    "pixels and", round(sum(patches$land_km2) / 1e6, 2), "million km2 of land\n")
cat("Patches by main country, largest counts:\n")
print(head(sort(table(patches$main_country), decreasing = TRUE), 10))
