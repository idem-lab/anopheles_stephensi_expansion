# The model's pixels: land and monthly temperature on an equal-area grid over Africa (#34).
#
# The model assumes patches of equal size. TerraClimate's cells are 1/30 degree wide, so they
# shrink away from the equator, from 13.7 to 10.9 km2 over Africa. This script reprojects them
# onto square pixels of equal area, about the same size (R/functions/pixel_functions.R). Each
# pixel takes the temperature of the TerraClimate cell that holds its centre.
#
# A pixel belongs to the model if its centre lies in one of the 55 African countries and
# TerraClimate has a temperature there. Every pixel counts as whole land, so pixels are equal
# in area along coasts too.
#
# Inputs:
#   output/rasters/climate/terraclimate_v1.1_tmean_2025.tif (R/terraclimate_monthly_temperature.R)
#   country boundaries from geodata::world(path = "~/build") (cached)
# Outputs:
#   output/tabular/pixels.RDS: one row per pixel: cell (its number in the raster below), col and
#     row (on the lattice), x and y (centre, m), lon and lat, country
#   output/rasters/climate/pixel_tmean_2025.tif: monthly mean air temperature, C, 12 layers
#
# Run from the project root: Rscript R/equal_area_pixels.R

library(terra)
source("R/functions/pixel_functions.R")

year <- 2025
source_file <- sprintf("output/rasters/climate/terraclimate_v1.1_tmean_%d.tif", year)

# ------------------------------------------------------------------ countries and temperature

world <- geodata::world(level = 0, path = "~/build")
africa <- project(world[world$GID_0 %in% africa_iso3, ], grid_crs)
template <- pixel_raster(as.vector(ext(africa)))

# the country at each pixel's centre
country_index <- values(rasterize(africa, template, field = seq_len(nrow(africa))), mat = FALSE)
temperature <- reproject_to_pixels(rast(source_file), template)
has_climate <- rowSums(is.na(values(temperature))) == 0

# ------------------------------------------------------------------ pixels

cell <- which(!is.na(country_index) & has_climate)
xy <- xyFromCell(template, cell)
lonlat <- project(xy, from = grid_crs, to = "EPSG:4326")
pixels <- data.frame(cell = cell, col = pixel_col(xy[, 1]), row = pixel_row(xy[, 2]),
                     x = xy[, 1], y = xy[, 2], lon = lonlat[, 1], lat = lonlat[, 2],
                     country = africa$GID_0[country_index[cell]])
stopifnot(!anyNA(pixels), !anyDuplicated(pixels[c("col", "row")]))

saveRDS(pixels, "output/tabular/pixels.RDS")
names(temperature) <- sprintf("%d_%02d", year, 1:12)
writeRaster(temperature, sprintf("output/rasters/climate/pixel_tmean_%d.tif", year),
            datatype = "FLT4S", overwrite = TRUE, gdal = c("COMPRESS=DEFLATE", "PREDICTOR=3"))

no_climate <- !is.na(country_index) & !has_climate
cat(sprintf("%d pixels of %.2f km2, %.2f million km2 of land\n", nrow(pixels), pixel_km^2,
            nrow(pixels) * pixel_km^2 / 1e6))
cat(sprintf("pixels in a country but without a temperature, left out: %d\n", sum(no_climate)))
cat("countries without a pixel:", setdiff(africa_iso3, pixels$country), "\n")
