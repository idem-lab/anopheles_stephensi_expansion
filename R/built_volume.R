# The built volume of each pixel, the covariate behind larval habitat (#38; README Eq 1).
#
# Built volume is the volume of all buildings above ground, m3, non-residential ones included,
# in 2020. The source is a global grid of 30 arc second cells, about 1 km wide. Each source
# cell is cut into 8 x 8 equal parts, and each part goes to the pixel that holds its centre.
# So nothing is lost or counted twice.
#
# terra::project(method = "sum") looks like a shortcut but does not keep the total: where the
# pixels are turned against the source's cells it is off by up to 6% over a region.
#
# The layer has straight edges where faint settlement starts or stops for no real reason, the
# clearest near the border of Sudan and Eritrea. They are left as they are
# (docs/smallest_habitat/smallest_habitat.md).
#
# Inputs:
#   output/tabular/pixels.RDS and output/rasters/climate/pixel_tmean_2025.tif
#     (R/equal_area_pixels.R)
#   data/GHSL/GHS_BUILT_V_E2020_GLOBE_R2023A_4326_30ss_V1_0.tif: GHS-BUILT-V R2023A, epoch
#     2020, European Commission JRC (doi:10.2905/AB2F107A-03CD-47A3-85E5-139D8EC63283)
# Output:
#   output/tabular/pixel_built_volume.RDS: one row per pixel, in the order of pixels.RDS:
#     cell (its number in the raster of pixels) and built_volume, m3
#
# Run from the project root: Rscript R/built_volume.R   (about 90 seconds on four cores)

library(terra)
source("R/functions/pixel_functions.R")
source("R/functions/landscape_functions.R")      # for x_min and built_volume_path

source_path <- "data/GHSL/GHS_BUILT_V_E2020_GLOBE_R2023A_4326_30ss_V1_0.tif"
template_path <- "output/rasters/climate/pixel_tmean_2025.tif"
africa_box <- c(-26.5, 58.5, -36, 39)            # Africa and its islands, with a margin
parts <- 8                                       # along each side of a source cell
rows_at_once <- 250
cores <- 4
terraOptions(progress = 0)

pixels <- readRDS("output/tabular/pixels.RDS")

# The built volume that a band of the source's rows gives to each cell of the raster of
# pixels. Returns a list: cell and volume, for the cells that get any.
share_out <- function(first_row) {
  source <- crop(rast(source_path), ext(africa_box))
  template <- rast(template_path)[[1]]
  n_rows <- min(rows_at_once, nrow(source) - first_row + 1)
  volume <- values(source, row = first_row, nrows = n_rows, mat = FALSE)
  built <- which(!is.na(volume) & volume > 0)
  if (length(built) == 0) return(list(cell = integer(0), volume = numeric(0)))
  volume <- volume[built]
  lon <- xFromCol(source, (built - 1) %% ncol(source) + 1)
  lat <- yFromRow(source, first_row + (built - 1) %/% ncol(source))

  out <- numeric(ncell(template))
  offset <- (seq_len(parts) - 0.5) / parts - 0.5          # of the parts' centres, in cells
  for (east in offset * xres(source)) {
    for (north in offset * yres(source)) {
      xy <- project(cbind(lon + east, lat + north), from = "EPSG:4326", to = grid_crs)
      cell <- cellFromXY(template, xy)
      on_grid <- !is.na(cell)
      sums <- rowsum(volume[on_grid] / parts^2, cell[on_grid])
      to <- as.integer(rownames(sums))
      out[to] <- out[to] + sums[, 1]
    }
  }
  given <- which(out > 0)
  list(cell = given, volume = out[given])
}

n_rows <- nrow(crop(rast(source_path), ext(africa_box)))
bands <- parallel::mclapply(seq(1, n_rows, by = rows_at_once), share_out, mc.cores = cores,
                            mc.preschedule = FALSE)
stopifnot(vapply(bands, is.list, logical(1)))

on_grid <- numeric(ncell(rast(template_path)))
for (band in bands) on_grid[band$cell] <- on_grid[band$cell] + band$volume
built_volume <- on_grid[pixels$cell]
saveRDS(data.frame(cell = pixels$cell, built_volume), built_volume_path)

# Is the total kept? In boxes inside the continent, near the grid's centre and far from it.
# Towns cut by a box's edge leave small differences.
source <- rast(source_path)
for (box in list(c(20, 30, -5, 5), c(-7, -2, 31, 34), c(22, 30, -31, -25))) {
  inside <- pixels$lon > box[1] & pixels$lon < box[2] & pixels$lat > box[3] & pixels$lat < box[4]
  there <- global(crop(source, ext(box)), "sum", na.rm = TRUE)[[1]]
  cat(sprintf("%g to %g E, %g to %g N: %.4f of the source's volume\n", box[1], box[2], box[3],
              box[4], sum(built_volume[inside]) / there))
}
cat(sprintf("%d pixels; built volume %.3g m3 in all, %.3g m3 in the fullest\n", nrow(pixels),
            sum(built_volume), max(built_volume)))
cat(sprintf("no buildings: %.1f%%; under %g m3, so no habitat: %.1f%%; habitat: %.1f%%\n",
            100 * mean(built_volume == 0), x_min,
            100 * mean(built_volume > 0 & built_volume < x_min), 100 * mean(built_volume >= x_min)))
