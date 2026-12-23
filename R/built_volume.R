# The built volume of each pixel, the covariate behind larval habitat (#38; README Eq 1).
#
# Built volume is the volume of all buildings above ground, m3, non-residential ones included,
# in 2020. The source is a global grid of 30 arc second cells, about 1 km wide. Each source
# cell is cut into 8 x 8 equal parts, and each part goes to the pixel that holds its centre.
#
# A pixel belongs to the model only if its own centre is on land, so some buildings on the
# coast stand in pixels that do not. Their parts go to the nearest pixel on land, up to 50 km
# away: the rule that find_pixel() follows for search sites, so a site and the buildings around
# it end up together. If that pixel is on land outside Africa, the part is not counted. The
# script prints how much was moved and how much was left out.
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
#   country boundaries from geodata::world(path = "~/build") (cached)
# Output:
#   output/tabular/pixel_built_volume.RDS: one row per pixel, in the order of pixels.RDS:
#     cell (its number in the raster of pixels) and built_volume, m3
#
# Run from the project root: Rscript R/built_volume.R
# It takes about 90 seconds on four cores. On Windows, set cores to 1.

library(terra)
source("R/functions/pixel_functions.R")
source("R/functions/landscape_functions.R")      # for x_min and built_volume_path

source_path <- "data/GHSL/GHS_BUILT_V_E2020_GLOBE_R2023A_4326_30ss_V1_0.tif"
template_path <- "output/rasters/climate/pixel_tmean_2025.tif"
africa_box <- c(-26.5, 58.5, -36, 39)            # Africa and its islands, with a margin
parts <- 8                                       # along each side of a source cell
furthest_km <- 50                                # as in find_pixel()
rows_at_once <- 250
cores <- 4
terraOptions(progress = 0)

pixels <- readRDS("output/tabular/pixels.RDS")

# ------------------------------------------------------------------ pixels on land

# The raster of pixels, widened so that it holds buildings just outside it. Below, a place is
# a cell number of this raster.
margin <- ceiling(furthest_km / pixel_km)
grid <- extend(rast(rast(template_path)[[1]]), margin)
model_place <- cellFromXY(grid, as.matrix(pixels[c("x", "y")]))
stopifnot(!anyNA(model_place), !anyDuplicated(model_place))

world <- crop(geodata::world(level = 0, path = "~/build"), ext(-30, 65, -40, 45))
elsewhere <- rasterize(project(world[!world$GID_0 %in% africa_iso3, ], grid_crs), grid)
is_land <- !is.na(values(elsewhere, mat = FALSE))        # outside Africa, or in the model
is_land[model_place] <- TRUE

# The nearest place on land to points at sea, by the distance to its centre, or NA if there is
# none within furthest_km. It looks in square rings around each point's own place. Ring r holds
# no centre closer than r - 0.5 pixels, so the search can stop once a closer one is found.
#   xy:    the points, in grid_crs, m
#   place: the place that holds each point
nearest_land <- function(xy, place) {
  at <- rowColFromCell(grid, place)
  nearest <- rep(NA_real_, length(place))
  least <- rep(furthest_km * 1e3, length(place))
  for (r in seq_len(margin + 1)) {
    open <- which(least > (r - 0.5) * pixel_km * 1e3)
    if (length(open) == 0) break
    ring <- expand.grid(down = -r:r, right = -r:r)
    ring <- ring[pmax(abs(ring$down), abs(ring$right)) == r, ]
    for (i in seq_len(nrow(ring))) {
      there <- cellFromRowCol(grid, at[open, 1] + ring$down[i], at[open, 2] + ring$right[i])
      distance <- sqrt(rowSums((xyFromCell(grid, there) - xy[open, , drop = FALSE])^2))
      closer <- which(is_land[there] & distance < least[open])
      least[open[closer]] <- distance[closer]
      nearest[open[closer]] <- there[closer]
    }
  }
  nearest
}

# ------------------------------------------------------------------ sharing out the volume

# The built volume that a band of the source's rows gives to each place.
# Returns a list:
#   place, volume, from_sea: the places on land that get any, the m3 they get, and how much of
#                            it stood in pixels at sea
#   too_far:                 m3 with no land within furthest_km
share_out <- function(first_row) {
  source <- crop(rast(source_path), ext(africa_box))
  n_rows <- min(rows_at_once, nrow(source) - first_row + 1)
  volume <- values(source, row = first_row, nrows = n_rows, mat = FALSE)
  built <- which(!is.na(volume) & volume > 0)
  if (length(built) == 0) {
    return(list(place = integer(0), volume = numeric(0), from_sea = numeric(0), too_far = 0))
  }
  part_volume <- volume[built] / parts^2
  lon <- xFromCol(source, (built - 1) %% ncol(source) + 1)
  lat <- yFromRow(source, first_row + (built - 1) %/% ncol(source))

  out <- from_sea <- numeric(ncell(grid))
  at_sea <- list()
  offset <- (seq_len(parts) - 0.5) / parts - 0.5          # of the parts' centres, in cells
  for (east in offset * xres(source)) {
    for (north in offset * yres(source)) {
      xy <- project(cbind(lon + east, lat + north), from = "EPSG:4326", to = grid_crs)
      place <- cellFromXY(grid, xy)                       # NA: nowhere near Africa
      on_land <- which(is_land[place])
      sums <- rowsum(part_volume[on_land], place[on_land])
      to <- as.integer(rownames(sums))
      out[to] <- out[to] + sums[, 1]
      sea <- which(!is_land[place])
      at_sea[[length(at_sea) + 1]] <- cbind(xy[sea, , drop = FALSE], place[sea], part_volume[sea])
    }
  }
  at_sea <- do.call(rbind, at_sea)
  to <- nearest_land(at_sea[, 1:2, drop = FALSE], at_sea[, 3])
  found <- !is.na(to)
  if (any(found)) {
    sums <- rowsum(at_sea[found, 4], to[found])
    from_sea[as.integer(rownames(sums))] <- sums[, 1]
  }
  given <- which(out + from_sea > 0)
  list(place = given, volume = (out + from_sea)[given], from_sea = from_sea[given],
       too_far = sum(at_sea[!found, 4]))
}

n_rows <- nrow(crop(rast(source_path), ext(africa_box)))
bands <- parallel::mclapply(seq(1, n_rows, by = rows_at_once), share_out, mc.cores = cores,
                            mc.preschedule = FALSE)
stopifnot(vapply(bands, is.list, logical(1)))

on_grid <- from_sea <- numeric(ncell(grid))
for (band in bands) {
  on_grid[band$place] <- on_grid[band$place] + band$volume
  from_sea[band$place] <- from_sea[band$place] + band$from_sea
}
built_volume <- on_grid[model_place]
moved <- from_sea[model_place]
saveRDS(data.frame(cell = pixels$cell, built_volume), built_volume_path)

# ------------------------------------------------------------------ is the total kept?

# In boxes inside the continent, near the grid's centre and far from it, and on the coast
# around Djibouti city. Towns cut by a box's edge leave small differences.
source <- rast(source_path)
for (box in list(c(20, 30, -5, 5), c(-7, -2, 31, 34), c(22, 30, -31, -25), c(42.9, 43.4, 11.4, 11.8))) {
  inside <- pixels$lon > box[1] & pixels$lon < box[2] & pixels$lat > box[3] & pixels$lat < box[4]
  there <- global(crop(source, ext(box)), "sum", na.rm = TRUE)[[1]]
  cat(sprintf("%g to %g E, %g to %g N: %.4f of the source's volume\n", box[1], box[2], box[3],
              box[4], sum(built_volume[inside]) / there))
}
cat(sprintf("moved from pixels at sea to the nearest on land: %.2f%% of the total, to %d pixels\n",
            100 * sum(moved) / sum(built_volume), sum(moved > 0)))
by_country <- sort(tapply(moved, pixels$country, sum) / tapply(built_volume, pixels$country, sum),
                   decreasing = TRUE)[1:8]
cat("  most by country:", paste(sprintf("%s %.0f%%", names(by_country), 100 * by_country),
                                collapse = ", "), "\n")
cat(sprintf("left out, over %g km from any land pixel: %.3f%% of the total\n", furthest_km,
            100 * sum(vapply(bands, `[[`, numeric(1), "too_far")) / sum(built_volume)))
cat(sprintf("%d pixels; built volume %.3g m3 in all, %.3g m3 in the fullest\n", nrow(pixels),
            sum(built_volume), max(built_volume)))
cat(sprintf("no buildings: %.1f%%; under %g m3, so no habitat: %.1f%%; habitat: %.1f%%\n",
            100 * mean(built_volume == 0), x_min,
            100 * mean(built_volume > 0 & built_volume < x_min), 100 * mean(built_volume >= x_min)))
