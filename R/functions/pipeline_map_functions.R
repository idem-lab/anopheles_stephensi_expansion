# Maps of one simulated spread, to catch nonsense by eye (#32).
#
# Nothing is read when this file is sourced. It needs landscape_functions.R, terra, and the
# country boundaries from geodata::world(path = "~/build") (cached).

# one hue, light to dark, as in R/plot_coarse_patch_maps.R
map_ramp <- c("#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e")

# A raster of one value per cell.
cell_raster <- function(values, landscape) {
  cells <- landscape$cells
  terra::rast(data.frame(x = cells$x, y = cells$y, value = values), type = "xyz", crs = grid_crs)
}

# Two maps side by side, saved as a PNG: the year each cell was first occupied, with the
# simulated search outcomes; and the adults per km2 of land in the last year. Grey cells have
# larval habitat but were never occupied; land left white has none.
#   result: from simulate_detections(summary = TRUE)
map_simulation <- function(result, landscape, path) {
  world <- terra::project(geodata::world(level = 0, path = "~/build"), grid_crs)
  last_year <- landscape$years[length(landscape$years)]
  sites <- landscape$sites
  points <- terra::project(as.matrix(sites[, c("x", "y")]), from = "EPSG:4326", to = grid_crs)
  detected <- tapply(result$detections$found, landscape$searches$site, max)[seq_len(nrow(sites))] == 1

  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  png(path, width = 2600, height = 1350, res = 200)
  on.exit(dev.off())
  par(mfrow = c(1, 2), oma = c(1.5, 0, 0, 0))

  # habitat that is never occupied, under the colours
  land <- cell_raster(rep(1, nrow(landscape$cells)), landscape)
  base <- function(title) {
    terra::plot(land, col = "#efefef", legend = FALSE, axes = FALSE, main = title,
                mar = c(2.5, 1, 2.5, 5))
  }

  base("Year each cell first held an adult")
  year <- floor(result$summary$arrival + 1e-9)
  if (any(!is.na(year))) {
    shown <- sort(unique(year))
    terra::plot(cell_raster(year, landscape), add = TRUE, type = "classes", levels = shown,
                col = colorRampPalette(rev(map_ramp))(length(shown)))
  }
  terra::lines(world, col = "#474747", lwd = 0.7)
  points(points[!detected, , drop = FALSE], pch = 1, cex = 0.5, col = "#191919")
  points(points[detected, , drop = FALSE], pch = 21, cex = 0.6, bg = "#ec4647", col = "white", lwd = 0.4)
  legend("bottom", c("searched and found", "searched, not found"), pch = c(21, 1),
         pt.bg = c("#ec4647", NA), col = c("#ec4647", "#191919"), pt.cex = 0.9, cex = 0.8,
         bty = "n", horiz = TRUE, xpd = NA, inset = c(0, -0.06))

  base(sprintf("Adults per km2 of land, mean of %d (log10)", last_year))
  density <- result$summary$last_adults / landscape$cells$land_km2
  if (any(density > 0)) {
    terra::plot(cell_raster(ifelse(density > 0, log10(density), NA), landscape), col = map_ramp,
                add = TRUE, type = "continuous")
  }
  terra::lines(world, col = "#474747", lwd = 0.7)

  mtext("Grey: habitat, never occupied. White: no habitat. Simulated with PLACEHOLDER inputs: not a result",
        side = 1, outer = TRUE, cex = 0.9,
        col = "#666666")
}
