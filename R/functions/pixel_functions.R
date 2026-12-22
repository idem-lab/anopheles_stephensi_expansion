# The model's grid: square pixels of equal area over Africa, and patches made of whole
# pixels (#34). README, "Space and time".
#
# Nothing is read when this file is sourced.

# ------------------------------------------------------------------ the grid

# The Lambert azimuthal equal-area projection and the lattice of the coarser grids, copied
# from R/coarse_grid.R. Keep them in step. Equal area does not mean equal distance: distances
# are off by up to 9% at Africa's far corners, but by less than 2% over half of its land.
grid_crs <- "+proj=laea +lat_0=5 +lon_0=20 +datum=WGS84 +units=m +no_defs"
lattice_x <- 34715.9527
lattice_y <- 28901.1185

# Pixel width, km. Close to TerraClimate's 1/30 degree cells, whose mean area over Africa is
# 13.0 km2, and a whole number of pixels spans 25, 50 and 250 km.
pixel_km <- 25 / 7

# The 55 African countries, copied from R/coarse_grid.R. Keep them in step.
africa_iso3 <- c(
  "DZA", "EGY", "LBY", "MAR", "SDN", "TUN", "ESH",
  "BEN", "BFA", "CPV", "CIV", "GMB", "GHA", "GIN", "GNB", "LBR", "MLI", "MRT",
  "NER", "NGA", "SEN", "SLE", "TGO",
  "AGO", "CMR", "CAF", "TCD", "COG", "COD", "GNQ", "GAB", "STP",
  "BDI", "COM", "DJI", "ERI", "ETH", "KEN", "MDG", "MWI", "MUS", "MOZ", "RWA",
  "SYC", "SOM", "SSD", "TZA", "UGA", "ZMB", "ZWE",
  "BWA", "SWZ", "LSO", "NAM", "ZAF"
)

# The column and row of the pixel that holds each point.
#   x, y: coordinates in grid_crs, m
pixel_col <- function(x) floor((x - lattice_x) / (pixel_km * 1e3))
pixel_row <- function(y) floor((y - lattice_y) / (pixel_km * 1e3))

# How many pixels span a patch.
#   cell_km: patch width, km. It must be a whole number of pixels and divide 250 km:
#            25/7, 50/7, 125/7, 25, 250/7, 50, 125 or 250
pixels_per_side <- function(cell_km) {
  side <- round(cell_km / pixel_km)
  if (side < 1 || abs(cell_km / pixel_km - side) > 1e-6 || 70 %% side != 0) {
    stop("a patch must be 1, 2, 5, 7, 10, 14, 35 or 70 pixels of 25/7 km wide")
  }
  side
}

# ------------------------------------------------------------------ reprojection

# An empty raster of pixels that covers a box.
#   box: xmin, xmax, ymin, ymax in grid_crs, m
pixel_raster <- function(box) {
  width <- pixel_km * 1e3
  terra::rast(xmin = lattice_x + pixel_col(box[1]) * width,
              xmax = lattice_x + (pixel_col(box[2]) + 1) * width,
              ymin = lattice_y + pixel_row(box[3]) * width,
              ymax = lattice_y + (pixel_row(box[4]) + 1) * width,
              resolution = width, crs = grid_crs)
}

# Reproject a layer whose cells are about as large as the pixels, such as TerraClimate, onto
# them. Each pixel takes the value of the source cell that holds its centre.
#
# Interpolating between source cells would smooth the peaks and valleys of mountains. Growth
# is far from linear in temperature, so that changes it: by up to 25% over a 250 km square in
# the Sahara, against about 2% this way (R/checks/check_equal_area_pixels.R).
reproject_to_pixels <- function(source, template) {
  terra::project(source, template, method = "near")
}
