# The landscape: everything the simulator needs that does not depend on the parameters,
# built once for a grid and a region (#8, #32). README, "Space and time".
#
# Nothing is read when this file is sourced. Call get_landscape(), which builds a landscape
# or reads it from the cache. It needs R/functions/effective_growth_functions.R and
# R/functions/placeholder_inputs.R.
#
# The landscape holds plain vectors and matrices, so it can be saved and shared between
# parallel runs.
#
# Everything that describes the world is defined on the TerraClimate pixels (climate,
# habitat, admin units, search sites) and then summed to cells, so that landscapes with
# different cell widths describe the same world. Every pixel is kept: unlike
# R/coarse_grid.R, no cell is dropped for having little land.

# ------------------------------------------------------------------ constants

# The grid's projection and lattice, copied from R/coarse_grid.R. Keep them in step.
grid_crs <- "+proj=laea +lat_0=5 +lon_0=20 +datum=WGS84 +units=m +no_defs"
lattice_x <- 34715.9527
lattice_y <- 28901.1185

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

# A smaller region for quick runs: the countries around the first detections.
horn_iso3 <- c("DJI", "ERI", "ETH", "KEN", "SDN", "SOM", "SSD")

# The TerraClimate temperatures come in steps of 0.005 C, so growth is tabulated at that
# step and each pixel holds a row number of the table.
temperature_step <- 0.005

# ------------------------------------------------------------------ helpers

# Evaluate an expression with its own random seed, and leave the caller's random numbers as
# they were. The generator is named, so that parallel workers draw the same numbers.
with_seed <- function(seed, expr) {
  old_kind <- RNGkind()
  old_seed <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit({
    RNGkind(old_kind[1], old_kind[2], old_kind[3])
    if (is.null(old_seed)) {
      rm(".Random.seed", envir = globalenv())
    } else {
      assign(".Random.seed", old_seed, envir = globalenv())
    }
  })
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  expr
}

# Sum over pixels in each cell. x: a vector or matrix over pixels; cell: 1..n_cells, with
# every cell present, in increasing order.
sum_by_cell <- function(x, cell) unname(rowsum(x, cell, reorder = FALSE))

# The group with the largest total weight, for each cell.
largest_share <- function(cell, group, weight) {
  groups <- sort(unique(group))
  id <- (cell - 1) * length(groups) + match(group, groups)
  total <- rowsum(weight, id)
  id <- as.integer(rownames(total)) - 1
  cell_of <- id %/% length(groups) + 1
  group_of <- id %% length(groups) + 1
  ranked <- order(cell_of, -total)
  first <- ranked[!duplicated(cell_of[ranked])]
  stopifnot(identical(as.numeric(cell_of[first]), as.numeric(seq_len(max(cell)))))
  groups[group_of[first]]
}

# ------------------------------------------------------------------ recorded searches

# The recorded searches for An. stephensi in Africa, from the WHO MTM file: one row per site
# and year with a record (README, "Detection").
#   x, y, country: the site
#   year:          the year the search started
#   found:         1 if any record of that site and year found it, 0 if none did
read_searches <- function(path = "data/MTM_INVASIVE_VECTOR_SPECIES_20230913.xlsx") {
  records <- as.data.frame(readxl::read_xlsx(path, sheet = "Data"))
  codes <- geodata::country_codes()
  records$country <- codes$ISO3[match(records$ISO2, codes$ISO2)]
  records <- records[records$country %in% africa_iso3, ]
  stopifnot(records$INVASIVE_STATUS %in% c("invasive", "not found"))
  searches <- data.frame(x = as.numeric(records$LONGITUDE), y = as.numeric(records$LATITUDE),
                         country = records$country, year = as.numeric(records$YEAR_START),
                         found = as.numeric(records$INVASIVE_STATUS == "invasive"))
  stopifnot(!anyNA(searches))
  searches <- aggregate(found ~ x + y + country + year, searches, max)
  searches[order(searches$year, searches$country, searches$x, searches$y), ]
}

# The pixel of each point: the one that contains it, or else the nearest within 50 km, as in
# the legacy model. NA if there is none.
#   raster: the TerraClimate grid, whose cell numbers are in pixels$cell
find_pixel <- function(points, pixels, raster, max_km = 50) {
  lonlat <- as.matrix(points[, c("x", "y")])
  pixel <- match(terra::cellFromXY(raster, lonlat), pixels$cell)
  at_sea <- which(is.na(pixel))
  if (length(at_sea) > 0) {
    xy <- terra::project(lonlat[at_sea, , drop = FALSE], from = "EPSG:4326", to = grid_crs)
    pixel[at_sea] <- vapply(seq_along(at_sea), function(i) {
      distance2 <- (pixels$x - xy[i, 1])^2 + (pixels$y - xy[i, 2])^2
      nearest <- which.min(distance2)
      if (distance2[nearest] <= (max_km * 1e3)^2) nearest else NA_integer_
    }, integer(1))
  }
  pixel
}

# ------------------------------------------------------------------ parts of a landscape

# Growth values by temperature and month for one climate year, and the row of the table for
# each pixel and month (README Eqs 2-5, through the #18 lookup).
growth_table <- function(temperature, year, lookup) {
  levels <- seq(min(lookup$T), max(lookup$T), by = temperature_step)
  used <- clamp_temperature(temperature, min(levels), max(levels))
  row <- round((used - levels[1]) / temperature_step) + 1
  stopifnot(!anyNA(row), max(abs(levels[row] - used)) <= temperature_step / 2 + 1e-9)
  storage.mode(row) <- "integer"
  by_month <- lapply(1:12, function(m) {
    effective_growth_month(levels, days_in_month(year, m), lookup)
  })
  column <- function(name) vapply(by_month, `[[`, numeric(length(levels)), name)
  list(row = row, f_1 = column("f_1"), g = column("g"), p1 = column("p1"),
       theta = column("theta"))
}

# Routes for jumps, from the journeys of the inputs (README, "Dispersal: creep and jump").
# Units and countries without a cell drop out, and with them the journeys to and from them.
#   units:   data frame with unit and country, the units that hold a cell
#   journeys: data frame with from, to and volume
#   unit_of_cell: row of units for each cell
# Returns:
#   V:        each unit's journeys to all its destinations
#   to, share: units x routes: the destination and its share q, largest first
#   split:    the chance of taking each route for a female who took none of those before it
#   destinations: list of the cells in each destination: the units, then the countries
build_routes <- function(units, journeys, unit_of_cell) {
  stopifnot(!anyDuplicated(units$unit), all(journeys$volume > 0))
  countries <- sort(unique(units$country))
  destinations <- c(split(seq_along(unit_of_cell), factor(unit_of_cell, seq_len(nrow(units)))),
                    split(seq_along(unit_of_cell), factor(units$country[unit_of_cell], countries)))
  names(destinations) <- c(units$unit, countries)
  stopifnot(all(lengths(destinations) > 0), !anyDuplicated(names(destinations)))

  from <- match(journeys$from, units$unit)
  to <- match(journeys$to, names(destinations))
  volume <- journeys$volume
  here <- !is.na(from) & !is.na(to)
  from <- from[here]; to <- to[here]; volume <- volume[here]
  # a jump leaves its own unit and never has its own country as a destination
  stopifnot(from != to, units$country[from] != names(destinations)[to])

  ordered <- order(from, -volume)
  from <- from[ordered]; to <- to[ordered]; volume <- volume[ordered]
  V <- numeric(nrow(units))
  V[sort(unique(from))] <- rowsum(volume, from)
  rank <- sequence(rle(from)$lengths)
  n_routes <- max(rank, 0)
  fill <- function(v, empty) {
    out <- matrix(empty, nrow(units), n_routes)
    out[cbind(from, rank)] <- v
    out
  }
  share <- fill(volume / V[from], 0)
  taken <- t(apply(share, 1, cumsum))
  dim(taken) <- dim(share)
  split <- share / pmax(1 - (taken - share), share)
  split[is.nan(split)] <- 0
  # a female who took none of the other routes takes the last one
  last <- !duplicated(from, fromLast = TRUE)
  split[cbind(from[last], rank[last])] <- 1
  list(V = V, to = fill(to, NA_integer_), share = share, split = split,
       destinations = destinations)
}

# ------------------------------------------------------------------ build

# Build a landscape.
#   cell_km: cell width, km. A multiple of 12.5 that divides 250, so that every grid nests in
#            the 250 km grid of R/coarse_grid.R: 12.5, 25, 50 (the baseline), 62.5, 125, 250
#   region:  ISO3 codes of the countries to cover. Nothing moves in or out of the region
#   inputs:  the list of inputs, see R/functions/placeholder_inputs.R
# Returns a list; the parts are commented below.
build_landscape <- function(cell_km = 50, region = africa_iso3, inputs = placeholder_inputs(),
                            pixels_path = "output/tabular/coarse_grid_pixels.RDS",
                            lookup_path = "output/tabular/effective_growth_lookup.RDS",
                            raster_path = "output/rasters/climate/terraclimate_v1.1_tmean_2025.tif") {
  stopifnot(cell_km %% 12.5 == 0, 250 %% cell_km == 0, region %in% africa_iso3)
  years <- inputs$years()
  lookup <- readRDS(lookup_path)
  raster <- terra::rast(raster_path)[[1]]

  pixels <- readRDS(pixels_path)
  pixels$patch <- NULL                          # the 250 km patch; cells are numbered afresh
  pixels <- pixels[pixels$country %in% africa_iso3, ]

  # ---- things defined over the whole of Africa, so that a region is a cut-out of it

  pixels$unit <- inputs$admin_units(pixels)
  total <- rowsum(pixels$area_km2 * cbind(1, pixels$x, pixels$y), pixels$unit)
  all_units <- data.frame(unit = rownames(total), x = total[, 2] / total[, 1],
                          y = total[, 3] / total[, 1], land_km2 = total[, 1])
  all_units$country <- pixels$country[match(all_units$unit, pixels$unit)]
  journeys <- inputs$journeys(all_units)

  searches <- read_searches()
  stopifnot(searches$year %in% years)
  searches$pixel <- find_pixel(searches, pixels, raster)
  too_far <- is.na(searches$pixel)
  # the site's land may lie across a border from its record, so the pixel's country decides
  searches$country <- pixels$country[searches$pixel]
  searches$pixel_cell <- pixels$cell[searches$pixel]
  searches <- searches[!too_far & searches$country %in% region, ]

  site <- inputs$introduction_site()
  site <- find_pixel(data.frame(x = site[["lon"]], y = site[["lat"]]), pixels, raster)
  if (!pixels$country[site] %in% region) stop("the introduction site is outside the region")
  site <- pixels$cell[site]

  # ---- cells

  pixels <- pixels[pixels$country %in% region, ]
  col <- floor((pixels$x - lattice_x) / (cell_km * 1e3))
  row <- floor((pixels$y - lattice_y) / (cell_km * 1e3))
  # number the cells from north to south, then west to east, and sort the pixels by cell
  ordered <- order(-row, col, pixels$cell)
  pixels <- pixels[ordered, ]
  col <- col[ordered]
  row <- row[ordered]
  new_cell <- !duplicated(cbind(col, row))
  pixels$grid_cell <- cumsum(new_cell)
  area <- pixels$area_km2
  cell <- pixels$grid_cell

  cells <- data.frame(col = col[new_cell], row = row[new_cell])
  cells$x <- lattice_x + (cells$col + 0.5) * cell_km * 1e3
  cells$y <- lattice_y + (cells$row + 0.5) * cell_km * 1e3
  cells$land_km2 <- as.numeric(sum_by_cell(area, cell))
  # A cell belongs to the country with most of its land, and to the unit of that country with
  # most of its land (#9, decision 4, is open).
  cells$country <- largest_share(cell, pixels$country, area)
  own <- pixels$country == cells$country[cell]
  cells$unit <- largest_share(cell[own], pixels$unit[own], area[own])

  # the cell at each place of the lattice, with a border of empty places
  col_at <- cells$col - min(cells$col) + 2
  row_at <- cells$row - min(cells$row) + 2
  lattice <- matrix(NA_integer_, max(row_at) + 1, max(col_at) + 1)
  lattice[cbind(row_at, col_at)] <- seq_len(nrow(cells))

  # ---- jumps

  units <- all_units[match(sort(unique(cells$unit)), all_units$unit), ]
  unit_of_cell <- match(cells$unit, units$unit)
  routes <- build_routes(units, journeys, unit_of_cell)

  # ---- climate and habitat

  climate <- inputs$climate(pixels, years)
  stopifnot(length(climate$index) == length(years), climate$index %in% seq_along(climate$temperature))
  growth <- Map(growth_table, climate$temperature, climate$source_year,
                MoreArgs = list(lookup = lookup))
  growth <- lapply(growth, function(tab) {
    # area-weighted for now: how to average p1 and theta is open (#25)
    cell_mean <- function(values) {
      vapply(1:12, function(m) sum_by_cell(area * values[tab$row[, m], m], cell)[, 1],
             numeric(nrow(cells))) / cells$land_km2
    }
    tab$p1 <- matrix(cell_mean(tab$p1), ncol = 12)
    tab$theta <- matrix(cell_mean(tab$theta), ncol = 12)
    tab
  })

  covariates <- inputs$habitat_covariates(pixels)
  stopifnot(identical(colnames(covariates), c("built_volume", "tcb", "tcw")),
            nrow(covariates) == nrow(pixels), !anyNA(covariates))

  # ---- searches

  searches$pixel <- match(searches$pixel_cell, pixels$cell)
  searches$cell <- cell[searches$pixel]
  searches$pixel_cell <- NULL
  rownames(searches) <- NULL
  stopifnot(!anyNA(searches))
  first <- !duplicated(searches[c("x", "y")])
  sites <- searches[first, c("x", "y", "country", "pixel", "cell")]
  rownames(sites) <- NULL
  searches$site <- match(paste(searches$x, searches$y), paste(sites$x, sites$y))

  list(
    cell_km = cell_km, region = region, years = years,
    sigma = attr(lookup, "levers")$sigma,
    cells = cells,                    # one row per cell: lattice position, land, country, unit
    lattice = lattice,                # the cell at each lattice place, NA where there is none
    row_at = row_at, col_at = col_at, # where each cell is in the lattice
    units = units,                    # the admin units that hold a cell
    unit_of_cell = unit_of_cell,
    routes = routes,                  # jumps, see build_routes()
    pixel_id = pixels$cell,           # each pixel's cell number in the TerraClimate raster
    pixel_cell = cell,                # the cell of each pixel, in increasing order
    pixel_area = area,                # km2
    covariates = covariates,          # pixels x habitat covariates
    growth = growth,                  # one growth_table() per climate year; p1, theta by cell
    climate_index = climate$index,    # the element of growth each simulated year uses
    sites = sites,                    # the places that were searched
    searches = searches,              # one row per site and year searched: site is the row in
                                      # sites, and found is the observed outcome
    searches_too_far = sum(too_far),  # searches over 50 km from land, dropped
    intro_cell = cell[match(site, pixels$cell)],
    placeholders = placeholder_table(inputs)
  )
}

# ------------------------------------------------------------------ cache

# Build a landscape, or read it from the cache if nothing it is made from has changed: the
# settings, the input functions, the code and the input files.
#   name: short name of the region, used in the file name
get_landscape <- function(cell_km = 50, region = africa_iso3, name = "africa",
                          inputs = placeholder_inputs(), dir = "output/landscapes") {
  code <- c("landscape_functions.R", "placeholder_inputs.R", "effective_growth_functions.R")
  files <- c("output/tabular/coarse_grid_pixels.RDS", "output/tabular/effective_growth_lookup.RDS",
             "output/rasters/climate/terraclimate_v1.1_tmean_2025.tif",
             "data/MTM_INVASIVE_VECTOR_SPECIES_20230913.xlsx")
  key <- list(cell_km, region, lapply(inputs, function(f) deparse(f)),
              unname(tools::md5sum(file.path("R/functions", code))),
              file.info(files)[c("size", "mtime")])

  path <- file.path(dir, sprintf("landscape_%s_%skm.RDS", name, format(cell_km)))
  if (file.exists(path)) {
    cached <- readRDS(path)
    if (identical(cached$key, key)) return(cached$landscape)
  }
  landscape <- build_landscape(cell_km, region, inputs)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  saveRDS(list(key = key, landscape = landscape), path)
  landscape
}
