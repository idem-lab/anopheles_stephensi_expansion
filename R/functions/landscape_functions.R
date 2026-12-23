# The landscape: everything the simulator needs that does not depend on the parameters,
# built once for a grid and a region (#8, #32). README, "Space and time".
#
# Nothing is read when this file is sourced. Call get_landscape(), which builds a landscape
# or reads it from the cache. It needs pixel_functions.R, detection_records.R,
# effective_growth_functions.R and placeholder_inputs.R, all in R/functions.
#
# The landscape holds plain vectors and matrices, so it can be saved and shared between
# parallel runs.
#
# Everything that describes the world is defined on the model's equal-area pixels (climate,
# habitat, admin units, search sites; R/functions/pixel_functions.R) and then summed to cells.
# A cell is a square of whole pixels, or a single one. So landscapes with different cell
# widths describe the same world.
#
# Pixels with no larval habitat (README Eq 1) can never hold a mosquito, so they are left out
# of the landscape, and so are cells that have no other pixels. What they still do is refuse
# creeping females, and lose the females carried to a unit that has no habitat at all.

# ------------------------------------------------------------------ constants

# A smaller region for quick runs: the countries around the first detections.
horn_iso3 <- c("DJI", "ERI", "ETH", "KEN", "SDN", "SOM", "SSD")

# The TerraClimate temperatures come in steps of 0.005 C, so growth is tabulated at that
# step and each pixel holds a row number of the table.
temperature_step <- 0.005

# The smallest built volume that counts as larval habitat, m3 per pixel (README Eq 1). The
# reasons for the value are in docs/smallest_habitat/smallest_habitat.md.
x_min <- 1e3

built_volume_path <- "output/tabular/pixel_built_volume.RDS"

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
  id <- as.numeric(rownames(total)) - 1      # too large for an integer on pixels
  cell_of <- id %/% length(groups) + 1
  group_of <- id %% length(groups) + 1
  ranked <- order(cell_of, -total)
  first <- ranked[!duplicated(cell_of[ranked])]
  stopifnot(identical(as.numeric(cell_of[first]), as.numeric(seq_len(max(cell)))))
  groups[group_of[first]]
}

# ------------------------------------------------------------------ recorded searches

# The recorded searches for An. stephensi in Africa, from the WHO MTM file: one row per site
# and year with a record (README, "Detection"). Misplaced sites are corrected
# (R/functions/detection_records.R).
#   x, y, country: the site
#   year:          the year the search started
#   found:         1 if any record of that site and year found it, 0 if none did
read_searches <- function(path = mtm_path) {
  records <- read_mtm_records(path)
  records <- records[records$country %in% africa_iso3, ]
  stopifnot(records$status %in% c("found", "not found"), !anyNA(records$year))
  records$found <- as.numeric(records$status == "found")
  searches <- aggregate(found ~ x + y + country + year, records, max)
  searches[order(searches$year, searches$country, searches$x, searches$y), ]
}

# ------------------------------------------------------------------ built volume

# The built volume x_c of each pixel, m3 (README Eq 1), from R/built_volume.R.
#   pixels: data frame with cell, the pixel's cell number in the raster of pixels
read_built_volume <- function(pixels, path = built_volume_path) {
  built <- readRDS(path)
  built$built_volume[match(pixels$cell, built$cell)]
}

# ------------------------------------------------------------------ places

# The pixel of each point: the one that contains it, or else the nearest within 50 km, as in
# the legacy model. NA if there is none. Returns row numbers of pixels.
#   points: data frame with x and y, longitude and latitude
find_pixel <- function(points, pixels, max_km = 50) {
  xy <- terra::project(as.matrix(points[, c("x", "y")]), from = "EPSG:4326", to = grid_crs)
  pixel <- match(paste(pixel_col(xy[, 1]), pixel_row(xy[, 2])), paste(pixels$col, pixels$row))
  at_sea <- which(is.na(pixel))
  pixel[at_sea] <- vapply(at_sea, function(i) {
    distance2 <- (pixels$x - xy[i, 1])^2 + (pixels$y - xy[i, 2])^2
    nearest <- which.min(distance2)
    if (distance2[nearest] <= (max_km * 1e3)^2) nearest else NA_integer_
  }, integer(1))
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
# Journeys to a unit or country with no habitat stay in: the females they carry are lost.
# Other units and countries without a cell drop out, and with them the journeys to and from
# them: those outside the region, and units too small to have a cell of a coarse grid.
#   units:   data frame with unit and country, the units that hold a cell
#   journeys: data frame with from, to and volume
#   unit_of_cell: row of units for each cell
#   no_habitat: names of the units and countries in the region with no habitat
# Returns:
#   V:        each unit's journeys to all its destinations
#   to, share: units x routes: the destination and its share q, largest first
#   split:    the chance of taking each route for a female who took none of those before it
#   destinations: list of the cells in each destination: the units, then the countries, then
#             those with no habitat, which have no cells
build_routes <- function(units, journeys, unit_of_cell, no_habitat = character(0)) {
  stopifnot(!anyDuplicated(units$unit), all(journeys$volume > 0))
  countries <- sort(unique(units$country))
  destinations <- c(split(seq_along(unit_of_cell), factor(unit_of_cell, seq_len(nrow(units)))),
                    split(seq_along(unit_of_cell), factor(units$country[unit_of_cell], countries)))
  names(destinations) <- c(units$unit, countries)
  stopifnot(all(lengths(destinations) > 0))
  destinations[no_habitat] <- rep(list(integer(0)), length(no_habitat))
  stopifnot(!anyDuplicated(names(destinations)),
            length(destinations) == nrow(units) + length(countries) + length(no_habitat))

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
#   cell_km: cell width, km: pixel_km for one cell per pixel, or a wider square of whole pixels,
#            such as 25, 50 or 250 (see pixels_per_side())
#   region:  ISO3 codes of the countries to cover. Nothing moves in or out of the region
#   inputs:  the list of inputs, see R/functions/placeholder_inputs.R
# Returns a list; the parts are commented below.
build_landscape <- function(cell_km = 50, region = africa_iso3, inputs = placeholder_inputs(),
                            pixels_path = "output/tabular/pixels.RDS",
                            lookup_path = "output/tabular/effective_growth_lookup.RDS") {
  side <- pixels_per_side(cell_km)
  stopifnot(region %in% africa_iso3)
  years <- inputs$years()
  lookup <- readRDS(lookup_path)
  pixels <- readRDS(pixels_path)
  pixels$area_km2 <- pixel_km^2
  pixels$x_c <- inputs$built_volume(pixels)
  stopifnot(!anyNA(pixels$x_c), pixels$x_c >= 0)

  # ---- things defined over the whole of Africa, so that a region is a cut-out of it

  pixels$unit <- inputs$admin_units(pixels)
  total <- rowsum(pixels$area_km2 * cbind(1, pixels$x, pixels$y), pixels$unit)
  all_units <- data.frame(unit = rownames(total), x = total[, 2] / total[, 1],
                          y = total[, 3] / total[, 1], land_km2 = total[, 1])
  all_units$country <- pixels$country[match(all_units$unit, pixels$unit)]
  journeys <- inputs$journeys(all_units)

  searches <- read_searches()
  stopifnot(searches$year %in% years)
  searches$pixel <- find_pixel(searches, pixels)
  too_far <- is.na(searches$pixel)
  # the site's land may lie across a border from its record, so the pixel's country decides
  searches$country <- pixels$country[searches$pixel]
  searches$pixel_cell <- pixels$cell[searches$pixel]
  searches <- searches[!too_far & searches$country %in% region, ]

  site <- inputs$introduction_site()
  site <- find_pixel(data.frame(x = site[["lon"]], y = site[["lat"]]), pixels)
  if (!pixels$country[site] %in% region) stop("the introduction site is outside the region")
  site <- pixels$cell[site]

  # ---- cells

  pixels <- pixels[pixels$country %in% region, ]
  col <- pixels$col %/% side
  row <- pixels$row %/% side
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

  # ---- only habitat is kept (README Eq 1)

  habitat <- pixels$x_c >= x_min
  no_habitat <- c(setdiff(pixels$unit, pixels$unit[habitat]),
                  setdiff(pixels$country, pixels$country[habitat]))
  has_habitat <- tabulate(cell[habitat], nrow(cells)) > 0
  cells <- cells[has_habitat, ]
  rownames(cells) <- NULL
  pixels <- pixels[habitat, ]
  area <- pixels$area_km2
  cell <- match(cell[habitat], which(has_habitat))

  # the cell at each place of the lattice, with a border of empty places. Places at sea,
  # outside the region or with no habitat are empty too: creep cannot end there
  col_at <- cells$col - min(cells$col) + 2
  row_at <- cells$row - min(cells$row) + 2
  lattice <- matrix(NA_integer_, max(row_at) + 1, max(col_at) + 1)
  lattice[cbind(row_at, col_at)] <- seq_len(nrow(cells))

  # ---- jumps

  units <- all_units[match(sort(unique(cells$unit)), all_units$unit), ]
  unit_of_cell <- match(cells$unit, units$unit)
  # a unit without habitat of its own can still hold a cell that lies partly in its neighbour
  routes <- build_routes(units, journeys, unit_of_cell,
                         setdiff(no_habitat, c(units$unit, units$country)))

  # ---- climate

  climate <- inputs$climate(pixels, years)
  stopifnot(length(climate$index) == length(years), climate$index %in% seq_along(climate$temperature))
  growth <- Map(growth_table, climate$temperature, climate$source_year,
                MoreArgs = list(lookup = lookup))
  growth <- lapply(growth, function(tab) {
    # area-weighted for now: how to average p1 and theta is open (#25)
    habitat_km2 <- sum_by_cell(area, cell)[, 1]
    cell_mean <- function(values) {
      vapply(1:12, function(m) sum_by_cell(area * values[tab$row[, m], m], cell)[, 1],
             numeric(nrow(cells))) / habitat_km2
    }
    tab$p1 <- matrix(cell_mean(tab$p1), ncol = 12)
    tab$theta <- matrix(cell_mean(tab$theta), ncol = 12)
    tab
  })

  # ---- searches

  # a site with no habitat has no pixel, no cell and no row in sites
  searches$pixel <- match(searches$pixel_cell, pixels$cell)
  searches$cell <- cell[searches$pixel]
  searches$pixel_cell <- NULL
  rownames(searches) <- NULL
  stopifnot(!anyNA(searches[setdiff(names(searches), c("pixel", "cell"))]))
  first <- !duplicated(searches[c("x", "y")]) & !is.na(searches$pixel)
  sites <- searches[first, c("x", "y", "country", "pixel", "cell")]
  rownames(sites) <- NULL
  searches$site <- match(paste(searches$x, searches$y), paste(sites$x, sites$y))

  intro_cell <- cell[match(site, pixels$cell)]
  if (is.na(intro_cell)) stop("the introduction site has no habitat")

  list(
    cell_km = cell_km, region = region, years = years,
    sigma = attr(lookup, "levers")$sigma,
    cells = cells,                    # one row per cell with habitat: lattice position, land
                                      # (with or without habitat), country, unit
    lattice = lattice,                # the cell at each lattice place, NA where there is none
    row_at = row_at, col_at = col_at, # where each cell is in the lattice
    units = units,                    # the admin units that hold a cell
    unit_of_cell = unit_of_cell,
    routes = routes,                  # jumps, see build_routes()
    pixel_id = pixels$cell,           # each pixel's cell number in the raster of pixels; only
                                      # pixels with habitat are kept
    pixel_cell = cell,                # the cell of each pixel, in increasing order
    pixel_area = area,                # km2
    x_c = pixels$x_c,                 # built volume of each pixel, m3
    x_min = x_min,                    # the smallest that counts as habitat, m3
    growth = growth,                  # one growth_table() per climate year; p1, theta by cell
    climate_index = climate$index,    # the element of growth each simulated year uses
    sites = sites,                    # the searched places that have habitat
    searches = searches,              # one row per site and year searched: site is the row in
                                      # sites, NA if the site has no habitat, and found is the
                                      # observed outcome
    searches_too_far = sum(too_far),  # searches over 50 km from land, dropped
    intro_cell = intro_cell,
    placeholders = placeholder_table(inputs)
  )
}

# ------------------------------------------------------------------ cache

# Build a landscape, or read it from the cache if nothing it is made from has changed: the
# settings, x_min, the input functions, the code and the input files listed below. It does not
# notice changes to other things an input uses: a file that is not listed, or a function
# defined elsewhere. After such a change, delete the landscape's file or give another name.
#   name: short name of the region, used in the file name
get_landscape <- function(cell_km = 50, region = africa_iso3, name = "africa",
                          inputs = placeholder_inputs(), dir = "output/landscapes") {
  code <- c("landscape_functions.R", "placeholder_inputs.R", "effective_growth_functions.R",
            "pixel_functions.R", "detection_records.R")
  files <- c("output/tabular/pixels.RDS", built_volume_path,
             "output/tabular/effective_growth_lookup.RDS",
             "output/rasters/climate/pixel_tmean_2025.tif", mtm_path)
  key <- list(cell_km, region, x_min, lapply(inputs, function(f) deparse(f)),
              unname(tools::md5sum(file.path("R/functions", code))),
              file.info(files)[c("size", "mtime")])

  path <- file.path(dir, sprintf("landscape_%s_%.4gkm.RDS", name, cell_km))
  if (file.exists(path)) {
    cached <- readRDS(path)
    if (identical(cached$key, key)) return(cached$landscape)
  }
  landscape <- build_landscape(cell_km, region, inputs)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  saveRDS(list(key = key, landscape = landscape), path)
  landscape
}
