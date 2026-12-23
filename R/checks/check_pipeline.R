# Checks of the simulator pipeline (#32). They test the code, not the model: several
# inputs are placeholders (R/functions/placeholder_inputs.R).
#
#   1. landscape: buildings on the coast are kept; only pixels with habitat are kept, and the
#      port and every site where the mosquito was found are among them; shares sum to 1;
#      landscapes of different cell widths and regions hold the same pixels, with the same
#      values; patch values match R/coarse_patch_values.R, which uses TerraClimate's own cells
#   2. dispersal: females are conserved, apart from those carried to a unit with no habitat;
#      the chance of being carried is Eq 7; the mean of many draws matches Eq 8, under both
#      rules for creep that leads to no habitat, and with units that have none; creep has the
#      right variance, whatever g is
#   3. the run: with creep and jumps off it is simulate_growth(), exactly; the same seed gives
#      the same result; no missing or negative values
#   4. detection: weights sum to 1 over a cell; search outcomes match Eqs 21-22
#   5. a batch from the prior on a small region, with failures recorded
#   6. runs over the whole of Africa, with run times (only with --africa)
#
# Inputs: as R/run_pipeline.R, plus output/tabular/coarse_patch_monthly_2025.csv
#   (R/coarse_patch_values.R) and output/tabular/first_detection.RDS (R/data_preparation.R)
# Outputs: output/pipeline/check_batch_horn_50km/, and with --africa
#   output/pipeline/check_africa_50km.csv and output/figures/pipeline/africa_50km_<run>.png
#
# Run from the project root: Rscript R/checks/check_pipeline.R [--africa]

for (file in c("pixel_functions.R", "detection_records.R", "effective_growth_functions.R",
               "growth_simulation_functions.R",
               "dispersal_functions.R", "placeholder_inputs.R", "landscape_functions.R",
               "simulator_functions.R", "batch_functions.R", "pipeline_map_functions.R")) {
  source(file.path("R/functions", file))
}

africa <- "--africa" %in% commandArgs(trailingOnly = TRUE)
cores <- 4
inputs <- placeholder_inputs()

passed <- function(what, ok, detail = "") {
  cat(sprintf("  %s  %s%s\n", if (ok) "ok  " else "FAIL", what,
              if (nzchar(detail)) paste0(": ", detail) else ""))
  if (!ok) failures <<- c(failures, what)
}
failures <- character(0)
largest <- function(x) sprintf("largest difference %.2g", max(abs(x)))

# made-up values with every process switched on
params <- c(s_J = 0.3, zeta = 0.8, xi = 10, eps_A = 1e-5, intro_year = 2008.5,
            intro_females = 50, rho = 0.01, C_min = 30, group_size = 30, creep_searches = 0)
with_values <- function(...) replace(params, names(c(...)), c(...))

horn <- get_landscape(50, horn_iso3, "horn", inputs)

# ------------------------------------------------------------------ 1. landscape

cat("1. Landscape\n")
# habitat, worked out here from the files alone
pixels <- readRDS("output/tabular/pixels.RDS")
built <- readRDS(built_volume_path)
passed("every pixel has a built volume", identical(built$cell, pixels$cell) &&
         !anyNA(built$built_volume) && all(built$built_volume >= 0))
ghsl <- terra::rast("data/GHSL/GHS_BUILT_V_E2020_GLOBE_R2023A_4326_30ss_V1_0.tif")
around_port <- c(42.9, 43.4, 11.4, 11.8)      # Djibouti city: part of it is in pixels at sea
kept <- sum(built$built_volume[pixels$lon > around_port[1] & pixels$lon < around_port[2] &
                                 pixels$lat > around_port[3] & pixels$lat < around_port[4]]) /
  sum(terra::values(terra::crop(ghsl, terra::ext(around_port))), na.rm = TRUE)
passed("buildings on the coast are kept", abs(kept - 1) < 0.02,
       sprintf("%.1f%% of the volume around Djibouti city", 100 * kept))
is_habitat <- pixels$country %in% horn_iso3 & built$built_volume >= 1000
passed("the landscape keeps the pixels with at least 1,000 m3, and no others",
       setequal(horn$pixel_id, pixels$cell[is_habitat]) &&
         identical(horn$x_c, built$built_volume[match(horn$pixel_id, built$cell)]),
       sprintf("%d of %d pixels", sum(is_habitat), sum(pixels$country %in% horn_iso3)))
recorded <- read_searches()
at_site <- built$built_volume[find_pixel(recorded, pixels)]
passed("every site where the mosquito was found has habitat", all(at_site[recorded$found == 1] >= 1000),
       sprintf("lowest %.0f m3; %d searches at sites with none", min(at_site[recorded$found == 1]),
               sum(at_site < 1000)))
passed("and those with none found nothing, and cannot in a simulation", {
  none <- is.na(horn$searches$site)
  sum(none) > 0 && all(horn$searches$found[none] == 0) &&
    all(draw_search_outcomes(matrix(1e9, nrow(horn$sites), length(horn$years)), 1, horn$searches,
                             horn$years) == !none)
})
port <- inputs$introduction_site()
port <- find_pixel(data.frame(x = port[["lon"]], y = port[["lat"]]), pixels)
passed("the introduction site has habitat, and the introduction is in its cell",
       built$built_volume[port] >= 1000 &&
         identical(horn$pixel_cell[match(pixels$cell[port], horn$pixel_id)], horn$intro_cell),
       sprintf("%.3g m3", built$built_volume[port]))
passed("one pixel has room for C_min (x_c / x_min)^zeta adults (Eqs 1, 1a)", {
  l <- get_landscape(pixel_km, c("DJI", "ERI"), "small", inputs)
  error <- sapply(c(15, 30, 60), function(C_min) {
    values <- values_for_draw(as.list(with_values(s_J = 1, C_min = C_min)), l)$climate[[1]]
    room <- month_density_factor(values$Lambda, values$g) / values$alpha
    max(abs(room / (C_min * (l$x_c / 1000)^0.8) - 1))
  })
  max(error) < 1e-9
}, "C_min of 15, 30 and 60")
passed("changing x_min in a session gives a new landscape", {
  count <- function() length(get_landscape(250, c("DJI", "ERI"), "x_min", inputs, dir = tempdir())$x_c)
  before <- count()
  x_min <- 1e4
  after <- count()
  x_min <- 1e3
  after < before && count() == before
})
coarse <- get_landscape(250, horn_iso3, "horn", inputs)
fine <- get_landscape(25, horn_iso3, "horn", inputs)
total_L <- sapply(list(horn, coarse, fine), function(l) sum(values_for_draw(as.list(params), l)$L))
passed("250, 50 and 25 km grids hold the same habitat", max(abs(total_L / total_L[1] - 1)) < 1e-12,
       sprintf("%d, %d and %d cells", nrow(coarse$cells), nrow(horn$cells), nrow(fine$cells)))
passed("the same searches, in the same order",
       identical(observed_detections(horn), observed_detections(fine)) &&
         identical(observed_detections(horn), observed_detections(coarse)))
passed("each 25 km cell lies in one 50 km cell", {
  cell_50 <- horn$pixel_cell[match(fine$pixel_id, horn$pixel_id)]
  all(tapply(cell_50, fine$pixel_cell, function(v) length(unique(v))) == 1)
})
sharing <- rowSums(horn$routes$share)
passed("route shares q sum to 1 in every unit", max(abs(sharing - 1)) < 1e-12)
# routes worked out by hand: units a1 and a2 in country A, b1 in B; c1 has no cell
toy <- build_routes(data.frame(unit = c("a1", "a2", "b1"), country = c("A", "A", "B")),
                    data.frame(from = c("a1", "a1", "a1", "a2", "b1", "c1"),
                               to = c("a2", "B", "C", "a1", "A", "A"), volume = c(1, 3, 9, 2, 5, 7)),
                    unit_of_cell = c(1, 1, 2, 3))
passed("routes match a small example worked out by hand",
       identical(toy$V, c(4, 2, 5)) && identical(names(toy$destinations)[toy$to[1, ]], c("B", "a2")) &&
         identical(toy$share[1, ], c(0.75, 0.25)) && identical(toy$split[1, ], c(0.75, 1)) &&
         identical(toy$destinations[["A"]], 1:3))
# the same with a unit a3 that has no habitat, on the way out of a1 and b1
toy <- build_routes(data.frame(unit = c("a1", "a2", "b1"), country = c("A", "A", "B")),
                    data.frame(from = c("a1", "a1", "a2", "b1", "a3"), to = c("a2", "a3", "a1", "a3", "a1"),
                               volume = c(1, 3, 2, 5, 8)),
                    unit_of_cell = c(1, 1, 2, 3), no_habitat = "a3")
passed("journeys to a unit with no habitat are kept, those from it are not",
       identical(toy$V, c(4, 2, 5)) && identical(names(toy$destinations)[toy$to[1, ]], c("a3", "a2")) &&
         identical(toy$destinations[["a3"]], integer(0)) &&
         sum(draw_jumps(c(40, 0, 0, 7), rep(1, 4), 1, list(routes = toy, unit_of_cell = c(1, 1, 2, 3)))$landed) <= 40)
small <- get_landscape(50, c("DJI", "ERI"), "small", inputs)
key <- function(l) paste(l$sites$x, l$sites$y)
both <- match(key(small), key(horn))
passed("a smaller region is a cut-out of a larger one", !anyNA(both) &&
         identical(small$x_c[small$sites$pixel], horn$x_c[horn$sites$pixel[both]]))

# one patch per pixel
by_pixel <- get_landscape(pixel_km, c("DJI", "ERI"), "small", inputs)
same_draw <- lapply(list(by_pixel, small), function(l) values_for_draw(as.list(params), l))
passed("creep can end in every cell of the landscape and nowhere else",
       setequal(na.omit(as.vector(by_pixel$lattice)), seq_along(by_pixel$x_c)) &&
         all(by_pixel$x_c >= 1000))
passed("with one patch per pixel, patches are the pixels, all of one size",
       identical(by_pixel$pixel_cell, seq_len(nrow(by_pixel$cells))) &&
         all(abs(by_pixel$cells$land_km2 - pixel_km^2) < 1e-9),
       sprintf("%d patches of %.2f km2", nrow(by_pixel$cells), pixel_km^2))
passed("then the detection weights (Eq 20) are all 1", all(same_draw[[1]]$climate[[1]]$weight == 1))
passed("and habitat and growth add up to those of 50 km patches", {
  in_patch <- small$pixel_cell[match(by_pixel$pixel_id, small$pixel_id)]
  L <- sum_by_cell(same_draw[[1]]$L[order(in_patch)], sort(in_patch))[, 1]
  Lf <- sum_by_cell((same_draw[[1]]$L * same_draw[[1]]$climate[[1]]$lambda)[order(in_patch), ], sort(in_patch))
  max(abs(L / same_draw[[2]]$L - 1), abs(Lf / L / same_draw[[2]]$climate[[1]]$lambda - 1)) < 1e-9
})

# patch values against the test ground's, where every pixel has the same habitat. It uses
# TerraClimate's own cells, so they differ a little (R/checks/check_equal_area_pixels.R)
even <- inputs
even$built_volume <- function(pixels) rep(x_min, nrow(pixels))
africa_250 <- get_landscape(250, africa_iso3, "africa_even", even)
reference <- read.csv("output/tabular/coarse_patch_monthly_2025.csv", check.names = FALSE)
patches <- read.csv("output/tabular/coarse_grid_patches.csv")
patch <- match(paste(africa_250$cells$col, africa_250$cells$row), paste(patches$col, patches$row))
whole <- !is.na(patch) & africa_250$cells$land_km2 > 0.5 * 250^2 &
  abs(africa_250$cells$land_km2 / patches$land_km2[patch] - 1) < 0.02
for (s_J in c(0.2, 1)) {
  flat <- values_for_draw(as.list(with_values(s_J = s_J)), africa_250)$climate[[1]]
  difference <- sapply(c(lambda = paste0("lambda_sJ", s_J), g = paste0("g_sJ", s_J), p1 = "p1",
                         theta = "theta"), function(column) {
    expected <- matrix(NA, nrow(patches), 12)
    expected[cbind(reference$patch, reference$month)] <- reference[[column]]
    max(abs(flat[[sub("_.*", "", column)]][whole, ] / expected[patch[whole], ] - 1))
  })
  passed(sprintf("lambda, g, p1, theta match R/coarse_patch_values.R at s_J = %g", s_J),
         max(difference) < 0.05, sprintf("%d of %d patches, largest relative difference %s",
                                         sum(whole), nrow(africa_250$cells),
                                         paste(names(difference), signif(difference, 2), collapse = ", ")))
}

# swapping in an input that is not a placeholder: here a climate with one entry per year, all
# of them 2025 except the last, which is far too cold to grow in
swapped <- inputs
swapped$climate <- function(pixels, years) {
  one <- placeholder_climate(pixels, years)
  n <- length(years)
  cold <- matrix(10, nrow(pixels), 12)
  list(source_year = rep(2025, n), temperature = c(rep(one$temperature, n - 1), list(cold)),
       index = seq_len(n))
}
swapped$years <- function() 2012:2025      # the first recorded search is in 2012
own_climate <- build_landscape(250, c("DJI", "ERI"), swapped)
swapped_values <- values_for_draw(as.list(params), own_climate)$climate
same_years <- values_for_draw(as.list(params), build_landscape(250, c("DJI", "ERI"), inputs))$climate
passed("an input can be swapped, with a climate for each year",
       length(swapped_values) == 14 && identical(swapped_values[[2]], same_years[[1]]) &&
         all(swapped_values[[14]]$Lambda < 1) &&
         simulate_detections(with_values(intro_year = 2012), own_climate, 1)$months == 168)
passed("a swapped input drops off the list of placeholders",
       setequal(setdiff(horn$placeholders$input, own_climate$placeholders$input), c("climate", "years")))

# ------------------------------------------------------------------ 2. dispersal

cat("2. Dispersal\n")
# large rates, so that both creep and jumps are common
p <- as.list(with_values(xi = 40, eps_A = 5))
draw <- values_for_draw(p, small)
values <- draw$climate[[1]]
expected <- expected_shares(p, draw, values, m = 7, small)
passed("expected shares (Eq 8) sum to 1 from every cell", max(abs(rowSums(expected) - 1)) < 1e-12)
passed("the chance of being carried is Eq 7", {
  unit <- small$unit_of_cell
  hazard <- 5 * small$routes$V[unit] / as.vector(tapply(draw$L, unit, sum))[unit]
  max(abs(values$P - (1 - exp(-values$g * hazard)))) < 1e-12
}, sprintf("%.2g to %.2g a month", min(values$P), max(values$P)))
for (sd_over_cell in c(0.02, 0.2, 1, 3)) {
  creep <- creep_table(sd_over_cell * 50, 50, c(0.45, 2.13))
  g <- seq(0.45, 2.13, length.out = 50)
  offsets <- -40:40
  variance <- drop(rounded_shares(approx(creep$g, creep$sd_cells, g)$y, offsets) %*% (offsets * 50)^2)
  passed(sprintf("creep variance is xi^2 g, xi = %g km", sd_over_cell * 50),
         max(abs(variance / ((sd_over_cell * 50)^2 * g) - 1)) < 1e-3,
         sprintf("largest relative error %.1g", max(abs(variance / ((sd_over_cell * 50)^2 * g) - 1))))
}

# creep alone, from a cell on the coast, under both rules for creep that leads to no habitat
# and drawn both ways: each female, or each cell's number
from_coast <- replace(numeric(nrow(small$cells)), small$intro_cell, 100)
for (searches in 0:1) {
  creep_only <- as.list(with_values(xi = 40, eps_A = 0, creep_searches = searches))
  creep_draw <- values_for_draw(creep_only, small)
  creep_shares <- expected_shares(creep_only, creep_draw, creep_draw$climate[[1]], m = 7, small)[small$intro_cell, ]
  for (few in c(Inf, 0)) {
    moved <- with_seed(4, replicate(4000, draw_creep(from_coast, creep_draw$creep,
                                                     creep_draw$climate[[1]]$g[, 7], small,
                                                     searches == 1, few)))
    often <- creep_shares > 1e-3
    z <- (rowMeans(moved) - 100 * creep_shares)[often] / sqrt(100 * (creep_shares * (1 - creep_shares))[often] / 4000)
    spread <- apply(moved, 1, var)[often] / (100 * creep_shares * (1 - creep_shares))[often]
    passed(sprintf("creep has the mean and variance of Eq 11, she %s, drawn by %s",
                   if (searches) "searches" else "stays", if (few > 0) "female" else "cell"),
           all(colSums(moved) == 100) && max(abs(z)) < 4 && abs(mean(spread) - 1) < 0.03,
           sprintf("%d cells, largest z %.1f, variance %.2f to %.2f of a multinomial's", sum(often),
                   max(abs(z)), min(spread), max(spread)))
  }
}
# long creep from a pixel with little habitat in reach, where drawing again would take too long
lonely <- by_pixel
keep <- c(by_pixel$intro_cell, with_seed(5, sample(nrow(by_pixel$cells), 40)))
lonely$lattice[!lonely$lattice %in% keep] <- NA
far <- as.list(with_values(xi = 30, eps_A = 0, creep_searches = 1))
long_table <- creep_table(30, pixel_km, c(1.9, 2))
offsets <- list(up = lonely$row_at - lonely$row_at[lonely$intro_cell],
                right = lonely$col_at - lonely$col_at[lonely$intro_cell])
s <- approx(long_table$g, long_table$sd_cells, 1.95)$y
long_shares <- rounded_shares(s, offsets$up) * rounded_shares(s, offsets$right)
long_shares[-keep] <- 0
long_shares <- long_shares / sum(long_shares)
moved <- with_seed(6, draw_creep(replace(numeric(length(long_shares)), lonely$intro_cell, 1e5), long_table,
                                 rep(1.95, length(long_shares)), lonely, searches = TRUE))
z <- ((moved - 1e5 * long_shares) / sqrt(1e5 * long_shares * (1 - long_shares)))[long_shares > 1e-4]
passed("she reaches habitat in the right proportions when there is little of it",
       sum(moved) == 1e5 && all(moved[-keep] == 0) && max(abs(z)) < 4,
       sprintf("%d of 41 pixels in reach, largest z %.1f", length(z), max(abs(z))))

disperse <- make_disperse(p, draw, values, m = 7, small)
n_cells <- nrow(small$cells)
n_draws <- 4000
start <- numeric(n_cells)
origins <- c(small$intro_cell, which.max(small$cells$land_km2), n_cells)
start[origins] <- c(500, 200, 3)      # the last is smaller than a group
arrived <- with_seed(1, replicate(n_draws, disperse(start)))
passed("females are conserved in every draw", all(colSums(arrived) == sum(start)),
       sprintf("%d draws", n_draws))
passed("no negative or fractional females", all(arrived >= 0 & arrived == round(arrived)))
mean_expected <- drop(start %*% expected)
standard_error <- apply(arrived, 1, sd) / sqrt(n_draws)
z <- ((rowMeans(arrived) - mean_expected) / standard_error)[mean_expected > 0.05]
passed("mean arrivals match Eq 8", max(abs(z)) < 4.5 && abs(sd(z) - 1) < 0.35,
       sprintf("%d cells, z scores: sd %.2f, largest %.1f; carried %.0f%%; total variation %.4f",
               length(z), sd(z), max(abs(z)), 100 * weighted.mean(values$P[origins, 7], start[origins]),
               sum(abs(rowMeans(arrived) - mean_expected)) / 2 / sum(start)))
# clumping: the number landing in one destination should vary group_size times as much as if
# females chose routes one by one (R/functions/dispersal_functions.R)
unit <- which.max(horn$routes$V)
carried <- replace(numeric(nrow(horn$cells)), which(horn$unit_of_cell == unit)[1], 2000)
destination <- horn$routes$destinations[[horn$routes$to[unit, 1]]]
q <- horn$routes$share[unit, 1]
ratio <- sapply(c(1, 30), function(b) {
  landed <- with_seed(2, replicate(4000, sum(draw_jumps(carried, rep(1, nrow(horn$cells)), b, horn)$landed[destination])))
  var(landed) / (2000 * q * (1 - q))
})
passed("jumps are clumped by group_size", abs(ratio[1] - 1) < 0.1 && abs(ratio[2] / 30 - 1) < 0.1,
       sprintf("variance over a multinomial's: %.2f in groups of 1, %.2f in groups of 30", ratio[1], ratio[2]))
# females carried to a unit with no habitat die. The Horn at 50 km has some such units
empty <- which(lengths(horn$routes$destinations) == 0)
to_empty <- rowSums(horn$routes$share * (horn$routes$to %in% empty), na.rm = TRUE)
unit <- which.max(to_empty)
carried <- replace(numeric(nrow(horn$cells)), which(horn$unit_of_cell == unit)[1], 2000)
jumps <- with_seed(8, replicate(4000, {
  jump <- draw_jumps(carried, rep(1, nrow(horn$cells)), 1, horn)
  c(jump$died, sum(jump$landed))
}))
z <- (mean(jumps[1, ]) - 2000 * to_empty[unit]) / sqrt(2000 * to_empty[unit] * (1 - to_empty[unit]) / 4000)
passed("females carried to a unit with no habitat die, and only those",
       length(empty) > 0 && all(colSums(jumps) == 2000) && abs(z) < 4,
       sprintf("%d such units; %.1f%% die on average, %.1f%% expected", length(empty),
               100 * mean(jumps[1, ]) / 2000, 100 * to_empty[unit]))
# the whole of dispersal, deaths included, under both rules for creep that leads to no habitat
start <- numeric(nrow(horn$cells))
start[match(order(-to_empty)[1:3], horn$unit_of_cell)] <- c(900, 400, 7)
with_deaths <- parallel::mclapply(0:1, function(searches) {
  p <- as.list(with_values(xi = 60, eps_A = 20, creep_searches = searches))
  draw <- values_for_draw(p, horn)
  values <- draw$climate[[1]]
  disperse <- make_disperse(p, draw, values, m = 7, horn)
  moved <- with_seed(9 + searches, replicate(2000, disperse(start)))
  list(moved = moved, mean = drop(start %*% expected_shares(p, draw, values, m = 7, horn)),
       died = sum(start * values$P[, 7] * to_empty[horn$unit_of_cell]))
}, mc.cores = 2)
stopifnot(vapply(with_deaths, is.list, logical(1)))
z_of <- function(draws, mean) (mean(draws) - mean) / (sd(draws) / sqrt(length(draws)))
for (searches in 0:1) {
  now <- with_deaths[[searches + 1]]
  often <- which(now$mean > 0.05)
  z <- vapply(often, function(k) z_of(now$moved[k, ], now$mean[k]), numeric(1))
  died <- sum(start) - colSums(now$moved)
  passed(sprintf("with units that have no habitat, arrivals and deaths match Eq 8, she %s",
                 if (searches) "searches" else "stays"),
         max(abs(z)) < 4.5 && abs(sd(z) - 1) < 0.35 && abs(z_of(died, now$died)) < 4,
         sprintf("%d cells, largest z %.1f; %.1f of %d die on average, %.1f expected",
                 length(often), max(abs(z)), mean(died), sum(start), now$died))
}
passed("landing shares sum to 1 in every destination", {
  sums <- sapply(small$routes$destinations, function(k) sum(draw$L[k] / sum(draw$L[k])))
  max(abs(sums - 1)) < 1e-12
})

# ------------------------------------------------------------------ 3. the run

cat("3. The run\n")
still <- with_values(xi = 0, eps_A = 0, intro_year = 2000)
p <- as.list(still)
draw <- values_for_draw(p, horn)
F0 <- M0 <- numeric(nrow(horn$cells))
F0[horn$intro_cell] <- M0[horn$intro_cell] <- p$intro_females
n_months <- 12 * length(horn$years)
growth <- with_seed(7, simulate_growth(F0, M0, draw$climate[[1]], n_months, horn$sigma))
spread <- with_seed(7, simulate_spread(p, draw, horn))
N <- growth$F[horn$intro_cell, 1, ] + growth$M[horn$intro_cell, 1, ]
annual <- colMeans(matrix(N[seq_len(n_months)], 12))
passed("without dispersal, the population is simulate_growth()'s, exactly",
       annual[1] > 0 && max(abs(spread$annual$mean_adults - annual)) < 1e-9,
       sprintf("%d years, mean adults %.0f in the last", length(annual), annual[length(annual)]))
passed("without dispersal, only the introduction cell is occupied",
       all(spread$annual$occupied_cells <= 1))

one <- simulate_detections(params, horn, 11, summary = TRUE)
again <- simulate_detections(params, horn, 11, summary = TRUE)
other <- simulate_detections(params, horn, 12, summary = TRUE)
same_parts <- c("detections", "summary", "months")
passed("the same seed gives the same result", identical(one[same_parts], again[same_parts]))
passed("with or without the summary",
       identical(one$detections, simulate_detections(params, horn, 11)$detections))
passed("another seed gives another result", !identical(one$detections, other$detections))
in_parallel <- run_parameters(rbind(params, params), horn, seed = 10, cores = 2)
passed("a parallel run gives the same result as a direct one",
       all(in_parallel$found[1, ] == one$detections$found))
passed("simulated and observed data have the same format, search by search",
       identical(one$detections[c("x", "y", "country", "year")],
                 observed_detections(horn)[c("x", "y", "country", "year")]) &&
         all(one$detections$found %in% 0:1))

# the recorded searches against R/data_preparation.R, which reads the same file on its own
searches <- read_searches()
prepared <- readRDS("output/tabular/first_detection.RDS")
site <- paste(searches$x, searches$y)
first_found <- tapply(ifelse(searches$found == 1, searches$year, Inf), site, min)
row <- match(names(first_found), paste(prepared$x, prepared$y))
passed("sites and first detections match R/data_preparation.R", !anyNA(row) &&
         all(is.finite(first_found) == (prepared$ever_detected[row] == 1)) &&
         all((first_found == prepared$year_first_detected[row])[is.finite(first_found)]),
       sprintf("%d searches at %d sites; %d find it", nrow(searches), length(first_found),
               sum(searches$found)))

# ------------------------------------------------------------------ 4. detection

cat("4. Detection\n")
# the weights over every pixel of the introduction cell
in_cell <- which(horn$pixel_cell == horn$intro_cell)
probe <- horn
probe$sites <- data.frame(pixel = in_cell, cell = horn$intro_cell)
weight <- values_for_draw(as.list(params), probe)$climate[[1]]$weight
passed("detection weights sum to 1 over a cell's pixels", max(abs(colSums(weight) - 1)) < 1e-12,
       sprintf("%d pixels", length(in_cell)))
# three sites with 0, 5 and 20 adults in 2021, and a different number in every other year
A <- cbind(c(50, 50, 0), c(0, 5, 20), c(50, 0, 50))
by_hand <- 1 - exp(-0.08 * c(0, 5, 20))
passed("the chance that a search finds it is Eq 21",
       max(abs(detection_probability(A[, 2], 0.08) - by_hand)) < 1e-12)
asked <- data.frame(site = rep(1:3, 40000), year = 2021)
outcomes <- with_seed(3, draw_search_outcomes(A, 0.08, asked, 2020:2022))
share <- as.numeric(tapply(outcomes, asked$site, mean))
passed("a search sees only its own site and year (Eq 22)", share[1] == 0 &&
         max(abs(share - by_hand)) < 0.01, largest(share - by_hand))

# an introduction in 2019, later than some searches, with adults easy to find
late <- simulate_detections(with_values(intro_year = 2019, xi = 30, rho = 1), horn, 21)$detections
passed("searches before the introduction find nothing",
       sum(late$year < 2019) > 0 && all(late$found[late$year < 2019] == 0) &&
         sum(late$found[late$year >= 2019]) > 0,
       sprintf("0 of %d before, %d of %d after", sum(late$year < 2019),
               sum(late$found[late$year >= 2019]), sum(late$year >= 2019)))

# ------------------------------------------------------------------ 5. a batch

cat("5. A batch from the placeholder prior\n")
batch <- run_batch(100, horn, inputs, seed = 5000, cores = cores,
                   dir = "output/pipeline/check_batch_horn_50km")
print_batch(batch)
done <- batch$runs$finished
passed("under 5% of runs fail", mean(!done) < 0.05)
passed("no missing data in finished runs", !anyNA(batch$found[done, ]) &&
         !anyNA(batch$parameters_unbounded))
passed("zeta's prior is Normal(0.8, 0.3), cut off at zero", {
  zeta <- sample_prior(1e5, inputs$priors(), inputs$fixed_parameters(), 1)[, "zeta"]
  below <- pnorm(0, 0.8, 0.3)
  p <- c(0.001, 0.025, 0.5, 0.975)
  all(zeta > 0) && max(abs(ecdf(zeta)(qnorm(below + p * (1 - below), 0.8, 0.3)) - p)) < 0.006
})
bad <- rbind(params, with_values(zeta = -1), with_values(s_J = NaN))
broken <- run_parameters(bad, horn, seed = 1, cores = 2)
passed("a run that fails is recorded, and the others go on",
       identical(broken$runs$finished, c(TRUE, FALSE, FALSE)) && all(is.na(broken$found[2:3, ])),
       paste(broken$runs$error[2:3], collapse = "; "))

# ------------------------------------------------------------------ 6. Africa

if (africa) {
  cat("6. The whole of Africa at 50 km\n")
  clock <- function() proc.time()[["elapsed"]]
  start <- clock()
  landscape <- build_landscape(50, africa_iso3, inputs)
  cat(sprintf("  set-up: %.0f s to build", clock() - start))
  get_landscape(50, africa_iso3, "africa", inputs)
  start <- clock()
  landscape <- get_landscape(50, africa_iso3, "africa", inputs)
  cat(sprintf(", %.1f s to read back; %d cells, %d pixels, %d units, %d searches, %s in memory\n",
              clock() - start, nrow(landscape$cells), length(landscape$pixel_cell),
              nrow(landscape$units), nrow(landscape$searches),
              format(object.size(landscape), units = "MB")))
  runs <- rbind(
    "slow creep, few jumps" = with_values(xi = 10, eps_A = 1e-6, intro_year = 2000),
    "fast creep, more jumps" = with_values(xi = 30, eps_A = 1e-4, intro_year = 2000),
    "creep only" = with_values(xi = 15, eps_A = 0, intro_year = 2000),
    "low growth" = with_values(s_J = 0.12, intro_year = 2000)
  )
  report <- lapply(seq_len(nrow(runs)), function(i) {
    r <- simulate_detections(runs[i, ], landscape, seed = 100 + i, summary = TRUE)
    map_simulation(r, landscape, sprintf("output/figures/pipeline/africa_50km_%d.png", i))
    last <- r$summary$annual[nrow(r$summary$annual), ]
    data.frame(run = rownames(runs)[i], months = r$months, seconds_draw = r$seconds[["draw"]],
               seconds_months = r$seconds[["months"]],
               ms_per_month = 1e3 * r$seconds[["months"]] / r$months,
               seconds_detection = r$seconds[["detection"]],
               occupied_million_km2 = last$occupied_km2 / 1e6, million_adults = last$mean_adults / 1e6,
               countries = sum(!is.na(r$summary$country$arrival_year)),
               searches_found = sum(r$detections$found))
  })
  report <- do.call(rbind, report)
  print(report, digits = 3, row.names = FALSE)
  write.csv(report, "output/pipeline/check_africa_50km.csv", row.names = FALSE)
  passed("a run over Africa takes under a minute", all(report$seconds_draw + report$seconds_months < 60))
}

cat(if (length(failures) == 0) "\nAll checks passed.\n" else
  sprintf("\n%d checks FAILED:\n  %s\n", length(failures), paste(failures, collapse = "\n  ")))
if (length(failures) > 0) quit(status = 1)
