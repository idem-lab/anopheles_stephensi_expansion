# Checks of the simulator pipeline (#32). They test the code, not the model: several
# inputs are placeholders (R/functions/placeholder_inputs.R).
#
#   1. landscape: shares sum to 1; landscapes of different cell widths and regions hold the
#      same pixels, with the same values; patch values match R/coarse_patch_values.R
#   2. dispersal: females are conserved; the mean of many draws matches Eq 8; creep has the
#      right variance, whatever g is
#   3. the run: with creep and jumps off it is simulate_growth(), exactly; the same seed gives
#      the same result; no missing or negative values
#   4. detection: weights sum to 1 over a cell; draws match Eqs 21-22, censoring included
#   5. a batch from the prior on a small region, with failures recorded
#   6. runs over the whole of Africa, with run times (only with --africa)
#
# Inputs: as R/run_pipeline.R, plus output/tabular/coarse_patch_monthly_2025.csv
#   (R/coarse_patch_values.R) and output/tabular/first_detection.RDS (R/data_preparation.R)
# Outputs: output/pipeline/check_batch_horn_50km/, and with --africa
#   output/pipeline/check_africa_50km.csv and output/figures/pipeline/africa_50km_<run>.png
#
# Run from the project root: Rscript R/checks/check_pipeline.R [--africa]

for (file in c("effective_growth_functions.R", "growth_simulation_functions.R",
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
params <- c(s_J = 0.3, zeta_built_volume = 0.5, zeta_tcb = -0.2, zeta_tcw = 0.2, xi = 10,
            eps_A = 1e-5, kappa = 3, intro_year = 2008.5, intro_females = 50,
            delta_0 = qlogis(0.01), delta_1 = 1, group_size = 30)
with_values <- function(...) replace(params, names(c(...)), c(...))

horn <- get_landscape(50, horn_iso3, "horn", inputs)

# ------------------------------------------------------------------ 1. landscape

cat("1. Landscape\n")
coarse <- get_landscape(250, horn_iso3, "horn", inputs)
fine <- get_landscape(25, horn_iso3, "horn", inputs)
total_L <- sapply(list(horn, coarse, fine), function(l) sum(values_for_draw(as.list(params), l)$L))
passed("250, 50 and 25 km grids hold the same habitat", max(abs(total_L / total_L[1] - 1)) < 1e-12,
       sprintf("%d, %d and %d cells", nrow(coarse$cells), nrow(horn$cells), nrow(fine$cells)))
passed("the same detection points, in the same order",
       identical(horn$points[c("x", "y", "type")], fine$points[c("x", "y", "type")]) &&
         identical(horn$points[c("x", "y", "type")], coarse$points[c("x", "y", "type")]))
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
small <- get_landscape(50, c("DJI", "ERI"), "small", inputs)
key <- function(l) paste(l$points$x, l$points$y)
both <- match(key(small), key(horn))
passed("a smaller region is a cut-out of a larger one", !anyNA(both) &&
         identical(unname(small$covariates[small$points$pixel, ]),
                   unname(horn$covariates[horn$points$pixel[both], ])))

# patch values against the test ground's, where habitat is area and every pixel is African
africa_250 <- get_landscape(250, africa_iso3, "africa", inputs)
reference <- read.csv("output/tabular/coarse_patch_monthly_2025.csv", check.names = FALSE)
patches <- read.csv("output/tabular/coarse_grid_patches.csv")
patch <- match(paste(africa_250$cells$col, africa_250$cells$row), paste(patches$col, patches$row))
whole <- !is.na(patch) & abs(africa_250$cells$land_km2 / patches$land_km2[patch] - 1) < 1e-9
for (s_J in c(0.2, 1)) {
  flat <- values_for_draw(as.list(with_values(s_J = s_J, zeta_built_volume = 0, zeta_tcb = 0,
                                              zeta_tcw = 0)), africa_250)$climate[[1]]
  difference <- sapply(c(lambda = paste0("lambda_sJ", s_J), g = paste0("g_sJ", s_J), p1 = "p1",
                         theta = "theta"), function(column) {
    expected <- matrix(NA, nrow(patches), 12)
    expected[cbind(reference$patch, reference$month)] <- reference[[column]]
    max(abs(flat[[sub("_.*", "", column)]][whole, ] / expected[patch[whole], ] - 1))
  })
  passed(sprintf("lambda, g, p1, theta match R/coarse_patch_values.R at s_J = %g", s_J),
         max(difference) < 1e-9, sprintf("%d of %d patches, largest relative difference %.1g",
                                         sum(whole), nrow(africa_250$cells), max(difference)))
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
swapped$years <- function() 2020:2022
own_climate <- build_landscape(250, c("DJI", "ERI"), swapped)
swapped_values <- values_for_draw(as.list(params), own_climate)$climate
same_years <- values_for_draw(as.list(params), build_landscape(250, c("DJI", "ERI"), inputs))$climate
passed("an input can be swapped, with a climate for each year",
       length(swapped_values) == 3 && identical(swapped_values[[2]], same_years[[1]]) &&
         all(swapped_values[[3]]$Lambda < 1) &&
         simulate_first_detections(with_values(intro_year = 2020), own_climate, 1)$months == 36)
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
passed("tabulated creep shares sum to 1", max(abs(rowSums(draw$creep$shares) - 1)) < 1e-12)
for (sd_over_cell in c(0.02, 0.2, 1, 3)) {
  creep <- creep_table(sd_over_cell * 50, 50, c(0.45, 2.13))
  g <- seq(0.45, 2.13, length.out = 50)
  variance <- drop(creep_shares_at(creep, g) %*% (creep$offsets * 50)^2)
  passed(sprintf("creep variance is xi^2 g, xi = %g km", sd_over_cell * 50),
         max(abs(variance / ((sd_over_cell * 50)^2 * g) - 1)) < 1e-3,
         sprintf("largest relative error %.1g", max(abs(variance / ((sd_over_cell * 50)^2 * g) - 1))))
}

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
  landed <- with_seed(2, replicate(4000, sum(draw_jumps(carried, rep(1, nrow(horn$cells)), b, horn)[destination])))
  var(landed) / (2000 * q * (1 - q))
})
passed("jumps are clumped by group_size", abs(ratio[1] - 1) < 0.1 && abs(ratio[2] / 30 - 1) < 0.1,
       sprintf("variance over a multinomial's: %.2f in groups of 1, %.2f in groups of 30", ratio[1], ratio[2]))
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

one <- simulate_first_detections(params, horn, 11, summary = TRUE)
again <- simulate_first_detections(params, horn, 11, summary = TRUE)
other <- simulate_first_detections(params, horn, 12, summary = TRUE)
same_parts <- c("detections", "summary", "months")
passed("the same seed gives the same result", identical(one[same_parts], again[same_parts]))
passed("with or without the summary",
       identical(one$detections, simulate_first_detections(params, horn, 11)$detections))
passed("another seed gives another result", !identical(one$detections, other$detections))
in_parallel <- run_parameters(rbind(params, params), horn, seed = 10, cores = 2)
passed("a parallel run gives the same result as a direct one",
       all(in_parallel$year_first_detected[1, ] == one$detections$year_first_detected))
passed("the format is that of first_detection.RDS",
       identical(names(one$detections), c("x", "y", "native", "year_first_detected", "ever_detected")) &&
         nrow(one$detections) == nrow(horn$points) && !anyNA(one$detections))
prepared <- readRDS("output/tabular/first_detection.RDS")
sites <- read_detection_sites(censor_year = 2022)
row <- match(paste(sites$x, sites$y), paste(prepared$x, prepared$y))
passed("the African sites and their first years match R/data_preparation.R", !anyNA(row) &&
         all(sites$year_first_detected == prepared$year_first_detected[row]) &&
         all(sites$ever_detected == prepared$ever_detected[row]), sprintf("%d sites", nrow(sites)))

# ------------------------------------------------------------------ 4. detection

cat("4. Detection\n")
# the weights over every pixel of the introduction cell
in_cell <- which(horn$pixel_cell == horn$intro_cell)
probe <- horn
probe$points <- data.frame(pixel = in_cell, cell = horn$intro_cell)
weight <- values_for_draw(as.list(params), probe)$climate[[1]]$weight
passed("detection weights sum to 1 over a cell's pixels", max(abs(colSums(weight) - 1)) < 1e-12,
       sprintf("%d pixels", length(in_cell)))
A <- matrix(c(0, 5, 20), 60000, 3, byrow = TRUE)
probability <- annual_detection_probability(A, e = 2, delta_0 = -3, delta_1 = 0.5)
rho <- 1 / (1 + exp(-(-3 + 0.5 * log(3))))
by_hand <- 1 - exp(-rho * c(0, 5, 20))
passed("the annual probability is Eq 21", max(abs(probability[1, ] - by_hand)) < 1e-12)
first <- with_seed(3, draw_first_detections(probability, 2020:2022))
share <- c(mean(first$ever_detected == 1 & first$year_first_detected == 2021),
           mean(first$ever_detected == 1 & first$year_first_detected == 2022),
           mean(first$ever_detected == 0 & first$year_first_detected == 2022))
right <- c(by_hand[2], (1 - by_hand[2]) * by_hand[3], (1 - by_hand[2]) * (1 - by_hand[3]))
passed("first years and censoring match Eq 22", abs(sum(share) - 1) < 1e-12 &&
         max(abs(share - right)) < 0.01, largest(share - right))
passed("a point with more earlier detections (e) is found more easily",
       annual_detection_probability(5, 10, -3, 1) > annual_detection_probability(5, 0, -3, 1))

# ------------------------------------------------------------------ 5. a batch

cat("5. A batch from the placeholder prior\n")
batch <- run_batch(100, horn, inputs, seed = 5000, cores = cores,
                   dir = "output/pipeline/check_batch_horn_50km")
print_batch(batch)
done <- batch$runs$finished
passed("under 5% of runs fail", mean(!done) < 0.05)
passed("no missing data in finished runs", !anyNA(batch$year_first_detected[done, ]) &&
         !anyNA(batch$ever_detected[done, ]) && !anyNA(batch$parameters_unbounded))
passed("points never detected are censored at the last year",
       all(batch$year_first_detected[done, ][batch$ever_detected[done, ] == 0] == max(horn$years)))
passed("nothing is detected before the introduction", {
  detected <- batch$ever_detected == 1
  all((batch$year_first_detected >= floor(batch$parameters[, "intro_year"]))[detected])
})
bad <- rbind(params, with_values(kappa = -1), with_values(s_J = NaN))
broken <- run_parameters(bad, horn, seed = 1, cores = 2)
passed("a run that fails is recorded, and the others go on",
       identical(broken$runs$finished, c(TRUE, FALSE, FALSE)) && all(is.na(broken$ever_detected[2:3, ])),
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
  cat(sprintf(", %.1f s to read back; %d cells, %d pixels, %d units, %d points, %s in memory\n",
              clock() - start, nrow(landscape$cells), length(landscape$pixel_cell),
              nrow(landscape$units), nrow(landscape$points),
              format(object.size(landscape), units = "MB")))
  runs <- rbind(
    "slow creep, few jumps" = with_values(xi = 10, eps_A = 1e-6, intro_year = 2000),
    "fast creep, more jumps" = with_values(xi = 30, eps_A = 1e-4, intro_year = 2000),
    "creep only" = with_values(xi = 15, eps_A = 0, intro_year = 2000),
    "low growth" = with_values(s_J = 0.12, intro_year = 2000)
  )
  report <- lapply(seq_len(nrow(runs)), function(i) {
    r <- simulate_first_detections(runs[i, ], landscape, seed = 100 + i, summary = TRUE)
    map_simulation(r, landscape, sprintf("output/figures/pipeline/africa_50km_%d.png", i))
    last <- r$summary$annual[nrow(r$summary$annual), ]
    data.frame(run = rownames(runs)[i], months = r$months, seconds_draw = r$seconds[["draw"]],
               seconds_months = r$seconds[["months"]],
               ms_per_month = 1e3 * r$seconds[["months"]] / r$months,
               seconds_detection = r$seconds[["detection"]],
               occupied_million_km2 = last$occupied_km2 / 1e6, million_adults = last$mean_adults / 1e6,
               countries = sum(!is.na(r$summary$country$arrival_year)),
               points_detected = sum(r$detections$ever_detected))
  })
  report <- do.call(rbind, report)
  print(report, digits = 3, row.names = FALSE)
  write.csv(report, "output/pipeline/check_africa_50km.csv", row.names = FALSE)
  passed("a run over Africa takes under a minute", all(report$seconds_draw + report$seconds_months < 60))
}

cat(if (length(failures) == 0) "\nAll checks passed.\n" else
  sprintf("\n%d checks FAILED:\n  %s\n", length(failures), paste(failures, collapse = "\n  ")))
if (length(failures) > 0) quit(status = 1)
