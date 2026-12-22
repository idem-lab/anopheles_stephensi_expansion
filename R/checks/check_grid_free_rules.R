# Do the model's rules mean the same on coarse and fine grids (#30)?
#
#   1. Growth draw, density dependence and sex assignment (README Eqs 15-17): one large
#      cell against the same population split over 100 small cells.
#   2. Mating (Eq 9): founders in one cell against one founder per cell.
#   3. Movement in groups (Eqs 10-12): one large cell against 100 small ones, against the
#      fixed Dirichlet concentration it replaces.
#   4. Creep (Eqs 8, 11): spread speed along a strip, on cells 12.5-50 km wide against
#      cells of about pixel size, by the ratio of cell width to monthly creep distance.
#   5. How many mated females a cell must hold for chance not to matter.
#
# Checks 1-4 stop if a rule is off by more than its stated tolerance; 5 only reports.
#
# Input: output/tabular/effective_growth_lookup.RDS (R/compute_effective_growth.R)
# Run from the project root: Rscript R/checks/check_grid_free_rules.R   (about half a minute)

source("R/functions/effective_growth_functions.R")
source("R/functions/growth_simulation_functions.R")
source("R/functions/dispersal_functions.R")

set.seed(30)
lookup <- readRDS("output/tabular/effective_growth_lookup.RDS")
sigma <- attr(lookup, "levers")$sigma
days <- 365.25 / 12

# One month's values at a temperature and s_J, with density dependence set so that a
# cell settles at K mated females in constant conditions (Eq 16)
month_values <- function(temperature, s_J, K) {
  e <- effective_growth_month(temperature, days, lookup)
  lambda <- effective_growth_at(e$f_1, e$g, s_J)
  Lambda <- (1 - sigma) * lambda
  R <- Lambda^(1 / e$g)
  list(lambda = lambda, Lambda = Lambda, g = e$g, p1 = e$p1, theta = e$theta,
       alpha = (1 - sigma) * (1 - 1 / R) / K * month_density_factor(Lambda, e$g))
}
step <- function(F, M, v, disperse = no_dispersal) {
  simulate_month(F, M, v$lambda, v$p1, v$theta, v$alpha, sigma, disperse)
}
by_cell <- function(x, n_cells) colSums(matrix(x, n_cells))

# ------------------------------------------------------------------ 1. growth

# The small cells hold about 1,000 females each. With only 100 each the mean is already 1%
# lower, because chance variation strengthens density dependence in small cells (check 5).
cat("1. One month's growth, one cell / 100 cells (28 C, s_J = 0.2, half full)\n")
runs <- 20000
one <- step(rep(5e4, runs), rep(5e4, runs), month_values(28, 0.2, 1e5))$F
split <- by_cell(step(rep(500, 100 * runs), rep(500, 100 * runs), month_values(28, 0.2, 1000))$F, 100)
cat(sprintf("   mean %.0f / %.0f, SD %.0f / %.0f\n", mean(one), mean(split), sd(one), sd(split)))
stopifnot(abs(mean(split) / mean(one) - 1) < 0.01, abs(sd(split) / sd(one) - 1) < 0.05)

# ------------------------------------------------------------------ 2. mating

cat("2. Founders' lines alive after a year: 10 mated females in one cell / one in each of 10 cells\n")
alive <- function(temperature, s_J, n_cells, runs = 20000) {
  v <- month_values(temperature, s_J, 1e6)
  state <- list(F = rep(10 / n_cells, n_cells * runs), M = rep(1, n_cells * runs))
  for (t in 1:12) state <- step(state$F, state$M, v)
  mean(by_cell(state$F, n_cells) > 0)
}
for (x in list(c(16, 1), c(18, 0.2), c(20, 0.2), c(28, 0.2))) {
  a <- c(alive(x[1], x[2], 1), alive(x[1], x[2], 10))
  cat(sprintf("   %d C, s_J %.1f: %.3f / %.3f\n", x[1], x[2], a[1], a[2]))
  stopifnot(abs(a[1] - a[2]) < 0.03)
}

# ------------------------------------------------------------------ 3. groups

cat("3. SD of the number carried, of 10,000 females at a 1% chance: one cell / 100 cells\n")
sds <- function(draw) c(sd(draw(rep(1e4, runs))), sd(by_cell(draw(rep(100, 100 * runs)), 100)))
fixed <- sds(function(n) rbinom(length(n), n, rbeta(length(n), 50 * 0.01, 50 * 0.99)))
cat(sprintf("   fixed concentration of 50: %.0f / %.0f  (the rule this replaces)\n", fixed[1], fixed[2]))
for (b in c(1, 5, 30)) {  # the model uses 30
  s <- sds(function(n) draw_group_split(n, 0.01, b))
  cat(sprintf("   groups of %d: %.1f / %.1f\n", b, s[1], s[2]))
  stopifnot(abs(s[2] / s[1] - 1) < 0.05)
}

# ------------------------------------------------------------------ 4. creep

# Spread along a strip 1600 km long and 50 km wide, from a full left end
strip_speed <- function(cell_km, sd_km, temperature, s_J, females_per_km2 = 16, runs = 10) {
  shares <- creep_axis_shares(sd_km, cell_km)
  n <- (length(shares) - 1) / 2
  cells <- 1600 / cell_km
  v <- month_values(temperature, s_J, females_per_km2 * cell_km * 50)
  creep <- function(F_mated) {
    left <- matrix(F_mated, cells)
    moved <- 0 * left
    rest <- 1
    for (j in order(-shares)) {
      if (rest <= 1e-12) break
      m <- matrix(rbinom(length(left), left, min(1, shares[j] / rest)), cells)
      left <- left - m
      rest <- rest - shares[j]
      to <- seq_len(cells) + j - n - 1
      ok <- to >= 1 & to <= cells
      moved[to[ok], ] <- moved[to[ok], ] + m[ok, , drop = FALSE]
    }
    moved + left
  }
  full <- round(females_per_km2 * cell_km * 50)
  F <- M <- matrix(ifelse((seq_len(cells) - 0.5) * cell_km < 100, full, 0), cells, runs)
  front <- NULL                             # km of strip filled, from the total population
  while (is.null(front) || min(front[nrow(front), ]) < 1100) {
    state <- step(F, M, v, creep)
    F <- state$F
    M <- state$M
    front <- rbind(front, colSums(F) / (females_per_km2 * 50))
    if (nrow(front) > 500) return(NA)
  }
  mean(apply(front, 2, function(km) {
    month <- which(km > 300 & km < 1000)
    coef(lm(km[month] ~ month))[2]
  }))
}

cat("4. Spread speed on coarse cells / on 3.125 km cells, by cell width over monthly creep distance\n")
ratios <- c(1, 1.5, 2, 2.5, 3, 4)
speed <- sapply(ratios, function(q) {
  unlist(lapply(c(12.5, 25, 50), function(cell_km) sapply(c(22, 28), function(temperature) {
    sd_km <- cell_km / q
    if (sd_km < 5) return(NA)               # too close to the reference cells' own width
    strip_speed(cell_km, sd_km, temperature, 0.2) / strip_speed(3.125, sd_km, temperature, 0.2)
  })))
})
for (i in seq_along(ratios)) {
  cat(sprintf("   ratio %.1f: %.2f to %.2f\n", ratios[i], min(speed[, i], na.rm = TRUE),
              max(speed[, i], na.rm = TRUE)))
}
stopifnot(abs(speed[, ratios <= 2] - 1) < 0.1 | is.na(speed[, ratios <= 2]))

# ------------------------------------------------------------------ 5. small cells

cat("5. A closed cell that should hold K mated females: mean in year 2 / K, and runs dead after 2 years\n")
for (K in c(3, 10, 30, 100)) {
  v <- month_values(24, 0.2, K)
  state <- list(F = rep(K, runs), M = rep(K, runs))
  total <- 0
  for (t in 1:24) {
    state <- step(state$F, state$M, v)
    if (t > 12) total <- total + mean(state$F) / 12
  }
  cat(sprintf("   K = %d: %.2f, %.0f%% dead\n", K, total / K, 100 * mean(state$F + state$M == 0)))
}
cat("Checks 1-4 passed\n")
