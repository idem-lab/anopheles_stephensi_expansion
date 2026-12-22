# The simulator: from a named vector of parameters, a landscape and a seed to a data set of
# first detections (README, "Model description"; #32).
#
# Nothing is read when this file is sourced. The top-level function is
# simulate_first_detections(). It needs landscape_functions.R (the landscape),
# growth_simulation_functions.R (the monthly update), dispersal_functions.R (creep shares
# and movement in groups) and effective_growth_functions.R, all in R/functions.
#
# Rules used here that the README leaves open or does not give:
provisional_rules <- function() {
  rule <- function(rule, issue) data.frame(rule, issue)
  rbind(
    rule("p1 and theta of a cell are area-weighted means over its pixels", "#25"),
    rule("detection weights use habitat times effective growth (Eq 20)", "#25"),
    rule("the creep kernel is Gaussian, and xi is its sd along each axis", "#9 decision 1"),
    rule("a cell belongs to the country, then the unit, with most of its land", "#9 decision 4"),
    rule("every detection point can be detected in every year, searched or not (under review)", "#32")
  )
}

# ------------------------------------------------------------------ parameters

# The parameters, in order.
#   s_J:            juvenile field survival factor, in (0, 1] (README Eq 3)
#   zeta_*:         habitat coefficients (Eq 1)
#   xi:             creep scale, km per generation; 0 turns creep off
#   eps_A:          jump rate (Eq 7); 0 turns jumps off
#   kappa:          density dependence per generation, km2 of habitat per adult (Eq 16)
#   intro_year:     time of the introduction, as a decimal year. It happens at the start of
#                   the month this falls in
#   intro_females:  females that arrive, rounded; as many males arrive with them
#   delta_0, delta_1: detection (Eq 21)
#   group_size:     females that are carried together, B in Eqs 10 and 12; 1 or more
parameter_names <- c("s_J", "zeta_built_volume", "zeta_tcb", "zeta_tcw", "xi", "eps_A", "kappa",
                     "intro_year", "intro_females", "delta_0", "delta_1", "group_size")

# Check the parameters and return them as a list.
check_parameters <- function(params, landscape) {
  if (!setequal(names(params), parameter_names) || length(params) != length(parameter_names)) {
    stop("params must have exactly these names: ", paste(parameter_names, collapse = ", "))
  }
  p <- as.list(params)
  if (!all(vapply(p, function(v) is.numeric(v) && is.finite(v), logical(1)))) {
    stop("every parameter must be a finite number")
  }
  first <- landscape$years[1]
  end <- landscape$years[length(landscape$years)] + 1
  ok <- c(s_J = p$s_J > 0 && p$s_J <= 1, xi = p$xi >= 0, eps_A = p$eps_A >= 0,
          kappa = p$kappa > 0, intro_year = p$intro_year >= first && p$intro_year < end,
          intro_females = round(p$intro_females) >= 0, delta_1 = p$delta_1 >= 0,
          group_size = p$group_size >= 1)
  if (!all(ok)) stop("out of range: ", paste(names(ok)[!ok], collapse = ", "))
  p
}

# ------------------------------------------------------------------ once per draw

# Everything that depends on the parameters but not on the state (#8).
# Returns a list:
#   L:       habitat of each cell, km2 (Eq 1)
#   climate: for each climate year, matrices of cells x 12 months: lambda, Lambda, R, g, p1,
#            theta and alpha, as patch_month_values() returns them, plus P, the chance of being
#            carried (Eq 7), and weight, points x 12, the detection weights (Eq 20)
#   creep:   from creep_table(), or NULL if creep is off
values_for_draw <- function(p, landscape) {
  cell <- landscape$pixel_cell
  zeta <- c(p$zeta_built_volume, p$zeta_tcb, p$zeta_tcw)
  h <- landscape$pixel_area * exp(drop(landscape$covariates %*% zeta))    # Eq 1
  L <- sum_by_cell(h, cell)[, 1]
  L_unit <- as.numeric(rowsum(L, landscape$unit_of_cell))
  sigma <- landscape$sigma
  at_points <- landscape$points$pixel

  climate <- lapply(landscape$growth, function(tab) {
    f <- effective_growth_at(tab$f_1, tab$g, p$s_J)            # by temperature and month
    lambda <- g <- matrix(0, length(L), 12)
    weight <- matrix(0, length(at_points), 12)
    for (m in 1:12) {
      row <- tab$row[, m]
      fh <- f[row, m] * h
      sums <- sum_by_cell(cbind(fh, fh * tab$g[row, m]), cell)
      lambda[, m] <- sums[, 1] / L                             # Eq 6
      g[, m] <- sums[, 2] / sums[, 1]                          # Eq 6a
      weight[, m] <- fh[at_points] / sums[landscape$points$cell, 1]    # Eq 20
    }
    Lambda <- (1 - sigma) * lambda                             # Eq 18
    hazard <- p$eps_A * (landscape$routes$V / L_unit)[landscape$unit_of_cell]
    list(lambda = lambda, Lambda = Lambda, R = Lambda^(1 / g), g = g,
         p1 = tab$p1, theta = tab$theta,
         alpha = (p$kappa / L) * month_density_factor(Lambda, g),          # Eq 16
         P = 1 - exp(-g * hazard),                             # Eq 7
         weight = weight)
  })

  g_range <- range(vapply(climate, function(v) range(v$g), numeric(2)))
  creep <- if (p$xi > 0) creep_table(p$xi, landscape$cell_km, g_range)
  list(L = L, climate = climate, creep = creep)
}

# Creep shares along one axis for a range of g, the generations in the month.
# Between two values of g the shares are interpolated. The kernel's variance, xi^2 g, is
# linear in g, so interpolated shares still have the right variance.
# Returns offsets (0, 1, -1, 2, -2, ...), and shares, values of g x offsets.
creep_table <- function(xi, cell_km, g_range, step = 0.1) {
  g <- seq(floor(g_range[1] / step), ceiling(g_range[2] / step) + 1) * step
  g <- g[g > 0]
  n <- max(3, ceiling(6 * xi * sqrt(max(g)) / cell_km) + 1)
  offsets <- c(0, rbind(seq_len(n), -seq_len(n)))
  shares <- t(vapply(g, function(g) creep_axis_shares(xi * sqrt(g), cell_km, n),
                     numeric(2 * n + 1)))
  list(offsets = offsets, shares = shares[, offsets + n + 1], g = g, step = step)
}

# The shares for each value of g, by interpolation: length(g) x offsets.
creep_shares_at <- function(creep, g) {
  position <- (g - creep$g[1]) / creep$step
  low <- pmin(pmax(floor(position), 0), length(creep$g) - 2)
  high_weight <- position - low
  stopifnot(high_weight >= -1e-9, high_weight <= 1 + 1e-9)
  (1 - high_weight) * creep$shares[low + 1, , drop = FALSE] +
    high_weight * creep$shares[low + 2, , drop = FALSE]
}

# ------------------------------------------------------------------ dispersal (Eqs 10-14)

# One multinomial draw per row: n[i] individuals over the columns of shares.
draw_multinomial_rows <- function(n, shares) {
  out <- matrix(0, length(n), ncol(shares))
  left <- n
  mass <- rep(1, length(n))
  for (j in seq_len(ncol(shares))) {
    active <- which(left > 0)
    if (length(active) == 0) break
    share <- shares[active, j]
    chance <- share / pmax(mass[active], share)
    chance[is.nan(chance)] <- 0
    moved <- rbinom(length(active), left[active], chance)
    out[active, j] <- moved
    left[active] <- left[active] - moved
    mass[active] <- mass[active] - share
  }
  out[, 1] <- out[, 1] + left      # left over only through rounding
  out
}

# Creep: every female moves on her own, along x and then along y (Eq 11, as independent
# draws). A female whose move would leave the domain stays home.
#   females: females that are not carried, by cell
#   g:       each cell's generations in the month
draw_creep <- function(females, creep, g, landscape) {
  out <- numeric(length(females))
  home <- which(females > 0)
  if (length(home) == 0) return(out)
  shares <- creep_shares_at(creep, g[home])
  offsets <- creep$offsets
  places <- dim(landscape$lattice)
  # beyond the lattice's edge, use its empty border
  row_to <- outer(landscape$row_at[home], offsets, "+")
  col_to <- outer(landscape$col_at[home], offsets, "+")
  row_to[] <- pmin(pmax(row_to, 1), places[1])
  col_to[] <- pmin(pmax(col_to, 1), places[2])

  along_x <- draw_multinomial_rows(females[home], shares)
  for (i in seq_along(offsets)) {
    from <- which(along_x[, i] > 0)
    if (length(from) == 0) next
    along_y <- draw_multinomial_rows(along_x[from, i], shares[from, , drop = FALSE])
    for (j in which(colSums(along_y) > 0)) {
      n <- along_y[, j]
      to <- landscape$lattice[cbind(row_to[from, j], col_to[from, i])]
      lost <- is.na(to)
      # within one offset, each destination has one origin
      out[to[!lost]] <- out[to[!lost]] + n[!lost]
      out[home[from[lost]]] <- out[home[from[lost]]] + n[lost]
    }
  }
  out
}

# Jumps: carried females choose a destination in groups (Eq 12), then each lands on her own,
# in proportion to habitat (Eq 13).
draw_jumps <- function(carried, L, group_size, landscape) {
  routes <- landscape$routes
  arrivals <- numeric(length(routes$destinations))
  from <- which(carried > 0)
  left <- carried[from]
  unit <- landscape$unit_of_cell[from]
  for (r in seq_len(ncol(routes$to))) {
    active <- which(left > 0)
    if (length(active) == 0) break
    taken <- draw_group_split(left[active], routes$split[unit[active], r], group_size)
    left[active] <- left[active] - taken
    went <- taken > 0
    if (any(went)) {
      n <- rowsum(taken[went], routes$to[unit[active[went]], r])
      to <- as.integer(rownames(n))
      arrivals[to] <- arrivals[to] + n[, 1]
    }
  }
  stopifnot(all(left == 0))

  out <- numeric(length(carried))
  for (v in which(arrivals > 0)) {
    cells <- routes$destinations[[v]]
    out[cells] <- out[cells] + rmultinom(1, arrivals[v], L[cells])[, 1]
  }
  out
}

# The dispersal of one month, as the disperse argument of simulate_month(): a function from
# mated females to mated females after dispersal.
#   values: one element of values_for_draw()$climate
#   m:      calendar month
make_disperse <- function(p, draw, values, m, landscape) {
  if (p$xi == 0 && p$eps_A == 0) return(no_dispersal)
  g <- values$g[, m]
  P <- values$P[, m]
  function(F_mated) {
    occupied <- which(F_mated > 0)
    if (length(occupied) == 0) return(F_mated)
    carried <- numeric(length(F_mated))
    if (p$eps_A > 0) {
      carried[occupied] <- draw_group_split(F_mated[occupied], P[occupied], p$group_size)  # Eq 10
    }
    stay <- F_mated - carried
    if (p$xi > 0) stay <- draw_creep(stay, draw$creep, g, landscape)
    F_bar <- if (any(carried > 0)) {
      stay + draw_jumps(carried, draw$L, p$group_size, landscape)      # Eq 14
    } else {
      stay
    }
    if (sum(F_bar) != sum(F_mated)) stop("dispersal created or lost females")
    F_bar
  }
}

# The expected shares of README Eq 8 with the rules above, cells x cells, for one month. For
# checks on small landscapes only: the simulator never builds this matrix.
expected_shares <- function(p, draw, values, m, landscape) {
  n <- nrow(landscape$cells)
  cells <- landscape$cells
  creep <- diag(n)
  if (p$xi > 0) {
    for (l in seq_len(n)) {
      sd_km <- p$xi * sqrt(values$g[l, m])
      reach <- max(abs(outer(cells$col, cells$col, "-")), abs(outer(cells$row, cells$row, "-")),
                   3, ceiling(6 * sd_km / landscape$cell_km) + 1)
      axis <- creep_axis_shares(sd_km, landscape$cell_km, reach)
      creep[l, ] <- axis[cells$col - cells$col[l] + reach + 1] *
        axis[cells$row - cells$row[l] + reach + 1]
      creep[l, l] <- creep[l, l] + 1 - sum(creep[l, ])           # those that would leave stay
    }
  }
  routes <- landscape$routes
  jump <- matrix(0, n, n)
  for (l in seq_len(n)) {
    u <- landscape$unit_of_cell[l]
    for (r in which(routes$share[u, ] > 0)) {
      land <- routes$destinations[[routes$to[u, r]]]
      jump[l, land] <- jump[l, land] + routes$share[u, r] * draw$L[land] / sum(draw$L[land])
    }
  }
  P <- values$P[, m]
  (1 - P) * creep + P * jump
}

# ------------------------------------------------------------------ spread

# Run the population from the introduction to the end of the last year.
# Returns a list:
#   A:           detection points x years, the year's mean number of adults at the point
#                (Eqs 20, 21). Months before the introduction count as 0
#   annual:      for each year, the land area and number of cells that held an adult at the
#                start of any month, and the mean number of adults over the year's months
#   arrival:     for each cell, the month it first held an adult, as a decimal year
#   last_adults: for each cell, the mean number of adults over the last year
#   months:      months simulated
simulate_spread <- function(p, draw, landscape) {
  years <- landscape$years
  n_cells <- nrow(landscape$cells)
  at_points <- landscape$points$cell
  first_month <- floor((p$intro_year - years[1]) * 12 + 1e-9)    # months from the start, from 0
  founders <- round(p$intro_females)

  A <- matrix(0, length(at_points), length(years))
  annual <- data.frame(year = years, occupied_km2 = 0, occupied_cells = 0, mean_adults = 0)
  arrival <- rep(NA_real_, n_cells)
  last_adults <- numeric(n_cells)
  state <- list(F = numeric(n_cells), M = numeric(n_cells))
  months <- 0

  for (y in seq_along(years)) {
    if (12 * y <= first_month) next
    values <- draw$climate[[landscape$climate_index[y]]]
    occupied <- logical(n_cells)
    for (m in 1:12) {
      t <- 12 * (y - 1) + m - 1
      if (t < first_month) next
      if (t == first_month) {
        state$F[landscape$intro_cell] <- state$F[landscape$intro_cell] + founders
        state$M[landscape$intro_cell] <- state$M[landscape$intro_cell] + founders
      }
      N <- state$F + state$M
      if (!any(N > 0)) break                                     # extinct: nothing more happens
      here <- N > 0
      occupied <- occupied | here
      arrival[here & is.na(arrival)] <- years[y] + (m - 1) / 12
      A[, y] <- A[, y] + N[at_points] * values$weight[, m] / 12
      annual$mean_adults[y] <- annual$mean_adults[y] + sum(N) / 12
      if (y == length(years)) last_adults <- last_adults + N / 12

      state <- simulate_month(state$F, state$M, values$lambda[, m], values$p1[, m],
                              values$theta[, m], values$alpha[, m], landscape$sigma,
                              disperse = make_disperse(p, draw, values, m, landscape))
      months <- months + 1
    }
    annual$occupied_km2[y] <- sum(landscape$cells$land_km2[occupied])
    annual$occupied_cells[y] <- sum(occupied)
    if (!any(state$F + state$M > 0)) break
  }
  list(A = A, annual = annual, arrival = arrival, last_adults = last_adults, months = months)
}

# ------------------------------------------------------------------ detection (Eqs 21-22)

# The chance of at least one detection at each point in each year.
annual_detection_probability <- function(A, e, delta_0, delta_1) {
  rho <- plogis(delta_0 + delta_1 * log1p(e))
  1 - exp(-rho * A)
}

# First detections, right-censored at the last year.
# Returns year_first_detected (the last year if never detected) and ever_detected (0 or 1).
draw_first_detections <- function(probability, years) {
  D <- matrix(rbinom(length(probability), 1, probability), nrow(probability))
  ever <- rowSums(D) > 0
  first <- max.col(D, ties.method = "first")
  data.frame(year_first_detected = ifelse(ever, years[first], years[length(years)]),
             ever_detected = as.numeric(ever))
}

# ------------------------------------------------------------------ top level

# Simulate one data set of first detections.
#   params:    named vector, see parameter_names
#   landscape: from get_landscape()
#   seed:      one number. The same params, landscape and seed give the same result
#   summary:   also return what happened, for comparing grids (#29)
# Returns a list:
#   detections: one row per detection point, in the order of landscape$points, with the
#               columns of the legacy first_detection.RDS: x, y, native, year_first_detected,
#               ever_detected
#   summary:    NULL, or a list:
#     annual:      occupied area, occupied cells and mean adults by year
#     country:     by country, the first year it held an adult, NA if it never did
#     arrival, last_adults: by cell, see simulate_spread()
#   seconds:    run time: the draw's values, the months, the detections
#   months:     months simulated
simulate_first_detections <- function(params, landscape, seed, summary = FALSE) {
  p <- check_parameters(params, landscape)
  clock <- function() proc.time()[["elapsed"]]
  start <- clock()
  draw <- values_for_draw(p, landscape)
  after_draw <- clock()
  with_seed(seed, {
    spread <- simulate_spread(p, draw, landscape)
    after_spread <- clock()
    probability <- annual_detection_probability(spread$A, landscape$points$e, p$delta_0, p$delta_1)
    first <- draw_first_detections(probability, landscape$years)
  })
  if (anyNA(spread$A) || anyNA(first)) stop("missing values in the simulation")
  end <- clock()

  what_happened <- NULL
  if (summary) {
    year <- floor(spread$arrival + 1e-9)
    country <- landscape$cells$country
    arrival_year <- tapply(year, country, function(v) if (all(is.na(v))) NA else min(v, na.rm = TRUE))
    what_happened <- list(
      annual = spread$annual,
      country = data.frame(country = names(arrival_year), arrival_year = as.numeric(arrival_year)),
      arrival = spread$arrival, last_adults = spread$last_adults
    )
  }
  list(detections = data.frame(landscape$points[c("x", "y", "native")], first),
       summary = what_happened,
       seconds = c(draw = after_draw - start, months = after_spread - after_draw,
                   detection = end - after_spread),
       months = spread$months)
}

# The observed data in the same form, for the same points.
observed_detections <- function(landscape) {
  landscape$points[c("x", "y", "native", "year_first_detected", "ever_detected")]
}
