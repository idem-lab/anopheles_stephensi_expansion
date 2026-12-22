# The simulator: from a named vector of parameters, a landscape and a seed to the outcome of
# every recorded search for the mosquito (README, "Model description"; #32).
#
# Nothing is read when this file is sourced. The top-level function is
# simulate_detections(). It needs landscape_functions.R (the landscape),
# growth_simulation_functions.R (the monthly update), dispersal_functions.R (creep shares
# and movement in groups) and effective_growth_functions.R, all in R/functions.
#
# Rules used here that are interim or still open:
provisional_rules <- function() {
  rule <- function(rule, issue) data.frame(rule, issue)
  rbind(
    rule("p1 and theta of a cell are area-weighted means over its pixels", "#25"),
    rule("detection weights use habitat times effective growth (Eq 20)", "#25"),
    rule("one introduction, at a fixed place, with as many males as females (interim rule)", "#3"),
    rule("a cell belongs to the country, then the unit, with most of its land", "#9 decision 4"),
    rule("searches outside Ethiopia and Eritrea are used as recorded, though no failed ones are", "#22")
  )
}

# ------------------------------------------------------------------ parameters

# The parameters, in order.
#   s_J:            juvenile field survival factor, in (0, 1] (README Eq 3)
#   zeta_*:         habitat coefficients (Eq 1)
#   xi:             creep scale, km per generation; 0 turns creep off
#   eps_A:          jump rate (Eq 7); 0 turns jumps off
#   kappa:          density dependence per generation, km2 of habitat per adult (Eq 16)
#   intro_year:     time of the introduction, t_0, as a decimal year. It happens at the start of
#                   the month this falls in
#   intro_females:  females that arrive, N_0, rounded; as many males arrive with them
#   rho:            detection rate per adult at the site, per search, between 0 and 1 (Eq 21)
#   group_size:     females that are carried together, B in Eqs 10 and 12; 1 or more
parameter_names <- c("s_J", "zeta_built_volume", "zeta_tcb", "zeta_tcw", "xi", "eps_A", "kappa",
                     "intro_year", "intro_females", "rho", "group_size")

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
          intro_females = round(p$intro_females) >= 0, rho = p$rho > 0 && p$rho <= 1,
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
#            carried (Eq 7), and weight, search sites x 12, the detection weights (Eq 20)
#   creep:   from creep_table(), or NULL if creep is off
values_for_draw <- function(p, landscape) {
  cell <- landscape$pixel_cell
  zeta <- c(p$zeta_built_volume, p$zeta_tcb, p$zeta_tcw)
  h <- landscape$pixel_area * exp(drop(landscape$covariates %*% zeta))    # Eq 1
  L <- sum_by_cell(h, cell)[, 1]
  L_unit <- as.numeric(rowsum(L, landscape$unit_of_cell))
  sigma <- landscape$sigma
  at_sites <- landscape$sites$pixel

  climate <- lapply(landscape$growth, function(tab) {
    f <- effective_growth_at(tab$f_1, tab$g, p$s_J)            # by temperature and month
    lambda <- g <- matrix(0, length(L), 12)
    weight <- matrix(0, length(at_sites), 12)
    for (m in 1:12) {
      row <- tab$row[, m]
      fh <- f[row, m] * h
      sums <- sum_by_cell(cbind(fh, fh * tab$g[row, m]), cell)
      lambda[, m] <- sums[, 1] / L                             # Eq 6
      g[, m] <- sums[, 2] / sums[, 1]                          # Eq 6a
      weight[, m] <- fh[at_sites] / sums[landscape$sites$cell, 1]    # Eq 20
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

# The matched standard deviation of creep (dispersal_functions.R), in cells, for a range of
# g, the generations in the month. Between two values of g it is interpolated.
creep_table <- function(xi, cell_km, g_range, step = 0.02) {
  g <- seq(floor(g_range[1] / step), ceiling(g_range[2] / step) + 1) * step
  g <- g[g > 0]
  list(g = g, sd_cells = vapply(xi * sqrt(g), matched_sd, numeric(1), cell_km = cell_km) / cell_km)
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

# Creep (Eq 11): every female moves on her own. Her displacement along each axis is Gaussian,
# rounded to whole cells. A female who would leave the domain stays home.
#   females: females that are not carried, by cell
#   g:       each cell's generations in the month
#   few:     in cells with at most this many females, each one is drawn; in the others, their
#            number is split over the destinations. Both give the same distribution, so this
#            only sets the speed. The default is about where the two take equally long: a
#            quarter of the number of destinations
# Returns females by cell after creep.
draw_creep <- function(females, creep, g, landscape, few = NULL) {
  home <- which(females > 0)
  if (length(home) == 0) return(females)
  s <- approx(creep$g, creep$sd_cells, g[home])$y
  stopifnot(!anyNA(s))
  if (is.null(few)) few <- (2 * ceiling(6 * max(s)) + 3)^2 / 4
  is_few <- females[home] <= few
  creep_by_female(females, home[is_few], s[is_few], landscape) +
    creep_by_cell(females, home[!is_few], s[!is_few], landscape)
}

# The cell at a displacement from each home cell, or NA outside the domain.
#   up, right: cells moved along each axis
cell_at <- function(home, up, right, landscape) {
  places <- dim(landscape$lattice)      # beyond the lattice's edge, use its empty border
  landscape$lattice[cbind(pmin(pmax(landscape$row_at[home] + up, 1), places[1]),
                          pmin(pmax(landscape$col_at[home] + right, 1), places[2]))]
}

# Draw each female's displacement.
#   home: the cells to move females from; s: their matched standard deviations, in cells
creep_by_female <- function(females, home, s, landscape, at_once = 5e6) {
  out <- numeric(length(females))
  block <- ceiling(cumsum(females[home]) / at_once)       # to limit memory
  for (i in split(seq_along(home), block)) {
    from <- rep.int(home[i], females[home[i]])            # one entry per female
    s_from <- rep.int(s[i], females[home[i]])
    to <- cell_at(from, round(rnorm(length(from)) * s_from), round(rnorm(length(from)) * s_from),
                  landscape)
    lost <- is.na(to)
    to[lost] <- from[lost]
    out <- out + tabulate(to, length(out))
  }
  out
}

# Split each cell's females over the displacements along x, then each of those along y.
creep_by_cell <- function(females, home, s, landscape) {
  out <- numeric(length(females))
  if (length(home) == 0) return(out)
  n <- max(3, ceiling(6 * max(s)) + 1)
  offsets <- c(0, rbind(seq_len(n), -seq_len(n)))         # 0, 1, -1, 2, -2, ...
  shares <- matrix(rounded_shares(s, offsets), length(home))
  along_x <- draw_multinomial_rows(females[home], shares)
  for (i in seq_along(offsets)) {
    from <- which(along_x[, i] > 0)
    if (length(from) == 0) next
    along_y <- draw_multinomial_rows(along_x[from, i], shares[from, , drop = FALSE])
    for (j in which(colSums(along_y) > 0)) {
      to <- cell_at(home[from], offsets[j], offsets[i], landscape)
      lost <- is.na(to)
      # within one displacement, each destination has one origin
      out[to[!lost]] <- out[to[!lost]] + along_y[!lost, j]
      out[home[from[lost]]] <- out[home[from[lost]]] + along_y[lost, j]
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
#   A:           search sites x years, the year's mean number of adults at the site
#                (Eqs 20, 21). Months before the introduction count as 0
#   annual:      for each year, the land area and number of cells that held an adult at the
#                start of any month, and the mean number of adults over the year's months
#   arrival:     for each cell, the month it first held an adult, as a decimal year
#   last_adults: for each cell, the mean number of adults over the last year
#   months:      months simulated
simulate_spread <- function(p, draw, landscape) {
  years <- landscape$years
  n_cells <- nrow(landscape$cells)
  at_sites <- landscape$sites$cell
  first_month <- floor((p$intro_year - years[1]) * 12 + 1e-9)    # months from the start, from 0
  founders <- round(p$intro_females)

  A <- matrix(0, length(at_sites), length(years))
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
      A[, y] <- A[, y] + N[at_sites] * values$weight[, m] / 12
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

# The chance that a search finds the mosquito, given the year's mean number of adults at the
# site.
detection_probability <- function(A, rho) 1 - exp(-rho * A)

# The outcome of each recorded search: 1 if it finds the mosquito, 0 if not.
#   A: search sites x years, from simulate_spread()
draw_search_outcomes <- function(A, rho, searches, years) {
  at_search <- A[cbind(searches$site, match(searches$year, years))]
  rbinom(nrow(searches), 1, detection_probability(at_search, rho))
}

# ------------------------------------------------------------------ top level

# Simulate the outcome of every recorded search.
#   params:    named vector, see parameter_names
#   landscape: from get_landscape()
#   seed:      one number. The same params, landscape and seed give the same result
#   summary:   also return what happened, for comparing grids (#29)
# Returns a list:
#   detections: one row per recorded search, in the order of landscape$searches: x, y,
#               country, year and found (0 or 1)
#   summary:    NULL, or a list:
#     annual:      occupied area, occupied cells and mean adults by year
#     country:     by country, the first year it held an adult, NA if it never did
#     arrival, last_adults: by cell, see simulate_spread()
#   seconds:    run time: the draw's values, the months, the detections
#   months:     months simulated
simulate_detections <- function(params, landscape, seed, summary = FALSE) {
  p <- check_parameters(params, landscape)
  clock <- function() proc.time()[["elapsed"]]
  start <- clock()
  draw <- values_for_draw(p, landscape)
  after_draw <- clock()
  with_seed(seed, {
    spread <- simulate_spread(p, draw, landscape)
    after_spread <- clock()
    found <- draw_search_outcomes(spread$A, p$rho, landscape$searches, landscape$years)
  })
  if (anyNA(spread$A) || anyNA(found)) stop("missing values in the simulation")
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
  list(detections = data.frame(landscape$searches[c("x", "y", "country", "year")], found = found),
       summary = what_happened,
       seconds = c(draw = after_draw - start, months = after_spread - after_draw,
                   detection = end - after_spread),
       months = spread$months)
}

# The observed data in the same form, for the same searches.
observed_detections <- function(landscape) {
  landscape$searches[c("x", "y", "country", "year", "found")]
}
