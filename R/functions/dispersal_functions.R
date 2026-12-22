# Dispersal rules that mean the same on any grid (#30, part of the multi-fidelity plan
# in #29): creep shares between square cells, and movement in groups.
#
# Nothing is read when this file is sourced.

# ------------------------------------------------------------------ creep

# Females move between whole cells, so a displacement is a Gaussian one rounded to the
# nearest whole number of cells. Rounding changes its spread, so the Gaussian that is rounded
# gets a slightly different standard deviation, matched so that the rounded displacement has
# the kernel's own.
#   sd_km:   standard deviation of the month's displacement along one axis, xi sqrt(g)
#   cell_km: cell width
# Returns the matched standard deviation, km.
#
# Without matching, that distance would depend on cell width. Starting every female at the
# cell's centre moves them too far while cells are narrower than about 3.5 sd_km, and not far
# enough beyond that. Starting them anywhere in the cell always moves them too far.
#
# With matching, the spread speed depends little on cell size while cells are at most about
# 2 sd_km wide. Beyond that no kernel rule holds the speed: a female who enters a cell is
# spread over all of it by the next month (R/checks/check_grid_free_rules.R).
matched_sd <- function(sd_km, cell_km) {
  stopifnot(sd_km > 0, cell_km > 0)
  n <- ceiling(6 * max(sd_km / cell_km, 1)) + 1
  offsets <- -n:n
  excess <- function(log_s) {
    sum(rounded_shares(exp(log_s) / cell_km, offsets) * (offsets * cell_km)^2) / sd_km^2 - 1
  }
  range <- c(min(sd_km, cell_km) / 20, 2 * max(sd_km, cell_km))
  exp(uniroot(excess, log(range), tol = 1e-10)$root)
}

# The chance that a Gaussian displacement, rounded to whole cells, equals each offset.
#   s:       standard deviation of the Gaussian, in cells; one value, or one per row
#   offsets: whole numbers of cells
# Returns a vector over offsets, or a matrix of s x offsets.
rounded_shares <- function(s, offsets) {
  if (length(s) == 1) return(pnorm((offsets + 0.5) / s) - pnorm((offsets - 0.5) / s))
  pnorm(outer(1 / s, offsets + 0.5)) - pnorm(outer(1 / s, offsets - 0.5))
}

# The creep kernel's shares along one axis of a square grid, for offsets -n..n. In two
# dimensions, the share for an offset (i, j) is the product of the shares for i and j.
#   n: cells to reach on each side
creep_axis_shares <- function(sd_km, cell_km, n = max(3, ceiling(6 * sd_km / cell_km) + 1)) {
  stopifnot(n >= 1)
  shares <- rounded_shares(matched_sd(sd_km, cell_km) / cell_km, -n:n)
  shares / sum(shares)
}

# ------------------------------------------------------------------ movement in groups

# Dirichlet concentration that makes n individuals move as if in groups of b:
# a Dirichlet-multinomial draw with this concentration has b times the variance of a
# multinomial one. Variances of separate cells add up, so splitting a cell does not
# change the total's variance, as long as cells hold more than b movers. A cell with b or
# fewer moves as one group (concentration 0).
group_concentration <- function(n, b) {
  stopifnot(all(b >= 1))
  ifelse(b == 1, Inf, pmax(n - b, 0) / (b - 1))
}

# Split n individuals into those that take a route, with chance p, and those that do not,
# moving in groups of b. Vectorised over n and p. A draw over more routes is a sequence of
# these splits.
draw_group_split <- function(n, p, b = 1) {
  size <- length(n)
  p <- rep_len(p, size)
  gamma <- rep_len(group_concentration(n, b), size)
  share <- p
  some <- is.finite(gamma) & gamma > 0 & p > 0 & p < 1
  share[some] <- rbeta(sum(some), gamma[some] * p[some], gamma[some] * (1 - p[some]))
  whole <- gamma == 0
  share[whole] <- rbinom(sum(whole), 1, p[whole])
  rbinom(size, n, share)
}
