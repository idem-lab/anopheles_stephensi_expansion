# Dispersal rules that mean the same on any grid (#30, part of the multi-fidelity plan
# in #29): creep shares between square cells, and movement in groups.
#
# Nothing is read when this file is sourced.

# ------------------------------------------------------------------ creep

# The creep kernel's shares along one axis of a square grid, for a Gaussian kernel.
#   sd_km:   standard deviation of the month's displacement along the axis, xi sqrt(g)
#   cell_km: cell width
#   n:       cells to reach on each side
# Returns shares for offsets -n..n. In two dimensions, the share for an offset (i, j) is
# the product of the shares for i and j.
#
# The shares are matched to the kernel: a female's displacement has standard deviation
# sd_km on any grid. Reading them straight off the kernel makes that distance depend on
# cell width. Starting every female at the cell's centre moves them too far while cells
# are narrower than about 3.5 sd_km, and not far enough beyond that. Starting them
# anywhere in the cell always moves them too far.
#
# With matched shares the spread speed depends little on cell size while cells are at most
# about 2 sd_km wide. Beyond that no kernel rule holds the speed: a female who enters a
# cell is spread over all of it by the next month (R/checks/check_grid_free_rules.R).
creep_axis_shares <- function(sd_km, cell_km, n = max(3, ceiling(6 * sd_km / cell_km) + 1)) {
  stopifnot(sd_km > 0, cell_km > 0, n >= 1)
  offsets <- -n:n
  shares <- function(s) {
    p <- pnorm((offsets + 0.5) * cell_km / s) - pnorm((offsets - 0.5) * cell_km / s)
    p / sum(p)
  }
  excess <- function(log_s) sum(shares(exp(log_s)) * (offsets * cell_km)^2) / sd_km^2 - 1
  wide <- 2 * max(sd_km, cell_km)
  shares(exp(uniroot(excess, log(c(min(sd_km, cell_km) / 20, wide)), tol = 1e-10)$root))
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
