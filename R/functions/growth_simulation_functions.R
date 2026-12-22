# The monthly update of the stochastic metapopulation model (README, "The update from one
# month to the next"): mating (Eq 9), dispersal (Eqs 10-14), the growth draw (Eq 15),
# density dependence (Eq 16) and sex assignment (Eq 17). Plus the deterministic version
# of the same update, and the yearly cycle it settles to (#27).
#
# Nothing is read when this file is sourced. Everything works on whole sets of patches at
# once: a state is a vector over patches, or a matrix with one row per patch and one
# column per replicate run. Patch values are vectors over patches, recycled over
# replicates.
#
# Dispersal is a hook: simulate_month() takes a function from the mated females in each
# patch to the mated females after dispersal, of the same shape. The default leaves every
# female where she is, which is the coarse test ground's stand-in (#27). The creep-and-jump
# model (#9) plugs in here.

# ------------------------------------------------------------------ patch values

# The values one month of the update needs, for each patch and calendar month.
#   monthly: one row per patch and month, with columns patch, month, p1, theta,
#            lambda_sJ<s_J> and g_sJ<s_J> (R/coarse_patch_values.R)
#   s_J:     the juvenile field survival factor; must have lambda_sJ<s_J> and g_sJ<s_J>
#            columns
#   L:       larval habitat of each patch, in the order of the patch ids (README Eq 1)
#   kappa:   density-dependence coefficient per generation (README Eq 16), in units of
#            habitat per adult
#   sigma:   share of new adults that are male
# Returns a list of matrices, patches x 12 months: lambda, Lambda, R, g, p1, theta, alpha.
#
# The patch's R is Lambda^(1/g), not the habitat-weighted mean of the pixels' R. In one
# pixel, Lambda = R^g exactly (README, "Step length"), so this keeps the patch's R and
# Lambda on the same side of 1. The weighted means of R and Lambda can fall on opposite
# sides, which makes the month's density dependence (Eq 16) negative. How to aggregate R
# in general is open (#25).
#
# The patch's g is the mean of the pixels' g weighted by habitat times effective growth
# f, at this s_J. It equals d log(lambda) / d log(s_J): the generations the patch's growth
# responds to s_J with, as a single pixel with g generations would. The area-weighted
# mean of g gives cold pixels, which contribute little growth, the same weight as warm
# ones. In patches that mix the two it differs by up to about 1 generation.
patch_month_values <- function(monthly, s_J, L, kappa, sigma) {
  monthly <- monthly[order(monthly$patch, monthly$month), ]
  n_patch <- length(unique(monthly$patch))
  stopifnot(nrow(monthly) == 12 * n_patch, all(monthly$month == rep(1:12, n_patch)),
            length(L) == n_patch, all(L > 0), kappa > 0)
  lambda_column <- paste0("lambda_sJ", s_J)
  g_column <- paste0("g_sJ", s_J)
  stopifnot(c(lambda_column, g_column) %in% names(monthly))
  as_matrix <- function(v) matrix(v, nrow = n_patch, ncol = 12, byrow = TRUE)

  lambda <- as_matrix(monthly[[lambda_column]])
  g <- as_matrix(monthly[[g_column]])
  Lambda <- (1 - sigma) * lambda                                   # Eq 18
  R <- Lambda^(1 / g)
  list(lambda = lambda, Lambda = Lambda, R = R, g = g,
       p1 = as_matrix(monthly$p1), theta = as_matrix(monthly$theta),
       alpha = (kappa / L) * month_density_factor(Lambda, g))      # Eq 16
}

# The factor that converts density dependence from one generation to the month (README
# Eq 16), (1 - 1/Lambda) / (1 - 1/R) with R = Lambda^(1/g). It tends to g as Lambda
# tends to 1.
month_density_factor <- function(Lambda, g) {
  R <- Lambda^(1 / g)
  near_one <- abs(log(Lambda)) < 1e-9
  ifelse(near_one, g, (1 - 1 / Lambda) / (1 - 1 / ifelse(near_one, 2, R)))
}

# ------------------------------------------------------------------ stochastic update

# No dispersal: every mated female stays in her patch.
no_dispersal <- function(F_mated) F_mated

# One month of the update (README Eqs 9-17), for every patch and replicate at once.
#   F, M:   females and males at the start of the month, a vector over patches or a
#           matrix of patches x replicates
#   lambda, p1, theta, alpha: the month's patch values, vectors over patches
#   sigma:  share of new adults that are male
#   disperse: a function from mated females to mated females after dispersal
# Returns list(F, M), the females and males at the start of the next month.
simulate_month <- function(F, M, lambda, p1, theta, alpha, sigma, disperse = no_dispersal) {
  n <- length(F)
  expand <- function(v) rep_len(v, n)      # patch values, recycled over replicates
  lambda <- expand(lambda); p1 <- expand(p1); theta <- expand(theta); alpha <- expand(alpha)

  F_mated <- F * (M > 0)                                           # Eq 9
  F_bar <- disperse(F_mated)                                       # Eqs 10-14
  stopifnot(length(F_bar) == n)

  F_plus <- rbinom(n, F_bar, p1)                                   # Eq 15
  J <- numeric(n)
  any_plus <- F_plus > 0
  J[any_plus] <- rnbinom(sum(any_plus), size = theta[any_plus] * F_plus[any_plus],
                         mu = lambda[any_plus] / p1[any_plus] * F_plus[any_plus])

  N_hat <- as.numeric(rbinom(n, J, 1 / (1 + alpha * J)))           # Eq 16
  M_next <- as.numeric(rbinom(n, N_hat, sigma))                    # Eq 17
  F_next <- N_hat - M_next

  if (is.matrix(F)) {
    dim(F_next) <- dim(F)
    dim(M_next) <- dim(F)
  }
  list(F = F_next, M = M_next)
}

# Run the update for n_months from F0 and M0.
#   values: from patch_month_values()
#   start_month: the calendar month of the first step
# Returns list(F, M): arrays of patches x replicates x (n_months + 1), the first slice
# being the start. Months cycle through values' 12 calendar months.
simulate_growth <- function(F0, M0, values, n_months, sigma, start_month = 1,
                            disperse = no_dispersal) {
  F0 <- as.matrix(F0)
  M0 <- as.matrix(M0)
  stopifnot(identical(dim(F0), dim(M0)), nrow(F0) == nrow(values$lambda))
  F_out <- M_out <- array(NA_real_, c(dim(F0), n_months + 1))
  F_out[, , 1] <- F0
  M_out[, , 1] <- M0
  state <- list(F = F0, M = M0)
  for (t in seq_len(n_months)) {
    m <- (start_month - 1 + t - 1) %% 12 + 1
    state <- simulate_month(state$F, state$M, values$lambda[, m], values$p1[, m],
                            values$theta[, m], values$alpha[, m], sigma, disperse)
    F_out[, , t + 1] <- state$F
    M_out[, , t + 1] <- state$M
  }
  list(F = F_out, M = M_out)
}

# ------------------------------------------------------------------ deterministic update

# The update with every draw replaced by its mean, all females mated and no dispersal
# (#27): mated females F map to Lambda F / (1 + alpha lambda F).
deterministic_month <- function(F, Lambda, lambda, alpha) {
  Lambda * F / (1 + alpha * lambda * F)
}

# The deterministic trajectory from F0 over n_months, starting in start_month.
# Returns a matrix of patches x (n_months + 1).
deterministic_growth <- function(F0, values, n_months, start_month = 1) {
  out <- matrix(NA_real_, length(F0), n_months + 1)
  out[, 1] <- F0
  for (t in seq_len(n_months)) {
    m <- (start_month - 1 + t - 1) %% 12 + 1
    out[, t + 1] <- deterministic_month(out[, t], values$Lambda[, m], values$lambda[, m],
                                        values$alpha[, m])
  }
  out
}

# The yearly cycle the deterministic update settles to (#27): the mated females at the
# start of each calendar month. The 12 monthly steps compose into one Beverton-Holt step,
# F -> A F / (1 + B F), with
#   A = prod_t Lambda_t,  B = sum_t alpha_t lambda_t prod_{s < t} Lambda_s,
# whose fixed point (A - 1) / B is the cycle's value at the start of January. It exists
# where A > 1, the persistence condition (README Eq 19); elsewhere the cycle is 0.
# Returns a matrix of patches x 12.
annual_cycle <- function(values) {
  Lambda <- values$Lambda
  growth_before <- cbind(1, t(apply(Lambda, 1, cumprod))[, -12, drop = FALSE])
  A <- growth_before[, 12] * Lambda[, 12]
  B <- rowSums(values$alpha * values$lambda * growth_before)
  F_january <- ifelse(A > 1, (A - 1) / B, 0)
  cycle <- deterministic_growth(F_january, values, n_months = 12)
  # a year of the monthly update returns to the start
  stopifnot(all(abs(cycle[, 13] - cycle[, 1]) <= 1e-8 * pmax(1, cycle[, 1])))
  cycle[, 1:12, drop = FALSE]
}
