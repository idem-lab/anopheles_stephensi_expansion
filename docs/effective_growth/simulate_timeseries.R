# Illustrative time series for docs/effective_growth/effective_growth.md: one patch, no dispersal.
# Each month (README Eqs 15-17): mating [M > 0], growth draw, Beverton-Holt density dependence, sex assignment.
# Usage (from the repo root): LC_ALL=en_AU.UTF-8 Rscript docs/effective_growth/simulate_timeseries.R
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
source("docs/effective_growth/life_table_functions.R")
s_J <- 0.2

month_pars <- function(temps) do.call(rbind, lapply(temps, function(t) {
  lt <- life_table(t, s_J); data.frame(T = t, lambda = lt$f, Lambda = lt$Lambda, R = lt$R, p1 = lt$p1, theta = lt$theta) }))

# carrying: the patch's equilibrium in adults, (1 - 1/R) L / kappa, at the reference temperature (26 C)
sim_runs <- function(pars, L_over_kappa, n_runs, founders, seed) {
  set.seed(seed); n_months <- nrow(pars)
  do.call(rbind, lapply(seq_len(n_runs), function(run) {
    N <- integer(n_months + 1); N[1] <- founders; F <- founders; M <- 1L     # founders arrive mated
    for (t in seq_len(n_months)) {
      p <- pars[t, ]
      F_bar <- if (M > 0) F else 0L                                          # mating
      F_plus <- rbinom(1, F_bar, p$p1)                                       # growth draw (15)
      J <- if (F_plus > 0) rnbinom(1, size = p$theta * F_plus, mu = p$lambda * F_plus / p$p1) else 0
      alpha <- (1 / L_over_kappa) * (1 - 1 / p$Lambda) / (1 - 1 / p$R)        # density dependence (16)
      N_hat <- if (J > 0) rbinom(1, J, 1 / (1 + alpha * J)) else 0L
      M <- rbinom(1, N_hat, sigma); F <- N_hat - M                           # sex assignment (17)
      N[t + 1] <- N_hat
    }
    data.frame(run = run, month = 0:n_months, adults = N)
  }))
}

n_months <- 36
warm <- month_pars(rep(26, n_months))
K_eq <- function(L_over_kappa) (1 - 1 / warm$R[1]) * L_over_kappa
big <- 1000 / (1 - 1 / warm$R[1]); small <- 20 / (1 - 1 / warm$R[1])
season_T <- round(23 + 7 * cos(2 * pi * ((1:n_months + 3) - 7) / 12), 1)     # month 1 = April; Jan 16 C, Jul 30 C
seasonal <- month_pars(season_T)

runs <- rbind(
  cbind(scenario = "a", sim_runs(warm, big, 25, founders = 1L, seed = 1)),
  cbind(scenario = "b", sim_runs(warm, small, 25, founders = 1L, seed = 2)),
  cbind(scenario = "c", sim_runs(seasonal, big, 25, founders = 1L, seed = 3)))
ext <- aggregate(adults ~ scenario + run, runs, function(a) if (any(a == 0)) which(a == 0)[1] - 1 else NA, na.action = na.pass)
names(ext)[3] <- "ext_month"
runs <- merge(runs, ext); runs$fate <- ifelse(is.na(runs$ext_month), "Persisted to month 36", "Died out")
runs <- runs[is.na(runs$ext_month) | runs$month <= runs$ext_month, ]
print(aggregate(cbind(died = !is.na(ext_month), first_month = ext_month == 1) ~ scenario, ext, sum, na.action = na.pass))
print(data.frame(warm[1, ], K_big = K_eq(big), K_small = K_eq(small)))
print(data.frame(month = 1:12, T = season_T[1:12], Lambda = round(seasonal$Lambda[1:12], 2), R = round(seasonal$R[1:12], 2)))
saveRDS(list(runs = runs, season_T = season_T, warm = warm[1, ], seasonal = seasonal), "docs/effective_growth/timeseries_runs.rds")
