# Life table for the effective growth f of An. stephensi (#18), as in docs/effective_growth/effective_growth.md.
# Same calculations as data/literature/life_history/stochasticity_comparison/life_table_grid.R and layer_spread.R, except
# that the share of females that ever lay (p_lay, from the cups) is dropped: field females that never lay stay
# nulliparous, so the parity data behind S already count them (#18).
# Inputs (local, gitignored):
#   output/life_history_params/life_table/life_table_fit.rds  (written by R/life_table_fit.R)
#   data/life_history_params/adult_survival/miazgowicz/constant_master.csv  (Miazgowicz et al. 2020, Dryad)
#   data/life_history_params/dehydrated/{mdr,das}_temp_As.RDS  (R/estimate_lifehistory_parameters.R)
suppressPackageStartupMessages(library(mgcv))
r_fit <- readRDS("output/life_history_params/life_table/life_table_fit.rds")
cups <- read.csv("data/life_history_params/adult_survival/miazgowicz/constant_master.csv")
rehydrate <- function(path) { object <- readRDS(path); do.call(`function`, list(object$arguments, body(object$dummy_function))) }
mdr <- rehydrate("data/life_history_params/dehydrated/mdr_temp_As.RDS")
das <- rehydrate("data/life_history_params/dehydrated/das_temp_As.RDS")

tc <- function(t) (t - 26) / 10                  # temperature scaling used inside the saved fits
S <- exp(-1.18)                                  # field survival per egg-laying cycle (Reisen et al. 1986)
sigma <- 0.5                                     # share of offspring that are male
egg_share <- 0.19                                # egg stage as a share of D_J (Abbasi et al. 2023); lever 0.12
d_m <- 365.25 / 12                               # days in an average month

# age at first batch a1(T): 1/a1 linear in T through 12.77 d at 18 C and 4.37 d at 27 C, held above 27 C
a1_fun <- function(t) with(r_fit$retimed$a1, ifelse(t >= cap_above, cap, ifelse(t > t0, 1 / (slope * (t - t0)), Inf)))
tau_fun <- function(t) pmax(2, 43.4 / (t - 8.9)) # days between batches (Mahmood & Reisen 1981, Fig. 1)
gomp <- function(t) { k <- r_fit$smooth$deg + 1; X <- outer(tc(t), 0:r_fit$smooth$deg, `^`)
  list(lg0 = drop(X %*% r_fit$smooth$par[1:k]), g1 = drop(X %*% r_fit$smooth$par[(k + 1):(2 * k)])) }
omega_lab_fun <- function(a, t) { s <- gomp(t); x <- pmax(a - r_fit$age_offset, 0); exp(-exp(s$lg0) / s$g1 * expm1(s$g1 * x)) }
lay <- cups[cups$Count > 0 & !is.na(cups$Count), ]
lab_T <- sort(unique(lay$Treatment)); bmean_lab <- tapply(lay$Count, lay$Treatment, mean)
bbar_fun <- function(t) approx(lab_T, bmean_lab[as.character(lab_T)], t)$y   # linear between lab temperatures

life_table <- function(Tt, sJ, kmax = 300) {
  D_J <- 1 / mdr(Tt); p_LA <- das(Tt)^(1 / mdr(Tt)); a1 <- a1_fun(Tt); tau <- tau_fun(Tt)
  D_E <- egg_share * D_J                          # days in the egg stage
  b <- bbar_fun(Tt)                               # mean eggs per batch among females that lay
  k <- 0:kmax; age <- a1 + k * tau; om_lab <- omega_lab_fun(age, Tt); om <- S^(k + 1) * om_lab
  x <- D_E + D_J + age                            # mother's age at laying, counted from the egg
  l_x <- sJ * p_LA * om                           # survival from egg to the mother's k-th batch
  m_x <- (1 - sigma) * b                          # female eggs per batch
  R <- sum(l_x * m_x)
  el <- function(r) { z <- log(l_x * m_x) - r * x; m <- max(z); m + log(sum(exp(z - m))) }
  r <- uniroot(el, c(-1, 5), tol = 1e-12)$root
  Tc <- sum(x * l_x * m_x) / R; Lambda <- exp(r * d_m)
  # growth draw (README Eq 15): p1 and the negative binomial size theta, over one generation
  near <- lab_T[which.min(abs(lab_T - Tt))]
  eggs <- lay$Count[lay$Treatment == near] * b / mean(lay$Count[lay$Treatment == near])
  pd <- (1 - sigma) * sJ * p_LA; p1 <- om[1]
  pj <- (om - c(om[-1], 0)) / om[1]; j <- seq_along(om)
  EK <- sum(j * pj); VK <- sum(j^2 * pj) - EK^2
  EX <- pd * mean(eggs); VX <- pd * (1 - pd) * mean(eggs) + pd^2 * mean((eggs - mean(eggs))^2)
  mu <- EK * EX; v <- EK * VX + VK * EX^2
  list(T = Tt, s_J = sJ, D_E = D_E, D_J = D_J, p_LA = p_LA, a1 = a1, tau = tau, b = b,
       rows = data.frame(k = k, age = age, x = x, omega_lab = om_lab, S_k = S^(k + 1), omega = om, l_x = l_x, m_x = m_x,
                         lm = l_x * m_x, disc = exp(-r * x) * l_x * m_x),
       R = R, r = r, Tc = Tc, T_g = if (abs(log(R)) > 1e-8) log(R) / r else Tc, Lambda = Lambda,
       f = Lambda / (1 - sigma), g = d_m * r / log(R), p1 = p1, theta = mu^2 / (v - mu))
}
