# Effective growth f of An. stephensi: the per-cycle life table of #18
# (README.md, "Seasonal effective growth", Eqs 2-6, and docs/effective_growth/effective_growth.md).
#
# Nothing is read when this file is sourced. Load the inputs once with
# load_life_table_inputs(), then call life_table() for one temperature, or
# effective_growth_lookup() for a grid of temperatures. effective_growth_month()
# turns the lookup into the values the simulator needs for each pixel and month.
#
# Every trait is evaluated at the monthly mean air temperature (#18, decided 9 Dec).
# The egg stage is a fixed share of the first-instar-to-adult duration D_J (#18,
# decided 21 Dec), so its temperature response is that of MDR.
# The life table exists only over the lab range, 16-36 C; temperatures outside it
# are clamped to the nearer edge (#18, decided 17 Dec and confirmed 21 Dec).

# ------------------------------------------------------------------ inputs

# Load what the life table needs. Paths are relative to the project root.
#   fit_path:  the Gompertz lab survival and the a1(T) retiming, written by
#              R/life_table_fit.R (Miazgowicz et al. 2020; Mahmood & Reisen 1981, Table 1)
#   cups_path: the Miazgowicz et al. 2020 per-female daily records (Dryad), for batch sizes
#   mdr_path, das_path: the An. stephensi juvenile fits from R/estimate_lifehistory_parameters.R
load_life_table_inputs <- function(
    fit_path = "output/life_history_params/life_table/life_table_fit.rds",
    cups_path = "data/life_history_params/adult_survival/miazgowicz/constant_master.csv",
    mdr_path = "data/life_history_params/dehydrated/mdr_temp_As.RDS",
    das_path = "data/life_history_params/dehydrated/das_temp_As.RDS") {

  # the dehydrated DAS fit calls mgcv when evaluated
  if (!requireNamespace("mgcv", quietly = TRUE)) stop("package mgcv is needed")
  suppressPackageStartupMessages(library(mgcv))

  rehydrate <- function(path) {
    object <- readRDS(path)
    do.call(`function`, list(object$arguments, body(object$dummy_function)))
  }
  fit <- readRDS(fit_path)
  cups <- read.csv(cups_path)

  # laying days: one laying day is taken as one batch (#18; the split-batch question is #23)
  lay <- cups[!is.na(cups$Count) & cups$Count > 0, ]
  lay$id <- paste(lay$Treatment, lay$Female)
  first <- lay[!duplicated(lay$id), ]    # each female's first batch (the file is in date order per female)

  list(
    mdr = rehydrate(mdr_path),
    das = rehydrate(das_path),
    gompertz = fit$smooth[c("deg", "par")], # log g0 and g1, each cubic in (T - 26) / 10
    age_offset = fit$age_offset,            # day 0 of the lab records is 3 days after emergence
    a1 = fit$retimed$a1[c("slope", "t0", "cap_above", "cap")],
    lab_T = sort(unique(lay$Treatment)),
    batches = list(
      all = split(lay$Count, lay$Treatment),
      first = split(first$Count, first$Treatment)
    ),
    sources = c(fit = fit_path, cups = cups_path, mdr = mdr_path, das = das_path)
  )
}

# ------------------------------------------------------------------ traits

# Age at the first batch, in days from emergence: 1/a1 is linear in T through
# 12.77 days at 18 C and 4.37 days at 27 C (Mahmood & Reisen 1981, Table 1), and
# a1 is held at 4.37 days above 27 C (our assumption). Infinite below 13.3 C.
a1_days <- function(temperature, inputs) {
  with(inputs$a1, ifelse(temperature >= cap_above, cap,
                         ifelse(temperature > t0, 1 / (slope * (temperature - t0)), Inf)))
}

# Days between batches: the cycle rate (T - 8.9) / 43.4 per day (Mahmood & Reisen
# 1981, Fig. 1), floored at 2 days.
tau_days <- function(temperature) {
  pmax(2, 43.4 / (temperature - 8.9))
}

# Background survival from emergence to age a (days), the Miazgowicz et al. 2020
# lab survival (Gompertz), applied on every day alive. Ages before day 0 of the
# records count as survived.
background_survival <- function(age, temperature, inputs) {
  deg <- inputs$gompertz$deg
  par <- inputs$gompertz$par
  X <- outer((temperature - 26) / 10, 0:deg, `^`)
  lg0 <- drop(X %*% par[1:(deg + 1)])
  g1 <- drop(X %*% par[(deg + 2):(2 * deg + 2)])
  x <- pmax(age - inputs$age_offset, 0)
  exp(-exp(lg0) / g1 * expm1(g1 * x))
}

# Mean eggs per batch of a female that lays, linear between the lab temperatures.
# batch = "all" (the default, the conservative end) uses every batch in the cups;
# batch = "first" uses each female's first batch only (a lever, #18).
batch_size <- function(temperature, inputs, batch = c("all", "first")) {
  batch <- match.arg(batch)
  means <- sapply(inputs$batches[[batch]], mean)
  approx(inputs$lab_T, means[as.character(inputs$lab_T)], temperature)$y
}

# ------------------------------------------------------------------ life table

# The life table at one temperature (README Eqs 2-5).
#   s_J:   the juvenile field survival factor, in (0, 1]
#   egg_share: days in the egg stage as a share of D_J, the same at every temperature
#          (developmental rate isomorphy). 0.19, the conservative end, is from Abbasi et
#          al. 2023, Table 4 (50% completion): 44.5 degree-days for the egg stage against
#          236.9 for the rest of development (281.4 from egg to adult). The lever is 0.12,
#          from Fazeli-Dinan et al. 2022, Table 2: 1.11 days for the egg stage against
#          9.41 for the rest (10.52 from egg to adult) at 27 C
#   S:     field survival per egg-laying cycle. exp(-1.18) = 0.31 is the conservative
#          end (Reisen et al. 1986, s2); the lever is 0.58 (s1, 0.27 per day over 2 days)
#   sigma: share of offspring that are male
#   d_m:   days in the month
# Returns the traits, R, r, the generation times, the monthly growth factor Lambda,
# f, g, and the growth draw's p1 and theta (README Eq 15).
life_table <- function(temperature, inputs, s_J = 1, S = exp(-1.18), sigma = 0.5,
                       egg_share = 0.19, d_m = 365.25 / 12, batch = c("all", "first"),
                       kmax = 300) {
  batch <- match.arg(batch)
  stopifnot(length(temperature) == 1, temperature >= min(inputs$lab_T),
            temperature <= max(inputs$lab_T), s_J > 0, s_J <= 1, egg_share >= 0)

  mdr <- inputs$mdr(temperature)
  D_J <- 1 / mdr                                   # days from first instar to adult
  D_E <- egg_share * D_J                           # days in the egg stage
  p_LA <- inputs$das(temperature)^(1 / mdr)        # survival from first instar to adult
  a1 <- a1_days(temperature, inputs)
  tau <- tau_days(temperature)
  b <- batch_size(temperature, inputs, batch)

  k <- 0:kmax                                      # batch index; 0 is the first
  age <- a1 + k * tau                              # her age at batch k, from emergence
  omega <- S^(k + 1) * background_survival(age, temperature, inputs)  # Eq 2
  x <- D_E + D_J + age                             # her age at batch k, from the egg
  l_x <- s_J * p_LA * omega                        # survival from egg to batch k
  m_x <- (1 - sigma) * b                           # female eggs per batch
  lm <- l_x * m_x

  R <- sum(lm)                                     # Eq 3
  euler_lotka <- function(r) {                     # log of sum(lm e^{-r x}); its root is r (Eq 4)
    z <- log(lm) - r * x
    m <- max(z)
    m + log(sum(exp(z - m)))
  }
  r <- uniroot(euler_lotka, c(-1, 5), tol = 1e-12)$root
  T_c <- sum(x * lm) / R                           # mean age of mothers at laying
  T_g <- if (abs(log(R)) > 1e-8) log(R) / r else T_c  # Eq 5; T_c is the limit as R -> 1
  Lambda <- exp(r * d_m)

  # growth draw (Eq 15): p1 is survival to lay the first batch; theta is the
  # negative binomial size of a contributing female's daughters over one generation.
  # Batch sizes come from the nearest lab temperature, rescaled to the mean b at T.
  near <- inputs$lab_T[which.min(abs(inputs$lab_T - temperature))]
  eggs <- inputs$batches[[batch]][[as.character(near)]]
  eggs <- eggs * b / mean(eggs)
  p_d <- (1 - sigma) * s_J * p_LA                  # chance an egg becomes an adult daughter
  p_j <- (omega - c(omega[-1], 0)) / omega[1]      # batches laid, given she lays the first
  j <- seq_along(omega)
  E_K <- sum(j * p_j)
  V_K <- sum(j^2 * p_j) - E_K^2
  E_X <- p_d * mean(eggs)
  V_X <- p_d * (1 - p_d) * mean(eggs) + p_d^2 * mean((eggs - mean(eggs))^2)
  mu <- E_K * E_X
  v <- E_K * V_X + V_K * E_X^2

  list(T = temperature, s_J = s_J, D_E = D_E, D_J = D_J, p_LA = p_LA, a1 = a1, tau = tau, b = b,
       R = R, r = r, T_c = T_c, T_g = T_g, Lambda = Lambda, f = Lambda / (1 - sigma),
       g = d_m / T_g, p1 = omega[1], theta = mu^2 / (v - mu))
}

# ------------------------------------------------------------------ lookup

# The life table at s_J = 1 on a temperature grid over the lab range. Everything
# the simulator needs follows from it for any month and any s_J:
#   R(s_J) = s_J R_1 exactly; f(s_J) ~ s_J^g f_1 (README, "Computing f for any s_J");
#   p1 and theta don't depend on s_J. g barely does, so T_g is taken at s_J = 1.
# The levers S, egg_share and batch are recorded as attributes.
effective_growth_lookup <- function(inputs, temperatures = seq(16, 36, by = 0.01),
                                    S = exp(-1.18), sigma = 0.5, egg_share = 0.19,
                                    batch = c("all", "first")) {
  batch <- match.arg(batch)
  rows <- lapply(temperatures, function(t) {
    lt <- life_table(t, inputs, s_J = 1, S = S, sigma = sigma, egg_share = egg_share,
                     batch = batch)
    data.frame(T = t, R_1 = lt$R, r_1 = lt$r, T_c = lt$T_c, T_g = lt$T_g,
               p1 = lt$p1, theta = lt$theta, a1 = lt$a1, tau = lt$tau,
               D_E = lt$D_E, D_J = lt$D_J, p_LA = lt$p_LA, b = lt$b)
  })
  lookup <- do.call(rbind, rows)
  attr(lookup, "levers") <- list(S = S, sigma = sigma, egg_share = egg_share, batch = batch)
  attr(lookup, "sources") <- inputs$sources
  lookup
}

# Clamp temperatures to [lower, upper], the range of the life table.
clamp_temperature <- function(temperature, lower = 16, upper = 36) {
  pmin(pmax(temperature, lower), upper)
}

# The values the simulator needs for each pixel and month (README, "Computing f
# for any s_J"), from the monthly mean air temperature and the days in the month.
# Temperatures outside the lookup's range are clamped to the nearer edge first.
#   f_1:  effective growth at s_J = 1, e^{r_1 d_m} / (1 - sigma)
#   g:    biological generations in the month, d_m / T_g
#   R_1:  net reproductive number at s_J = 1
#   p1, theta: the growth draw's parameters (README Eq 15)
effective_growth_month <- function(temperature, d_m, lookup) {
  sigma <- attr(lookup, "levers")$sigma
  t_used <- clamp_temperature(temperature, min(lookup$T), max(lookup$T))
  at <- function(column) approx(lookup$T, lookup[[column]], t_used)$y
  data.frame(T = temperature, T_used = t_used,
             f_1 = exp(at("r_1") * d_m) / (1 - sigma),
             g = d_m / at("T_g"),
             R_1 = at("R_1"),
             p1 = at("p1"),
             theta = at("theta"))
}

# Effective growth for a value of s_J, from f_1 and g: f ~ s_J^g f_1.
effective_growth_at <- function(f_1, g, s_J) {
  s_J^g * f_1
}

# Days in a calendar month.
days_in_month <- function(year, month) {
  start <- as.Date(sprintf("%d-%02d-01", year, month))
  end <- as.Date(sprintf("%d-%02d-01", year + (month == 12), month %% 12 + 1))
  as.numeric(end - start)
}
