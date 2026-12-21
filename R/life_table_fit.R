# Life table for An. stephensi from Miazgowicz et al. 2020 (constant 16-36 C, 80% RH, one female per cup,
# a 15-min blood meal offered daily), for the effective growth f (#18).
#
# What f uses: R/functions/effective_growth_functions.R reads two parts of life_table_fit.rds,
#   - the Gompertz adult survival smooth in temperature (smooth) and age_offset;
#   - the field age at the first batch, a1(T) (retimed$a1).
# The rest (the egg GAMs, eggs under a daily field mortality mu_f, the share that lays q(T) and the first
# batch F1(T)) are the checks of 9 Dec 2026 behind the decisions in #18. They were superseded by the
# per-cycle form of f (10 Dec) and by counting failure to lay in S (16 Dec), and are kept as the record.
#
# Fits
#   (1) Gompertz adult survival, omega_lab(x; T) = exp(-(g0/g1) (exp(g1 x) - 1)), x = days in treatment:
#       per temperature, and smooth in T (polynomials in T for log g0 and g1);
#   (2) the daily egg schedule E(x; T): eggs laid over (x, x+1] by a female alive at x, as a GAM smooth
#       in x and T (Tweedie), fitted to every female-day at risk.
# Then checks lifetime eggs against the data, and computes eggs per female under field mortality.
#
# Data facts used (sources):
#   - Day 0 is 3 days after emergence: "initiated 3 days after adult emergence to permit mating"
#     (Miazgowicz 2020, Section 2(a)). So age since emergence a = x + 3.
#   - Dead: 0 alive, 1 found dead, 2 censored (Metadata.xlsx in the Dryad archive).
#   - Day: the Day column repeats values in block 2 (e.g. 54, 55, 54, 55 on consecutive dates) and the
#     Date column skips one date in blocks 3-4, so x = index of the daily check within each female, in
#     file order (one row per daily check).
#
# Usage, from the project root: Rscript R/life_table_fit.R [constant_master.csv] [outdir]
#   The defaults are data/life_history_params/adult_survival/miazgowicz/constant_master.csv and
#   output/life_history_params/life_table. Writes life_table_*.csv, life_table_fit.rds and
#   life_table_fit.png. Use a UTF-8 locale for the degree sign in the figure, e.g. LC_ALL=en_AU.UTF-8.

suppressPackageStartupMessages({
  library(mgcv)
  library(ggplot2)
  library(survival)
})

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) <= 2)
cups_path <- if (length(args) >= 1) args[1] else "data/life_history_params/adult_survival/miazgowicz/constant_master.csv"
outdir <- if (length(args) == 2) args[2] else "output/life_history_params/life_table"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
d <- read.csv(cups_path)
age_offset <- 3 # days from emergence to experiment day 0

d$id <- paste(d$Treatment, d$Female)
d$row <- seq_len(nrow(d))
d <- d[order(d$id, d$row), ]
d$x <- ave(d$row, d$id, FUN = function(r) seq_along(r) - 1)

# ---------------------------------------------------------------- survival, one row per female
fem <- do.call(rbind, lapply(split(d, d$id), function(z) {
  i <- which(z$Dead %in% c(1, 2))
  if (length(i)) {
    e <- z$x[i[1]]
    st <- z$Dead[i[1]]
  } else {
    e <- max(z$x)
    st <- 0
  }
  data.frame(id = z$id[1], T = z$Treatment[1], block = z$Block[1], end = e, status = st)
}))
stopifnot(nrow(fem) == 390)

cumhaz <- function(x, lg0, g1) {
  n <- max(length(x), length(lg0), length(g1))
  x <- rep_len(x, n)
  g0 <- rep_len(exp(lg0), n)
  g1 <- rep_len(g1, n)
  ifelse(abs(g1) < 1e-8, g0 * x, g0 / g1 * expm1(g1 * x))
}
surv_lab <- function(x, lg0, g1) exp(-cumhaz(x, lg0, g1))

# found dead at check e: died in (e-1, e]; censored (2) at e: alive at e-1; no death recorded: alive at e
nll_surv <- function(lg0, g1, f) {
  lo <- pmax(f$end - 1, 0)
  h_lo <- cumhaz(lo, lg0, g1)
  h_hi <- cumhaz(f$end, lg0, g1)
  ll <- ifelse(f$status == 1, -h_lo + log(-expm1(-(h_hi - h_lo))),
    ifelse(f$status == 2, -h_lo, -h_hi)
  )
  -sum(ll)
}

temps <- sort(unique(fem$T))
per_t <- do.call(rbind, lapply(temps, function(t) {
  f <- fem[fem$T == t, ]
  o <- optim(c(log(0.01), 0.1), function(p) nll_surv(p[1], p[2], f), method = "BFGS", hessian = TRUE)
  se <- sqrt(diag(solve(o$hessian)))
  data.frame(
    T = t, n = nrow(f), deaths = sum(f$status == 1), censored = sum(f$status != 1),
    lg0 = o$par[1], lg0_se = se[1], g1 = o$par[2], g1_se = se[2], nll = o$value, conv = o$convergence
  )
}))

# smooth in T: log g0 and g1 as polynomials in Tc = (T - 26) / 10
tc <- function(t) (t - 26) / 10
fit_smooth <- function(deg) {
  X <- outer(tc(fem$T), 0:deg, `^`)
  k <- deg + 1
  start <- c(
    coef(lm(lg0 ~ poly(tc(T), deg, raw = TRUE), per_t)),
    coef(lm(g1 ~ poly(tc(T), deg, raw = TRUE), per_t))
  )
  nll <- function(p) {
    v <- nll_surv(drop(X %*% p[1:k]), drop(X %*% p[(k + 1):(2 * k)]), fem)
    if (is.finite(v)) v else 1e10
  }
  o <- optim(start, nll, method = "Nelder-Mead", control = list(maxit = 20000, reltol = 1e-12))
  o <- optim(o$par, nll, method = "BFGS", control = list(maxit = 2000, reltol = 1e-12), hessian = TRUE)
  list(deg = deg, par = o$par, se = sqrt(diag(solve(o$hessian))), nll = o$value, conv = o$convergence,
       aic = 2 * o$value + 2 * length(o$par))
}
sm <- lapply(2:4, fit_smooth)
aic <- data.frame(
  model = c("per temperature (12 par)", sprintf("polynomial degree %d (%d par)", 2:4, 2 * (3:5))),
  nll = c(sum(per_t$nll), sapply(sm, `[[`, "nll")),
  conv = c(max(per_t$conv), sapply(sm, `[[`, "conv"))
)
aic$aic <- 2 * aic$nll + 2 * c(12, 6, 8, 10)
best <- sm[[which.min(sapply(sm, `[[`, "aic"))]]
gomp_smooth <- function(t, fit = best) {
  k <- fit$deg + 1
  X <- outer(tc(t), 0:fit$deg, `^`)
  list(lg0 = drop(X %*% fit$par[1:k]), g1 = drop(X %*% fit$par[(k + 1):(2 * k)]))
}

# ---------------------------------------------------------------- eggs, one row per female-day at risk
ev <- d[d$x >= 1, ]
ev <- merge(ev, fem[, c("id", "end")], by = "id")
ev <- ev[ev$x <= ev$end, ]
ev$eggs <- ifelse(is.na(ev$Count), ifelse(ev$Laid == 1, NA, 0), ev$Count)
n_uncounted <- sum(is.na(ev$eggs))
ev <- ev[!is.na(ev$eggs), ]
ev$x0 <- ev$x - 1 # female alive at x0, eggs laid over (x0, x0 + 1]
ev$T <- ev$Treatment

# Age on the log1p scale: resolves the sharp onset of laying (no eggs at x0 = 0 at any temperature) and
# smooths the later wiggles from synchronised cohorts. AIC 17960 (24 edf) against 18011 (28 edf) for a
# linear-age te(k = 10, 6) and 17983 (42 edf) for te(k = 20, 6); the linear-age fits put 3-6 eggs per
# day on day 0 at 28-36 C and so overstate eggs under field mortality.
g <- gam(eggs ~ te(log1p(x0), T, k = c(12, 6), bs = c("cr", "cr")),
  family = tw(), data = ev, method = "REML"
)
egg_rate <- function(x0, t) predict(g, newdata = data.frame(x0 = x0, T = t), type = "response")

emp <- do.call(rbind, lapply(split(ev, list(ev$T, ev$x0), drop = TRUE), function(z) {
  data.frame(T = z$T[1], x0 = z$x0[1], n = nrow(z), eggs = mean(z$eggs))
}))
emp <- emp[order(emp$T, emp$x0), ]

# ---------------------------------------------------------------- checks
xs <- 0:120
obs_life <- aggregate(eggs ~ id + T, ev, sum)
first_lay <- aggregate(x ~ id + Treatment, d[d$Laid %in% 1, ], min)
# laying events per female: day of each laying check, eggs, first feed day
lay <- do.call(rbind, lapply(split(d, d$id), function(z) {
  l <- z$x[z$Laid %in% 1]
  if (!length(l)) return(NULL)
  fd <- z$x[z$Feed %in% 1]
  data.frame(id = z$id[1], T = z$Treatment[1], first_lay = l[1],
    first_feed = if (length(fd)) fd[1] else NA,
    first_batch = z$Count[z$Laid %in% 1][1],
    interval = if (length(l) > 1) c(diff(l), rep(NA, 0))[1] else NA,
    med_interval = if (length(l) > 1) median(diff(l)) else NA)
}))
check <- do.call(rbind, lapply(temps, function(t) {
  p <- per_t[per_t$T == t, ]
  s <- gomp_smooth(t)
  E <- egg_rate(xs, t)
  f <- fem[fem$T == t, ]
  km <- survfit(Surv(end, status == 1) ~ 1, data = f)
  data.frame(
    T = t,
    mean_life_km = unname(summary(km)$table["rmean"]),
    mean_life_gomp_perT = sum(surv_lab(xs, p$lg0, p$g1)),
    mean_life_gomp_smooth = sum(surv_lab(xs, s$lg0, s$g1)),
    lifetime_eggs_obs = mean(obs_life$eggs[obs_life$T == t]) * nrow(obs_life[obs_life$T == t, ]) / nrow(f),
    lifetime_eggs_model = sum(surv_lab(xs, s$lg0, s$g1) * E),
    first_lay_day_median = median(first_lay$x[first_lay$Treatment == t]),
    n_laid = sum(first_lay$Treatment == t),
    first_feed_day_median = median(lay$first_feed[lay$T == t], na.rm = TRUE),
    first_batch_mean = mean(lay$first_batch[lay$T == t], na.rm = TRUE),
    lay_interval_median = median(lay$med_interval[lay$T == t], na.rm = TRUE),
    n_laid_twice = sum(!is.na(lay$med_interval[lay$T == t]))
  )
}))

# field mortality from emergence: omega(x) = omega_lab(x) exp(-mu_f (x + 3))
field <- do.call(rbind, lapply(16:36, function(t) {
  s <- gomp_smooth(t)
  E <- egg_rate(xs, t)
  do.call(rbind, lapply(c(0, 0.27, 0.59), function(mu) {
    w <- surv_lab(xs, s$lg0, s$g1) * exp(-mu * (xs + age_offset))
    data.frame(
      T = t, mu_f = mu,
      eggs_per_female = sum(w * E),
      eggs_per_female_empE = if (t %in% emp$T) { e <- emp[emp$T == t, ]; sum(e$eggs * surv_lab(e$x0, s$lg0, s$g1) * exp(-mu * (e$x0 + age_offset))) } else NA,
      female_eggs_per_female = 0.5 * sum(w * E),
      mean_age_laying = sum((xs + age_offset + 0.5) * w * E) / sum(w * E),
      surv_to_median_first_lay = surv_lab(median(first_lay$x[first_lay$Treatment == t]), s$lg0, s$g1) *
        exp(-mu * (median(first_lay$x[first_lay$Treatment == t]) + age_offset))
    )
  }))
}))

# ---------------------------------------------------------------- field timing of the first batch
# Decision 9 Dec 2026 (option 1): in the cups the first batch comes late (median age 11 d at 28 C), so place
# it at the field age of first oviposition and keep daily mu_f. A plain shift of the whole schedule fails:
# cup first-laying ages are widely spread (SD 7-9 d at 16-28 C), so the earliest layers would land before
# emergence. Instead each female's laying is re-aligned to her own first batch (u = days since it).
#
# Field age at first oviposition a1(T): Mahmood & Reisen 1981 Table 1 (insectary, emergence to oviposition),
# 12.77 d at 18 C and 4.37 d at 26-28 C (taken as 27 C). Development rate linear in T through the two
# points; held at 4.37 d above 27 C (the paper holds the cycle at ~2 d above 28 C by the dusk oviposition
# rhythm, p. 48-49; holding the first cycle too is our assumption, and the conservative one).
mr <- data.frame(T = c(18, 27), a1 = c(12.77, 4.37))
a1_slope <- diff(1 / mr$a1) / diff(mr$T)
a1_t0 <- mr$T[1] - (1 / mr$a1[1]) / a1_slope
a1_field <- function(t) ifelse(t >= 27, 4.37, ifelse(t > a1_t0, 1 / (a1_slope * (t - a1_t0)), Inf))

first_x <- aggregate(x ~ id, d[d$Laid %in% 1, ], min)
names(first_x)[2] <- "x_first"
fem$laid <- fem$id %in% first_x$id
# q(T): share of cup females that ever laid, among those still alive at the median first-laying day
# (many non-layers lived long without laying, so this is not only early death)
med_first <- tapply(merge(fem, first_x)$x_first, merge(fem, first_x)$T, median)
fem$alive_at_med <- fem$end >= med_first[as.character(fem$T)]
q_fit <- glm(laid ~ poly(tc(T), 2, raw = TRUE), family = binomial, data = fem[fem$alive_at_med, ])
q_lay <- function(t) unname(predict(q_fit, data.frame(T = t), type = "response"))

# first batch size F1(T): eggs at each layer's first laying check
fb <- merge(merge(fem[fem$laid, c("id", "T")], first_x), d[, c("id", "x", "Count")], by.x = c("id", "x_first"), by.y = c("id", "x"))
fb <- fb[!is.na(fb$Count), ]
f1_fit <- glm(Count ~ poly(tc(T), 2, raw = TRUE), family = quasipoisson, data = fb)
f1 <- function(t) unname(predict(f1_fit, data.frame(T = t), type = "response"))

# later eggs B(u; T), u >= 1 days after the first batch, per layer alive at the start of the day
ra <- merge(ev, first_x, by = "id")
ra$u <- ra$x - ra$x_first
ra <- ra[ra$u >= 1, ]
gB <- gam(eggs ~ te(log(u), T, k = c(10, 6), bs = c("cr", "cr")), family = tw(), data = ra, method = "REML")
b_rate <- function(u, t) predict(gB, newdata = data.frame(u = u, T = t), type = "response")
empB <- do.call(rbind, lapply(split(ra, list(ra$T, ra$u), drop = TRUE), function(z) {
  data.frame(T = z$T[1], u = z$u[1], n = nrow(z), eggs = mean(z$eggs))
}))

# eggs per female from emergence: q(T) sum_u omega(a1 + u) e(u), e(0) = F1(T), e(u >= 1) = B(u; T)
retimed_eggs <- function(t, mu, umax = 120) {
  a1 <- a1_field(t)
  if (!is.finite(a1)) return(data.frame(T = t, mu_f = mu, a1 = Inf, q = NA, F1 = NA, surv_a1 = 0,
                                        eggs_first = 0, eggs_per_female = 0, mean_age_laying = NA))
  s <- gomp_smooth(t)
  u <- 0:umax
  a <- a1 + u
  w <- surv_lab(pmax(a - age_offset, 0), s$lg0, s$g1) * exp(-mu * a)
  e <- c(f1(t), b_rate(u[-1], t))
  data.frame(T = t, mu_f = mu, a1 = a1, q = q_lay(t), F1 = e[1], surv_a1 = w[1],
             eggs_first = q_lay(t) * w[1] * e[1], eggs_per_female = q_lay(t) * sum(w * e),
             mean_age_laying = sum(a * w * e) / sum(w * e))
}
retimed <- do.call(rbind, lapply(16:36, function(t) do.call(rbind, lapply(c(0, 0.27, 0.59), function(mu) retimed_eggs(t, mu)))))
retimed$female_eggs_per_female <- 0.5 * retimed$eggs_per_female

# ---------------------------------------------------------------- outputs
sm_tab <- do.call(rbind, lapply(sm, function(f) {
  k <- f$deg + 1
  data.frame(deg = f$deg, term = c(paste0("lg0_Tc", 0:f$deg), paste0("g1_Tc", 0:f$deg)), est = f$par, se = f$se)
}))
write.csv(per_t, file.path(outdir, "life_table_gompertz_perT.csv"), row.names = FALSE)
write.csv(sm_tab, file.path(outdir, "life_table_gompertz_smooth.csv"), row.names = FALSE)
write.csv(emp, file.path(outdir, "life_table_eggs_empirical.csv"), row.names = FALSE)
write.csv(check, file.path(outdir, "life_table_checks.csv"), row.names = FALSE)
write.csv(field, file.path(outdir, "life_table_field_eggs.csv"), row.names = FALSE)
write.csv(retimed, file.path(outdir, "life_table_retimed_eggs.csv"), row.names = FALSE)
saveRDS(list(per_t = per_t, smooth = best, egg_gam = g, age_offset = age_offset, tc = "Tc = (T - 26) / 10",
             retimed = list(a1 = list(points = mr, slope = a1_slope, t0 = a1_t0, cap_above = 27, cap = 4.37),
                            q_fit = q_fit, f1_fit = f1_fit, later_gam = gB)),
  file.path(outdir, "life_table_fit.rds"))

cat("\nUncounted egg days (Laid = 1, Count NA) dropped:", n_uncounted, "\n")
cat("Females:", nrow(fem), " status table:\n"); print(table(fem$T, fem$status))
cat("\nGompertz per temperature (x = days in treatment):\n"); print(per_t, digits = 3)
cat("\nModel comparison:\n"); print(aic, digits = 5)
cat("\nChosen smooth: degree", best$deg, "\n"); print(sm_tab[sm_tab$deg == best$deg, ], digits = 3)
cat("\nEgg GAM:\n"); print(summary(g)$s.table); cat("deviance explained", summary(g)$dev.expl, "\n")
cat("\nChecks:\n"); print(check, digits = 3)
cat("\nField mortality from emergence (T 16-36 by 4):\n"); print(field[field$T %in% seq(16, 36, 4), ], digits = 3)
cat("\nField first-oviposition age: rate slope", signif(a1_slope, 4), "per C, threshold", signif(a1_t0, 4), "C, held at 4.37 d above 27 C\n")
cat("q(T) data (laid among alive at median first-lay day):\n"); print(tapply(fem$laid[fem$alive_at_med], fem$T[fem$alive_at_med], mean), digits = 3)
cat("First batch mean by T:\n"); print(tapply(fb$Count, fb$T, mean), digits = 4)
cat("Later-eggs GAM:\n"); print(summary(gB)$s.table)
cat("\nRe-timed eggs per female (T 16-36 by 4):\n"); print(retimed[retimed$T %in% seq(16, 36, 4), ], digits = 3)

# ---------------------------------------------------------------- figure
ink <- "#6b6b6b"
col <- c("Gompertz, per temperature" = "#257de0", "Smooth in temperature" = "#f47230", "Observed" = ink)
km_df <- do.call(rbind, lapply(temps, function(t) {
  k <- survfit(Surv(end, status == 1) ~ 1, data = fem[fem$T == t, ])
  data.frame(T = t, x = c(0, k$time), y = c(1, k$surv))
}))
curve_df <- do.call(rbind, lapply(temps, function(t) {
  p <- per_t[per_t$T == t, ]
  s <- gomp_smooth(t)
  xx <- seq(0, max(fem$end[fem$T == t]), 0.25)
  rbind(
    data.frame(T = t, x = xx, y = surv_lab(xx, p$lg0, p$g1), series = "Gompertz, per temperature"),
    data.frame(T = t, x = xx, y = surv_lab(xx, s$lg0, s$g1), series = "Smooth in temperature")
  )
}))
egg_df <- do.call(rbind, lapply(temps, function(t) {
  xx <- seq(0, max(emp$x0[emp$T == t]), 0.25)
  data.frame(T = t, x = xx, y = egg_rate(xx, t), series = "Smooth in temperature")
}))
lab_t <- function(v) paste0(v, " \u00b0C")
th <- theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#ececec", linewidth = 0.3),
        legend.position = "top", legend.title = element_blank(), strip.text = element_text(face = "bold"))
p1 <- ggplot() +
  geom_step(data = km_df, aes(x, y, colour = "Observed"), linewidth = 0.5) +
  geom_line(data = curve_df, aes(x, y, colour = series), linewidth = 0.7) +
  facet_wrap(~T, nrow = 1, labeller = as_labeller(lab_t)) +
  scale_colour_manual(values = col) +
  labs(x = "Days in treatment (age since emergence minus 3)", y = "Proportion alive (lab)",
       title = "Adult survival: Kaplan-Meier against Gompertz fits") + th
p2 <- ggplot() +
  geom_point(data = emp[emp$n >= 5, ], aes(x0, eggs, colour = "Observed"), size = 0.9) +
  geom_line(data = egg_df, aes(x, y, colour = series), linewidth = 0.7) +
  facet_wrap(~T, nrow = 1, labeller = as_labeller(lab_t)) +
  scale_colour_manual(values = col) +
  labs(x = "Days in treatment", y = "Eggs per live female per day",
       title = "Daily eggs: mean over live females (days with 5 or more) against the smooth fit") + th
b_df <- do.call(rbind, lapply(temps, function(t) {
  uu <- seq(1, max(empB$u[empB$T == t & empB$n >= 5]), 0.25)
  data.frame(T = t, x = uu, y = b_rate(uu, t), series = "Smooth in temperature")
}))
fb_df <- aggregate(Count ~ T, fb, mean)
p3 <- ggplot() +
  geom_point(data = empB[empB$n >= 5, ], aes(u, eggs, colour = "Observed"), size = 0.9) +
  geom_point(data = fb_df, aes(0, Count, colour = "Observed"), size = 1.6, shape = 1) +
  geom_point(data = data.frame(T = temps, y = f1(temps)), aes(0, y, colour = "Smooth in temperature"), size = 1.6) +
  geom_line(data = b_df, aes(x, y, colour = series), linewidth = 0.7) +
  facet_wrap(~T, nrow = 1, labeller = as_labeller(lab_t)) +
  scale_colour_manual(values = col) +
  labs(x = "Days since the female's first batch (day 0: first batch, circles)", y = "Eggs per live layer per day",
       title = "Re-aligned to each female's first batch: first batch size and later eggs") + th
png(file.path(outdir, "life_table_fit.png"), width = 12, height = 10.5, units = "in", res = 150)
grid::grid.newpage()
grid::pushViewport(grid::viewport(layout = grid::grid.layout(3, 1)))
print(p1, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
print(p2, vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 1))
print(p3, vp = grid::viewport(layout.pos.row = 3, layout.pos.col = 1))
invisible(dev.off())
cat("\nWrote outputs to", outdir, "\n")
