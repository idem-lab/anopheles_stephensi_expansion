# Benchmark the effective growth life table at 27 C against the lab life table of
# Fazeli-Dinan et al. 2022 (Malar J 21:178, doi:10.1186/s12936-022-04201-x), #18.
#
# Fazeli-Dinan et al. 2022: Beech lab strain, 27 +- 2 C, 75% RH, clean-water treatment.
# 150 newly hatched first instars reared singly; adults group-reared in cages with blood
# offered every 3 days; fecundity counted as hatched eggs; age-stage two-sex life table.
# R0 counts hatched offspring per hatched individual, so it is a generation ratio like
# our R (adult daughters per adult female), but measured in the lab.
#
# Run from the project root, after R/life_table_fit.R:
#   Rscript R/checks/check_effective_growth_benchmark.R

source("R/functions/effective_growth_functions.R")
inputs <- load_life_table_inputs()
t27 <- 27

# ------------------------------------------------------------------ Fazeli-Dinan et al. 2022
fd <- list(
  egg_days = 1.11,              # Table 2, egg duration
  pre_adult_days = 10.52,       # Table 2, egg to adult
  survival_L1_adult = 0.79,     # Table 2, immature survival (118 of 150 first instars)
  apop_days = 1.48,             # Table 2, emergence to first oviposition (group-reared)
  tpop_days = 12.00,            # Table 2, egg to first oviposition
  female_longevity_days = 12.43,# Table 2, female adult longevity
  F_hatched = 251.72,           # Table 2, hatched eggs per female
  R0 = 109.08,                  # Table 3
  r = 0.2568,                   # Table 3, per day
  T = 18.27                     # Table 3, mean generation time ln(R0) / r
)

# ------------------------------------------------------------------ our life table at 27 C
# The life table's terms, so that the timing can be varied (as in life_table())
terms_at <- function(t, S = exp(-1.18), s_J = 1, a1 = a1_days(t, inputs), p_lay = 1,
                     egg_share = 0.19, sigma = 0.5, kmax = 300) {
  mdr <- inputs$mdr(t)
  k <- 0:kmax
  age <- a1 + k * tau_days(t)
  omega <- S^(k + 1) * background_survival(age, t, inputs)
  list(x = (1 + egg_share) / mdr + age,
       lm = s_J * inputs$das(t)^(1 / mdr) * p_lay * omega * (1 - sigma) * batch_size(t, inputs))
}
growth <- function(terms, shift = 0) {
  x <- terms$x + shift
  lm <- terms$lm
  R <- sum(lm)
  euler_lotka <- function(r) { z <- log(lm) - r * x; m <- max(z); m + log(sum(exp(z - m))) }
  r <- uniroot(euler_lotka, c(-1, 5), tol = 1e-12)$root
  c(R = R, r = r, T_g = log(R) / r, T_c = sum(x * lm) / R)
}

lt <- life_table(t27, inputs, s_J = 1)
stopifnot(isTRUE(all.equal(unname(growth(terms_at(t27))["r"]), lt$r, tolerance = 1e-8)))
cat("Components at 27 C:\n")
print(data.frame(
  quantity = c("egg stage (days)", "first instar to adult (days)", "survival, first instar to adult",
               "emergence to first batch (days)", "egg to first batch (days)",
               "days between batches", "eggs per batch"),
  fazeli_dinan = c(fd$egg_days, fd$pre_adult_days - fd$egg_days, fd$survival_L1_adult,
                   fd$apop_days, fd$tpop_days, NA, NA),
  ours = round(c(lt$D_E, lt$D_J, lt$p_LA, lt$a1, lt$D_E + lt$D_J + lt$a1, lt$tau, lt$b), 2)
), row.names = FALSE)

# ------------------------------------------------------------------ R, r and T
field <- terms_at(t27)
# lab version: no field loss per cycle, the cups' share that ever laid instead (it is in S
# in the field version), and the Miazgowicz lab survival as the only adult deaths
cups <- read.csv(inputs$sources[["cups"]])
cups$id <- paste(cups$Treatment, cups$Female)
laid <- tapply(!is.na(cups$Count) & cups$Count > 0, cups$id, any)
lab_T <- tapply(cups$Treatment, cups$id, unique)
p_lay_lab <- tapply(laid, lab_T, mean)
p_lay_27 <- approx(as.numeric(names(p_lay_lab)), p_lay_lab, t27)$y
lab <- terms_at(t27, S = 1, p_lay = p_lay_27)

rows <- rbind(
  "Fazeli-Dinan et al. 2022 (lab)" = c(R = fd$R0, r = fd$r, T_g = fd$T, T_c = NA),
  "ours, field, s_J = 1" = growth(field),
  "ours, field, s_J = 1, egg share 0.12 (lever)" = growth(terms_at(t27, egg_share = 0.12)),
  "ours, field, s_J = 1, no egg stage" = growth(terms_at(t27, egg_share = 0)),
  "ours, field, s_J = 1, first batch at their APOP" = growth(terms_at(t27, a1 = fd$apop_days)),
  "ours, field, s_J = 0.2" = growth(terms_at(t27, s_J = 0.2)),
  "ours, lab (S = 1, cups' share that laid)" = growth(lab)
)
cat(sprintf("\nR, r and generation time at 27 C (cups' share that ever laid at 27 C: %.2f):\n", p_lay_27))
print(round(rows, 3))
