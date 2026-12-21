# Build the effective growth lookup for An. stephensi (#18).
#
# Computes the per-cycle life table at s_J = 1 on a 0.01 C grid over the lab
# range, 16-36 C, and saves it for the climate pipeline (#6) and the simulator.
# For each pixel and month, effective_growth_month() turns it into f_1, g, R_1,
# p1 and theta, clamping temperatures outside 16-36 C to the nearer edge; the
# simulator then computes f for any s_J as s_J^g f_1 (README, "Computing f for
# any s_J").
#
# Inputs (local, gitignored; see load_life_table_inputs()):
#   output/life_history_params/life_table/life_table_fit.rds (run R/life_table_fit.R first)
#   data/life_history_params/adult_survival/miazgowicz/constant_master.csv
#   data/life_history_params/dehydrated/{mdr,das}_temp_As.RDS
# Output:
#   output/tabular/effective_growth_lookup.RDS
#
# Run from the project root: Rscript R/compute_effective_growth.R

source("R/functions/effective_growth_functions.R")

# Levers (#18). The defaults are the conservative ends.
S <- exp(-1.18)   # field survival per egg-laying cycle; lever: 0.58
egg_share <- 0.19 # days in the egg stage as a share of D_J; lever: 0.12
batch <- "all"    # mean of all batches in the cups; lever: "first"

inputs <- load_life_table_inputs()
lookup <- effective_growth_lookup(inputs, temperatures = seq(16, 36, by = 0.01),
                                  S = S, egg_share = egg_share, batch = batch)

# ------------------------------------------------------------------ checks

# Values at the write-up's temperatures, for an average month
# (compare docs/effective_growth/effective_growth.md and README.md)
d_avg <- 365.25 / 12
show_T <- c(16, 20, 24, 28, 32, 36)
shown <- effective_growth_month(show_T, d_avg, lookup)
cat("Effective growth at s_J = 1, average month of", round(d_avg, 2), "days:\n")
print(data.frame(T = show_T,
                 R_1 = signif(shown$R_1, 3),
                 T_g = round(lookup$T_g[match(show_T, lookup$T)], 1),
                 g = round(shown$g, 2),
                 f_1 = signif(shown$f_1, 4),
                 p1 = round(shown$p1, 3),
                 theta = round(shown$theta, 2)),
      row.names = FALSE)

# How close f ~ s_J^g f_1 is to the exact life table
cat("\nError of f ~ s_J^g f_1 against the exact life table:\n")
approx_error <- do.call(rbind, lapply(c(0.1, 0.2, 0.5), function(s_J) {
  do.call(rbind, lapply(16:36, function(t) {
    exact <- life_table(t, inputs, s_J = s_J, S = S, egg_share = egg_share, batch = batch)$f
    month <- effective_growth_month(t, d_avg, lookup)
    data.frame(s_J = s_J, T = t, rel_error = effective_growth_at(month$f_1, month$g, s_J) / exact - 1)
  }))
}))
for (band in list(c(16, 32), c(33, 36))) {
  inside <- approx_error$T >= band[1] & approx_error$T <= band[2]
  cat(sprintf("  %d-%d C, s_J 0.1-0.5: largest error %.1f%%\n", band[1], band[2],
              100 * max(abs(approx_error$rel_error[inside]))))
}

# Clamping: a month outside 16-36 C takes the value at the nearer edge
edge <- effective_growth_month(c(14.2, 16, 36, 37.7), d_avg, lookup)
stopifnot(edge$f_1[1] == edge$f_1[2], edge$f_1[3] == edge$f_1[4])

# ------------------------------------------------------------------ save

dir.create("output/tabular", recursive = TRUE, showWarnings = FALSE)
saveRDS(lookup, "output/tabular/effective_growth_lookup.RDS")
cat("\nSaved output/tabular/effective_growth_lookup.RDS:", nrow(lookup), "temperatures\n")
