# First simulations on the coarse test ground (#27): population growth on the 250 km grid,
# without dispersal, checked against the deterministic yearly cycle.
#
# Settings, for the test ground only:
#   - climate: the 12 months of 2025, repeated every year (R/terraclimate_monthly_temperature.R);
#   - habitat proportional to land area: L_k is the patch's land area, in km2;
#   - s_J = 0.2, 0.5 and 1;
#   - kappa from the most mated females a full patch (62,500 km2 of land) could hold in
#     constant conditions, (1 - sigma) L_k / kappa (README Eq 16, as R grows large):
#     1,000 or 1,000,000;
#   - two starting states, in January:
#       cycle:    each patch on its deterministic yearly cycle (rounded), with males in the
#                 sex ratio. Patches that cannot persist (README Eq 19) start empty.
#       founders: 10 females and 10 males in every patch;
#   - no dispersal;
#   - 10 years, 100 replicate runs of each setting.
# The patch's R is Lambda^(1/g), with g the growth-weighted mean of the pixels' g
# (R/functions/growth_simulation_functions.R, #25).
#
# Inputs:
#   output/tabular/coarse_patch_monthly_2025.csv (R/coarse_patch_values.R)
#   output/tabular/coarse_grid_pixels.RDS (R/coarse_grid.R)
#   output/tabular/effective_growth_lookup.RDS (R/compute_effective_growth.R), for sigma
# Output:
#   output/tabular/coarse_growth_test.RDS: for each setting, by patch and month, the mean of
#   F over replicates (all, and those still alive), the share of replicates alive, and the
#   deterministic trajectory and yearly cycle.
#
# Run from the project root: Rscript R/coarse_growth_test.R

source("R/functions/growth_simulation_functions.R")

n_years <- 10
n_reps <- 100
seed <- 2027
s_J_values <- c(0.2, 0.5, 1)
max_females_full_patch <- c(1e3, 1e6)
full_patch_km2 <- 250^2
n_founders <- 10

monthly <- read.csv("output/tabular/coarse_patch_monthly_2025.csv", check.names = FALSE)
pixels <- readRDS("output/tabular/coarse_grid_pixels.RDS")
sigma <- attr(readRDS("output/tabular/effective_growth_lookup.RDS"), "levers")$sigma

patch_ids <- sort(unique(monthly$patch))
land <- rowsum(pixels$area_km2, pixels$patch)
stopifnot(identical(as.integer(rownames(land)), patch_ids))
L <- as.numeric(land)
n_patch <- length(patch_ids)
n_months <- 12 * n_years
year_last <- 12 * (n_years - 1) + 1:12    # slices of the last year's January to December

settings <- expand.grid(start = c("cycle", "founders"), max_females = max_females_full_patch,
                        s_J = s_J_values, stringsAsFactors = FALSE)
settings$kappa <- (1 - sigma) * full_patch_km2 / settings$max_females

# patches x time slices, from an array of patches x replicates x time slices
over_replicates <- function(x, f = colMeans) f(aperm(x, c(2, 1, 3)))

results <- vector("list", nrow(settings))
for (i in seq_len(nrow(settings))) {
  setting <- settings[i, ]
  values <- patch_month_values(monthly, setting$s_J, L, setting$kappa, sigma)
  cycle <- annual_cycle(values)
  persists <- cycle[, 1] > 0

  if (setting$start == "cycle") {
    F0 <- round(cycle[, 1])
    M0 <- round(cycle[, 1] * sigma / (1 - sigma))
  } else {
    F0 <- M0 <- rep(n_founders, n_patch)
  }

  set.seed(seed + i)
  started <- Sys.time()
  sim <- simulate_growth(matrix(F0, n_patch, n_reps), matrix(M0, n_patch, n_reps),
                         values, n_months, sigma)
  seconds <- as.numeric(difftime(Sys.time(), started, units = "secs"))

  alive <- (sim$F + sim$M) > 0
  n_alive <- over_replicates(alive, colSums)
  results[[i]] <- list(
    setting = setting, seconds = seconds, persists = persists, cycle = cycle,
    growth_first_quarter = values$Lambda[, 1] * values$Lambda[, 2] * values$Lambda[, 3],
    deterministic = deterministic_growth(F0, values, n_months),
    mean_F = over_replicates(sim$F),
    mean_F_alive = over_replicates(sim$F, colSums) / pmax(n_alive, 1),
    share_alive = n_alive / n_reps
  )
}

dir.create("output/tabular", recursive = TRUE, showWarnings = FALSE)
saveRDS(list(settings = settings, results = results, patch = patch_ids, L = L,
             n_reps = n_reps, n_years = n_years, sigma = sigma),
        "output/tabular/coarse_growth_test.RDS")

# ------------------------------------------------------------------ report

cat(sprintf("%d patches, %d years, %d replicates per setting\n\n", n_patch, n_years, n_reps))
percent <- function(x) sprintf("%.1f%%", 100 * x)
spread <- function(x, digits = 2) {
  sprintf("%.*f (%.*f-%.*f)", digits, median(x), digits, quantile(x, 0.1), digits, quantile(x, 0.9))
}

for (r in results) {
  s <- r$setting
  cat(sprintf("s_J = %.1f, at most %s mated females in a full patch, start: %s  (%.1f s)\n",
              s$s_J, format(s$max_females, big.mark = ",", scientific = FALSE), s$start, r$seconds))
  p <- r$persists
  cat(sprintf("  can persist (Eq 19): %d of %d patches\n", sum(p), length(p)))
  alive_end <- r$share_alive[, ncol(r$share_alive)]

  if (s$start == "cycle") {
    on_cycle <- p & r$deterministic[, 1] >= 1
    trough <- apply(r$cycle, 1, min)
    ratio <- rowSums(r$mean_F[, year_last]) / rowSums(r$cycle)
    ratio_alive <- rowSums(r$mean_F_alive[, year_last]) / rowSums(r$cycle)
    died <- function(sel) if (any(sel)) percent(1 - mean(alive_end[sel])) else "no patches"
    cat(sprintf("  died out by year %d: %s of runs in patches on a cycle; %s where the cycle's low is under 10 females, %s where it is 10-100\n",
                n_years, died(on_cycle), died(on_cycle & trough < 10),
                died(on_cycle & trough >= 10 & trough < 100)))
    big <- on_cycle & trough >= 100
    cat(sprintf("  last year's mean F / cycle, median (10-90%%) over %d patches whose low is >= 100: all runs %s; runs still alive %s\n",
                sum(big), spread(ratio[big], 3), spread(ratio_alive[big], 3)))
  } else {
    # Where density dependence is weak (the large scale), the mean after one month should
    # match the deterministic step: a check of the growth draw. Where it is strong, the
    # mean falls below, because thinning a random J is concave in J.
    cat(sprintf("  first month, mean F / deterministic, pooled over patches: %.3f\n",
                sum(r$mean_F[, 2]) / sum(r$deterministic[, 2])))
    cat(sprintf("  alive after %d years: %s of runs where the patch can persist; %s where it cannot\n",
                n_years, percent(mean(alive_end[p])), if (any(!p)) percent(mean(alive_end[!p])) else "no such patches"))
    # founders die out mostly where the first months barely grow
    for (band in list(c(0, 1.1), c(1.1, 100), c(100, Inf))) {
      in_band <- p & r$growth_first_quarter >= band[1] & r$growth_first_quarter < band[2]
      if (any(in_band)) {
        cat(sprintf("    growth over January-March in [%g, %g): %d patches, alive after %d years %s\n",
                    band[1], band[2], sum(in_band), n_years, percent(mean(alive_end[in_band]))))
      }
    }
    # months until the population reaches half its cycle's yearly mean
    target <- rowMeans(r$cycle) / 2
    first_month <- function(x) apply(x >= target, 1, function(v) if (any(v)) which(v)[1] - 1 else NA)
    sim_months <- first_month(r$mean_F_alive)
    det_months <- first_month(r$deterministic)
    ok <- p & !is.na(sim_months) & !is.na(det_months)
    cat(sprintf("  months to reach half the cycle's mean, median (10-90%%): deterministic %s; runs still alive %s (%d patches)\n",
                spread(det_months[ok]), spread(sim_months[ok]), sum(ok)))
  }
  cat("\n")
}
cat("Saved output/tabular/coarse_growth_test.RDS\n")
