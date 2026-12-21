# Lifetime-egg check of the effective growth life table against the Miazgowicz et al. 2020
# cups (#17, #18).
#
# The life table's egg schedule mixes two lab sources: the batch size b(T) and the background
# survival omega_lab come from the cups, the timing (age at first batch a1, days between
# batches tau) from Mahmood & Reisen 1981. With lab survival only, a female's lifetime eggs are
#   q b sum_k omega_lab(a1 + k tau)
# where q is the share of females that lay. Two steps, at the six lab temperatures:
#   Step 1: the cups' own timing. Tests omega_lab, b and the regular schedule against the
#           lifetime eggs the cups actually laid.
#   Step 2: swap in Mahmood & Reisen's timing: tau only, a1 only, then both (the timing f uses).
# No field survival S and no juvenile terms: these are eggs laid, as in the cups.
#
# Cup definitions (as in R/life_table_fit.R):
#   - x is the index of the daily check within each female (the Day column repeats values in
#     block 2); day 0 is 3 days after emergence, so age = x + 3.
#   - A laying check is Laid == 1. Eggs laid at check x were laid over (x - 1, x], so the age at
#     laying is taken as x - 0.5 + 3.
#   - A female's end is the first check at which she was found dead or censored (Dead 1 or 2).
#   - Observed lifetime eggs: the counted eggs over checks 1 to end, averaged over all females,
#     those that never laid included. Laying checks without a count are left out.
#   - q: the share of females that ever laid, among those still alive at the median first-laying
#     check. Females that die before then are counted by omega_lab, not by q.
#   - Cups' timing: a1 is the mean age at the first laying check, over females that laid; tau is
#     the mean of all intervals between laying checks, pooled over females. Means, because
#     Mahmood & Reisen's a1 are cohort means and their tau a fitted rate, and because ages and
#     intervals are right-skewed. Step 1 is also shown with medians (a1: median first-laying
#     age; tau: median over females of each female's median interval), the values quoted in #18.
#
# Inputs (local, gitignored): as for R/compute_effective_growth.R.
# Outputs: output/tabular/lifetime_eggs_check.csv, output/figures/lifetime_eggs_check.png
#
# Run from the project root: LC_ALL=en_AU.UTF-8 Rscript R/checks/check_lifetime_eggs.R

suppressPackageStartupMessages(library(ggplot2))
source("R/functions/effective_growth_functions.R")
inputs <- load_life_table_inputs()

# ------------------------------------------------------------------ the cups

d <- read.csv(inputs$sources[["cups"]])
d$id <- paste(d$Treatment, d$Female)
d$row <- seq_len(nrow(d))
d <- d[order(d$id, d$row), ]
d$x <- ave(d$row, d$id, FUN = function(r) seq_along(r) - 1)

fem <- do.call(rbind, lapply(split(d, d$id), function(z) {
  dead <- which(z$Dead %in% c(1, 2))
  end <- if (length(dead)) z$x[dead[1]] else max(z$x)
  lays <- z$x[z$Laid %in% 1]
  at_risk <- z$x >= 1 & z$x <= end
  data.frame(id = z$id[1], T = z$Treatment[1], end = end,
             laid = length(lays) > 0,
             x_first = if (length(lays)) lays[1] else NA,
             med_interval = if (length(lays) > 1) median(diff(lays)) else NA,
             sum_interval = if (length(lays) > 1) sum(diff(lays)) else 0,
             n_interval = max(length(lays) - 1, 0),
             eggs = sum(z$Count[at_risk], na.rm = TRUE))
}))
stopifnot(nrow(fem) == 390)

age_offset <- inputs$age_offset
cups <- do.call(rbind, lapply(inputs$lab_T, function(t) {
  f <- fem[fem$T == t, ]
  x_med <- median(f$x_first, na.rm = TRUE)
  data.frame(T = t, n = nrow(f),
             eggs_obs = mean(f$eggs),
             p_lay = mean(f$laid),
             q = mean(f$laid[f$end >= x_med]),
             a1_cups = mean(f$x_first, na.rm = TRUE) - 0.5 + age_offset,
             tau_cups = sum(f$sum_interval) / sum(f$n_interval),
             a1_cups_median = x_med - 0.5 + age_offset,
             tau_cups_median = median(f$med_interval, na.rm = TRUE),
             b = batch_size(t, inputs))
}))

# ------------------------------------------------------------------ the life table, lab survival only

lifetime_eggs <- function(t, a1, tau, q, b, kmax = 300) {
  q * b * sum(background_survival(a1 + (0:kmax) * tau, t, inputs))
}

cups$a1_mr <- a1_days(cups$T, inputs)
cups$tau_mr <- tau_days(cups$T)
steps <- list(
  "1. Cups' timing" = c("a1_cups", "tau_cups"),
  "1m. Cups' timing, medians" = c("a1_cups_median", "tau_cups_median"),
  "2a. Mahmood & Reisen tau" = c("a1_cups", "tau_mr"),
  "2b. Mahmood & Reisen a1" = c("a1_mr", "tau_cups"),
  "2c. Mahmood & Reisen timing (as in f)" = c("a1_mr", "tau_mr")
)
for (s in names(steps)) {
  cups[[s]] <- mapply(function(t, a1, tau, q, b) lifetime_eggs(t, a1, tau, q, b),
                      cups$T, cups[[steps[[s]][1]]], cups[[steps[[s]][2]]], cups$q, cups$b)
}

# ------------------------------------------------------------------ report

cat("Cups (Miazgowicz et al. 2020) and timing, by lab temperature:\n")
print(data.frame(T = cups$T, n = cups$n, eggs_obs = round(cups$eggs_obs, 1),
                 p_lay = round(cups$p_lay, 3), q = round(cups$q, 3), b = round(cups$b, 1),
                 a1_cups = round(cups$a1_cups, 2), a1_cups_median = cups$a1_cups_median,
                 a1_mr = round(cups$a1_mr, 2), tau_cups = round(cups$tau_cups, 2),
                 tau_cups_median = cups$tau_cups_median, tau_mr = round(cups$tau_mr, 2)),
      row.names = FALSE)

cat("\nLifetime eggs per female, lab survival only:\n")
eggs_tab <- data.frame(T = cups$T, observed = round(cups$eggs_obs, 1),
                       sapply(names(steps), function(s) round(cups[[s]], 1)),
                       check.names = FALSE)
print(eggs_tab, row.names = FALSE)

cat("\nAs a ratio to the observed:\n")
print(data.frame(T = cups$T, sapply(names(steps), function(s) round(cups[[s]] / cups$eggs_obs, 2)),
                 check.names = FALSE), row.names = FALSE)

cat("\nStep 2 as a factor on step 1:\n")
print(data.frame(T = cups$T,
                 sapply(names(steps)[-(1:2)], function(s) round(cups[[s]] / cups[["1. Cups' timing"]], 2)),
                 check.names = FALSE), row.names = FALSE)

# What the timing does to the field f: the full life table (field survival S, egg stage,
# s_J = 1) with the cups' timing in place of Mahmood & Reisen's, as a factor on the f in use.
life_table_timed <- function(t, a1 = NULL, tau = NULL) {
  lt <- life_table
  e <- new.env(parent = globalenv())
  if (!is.null(a1)) e$a1_days <- function(temperature, inputs) a1
  if (!is.null(tau)) e$tau_days <- function(temperature) tau
  environment(lt) <- e
  lt(t, inputs, s_J = 1)
}
field <- do.call(rbind, lapply(seq_len(nrow(cups)), function(i) {
  t <- cups$T[i]
  f0 <- life_table_timed(t)
  data.frame(T = t, f_1 = f0$f, g = f0$g,
             cups_tau = life_table_timed(t, tau = cups$tau_cups[i])$f / f0$f,
             cups_a1 = life_table_timed(t, a1 = cups$a1_cups[i])$f / f0$f,
             cups_both = life_table_timed(t, a1 = cups$a1_cups[i], tau = cups$tau_cups[i])$f / f0$f)
}))
cat("\nField f at s_J = 1 with the cups' timing, as a factor on the f in use:\n")
print(data.frame(T = field$T, f_1 = signif(field$f_1, 4), g = round(field$g, 2),
                 cups_tau = round(field$cups_tau, 2), cups_a1 = round(field$cups_a1, 3),
                 cups_both = round(field$cups_both, 3)), row.names = FALSE)

dir.create("output/tabular", recursive = TRUE, showWarnings = FALSE)
write.csv(merge(cups, field[, c("T", "cups_tau", "cups_a1", "cups_both")], by = "T"),
          "output/tabular/lifetime_eggs_check.csv", row.names = FALSE)

# ------------------------------------------------------------------ figure

ink <- "#191919"; ink2 <- "#666666"; grid_col <- "#e6e6e6"
series <- c("1. Cups' timing" = "#257de0",
            "2a. Mahmood & Reisen tau" = "#9c9c9c",
            "2b. Mahmood & Reisen a1" = "#9c9c9c",
            "2c. Mahmood & Reisen timing (as in f)" = "#f47230")
labels <- c("1. Cups' timing" = "Cups' timing (means)",
            "2a. Mahmood & Reisen tau" = "Mahmood & Reisen τ only",
            "2b. Mahmood & Reisen a1" = "Mahmood & Reisen a₁ only",
            "2c. Mahmood & Reisen timing (as in f)" = "Mahmood & Reisen timing (as in f)")
plotted <- names(series)
long <- do.call(rbind, lapply(plotted, function(s)
  data.frame(T = cups$T, eggs = cups[[s]], step = s)))
long$step <- factor(long$step, levels = plotted)
ends <- long[long$T == max(long$T), ]
ends$label <- labels[as.character(ends$step)]
ends$label_y <- ends$eggs * c(1, 1.12, 0.88, 1)[match(as.character(ends$step), plotted)]  # the grey pair sit close

p <- ggplot(long, aes(T, eggs, colour = step)) +
  geom_line(aes(linetype = step), linewidth = 0.7) +
  geom_point(size = 1.6) +
  geom_point(data = cups, aes(T, eggs_obs), inherit.aes = FALSE, colour = ink, size = 3, shape = 21,
             fill = "white", stroke = 1) +
  geom_text(data = ends, aes(y = label_y, label = label), hjust = 0, nudge_x = 0.4, size = 3, show.legend = FALSE) +
  annotate("text", x = cups$T[2], y = cups$eggs_obs[2] * 0.8, label = "observed in the cups",
           colour = ink, size = 3, vjust = 1) +
  scale_colour_manual(values = series, labels = labels, name = NULL) +
  scale_linetype_manual(values = c("solid", "22", "62", "solid"), labels = labels, name = NULL) +
  scale_x_continuous(breaks = cups$T, labels = paste0(cups$T, " °C"),
                     expand = expansion(mult = c(0.03, 0.45))) +
  scale_y_log10(breaks = c(50, 100, 200, 500, 1000, 2000), labels = scales::label_comma()) +
  labs(x = "Constant temperature", y = "Lifetime eggs per female (log scale)",
       title = "Lifetime eggs per female, lab survival only",
       subtitle = "Open circles: observed in the Miazgowicz et al. 2020 cups. Lines: the life table with each timing.") +
  theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = grid_col, linewidth = 0.3),
        axis.text = element_text(colour = ink2), axis.title = element_text(colour = ink2, size = 9),
        plot.title = element_text(colour = ink, face = "bold"),
        plot.subtitle = element_text(colour = ink2, size = 8.5),
        legend.position = "bottom", legend.text = element_text(size = 8))

dir.create("output/figures", recursive = TRUE, showWarnings = FALSE)
ggsave("output/figures/lifetime_eggs_check.png", p, width = 8, height = 5, dpi = 200, bg = "white")
cat("\nSaved output/tabular/lifetime_eggs_check.csv and output/figures/lifetime_eggs_check.png\n")
