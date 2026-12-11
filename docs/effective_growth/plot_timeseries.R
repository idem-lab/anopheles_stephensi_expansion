# Figure for docs/effective_growth/effective_growth.md from timeseries_runs.rds (simulate_timeseries.R).
# Usage (from the repo root): LC_ALL=en_AU.UTF-8 Rscript docs/effective_growth/plot_timeseries.R
suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(scales) })
d <- readRDS("docs/effective_growth/timeseries_runs.rds"); runs <- d$runs
ink <- "#191919"; ink2 <- "#666666"; grid_col <- "#e6e6e6"
fate_col <- c("Persisted to month 36" = "#257de0", "Died out" = "#f47230")
th <- theme_minimal(base_size = 10) + theme(
  panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = grid_col, linewidth = 0.3),
  axis.text = element_text(colour = ink2), axis.title = element_text(colour = ink2, size = 9),
  plot.title = element_text(colour = ink, size = 10, face = "bold"), plot.subtitle = element_text(colour = ink2, size = 8.5),
  legend.position = "none", plot.margin = margin(6, 8, 6, 6))
ylog <- scale_y_continuous(trans = pseudo_log_trans(sigma = 1, base = 10), breaks = c(0, 1, 10, 100, 1000),
                           labels = label_comma(), limits = c(0, 3000), expand = expansion(mult = c(0.02, 0.02)))
panel <- function(sc, title, subtitle, K = NULL, xlab = "Months since one mated female arrived") {
  r <- runs[runs$scenario == sc, ]; e <- r[!is.na(r$ext_month) & r$month == r$ext_month, ]
  n_died <- length(unique(e$run)); n_runs <- length(unique(r$run))
  p <- ggplot(r, aes(month, adults, group = run, colour = fate))
  if (!is.null(K)) p <- p + geom_hline(yintercept = K, linetype = "22", colour = ink2, linewidth = 0.35) +
    annotate("text", x = 36, y = K * 1.6, label = "carrying capacity", hjust = 1, vjust = 0, size = 2.8, colour = ink2)
  n_first <- sum(e$month == 1)
  when <- if (n_first == n_died) "all in month 1" else sprintf("%d in month 1, %d later", n_first, n_died - n_first)
  p + geom_line(linewidth = 0.4, alpha = 0.85) +
    geom_point(data = e, shape = 4, size = 1.8, stroke = 0.7) +
    scale_colour_manual(values = fate_col, limits = names(fate_col), drop = FALSE, name = NULL,
                        labels = c("Persisted to month 36", "Died out (× marks the month)")) + ylog + scale_x_continuous(breaks = seq(0, 36, 6), limits = c(0, 36)) +
    labs(title = title, subtitle = sprintf("%s\n%d of %d runs died out (×), %s", subtitle, n_died, n_runs, when),
         x = xlab, y = "Adults at the census (log scale)") + th
}
pa <- panel("a", "a. Large habitat, 26 °C every month", "carrying capacity about 1,000 adults", K = 1000)
pb <- panel("b", "b. Small habitat, 26 °C every month", "carrying capacity about 20 adults", K = 20)
pc <- panel("c", "c. Large habitat, seasonal temperature", "same habitat as a; arrival in April", xlab = NULL) +
  theme(axis.text.x = element_blank())
temp <- data.frame(month = 0:length(d$season_T), T = c(d$season_T, tail(d$season_T, 1)))
pt <- ggplot(temp, aes(month, T)) + geom_step(direction = "hv", colour = ink2, linewidth = 0.5) +
  scale_x_continuous(breaks = seq(0, 36, 6), limits = c(0, 36)) + scale_y_continuous(breaks = c(16, 23, 30)) +
  labs(x = "Months since one mated female arrived", y = "Mean temp. (°C)") + th
pc <- pc + theme(legend.position = "inside", legend.position.inside = c(0.99, 0.08), legend.justification = c(1, 0),
                 legend.text = element_text(colour = ink, size = 9), legend.background = element_rect(fill = "white", colour = NA))
out <- (pa | pb) / (pc / pt + plot_layout(heights = c(3, 1))) + plot_layout(heights = c(1, 1.25))
ggsave("docs/effective_growth/fig_timeseries.png", out, width = 9, height = 7.6, dpi = 200, bg = "white", device = ragg::agg_png)
