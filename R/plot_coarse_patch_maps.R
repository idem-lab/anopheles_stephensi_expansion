# Maps of the patch values on the 250 km grid of the coarse test ground (#27), for the
# stand-in climate (TerraClimate 2025). One figure per quantity, as small multiples:
#   - air temperature: annual mean, coldest and warmest month; each month's mean;
#   - the compute-once quantities, by month: f_1, g, R_1, p1, theta;
#   - for s_J = 0.2, 0.5 and 1, by month: lambda, f at the patch's mean temperature, and
#     R = s_J R_1; and lambda / f at the patch's mean temperature in January and July;
#   - persistence: the monthly growth factor Lambda for each s_J, the year's growth
#     (log10 of the product of the 12 monthly Lambda), and the months with Lambda > 1.
# Figures of the same quantity at different s_J share their colour limits, so they can be
# compared. Quantities with a threshold (R = 1, Lambda = 1, a ratio of 1, annual growth 0)
# use a diverging scale with the grey midpoint at the threshold.
#
# Inputs:
#   output/vector/coarse_grid_patches.gpkg (R/coarse_grid.R)
#   output/tabular/coarse_patch_monthly_2025.csv, coarse_patch_annual_2025.csv
#     (R/coarse_patch_values.R)
#   country borders from geodata::world(path = "~/build")
# Outputs: PNGs in output/figures/coarse_grid/: temperature_{annual,monthly}.png,
#   {f1,g,R1,p1,theta}_monthly.png, {lambda,f_at_T,R}_sJ<s>_monthly.png,
#   lambda_over_f_at_T.png, persistence_Lambda_sJ<s>_monthly.png, persistence_annual.png,
#   months_growing.png
#
# Run from the project root: Rscript R/plot_coarse_patch_maps.R

# the labels use Greek letters, subscripts and the degree sign, which need a UTF-8 locale
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))

suppressPackageStartupMessages({
  library(ggplot2)
  library(sf)
})

year <- 2025
s_J_values <- c(0.2, 0.5, 1)
out_dir <- "output/figures/coarse_grid"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------ colours and text

ink <- "#191919"
ink2 <- "#666666"
border_col <- "#474747"

# sequential: one hue, light to dark
ramp <- c("#cce3fd", "#b6d5f8", "#9dc8f7", "#84b9f3", "#6aabf1", "#519ced", "#338ced",
          "#257de0", "#2370cd", "#1b64be", "#1757ac", "#0f4a96", "#0e3d7e")

# diverging: blue arm (below the threshold), grey midpoint, red arm (above). The red arm
# takes the hue of the palette's red (#ec4647) and the OKLab lightness and chroma of the
# blue arm, step for step.
blue_arm <- c("#0e3d7e", "#2370cd", "#6aabf1", "#cce3fd")
mid_grey <- "#efefef"
blue_lch <- farver::convert_colour(farver::decode_colour(blue_arm), "rgb", "oklch")
red_hue <- farver::convert_colour(farver::decode_colour("#ec4647"), "rgb", "oklch")[, "h"]
red_arm <- rev(farver::encode_colour(farver::convert_colour(
  cbind(l = blue_lch[, "l"], c = blue_lch[, "c"], h = red_hue), "oklch", "rgb")))
diverging <- c(blue_arm, mid_grey, red_arm)

# ordinal (months with Lambda > 1): five steps of the ramp from step 250 to the darkest,
# so that neighbouring classes differ in OKLab lightness by at least 0.06 and the lightest
# class keeps 2:1 contrast with the white background
ordinal <- c("#84b9f3", "#519ced", "#257de0", "#1757ac", "#0e3d7e")

sJ_lab <- function(s) paste0("s_J = ", s)
source_note <- sprintf("TerraClimate %d, 250 km patches, area-weighted means", year)
open_note <- "patch aggregation open (#25)"
clamp_note <- "The effective growth lookup clamps air temperature to 16\u201336 \u00b0C"

# ------------------------------------------------------------------ patches and borders

patches <- st_read("output/vector/coarse_grid_patches.gpkg", quiet = TRUE)[, "patch"]
monthly <- read.csv(sprintf("output/tabular/coarse_patch_monthly_%d.csv", year))
annual <- read.csv(sprintf("output/tabular/coarse_patch_annual_%d.csv", year))
monthly$month_name <- factor(month.name[monthly$month], levels = month.name)

bb <- st_bbox(patches)
asp <- unname((bb["ymax"] - bb["ymin"]) / (bb["xmax"] - bb["xmin"]))

# country borders as lines: crop in longitude-latitude to a box around the grid, project,
# then clip to the box
margin <- 300e3
box <- st_as_sfc(st_bbox(bb + c(-1, -1, 1, 1) * margin, crs = st_crs(patches)))
box_ll <- st_bbox(st_transform(st_segmentize(box, 50e3), 4326))
world <- geodata::world(resolution = 5, level = 0, path = "~/build")
world <- terra::crop(world, terra::ext(box_ll[c("xmin", "xmax", "ymin", "ymax")]))
borders <- st_as_sf(world)
borders <- st_transform(st_make_valid(borders), st_crs(patches))
borders <- st_cast(st_boundary(st_geometry(borders)), "MULTILINESTRING")
borders <- suppressWarnings(st_intersection(st_make_valid(borders), box))

# ------------------------------------------------------------------ helpers

# a long table of one quantity for each s_J: columns patch, month_name, s_J, value
by_sJ <- function(quantity, data = monthly, s_J = s_J_values) {
  do.call(rbind, lapply(s_J, function(s) {
    data.frame(patch = data$patch, month = data$month, month_name = data$month_name,
               s_J = sJ_lab(s), value = data[[paste0(quantity, "_sJ", s)]])
  }))
}

with_geometry <- function(d) {
  d <- merge(patches, d, by = "patch")
  if ("s_J" %in% names(d)) d$s_J <- factor(d$s_J, levels = sJ_lab(s_J_values))
  d
}

log_breaks <- function(limits) {
  b <- scales::breaks_log(n = 7)(limits)
  b[b >= limits[1] * 0.999 & b <= limits[2] * 1.001]
}
num_label <- function(x) prettyNum(signif(x, 2), drop0trailing = TRUE)

# sequential scale over the values' range, or over given limits with values outside them
# drawn in the end colours; log = TRUE draws it on a log10 scale
scale_seq <- function(values, name, log = FALSE, limits = range(values)) {
  if (log) {
    scale_fill_gradientn(name = name, colours = ramp, limits = limits, transform = "log10",
                         breaks = log_breaks(limits), labels = num_label)
  } else {
    scale_fill_gradientn(name = name, colours = ramp, limits = limits, oob = scales::squish,
                         breaks = scales::breaks_extended(n = 6), labels = num_label)
  }
}

# diverging scale on log10, symmetric around the threshold 1 so that a colour stands for
# the same fold change on either side
scale_div_log <- function(values, name) {
  m <- max(abs(log10(range(values))))
  limits <- 10^c(-m, m)
  scale_fill_gradientn(name = name, colours = diverging, values = seq(0, 1, length.out = 9),
                       limits = limits, transform = "log10", breaks = log_breaks(limits),
                       labels = num_label)
}

# diverging scale on a linear scale whose two arms are scaled separately, with the grey
# exactly at the threshold
scale_div_split <- function(values, name, threshold = 0) {
  limits <- range(values, threshold)
  z <- (threshold - limits[1]) / diff(limits)
  pos <- c(seq(0, z, length.out = 5)[1:4], z, seq(z, 1, length.out = 5)[2:5])
  scale_fill_gradientn(name = name, colours = diverging, values = pos, limits = limits,
                       breaks = sort(unique(c(ceiling(limits[1]), threshold,
                                              scales::breaks_extended(n = 6)(limits)))),
                       labels = num_label)
}

map_theme <- theme_void(base_size = 10) +
  theme(plot.background = element_rect(fill = "#ffffff", colour = NA),
        plot.title = element_text(colour = ink, face = "bold", size = 13,
                                  margin = margin(b = 4)),
        plot.subtitle = element_text(colour = ink2, size = 9.5, lineheight = 1.15,
                                     margin = margin(b = 8)),
        plot.title.position = "plot",
        strip.text = element_text(colour = ink, size = 10, hjust = 0,
                                  margin = margin(b = 2, t = 2)),
        panel.spacing.x = unit(0.12, "in"), panel.spacing.y = unit(0.08, "in"),
        legend.position = "bottom",
        legend.title = element_text(colour = ink2, size = 9),
        legend.title.position = "top",
        legend.text = element_text(colour = ink2, size = 8.5),
        legend.key.width = unit(1.1, "in"), legend.key.height = unit(0.13, "in"),
        legend.margin = margin(t = 2),
        plot.margin = margin(12, 14, 8, 14))

# one map figure: patch fills, then the country borders as hairlines on top
map_figure <- function(d, fill_scale, facet, title, subtitle, outline = NULL,
                       outline_label = NULL) {
  p <- ggplot(d) +
    geom_sf(aes(fill = value), colour = "#ffffff", linewidth = 0.05) +
    fill_scale +
    geom_sf(data = borders, colour = border_col, linewidth = 0.2, inherit.aes = FALSE)
  if (!is.null(outline)) {
    p <- p +
      geom_sf(data = outline, aes(colour = outline_label), fill = NA, linewidth = 0.4,
              inherit.aes = FALSE) +
      scale_colour_manual(name = NULL, values = ink,
                          guide = guide_legend(override.aes = list(fill = "#ffffff"),
                                               theme = theme(legend.key.width = unit(0.22, "in"),
                                                             legend.key.height = unit(0.16, "in"))))
  }
  p + facet +
    coord_sf(xlim = bb[c("xmin", "xmax")], ylim = bb[c("ymin", "ymax")], expand = FALSE,
             datum = NA) +
    labs(title = title, subtitle = subtitle) +
    map_theme
}

save_figure <- function(p, file, n_col, n_row, width = 12) {
  # panel width from the figure width, panel height from the grid's aspect, plus room for
  # the strips, the title block (one line per subtitle line) and the legend
  panel_w <- (width - 0.4 - 0.12 * (n_col - 1)) / n_col
  subtitle_lines <- length(strsplit(p$labels$subtitle, "\n", fixed = TRUE)[[1]])
  height <- n_row * (panel_w * asp + 0.25) + 0.08 * (n_row - 1) + 1.4 + 0.18 * subtitle_lines
  ragg::agg_png(file.path(out_dir, file), width = width, height = height, units = "in",
                res = 300, background = "#ffffff")
  print(p)
  invisible(dev.off())
}

monthly_facet <- facet_wrap(~ month_name, ncol = 4)

# a 12-month figure of one column of the monthly table
monthly_figure <- function(d, fill_scale, title, subtitle, file) {
  save_figure(map_figure(with_geometry(d), fill_scale, monthly_facet, title, subtitle),
              file, n_col = 4, n_row = 3)
}

# ------------------------------------------------------------------ 1. air temperature

temp_name <- "Air temperature (\u00b0C)"
# The colour scale starts at 0 C so that the differences across Africa show: the few
# patch-months below 0 C, in the mountains of Central Asia, would otherwise take up a third
# of the scale. They are drawn in the lightest colour.
temp_limits <- c(0, max(monthly$T_mean))
below_zero <- function(values) {
  sprintf("Colour scale starts at 0 \u00b0C so that differences across Africa show: %d of %d %s below 0 \u00b0C (Central Asian mountains) take the lightest colour.",
          sum(values < 0), length(values), if (length(values) > 3000) "patch-months" else "patch values")
}
t_annual <- rbind(
  data.frame(patch = annual$patch, panel = "Annual mean", value = annual$T_annual_mean),
  data.frame(patch = annual$patch, panel = "Coldest month", value = annual$T_coldest_month),
  data.frame(patch = annual$patch, panel = "Warmest month", value = annual$T_warmest_month))
t_annual$panel <- factor(t_annual$panel, levels = unique(t_annual$panel))
save_figure(
  map_figure(with_geometry(t_annual), scale_seq(t_annual$value, temp_name, limits = temp_limits),
             facet_wrap(~ panel, nrow = 1),
             "Air temperature: annual mean, coldest month and warmest month",
             paste0(source_note, ". The patch's monthly mean air temperature, unclamped; ",
                    "the annual mean is the mean of the 12 months.\n",
                    below_zero(t_annual$value))),
  "temperature_annual.png", n_col = 3, n_row = 1)

monthly_figure(data.frame(patch = monthly$patch, month_name = monthly$month_name,
                          value = monthly$T_mean),
               scale_seq(monthly$T_mean, temp_name, limits = temp_limits),
               "Monthly mean air temperature",
               paste0(source_note, ". (tmax + tmin) / 2, unclamped.\n",
                      below_zero(monthly$T_mean)),
               "temperature_monthly.png")

# ------------------------------------------------------------------ 2. compute-once quantities

one_column <- function(column) {
  data.frame(patch = monthly$patch, month_name = monthly$month_name, value = monthly[[column]])
}

monthly_figure(one_column("f_1"), scale_seq(monthly$f_1, "f\u2081 (log10 scale)", log = TRUE),
               "Monthly effective growth at s_J = 1, f\u2081: adults at the next census per mated female",
               paste0("s_J = 1. ", source_note, ". ", clamp_note, "."),
               "f1_monthly.png")
monthly_figure(one_column("g"), scale_seq(monthly$g, "g (generations per month)"),
               "Biological generations per month, g",
               paste0(source_note, "; ", open_note, ". ", clamp_note, "."),
               "g_monthly.png")
monthly_figure(one_column("R_1"), scale_seq(monthly$R_1, "R\u2081 (log10 scale)", log = TRUE),
               "Net reproductive number per generation at s_J = 1, R\u2081",
               paste0("s_J = 1. ", source_note, "; ", open_note, ". ", clamp_note, "."),
               "R1_monthly.png")
monthly_figure(one_column("p1"), scale_seq(monthly$p1, "p\u2081"),
               "Probability that a female survives to lay her first batch, p\u2081",
               paste0(source_note, "; ", open_note, ". ", clamp_note, "."),
               "p1_monthly.png")
monthly_figure(one_column("theta"), scale_seq(monthly$theta, "\u03b8"),
               "Negative-binomial size of the growth draw, \u03b8",
               paste0(source_note, "; ", open_note, ". ", clamp_note, "."),
               "theta_monthly.png")

# ------------------------------------------------------------------ 3. lambda, f at mean T, R by s_J

lambda_all <- by_sJ("lambda")
f_at_T_all <- by_sJ("f_at_T")
R_all <- by_sJ("R")
same_limits <- "Same colour limits for s_J = 0.2, 0.5 and 1"

for (s in s_J_values) {
  monthly_figure(subset(lambda_all, s_J == sJ_lab(s)),
                 scale_seq(lambda_all$value, "\u03bb (log10 scale)", log = TRUE),
                 "Patch effective growth \u03bb: the area-weighted mean of pixel f",
                 paste0(sJ_lab(s), ". ", source_note, ".\n", clamp_note, ". ", same_limits, "."),
                 sprintf("lambda_sJ%s_monthly.png", s))
  monthly_figure(subset(f_at_T_all, s_J == sJ_lab(s)),
                 scale_seq(f_at_T_all$value, "f at the patch's mean temperature (log10 scale)",
                           log = TRUE),
                 "Effective growth f at the patch's mean temperature",
                 paste0(sJ_lab(s), ". TerraClimate ", year, ", 250 km patches; f evaluated at ",
                        "the patch's area-weighted mean temperature.\n", clamp_note, ". ",
                        same_limits, "."),
                 sprintf("f_at_T_sJ%s_monthly.png", s))
  monthly_figure(subset(R_all, s_J == sJ_lab(s)),
                 scale_div_log(R_all$value, "R (log10 scale; grey at R = 1, blue below, red above)"),
                 "Net reproductive number per generation, R = s_J R\u2081",
                 paste0(sJ_lab(s), ". ", source_note, "; ", open_note, ".\n", clamp_note, ". ",
                        same_limits, "."),
                 sprintf("R_sJ%s_monthly.png", s))
}

# the effect of averaging f over a patch, in January and July
ratio <- lambda_all
ratio$value <- lambda_all$value / f_at_T_all$value
ratio <- subset(ratio, month %in% c(1, 7))
ratio$panel <- paste0(ratio$month_name, ", ", ratio$s_J)
ratio$panel <- factor(ratio$panel, levels = unique(ratio$panel[order(ratio$month)]))
save_figure(
  map_figure(with_geometry(ratio),
             scale_div_log(ratio$value, "\u03bb / f at the patch's mean temperature (log10 scale; grey at 1)"),
             facet_wrap(~ panel, ncol = 3),
             "Effect of averaging f over a patch: \u03bb / f at the patch's mean temperature",
             paste0("Above 1 (red): the patch's mean of pixel f is larger than f at its mean ",
                    "temperature. ", source_note, ".\n", clamp_note, ". Rows: January and July; ",
                    "columns: s_J = 0.2, 0.5 and 1.")),
  "lambda_over_f_at_T.png", n_col = 3, n_row = 2)

# ------------------------------------------------------------------ 4. persistence

# the file names start with "persistence_": "Lambda_..." and "lambda_..." would be the
# same file on a case-insensitive file system (the default on macOS)
Lambda_all <- by_sJ("Lambda")
for (s in s_J_values) {
  monthly_figure(subset(Lambda_all, s_J == sJ_lab(s)),
                 scale_div_log(Lambda_all$value,
                               "\u039b (log10 scale; grey at \u039b = 1, blue: declines, red: grows)"),
                 "Monthly growth factor \u039b = 0.5 \u03bb: the population grows in a month where \u039b > 1",
                 paste0(sJ_lab(s), ". ", source_note, ".\n", clamp_note, ". ", same_limits, "."),
                 sprintf("persistence_Lambda_sJ%s_monthly.png", s))
}

growth <- by_sJ("log10_annual_growth", data = transform(annual, month = NA, month_name = NA))
growth <- with_geometry(growth)
no_persist <- "Cannot hold a population over the year (annual growth < 0)"
fails <- subset(growth, value < 0)
save_figure(
  map_figure(growth,
             scale_div_split(growth$value, "log10 of the year's growth (grey at 0)"),
             facet_wrap(~ s_J, nrow = 1),
             "Persistence over the year: log10 of the product of the 12 monthly \u039b",
             paste0("Above 0 (red): the patch can hold a population over the year. ", source_note,
                    ". ", clamp_note, ".\nThe blue and red arms of the colour scale span ",
                    "different ranges, so the grey sits at 0."),
             outline = fails, outline_label = no_persist) +
    theme(legend.box = "horizontal"),
  "persistence_annual.png", n_col = 3, n_row = 1)

months <- by_sJ("months_growing", data = transform(annual, month = NA, month_name = NA))
months$value <- cut(months$value, breaks = c(-0.5, 0.5, 6.5, 9.5, 11.5, 12.5),
                    labels = c("0", "1\u20136", "7\u20139", "10\u201311", "12"))
save_figure(
  map_figure(with_geometry(months),
             scale_fill_manual(name = "Months with \u039b > 1", values = ordinal, drop = FALSE,
                               guide = guide_legend(nrow = 1,
                                                    theme = theme(legend.key.width = unit(0.4, "in"),
                                                                  legend.key.height = unit(0.16, "in")))),
             facet_wrap(~ s_J, nrow = 1),
             "Months of the year in which the population grows (\u039b > 1)",
             paste0(source_note, ". ", clamp_note, ". Months grouped into five classes.")),
  "months_growing.png", n_col = 3, n_row = 1)
