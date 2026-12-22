# The calculations behind the prior for zeta, Normal(0.8, 0.3) cut off at zero. They are
# explained in smallest_habitat.md. Sections A to E are in calculations.R.
#
#   F. the zeta that published surveys imply
#   G. what the prior allows
#   H. what zeta does to the spread
#   I. can recorded searches recover zeta? On simulated outcomes only
#   J. straight edges in the built-volume layer
#
# Run from the project root: Rscript docs/smallest_habitat/zeta_prior.R
# It takes about a minute and a half on four cores, and needs what calculations.R needs, plus
# output/tabular/pixel_built_volume.RDS, which calculations.R writes.

for (f in c("pixel_functions.R", "detection_records.R", "effective_growth_functions.R",
            "growth_simulation_functions.R", "dispersal_functions.R", "placeholder_inputs.R",
            "landscape_functions.R", "simulator_functions.R")) {
  source(file.path("R/functions", f))
}

sigma <- 0.5        # share of offspring that are male
V_min <- 1e3        # built volume of the smallest habitat, m3 per pixel
C_min <- 30         # adults that the smallest habitat holds
house <- 150        # built volume of a house, m3: an assumption, not a source
prior_mean <- 0.8
prior_sd <- 0.3
cores <- 4

pixels <- readRDS("output/tabular/pixels.RDS")
V <- readRDS("output/tabular/pixel_built_volume.RDS")       # m3 per pixel

# Room for adults in a pixel with built volume V.
room <- function(V, zeta) ifelse(V >= V_min, C_min * (V / V_min)^zeta, 0)


# F. The zeta that surveys imply -----------------------------------------------------

# Kebri Dehar: 34 larvae a house a survey. The larvae per adult alive (52 if crowding
# deaths come late, 16 if they are spread evenly) and the 4.5 adults emerging per adult
# alive are from section A of calculations.R, at 25 C.
V_kebri_dehar <- V[find_pixel(data.frame(x = 44.28, y = 6.74), pixels)]
per_house <- 13635 / (4 * 100) / c(late = 52, evenly = 16) * 4.5
zeta_at <- function(adults) log(adults / C_min) / log(V_kebri_dehar / V_min)
houses <- V_kebri_dehar / house

cat(sprintf("F. Kebri Dehar: %.3g m3, %.0f houses; %.1f to %.1f adults a house a generation\n",
            V_kebri_dehar, houses, per_house[1], per_house[2]))
readings <- list("the 100 houses hold all the mosquitoes" = 100 * per_house,
                 "a tenth of houses are like them" = 0.1 * houses * per_house,
                 "all houses are like them" = houses * per_house,
                 "all are, and dips caught a tenth" = 10 * houses * per_house)
for (reading in names(readings)) {
  cat(sprintf("  %-40s zeta %.2f to %.2f\n", reading, zeta_at(readings[[reading]])[1],
              zeta_at(readings[[reading]])[2]))
}

cat("  A village house or person has r times as many as one in town: zeta, if the town has\n")
cat("  10, 100 or 1,000 times the built volume\n")
for (r in c(1.5, 1.7, 2.3, 2.9, 3.3)) {
  cat(sprintf("  r = %.1f: %s\n", r,
              paste(sprintf("%.2f", 1 - log(r) / log(c(10, 100, 1000))), collapse = "  ")))
}


# G. What the prior allows -----------------------------------------------------------

below_zero <- function(sd) pnorm(0, prior_mean, sd)
prior_quantile <- function(p, sd) qnorm(below_zero(sd) + p * (1 - below_zero(sd)), prior_mean, sd)
prior_above <- function(z, sd) pnorm(z, prior_mean, sd, lower.tail = FALSE) / (1 - below_zero(sd))

cat("\nG. The prior, cut off at zero\n")
for (sd in c(0.2, 0.3, 0.4)) {
  cat(sprintf("  SD %.1f: 95%% between %.2f and %.2f; above 1: %.0f%%; cut off below zero: %.1f%%\n",
              sd, prior_quantile(0.025, sd), prior_quantile(0.975, sd),
              100 * prior_above(1, sd), 100 * below_zero(sd)))
}
habitat_V <- V[V >= V_min]
cat("  Room for adults:\n")
for (zeta in c(prior_quantile(0.025, prior_sd), 0.4, 0.8, 1, 1.2, prior_quantile(0.975, prior_sd))) {
  cat(sprintf("  zeta %.2f: middle habitat pixel %.0f; fullest pixel %.3g; Africa %.3g million\n",
              zeta, room(median(habitat_V), zeta), room(max(V), zeta),
              sum(room(habitat_V, zeta)) / 1e6))
}


# H. What zeta does to the spread ----------------------------------------------------

# Djibouti, Eritrea and Ethiopia; creep only; 50 females and 50 males in the port pixel in
# January; three years of the placeholder climate; s_J 0.3. Pixels with no habitat are
# taken off the lattice, as the sea is, so a female heading for one stays where she is.
landscape <- get_landscape(pixel_km, c("DJI", "ERI", "ETH"), "ethiopia", placeholder_inputs())
v <- V[match(landscape$pixel_id, pixels$cell)]
habitat <- v >= V_min
on_land <- !is.na(landscape$lattice)
landscape$lattice[on_land] <- ifelse(habitat[landscape$lattice[on_land]],
                                     landscape$lattice[on_land], NA)
growth <- landscape$growth[[1]]
f <- effective_growth_at(growth$f_1, growth$g, 0.3)

# One run. Returns the share of habitat pixels occupied after three years, in %, and the
# adults then, in millions.
spread <- function(run) {
  set.seed(run$seed)
  C <- room(v, run$zeta)
  xi_table <- creep_table(run$xi, pixel_km, range(growth$g))
  F <- M <- numeric(length(v))
  F[landscape$intro_cell] <- M[landscape$intro_cell] <- 50
  for (t in 1:36) {
    m <- (t - 1) %% 12 + 1
    r <- growth$row[, m]
    lambda <- f[r, m]
    g <- growth$g[r, m]
    alpha <- ifelse(habitat, month_density_factor((1 - sigma) * lambda, g) / C, 0)   # Eq 16
    s <- simulate_month(F, M, lambda, growth$p1[r, m], growth$theta[r, m], alpha, sigma,
                        function(females) draw_creep(females, xi_table, g, landscape))
    F <- s$F
    M <- s$M
  }
  stopifnot(all((F + M)[!habitat] == 0))
  data.frame(run[c("xi", "zeta")], occupied = 100 * mean((F + M > 0)[habitat]),
             adults_million = sum(F + M) / 1e6)
}

runs <- expand.grid(zeta = c(1.2, 1, 0.8, 0.6, 0.4), xi = c(10, 3), seed = 1:4)
out <- parallel::mclapply(split(runs, seq_len(nrow(runs))), spread,
                          mc.cores = cores, mc.preschedule = FALSE)
failed <- !vapply(out, is.data.frame, logical(1))
if (any(failed)) stop(sum(failed), " of ", length(out), " runs failed")
cat("\nH. After three years: % of habitat pixels occupied, and adults; mean of 4 runs\n")
print(aggregate(cbind(occupied, adults_million) ~ zeta + xi, do.call(rbind, out), mean),
      digits = 2, row.names = FALSE)


# I. Can recorded searches recover zeta? ---------------------------------------------

# Simulated outcomes at the real search places and years. The real outcomes are dropped
# here: they are the data that zeta will be fitted to, so they must not shape its prior.
searches <- read_searches()
searches$found <- NULL
at <- find_pixel(searches, pixels)
searches$V <- V[at]

# To allow many thousands of draws, the full simulator is replaced by a shortcut:
#   - a settled pixel holds its long-run mean number of adults, by month;
#   - a front reaches a search site at a time set by its distance from the port, a start
#     year and a speed. Creep, jumps and chance are not simulated.

# Adults in a settled pixel, as a share of its room, averaged over the year: one row per
# search, one column per s_J. It repeats the mean of the monthly update until it settles.
s_J_grid <- seq(0.1, 1, by = 0.05)
tmean <- as.matrix(terra::rast("output/rasters/climate/pixel_tmean_2025.tif")[pixels$cell[at]])
lookup <- readRDS("output/tabular/effective_growth_lookup.RDS")
month_days <- c(31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31)
growth_at_sites <- lapply(1:12, function(m) effective_growth_month(tmean[, m], month_days[m], lookup))

settled_share <- function(s_J, years = 30) {
  F <- rep(0.5, nrow(searches))                      # females, as a share of room
  mean_adults <- 0
  for (y in seq_len(years)) for (m in 1:12) {
    e <- growth_at_sites[[m]]
    Lambda <- (1 - sigma) * effective_growth_at(e$f_1, e$g, s_J)       # Eq 18
    alpha <- month_density_factor(Lambda, e$g)                         # Eq 16, per unit of room
    if (y == years) mean_adults <- mean_adults + F / (1 - sigma) / 12
    J <- Lambda * F / (1 - sigma)                                      # Eq 15, mean
    F <- (1 - sigma) * J / (1 + alpha * J)                             # Eqs 16 and 17, mean
  }
  ifelse(mean_adults < 1e-6, 0, mean_adults)
}
share <- vapply(s_J_grid, settled_share, numeric(nrow(searches)))

port <- which(pixels$country == "DJI")
port <- port[which.max(V[port])]
distance_km <- sqrt((pixels$x[at] - pixels$x[port])^2 + (pixels$y[at] - pixels$y[port])^2) / 1e3

# n draws from the priors. rho is drawn on the logit scale (SD 1) around rho_middle, or
# is known if rho_sd is 0.
draw_priors <- function(n, zeta_sd, rho_middle, rho_sd) {
  data.frame(zeta = prior_quantile(runif(n), zeta_sd),
             rho = plogis(rnorm(n, qlogis(rho_middle), rho_sd)),
             s_J = runif(n, 0.1, 1),
             start = runif(n, 2000, 2012 + 8 / 12),              # year
             speed = exp(runif(n, log(20), log(2000))))          # km per year
}

# The chance that each search finds the mosquito: searches x draws.
search_probability <- function(draws) {
  column <- (draws$s_J - 0.1) / 0.05 + 1
  low <- pmin(floor(column), length(s_J_grid) - 1)
  between <- rep(column - low, each = nrow(searches))
  settled <- share[, low] * (1 - between) + share[, low + 1] * between
  A <- settled * outer(searches$V, draws$zeta, room)
  since <- outer(searches$year + 0.5, draws$start, "-")
  # reached at distance / speed years after the start, give or take a factor of e^0.5
  reached <- pnorm((log(pmax(since, 1e-3)) - log(outer(pmax(distance_km, 1), draws$speed, "/"))) / 0.5)
  p <- reached * (1 - exp(-rep(draws$rho, each = nrow(searches)) * A))   # Eq 21
  pmin(pmax(p, 1e-9), 1 - 1e-9)
}

# Draw outcomes for `datasets` sets of true values, and find zeta's posterior for each by
# weighting n_draws draws from the prior by their likelihood.
# Returns one row: the median posterior SD, its 10% and 90% points, the typical error of
# the posterior mean, the correlation of zeta with log rho in the posterior, and how many
# datasets were used. Those with fewer than 20 finds, or resting on fewer than 10
# effective draws, are left out.
recover_zeta <- function(case, n_draws = 1e5, datasets = 300) {
  set.seed(1)
  draw <- function(n) draw_priors(n, case$zeta_sd, case$rho_middle, case$rho_sd)
  truth <- draw(datasets)
  p_true <- search_probability(truth)
  found <- matrix(rbinom(length(p_true), 1, p_true), nrow(p_true))       # Eq 22

  draws <- draw(n_draws)
  log_likelihood <- do.call(cbind, lapply(split(seq_len(n_draws), ceiling(seq_len(n_draws) / 1e4)),
    function(k) {
      p <- search_probability(draws[k, ])
      # sum over searches of found log p + (1 - found) log(1 - p)
      crossprod(found, log(p) - log1p(-p)) + rep(colSums(log1p(-p)), each = datasets)
    }))
  weight <- exp(log_likelihood - apply(log_likelihood, 1, max))
  weight <- weight / rowSums(weight)
  mean_of <- function(x) drop(weight %*% x)

  zeta_mean <- mean_of(draws$zeta)
  zeta_sd <- sqrt(mean_of(draws$zeta^2) - zeta_mean^2)
  log_rho <- log(draws$rho)
  rho_sd <- sqrt(pmax(mean_of(log_rho^2) - mean_of(log_rho)^2, 0))
  correlation <- (mean_of(draws$zeta * log_rho) - zeta_mean * mean_of(log_rho)) / (zeta_sd * rho_sd)
  use <- colSums(found) >= 20 & 1 / rowSums(weight^2) > 10
  data.frame(rho = case$rho_middle, rho_known = case$rho_sd == 0, prior_sd = case$zeta_sd,
             posterior_sd = median(zeta_sd[use]),
             from = quantile(zeta_sd[use], 0.1), to = quantile(zeta_sd[use], 0.9),
             error = sqrt(mean((zeta_mean - truth$zeta)[use]^2)),
             with_rho = if (case$rho_sd > 0) median(correlation[use]) else NA, used = sum(use))
}

cases <- rbind(expand.grid(zeta_sd = c(0.2, 0.3, 0.4), rho_middle = c(1e-2, 1e-4), rho_sd = 1),
               expand.grid(zeta_sd = 0.3, rho_middle = c(1e-2, 1e-4), rho_sd = 0))
out <- parallel::mclapply(split(cases, seq_len(nrow(cases))), recover_zeta,
                          mc.cores = 3, mc.preschedule = FALSE)
failed <- !vapply(out, is.data.frame, logical(1))
if (any(failed)) stop(sum(failed), " of ", length(out), " cases failed")
cat(sprintf("\nI. zeta recovered from simulated outcomes of %d searches; 300 datasets a case\n",
            nrow(searches)))
print(do.call(rbind, out), digits = 2, row.names = FALSE)

settled <- share[, which.min(abs(s_J_grid - 0.3))] * room(searches$V, 0.8)
cat("  Searches in a settled place that succeed with probability above 0.95, zeta 0.8, s_J 0.3:\n")
for (rho in c(1e-2, 1e-3, 1e-4)) {
  cat(sprintf("  rho %g: %.0f%%\n", rho, 100 * mean(1 - exp(-rho * settled) > 0.95)))
}
cat(sprintf("  Mean adults / room at the sites, s_J 0.1: %.2f; s_J 1: %.2f\n",
            mean(share[, 1]), mean(share[, length(s_J_grid)])))


# J. Straight edges in the layer -----------------------------------------------------

terra::terraOptions(progress = 0)
ghsl <- terra::rast("data/GHSL/GHS_BUILT_V_E2020_GLOBE_R2023A_4326_30ss_V1_0.tif")
ghsl <- terra::crop(ghsl, terra::ext(-26, 58, -36, 38))
built <- terra::ifel(is.na(ghsl), 0, ghsl > 0)

# The clearest edge, at 14.62 N between 35.5 and 37.2 E.
near <- terra::crop(built, terra::ext(35.5, 37.2, 14.5, 14.75))
rows <- data.frame(latitude = terra::yFromRow(near, seq_len(nrow(near))),
                   with_buildings = rowMeans(as.matrix(near, wide = TRUE)))
cat("\nJ. Share of 1 km cells with any buildings, row by row, 35.5 to 37.2 E\n")
print(rows[abs(rows$latitude - 14.62) < 0.035, ], digits = 4, row.names = FALSE)
for (side in list(c(14.62, 14.80), c(14.44, 14.62))) {
  k <- pixels$lon > 35.5 & pixels$lon < 37.2 & pixels$lat > side[1] & pixels$lat < side[2]
  cat(sprintf("  %.2f to %.2f N: %.0f%% of %d pixels are habitat; mean %.0f m3\n",
              side[1], side[2], 100 * mean(V[k] >= V_min), sum(k), mean(V[k])))
}

# How common are they? In strips 1 degree wide, compare the share of cells with buildings
# in the 10 rows (9 km) above and below each row boundary. An edge is a change of more than
# 20 points, most of it in a single row. This only sees edges that run east to west, and
# some of those it finds are real, such as straight country borders.
strips <- as.matrix(terra::aggregate(built, c(1, 120), "mean"), wide = TRUE)
total <- rbind(0, apply(strips, 2, cumsum))
i <- 11:(nrow(strips) - 10)                                   # the row below the boundary
change <- (total[i + 10, ] - 2 * total[i, ] + total[i - 10, ]) / 10
one_row <- strips[i, ] - strips[i - 1, ]
is_edge <- abs(change) > 0.2 & sign(one_row) == sign(change) & abs(one_row) > 0.7 * abs(change)
hit <- which(is_edge, arr.ind = TRUE)
edges <- data.frame(lat = terra::ymax(built) - (i[hit[, 1]] - 1) * terra::res(built)[2],
                    lon = terra::xmin(built) + hit[, 2] - 0.5, change = change[is_edge])

# Keep strips whose nearest pixel is on the model's land, and count each edge once.
edges <- edges[!is.na(find_pixel(data.frame(x = edges$lon, y = edges$lat), pixels, max_km = 5)), ]
edges <- edges[order(edges$lon, edges$lat), ]
edges <- edges[c(TRUE, diff(edges$lon) != 0 | diff(edges$lat) > 0.05), ]
land_strips <- nrow(unique(data.frame(floor(pixels$lon), floor(pixels$lat))[V > 0, ]))
cat(sprintf("  %d edges in Africa, in %d squares of 1 degree with buildings\n",
            nrow(edges), land_strips))
mollweide_km <- terra::crds(terra::project(terra::vect(as.matrix(edges[c("lon", "lat")]),
                                                       crs = "EPSG:4326"), "ESRI:54009"))[, 2] / 1e3
edges$from_100_km_line <- abs(mollweide_km - 100 * round(mollweide_km / 100))
print(head(edges[order(-abs(edges$change)), ], 12), digits = 3, row.names = FALSE)
