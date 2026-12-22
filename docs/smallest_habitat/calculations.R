# The calculations behind the smallest habitat: V_min = 1,000 m3 of built volume
# per pixel, holding C_min = 30 adults. They are explained in smallest_habitat.md.
#
#   A. larvae and pupae per adult, to turn a larval survey into adults
#   B. can a lone female replace herself in a pixel with room for C adults?
#   C. how long does a pixel with room for C adults last on its own, and how many adults
#      make a population that sustains itself?
#   D. how many pixels and found sites does V_min keep?
#   E. how far does the mosquito spread, for different C_min and zeta?
#
# Run from the project root: Rscript docs/smallest_habitat/calculations.R
# It takes about a minute on four cores. The first run also builds the built volume
# of every pixel. It needs the pixels (R/equal_area_pixels.R), the growth lookup
# (R/run_reference.R), the GHSL layer and the WHO file. D and E use the habitat
# definition under discussion, which the simulator does not have yet.

for (f in c("pixel_functions.R", "detection_records.R", "effective_growth_functions.R",
            "growth_simulation_functions.R", "dispersal_functions.R", "placeholder_inputs.R",
            "landscape_functions.R", "simulator_functions.R")) {
  source(file.path("R/functions", f))
}

sigma <- 0.5          # share of offspring that are male
S <- exp(-1.18)       # field survival per egg-laying cycle (README, Eq 2)
V_min <- 1e3          # built volume of the smallest habitat, m3 per pixel
C_tried <- c(8, 15, 30, 60)   # adults that the smallest habitat holds
cores <- 4


# A. Larvae and pupae per adult --------------------------------------------------

# In a settled population each female is replaced by one daughter. Larvae and pupae
# alive at one moment, per adult alive at that moment, depend on when the crowding
# deaths happen: on hatching, evenly through development, or just before emergence.
# Every egg is taken to hatch, so these ratios are on the high side.
#   temperature: degrees C;  inputs: from load_life_table_inputs()
# Returns one row: the ratios, and adults emerging per generation per adult alive.
larvae_per_adult <- function(temperature, inputs) {
  k <- 0:60
  a_k <- a1_days(temperature, inputs) + k * tau_days(temperature)      # age at batch k
  omega_k <- S^(k + 1) * background_survival(a_k, temperature, inputs) # Eq 2
  eggs <- batch_size(temperature, inputs) * sum(omega_k)               # per emerged female
  D_J <- 1 / inputs$mdr(temperature)                                   # days, first instar to adult
  D_E <- 0.19 * D_J                                                    # days, egg stage

  age <- seq(0, 150, by = 0.1)
  adult_days <- 0.1 * sum(approx(c(0, a_k), c(1, omega_k), age, rule = 2)$y)

  survive <- 2 / eggs                      # she leaves one daughter and one son
  death_rate <- -log(survive) / D_J        # per day, if deaths are spread evenly
  T_g <- D_E + D_J + sum(omega_k * a_k) / sum(omega_k)                 # Eq 5, at R = 1

  data.frame(temperature,
             die_early = 2 * D_J / (2 * adult_days),
             die_evenly = eggs * (1 - survive) / death_rate / (2 * adult_days),
             die_late = eggs * D_J / (2 * adult_days),
             emerging_per_generation = T_g / adult_days)
}

cat("A. Larvae and pupae alive per adult alive, in a settled population\n")
ratios <- do.call(rbind, lapply(c(22, 25, 28), larvae_per_adult, load_life_table_inputs()))
print(ratios, digits = 2, row.names = FALSE)

# Kebri Dehar (doi:10.1186/s12936-025-05589-y): 13,635 An. stephensi larvae in four
# monthly surveys of a cohort of 100 houses
larvae_per_house <- 13635 / (4 * 100)
houses <- V_min / 150                      # 150 m3 a house is an assumption, not a source
at_25 <- ratios[ratios$temperature == 25, ]
alive <- larvae_per_house * houses / c(at_25$die_late, at_25$die_evenly)
cat(sprintf("Kebri Dehar: %.0f larvae a house a survey; %.1f houses\n", larvae_per_house, houses))
cat(sprintf("  adults alive at one moment: %.0f to %.0f; emerging in a generation: %.0f to %.0f\n",
            alive[1], alive[2], alive[1] * at_25$emerging_per_generation,
            alive[2] * at_25$emerging_per_generation))


# B. A lone female, and C. a pixel on its own --------------------------------------

lookup <- readRDS("output/tabular/effective_growth_lookup.RDS")

# One month's growth inputs at a constant temperature.
month_at <- function(temperature, s_J) {
  e <- effective_growth_month(temperature, 30.4, lookup)
  lambda <- effective_growth_at(e$f_1, e$g, s_J)
  list(lambda = lambda, Lambda = (1 - sigma) * lambda, g = e$g, p_1 = e$p1, theta = e$theta)
}

# One month in n separate pixels, each with room for C adults, without dispersal.
month_alone <- function(F, M, x, C) {
  alpha <- month_density_factor(x$Lambda, x$g) / C                     # Eq 16, C = L / kappa
  simulate_month(F, M, x$lambda, x$p_1, x$theta, alpha, sigma)
}

cat("\nB. Mean daughters after a month, for one mated female alone (200,000 draws)\n")
set.seed(1)
C_lone <- c(4, 8, 12, 15, 20, 30, 60)
for (temperature in c(20, 25, 30)) for (s_J in c(0.2, 0.3)) {
  x <- month_at(temperature, s_J)
  daughters <- sapply(C_lone, function(C) {
    mean(month_alone(rep(1, 2e5), rep(1, 2e5), x, C)$F)
  })
  cat(sprintf("  %d C, s_J %.1f: %s\n", temperature, s_J,
              paste(sprintf("%d: %.2f", C_lone, daughters), collapse = "  ")))
}

# How long a full pixel lasts on its own at a constant 25 C: the share of 5,000 pixels
# still occupied after 2, 5, 10 and 20 years, and the mean adults in those left at 5.
#   C: room for adults;  s_J: juvenile field survival factor
#   step: "month", as in the model, or "generation", the same life table stepped once
#         per generation. The monthly step leaves out the chance in the later
#         generations of a month (README, "Growth"), so it dies out slightly too rarely.
#         The generation step draws every generation, but all in step with each other,
#         which exaggerates chance. The truth should lie between the two.
last_alone <- function(C, s_J, step) {
  set.seed(C)
  x <- month_at(25, s_J)
  steps <- 12 * c(2, 5, 10, 20)
  if (step == "generation") {
    steps <- round(steps * x$g)
    x$Lambda <- x$Lambda^(1 / x$g)                                     # R, Eq 6a
    x$lambda <- x$Lambda / (1 - sigma)
    x$g <- 1
  }
  F <- M <- rep(round(C / 2), 5e3)
  occupied <- numeric(4)
  adults <- NA
  for (t in seq_len(max(steps))) {
    s <- month_alone(F, M, x, C)
    F <- s$F
    M <- s$M
    occupied[steps == t] <- mean(F > 0)
    if (t == steps[2]) adults <- mean((F + M)[F > 0])
  }
  data.frame(step, s_J, C, year_2 = occupied[1], year_5 = occupied[2],
             year_10 = occupied[3], year_20 = occupied[4], adults)
}

rooms <- c(8, 15, 30, 40, 50, 60, 70, 80, 90, 100, 120, 150, 200, 300, 450)
runs <- expand.grid(C = rooms, s_J = c(0.1, 0.2, 0.3, 1), step = c("month", "generation"),
                    stringsAsFactors = FALSE)
alone <- do.call(rbind, parallel::mcmapply(last_alone, runs$C, runs$s_J, runs$step,
                                           SIMPLIFY = FALSE, mc.cores = cores,
                                           mc.preschedule = FALSE))

cat("\nC. A full pixel on its own at 25 C: share still occupied, s_J 0.3, monthly step\n")
print(alone[alone$step == "month" & alone$s_J == 0.3 & alone$C %in% C_tried,
            c("C", "year_2", "year_5", "year_10", "year_20", "adults")],
      digits = 2, row.names = FALSE)

cat("   The least room, and mean adults present, for 95% to last 5, 10 and 20 years\n")
for (d in split(alone, list(alone$s_J, alone$step))) {
  room <- sapply(d[c("year_5", "year_10", "year_20")], function(occupied) {
    above <- which(occupied >= 0.95)[1]
    approx(occupied[above - 1:0], d$C[above - 1:0], 0.95)$y
  })
  cat(sprintf("  %-10s s_J %.1f: room for %s; adults present %s\n", d$step[1], d$s_J[1],
              paste(round(room), collapse = " / "),
              paste(round(approx(d$C, d$adults, room)$y), collapse = " / ")))
}


# D. What V_min keeps ---------------------------------------------------------------

pixels <- readRDS("output/tabular/pixels.RDS")
volume_path <- "output/tabular/pixel_built_volume.RDS"

# Built volume of each pixel, m3: GHSL's 30 arc second cells, shared among the pixels
# they overlap so that the total is conserved.
if (!file.exists(volume_path)) {
  template <- terra::rast("output/rasters/climate/pixel_tmean_2025.tif")[[1]]
  ghsl <- terra::rast("data/GHSL/GHS_BUILT_V_E2020_GLOBE_R2023A_4326_30ss_V1_0.tif")
  ghsl <- terra::crop(ghsl, terra::ext(-26.5, 58.5, -36, 39))
  built <- terra::project(ghsl, template, method = "sum")
  V <- terra::values(built, mat = FALSE)[pixels$cell]
  V[is.na(V)] <- 0
  saveRDS(V, volume_path)
}
V <- readRDS(volume_path)

searches <- read_searches()
searches$V <- V[find_pixel(searches, pixels)]
place <- paste(searches$x, searches$y)
sites <- data.frame(V = searches$V[!duplicated(place)],
                    found = as.logical(tapply(searches$found, place, max)[unique(place)]))

cat("\nD. Pixels kept, and searched sites lost, by smallest built volume\n")
for (v in c(1e3, 3e3, 1e4, 3e4, 1e5)) {
  cat(sprintf("  %6.0f m3: %2.0f%% of pixels; found sites lost %2d of %d; sites never found lost %2d of %d\n",
              v, 100 * mean(V >= v), sum(sites$V[sites$found] < v), sum(sites$found),
              sum(sites$V[!sites$found] < v), sum(!sites$found)))
}
cat(sprintf("  lowest found site: %.0f m3; most built-up pixel: %.3g m3\n",
            min(sites$V[sites$found]), max(V)))
kept <- V[V >= V_min]
for (zeta in c(0, 0.3, 0.6, 1)) {
  C <- 30 * (kept / V_min)^zeta
  cat(sprintf("  C_min 30, zeta %.1f: middle pixel holds %.0f adults, the fullest %.3g\n",
              zeta, median(C), max(C)))
}


# E. Spread on real built volume ------------------------------------------------------

# Djibouti, Eritrea and Ethiopia; creep only, no jumps; 50 females and 50 males in the
# port pixel in January; five years of the placeholder climate; s_J 0.3.
landscape <- get_landscape(pixel_km, c("DJI", "ERI", "ETH"), "ethiopia", placeholder_inputs())
v <- V[match(landscape$pixel_id, pixels$cell)]
habitat <- v >= V_min
n <- length(v)
growth <- landscape$growth[[1]]
f <- effective_growth_at(growth$f_1, growth$g, 0.3)

# Creep in which a female heading into a pixel with no habitat, or into the sea,
# stays in her own pixel ("stays").
creep_and_stay <- function(F, xi_table, g) {
  home <- rep.int(which(F > 0), F[F > 0])
  sd_cells <- approx(xi_table$g, xi_table$sd_cells, g[home])$y
  to <- cell_at(home, round(rnorm(length(home)) * sd_cells),
                round(rnorm(length(home)) * sd_cells), landscape)
  refused <- is.na(to) | !habitat[to]
  to[refused] <- home[refused]
  tabulate(to, n)
}

# One run. Returns the share of habitat pixels occupied after 3 and 5 years, in %.
spread <- function(run) {
  set.seed(run$seed)
  C <- ifelse(habitat, run$C_min * (v / V_min)^run$zeta, 0)
  xi_table <- creep_table(run$xi, pixel_km, range(growth$g))
  F <- M <- numeric(n)
  F[landscape$intro_cell] <- M[landscape$intro_cell] <- 50
  occupied <- c(0, 0)
  for (t in 1:60) {
    m <- (t - 1) %% 12 + 1
    r <- growth$row[, m]
    lambda <- f[r, m]
    g <- growth$g[r, m]
    alpha <- ifelse(habitat, month_density_factor((1 - sigma) * lambda, g) / C, 0)
    s <- simulate_month(F, M, lambda, growth$p1[r, m], growth$theta[r, m], alpha, sigma,
                        function(x) creep_and_stay(x, xi_table, g))
    F <- s$F
    M <- s$M
    if (t %in% c(36, 60)) occupied[t / 24 - 0.5] <- 100 * mean((F + M > 0)[habitat])
    if (!any(F > 0)) break
  }
  data.frame(run[c("xi", "zeta", "C_min")], middle_pixel = median(C[habitat]),
             year_3 = occupied[1], year_5 = occupied[2])
}

runs <- rbind(expand.grid(C_min = C_tried, zeta = c(0.3, 0.6), xi = 10, seed = 1:2),
              expand.grid(C_min = c(15, 30, 60), zeta = 0.3, xi = 3, seed = 1:2))
out <- parallel::mclapply(split(runs, seq_len(nrow(runs))), spread,
                          mc.cores = cores, mc.preschedule = FALSE)
failed <- !vapply(out, is.data.frame, logical(1))
if (any(failed)) stop(sum(failed), " of ", length(out), " runs failed")

cat(sprintf("\nE. Share of habitat pixels occupied, %%; mean of 2 runs; %.0f%% of %d pixels are habitat\n",
            100 * mean(habitat), n))
print(aggregate(. ~ C_min + zeta + xi, do.call(rbind, out), mean), digits = 2, row.names = FALSE)
