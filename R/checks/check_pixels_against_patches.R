# Does the simulator behave the same with one patch per pixel as with larger patches (#34)?
# The README ("Space and time") gives two limits: how wide a patch may be, and how few
# mosquitoes it may hold. On pixels, the second one matters.
#
#   1. A mated female alone in a pixel: how many daughters does she leave after a month, by
#      how many adults the pixel has room for? Below 1, she cannot replace herself.
#   2. The same parameters on pixels and on 25 and 50 km patches: Djibouti, Eritrea and
#      Ethiopia, creep only, habitat the same everywhere, one introduction at Djibouti in
#      January 2018. The spread is measured on the same 50 km squares for every patch width.
#
# "Room for C adults" means C = L / kappa: what the patch would hold in constant conditions
# if growth were very fast (README Eqs 1a and 16). The script only reports.
#
# Output: output/pipeline/pixels_against_patches.csv, one row per run
# Run from the project root: Rscript R/checks/check_pixels_against_patches.R   (about 15 minutes)

for (file in c("pixel_functions.R", "detection_records.R", "effective_growth_functions.R",
               "growth_simulation_functions.R",
               "dispersal_functions.R", "placeholder_inputs.R", "landscape_functions.R",
               "simulator_functions.R")) {
  source(file.path("R/functions", file))
}

# ------------------------------------------------------------------ 1. a female alone

lookup <- readRDS("output/tabular/effective_growth_lookup.RDS")
sigma <- attr(lookup, "levers")$sigma
room <- c(2, 4, 8, 16, 32, 64, 128, 512)
draws <- 2e5
set.seed(34)
cat("1. Mean daughters after a month of a mated female alone, by the adults her pixel has room for\n")
cat(sprintf("   %-24s %s\n", "", paste(sprintf("%6d", room), collapse = "")))
for (temperature in c(20, 25, 30)) {
  for (s_J in c(0.2, 0.3, 1)) {
    e <- effective_growth_month(temperature, 365.25 / 12, lookup)
    lambda <- effective_growth_at(e$f_1, e$g, s_J)
    Lambda <- (1 - sigma) * lambda
    daughters <- vapply(room, function(C) {
      alpha <- month_density_factor(Lambda, e$g) / C                       # Eq 16
      mean(simulate_month(rep(1, draws), rep(1, draws), lambda, e$p1, e$theta, alpha, sigma)$F)
    }, numeric(1))
    cat(sprintf("   %d C, s_J %.1f, Lambda %3.0f: %s\n", temperature, s_J, Lambda,
                paste(sprintf("%6.2f", daughters), collapse = "")))
  }
}

# ------------------------------------------------------------------ 2. spread

n_runs <- 4
# every pixel is a smallest habitat, so C_min sets the room of them all
inputs <- placeholder_inputs()
inputs$built_volume <- function(pixels) rep(x_min, nrow(pixels))
widths <- c(50, 25, pixel_km)
landscapes <- lapply(widths, get_landscape, region = c("DJI", "ERI", "ETH"), name = "even",
                     inputs = inputs)
squares <- landscapes[[1]]                                   # the 50 km squares
square_of_cell <- lapply(landscapes, function(l) {
  squares$pixel_cell[match(l$pixel_id[!duplicated(l$pixel_cell)], squares$pixel_id)]
})

base <- c(s_J = 0.3, zeta = 0, xi = 10, eps_A = 0, intro_year = 2018, intro_females = 50,
          rho = 0.01, inputs$fixed_parameters())
# kappa of 3, 0.3, 0.1 and 0.03 km2 per adult (README Eq 1a)
room_tried <- pixel_km^2 / c(3, 0.3, 0.1, 0.03)
settings <- rbind(expand.grid(width = 1:3, xi = 10, C_min = room_tried),
                  expand.grid(width = 1:3, xi = c(5, 20), C_min = room_tried[3]))

cat(sprintf("2. 50 km squares reached, of %d, and adults: mean of %d runs\n", nrow(squares$cells), n_runs))
cat("   adults a pixel   xi   patch km    after 1   2   3 years   million adults in year 3   s a run\n")
results <- do.call(rbind, lapply(seq_len(nrow(settings)), function(i) {
  w <- settings$width[i]
  params <- replace(base, c("xi", "C_min"), c(settings$xi[i], settings$C_min[i]))
  runs <- parallel::mclapply(seq_len(n_runs), function(seed) {
    r <- simulate_detections(params, landscapes[[w]], seed, summary = TRUE)
    reached <- tapply(r$summary$arrival, square_of_cell[[w]],
                      function(v) if (all(is.na(v))) Inf else min(v, na.rm = TRUE))
    data.frame(run = seed, squares_1y = sum(reached < 2019), squares_2y = sum(reached < 2020),
               squares_3y = sum(reached < 2021),
               adults_3y = with(r$summary$annual, mean_adults[year == 2020]), seconds = sum(r$seconds))
  }, mc.cores = n_runs)
  out <- cbind(patch_km = signif(widths[w], 3), xi = settings$xi[i],
               room_per_pixel = settings$C_min[i], do.call(rbind, runs))
  cat(sprintf("   %14.0f %4d %10.2f %10.0f %3.0f %3.0f %21.2f %14.0f\n", out$room_per_pixel[1], out$xi[1],
              widths[w], mean(out$squares_1y), mean(out$squares_2y), mean(out$squares_3y),
              mean(out$adults_3y) / 1e6, mean(out$seconds)))
  out
}))
dir.create("output/pipeline", recursive = TRUE, showWarnings = FALSE)
# Parallel processes that end just then can interrupt the write in a synced folder, so try again
saved <- FALSE
for (attempt in 1:5) {
  saved <- tryCatch({
    write.csv(results, "output/pipeline/pixels_against_patches.csv", row.names = FALSE)
    TRUE
  }, error = function(e) {
    Sys.sleep(1)
    FALSE
  })
  if (saved) break
}
if (!saved) stop("could not save output/pipeline/pixels_against_patches.csv")
