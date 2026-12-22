# The simulator pipeline from end to end, on a small example (#32): parameter values
# in, simulated first-detection data out.
#
# THE OUTPUT IS NOT A RESULT. Several inputs are placeholders (R/functions/placeholder_inputs.R).
# The script prints them, and saves the list next to the output.
#
# Steps:
#   1. build the landscape: cells, climate, habitat, admin units, journeys, detection points;
#   2. simulate one data set, from one set of made-up parameter values, and map it;
#   3. draw parameter sets from the placeholder prior, run them all, and save parameters and
#      data for simulation-based inference.
#
# Inputs (local, gitignored):
#   output/tabular/coarse_grid_pixels.RDS (R/coarse_grid.R)
#   output/tabular/effective_growth_lookup.RDS (R/compute_effective_growth.R)
#   output/rasters/climate/terraclimate_v1.1_tmean_2025.tif (R/terraclimate_monthly_temperature.R)
#   data/MTM_INVASIVE_VECTOR_SPECIES_20230913.xlsx
#   country boundaries from geodata::world(path = "~/build") (cached), for the maps
# Outputs:
#   output/landscapes/: the landscape, kept for the next run
#   output/pipeline/example/: first_detection.RDS and .csv, in the format of the legacy
#     output/tabular/first_detection.RDS; the parameters; the placeholders
#   output/pipeline/batch_<region>_<cell width>km/: see run_batch()
#   output/figures/pipeline/example_<region>_<cell width>km.png
#
# Run from the project root: Rscript R/run_pipeline.R

for (file in c("effective_growth_functions.R", "growth_simulation_functions.R",
               "dispersal_functions.R", "placeholder_inputs.R", "landscape_functions.R",
               "simulator_functions.R", "batch_functions.R", "pipeline_map_functions.R")) {
  source(file.path("R/functions", file))
}

# ------------------------------------------------------------------ settings

region <- horn_iso3        # africa_iso3 for the whole of Africa
region_name <- "horn"
cell_km <- 50
n_runs <- 60
cores <- 4
seed <- 2028

# the inputs. Replace an element to swap in a real one, for example
#   inputs$habitat_covariates <- read_habitat_covariates
inputs <- placeholder_inputs()

# One set of parameter values, for the example. Made up: not estimates.
example_params <- c(
  s_J = 0.3, zeta_built_volume = 0.5, zeta_tcb = -0.2, zeta_tcw = 0.2,
  xi = 10, eps_A = 1e-6, kappa = 3, intro_year = 2008.5, intro_females = 50,
  delta_0 = qlogis(0.01), delta_1 = 1, inputs$fixed_parameters()
)

print_placeholders(placeholder_table(inputs))

# ------------------------------------------------------------------ 1. landscape

started <- proc.time()[["elapsed"]]
landscape <- get_landscape(cell_km, region, region_name, inputs)
cat(sprintf("\nLandscape: %d cells of %g km, %d pixels, %d admin units, %d detection points (%.1f s)\n",
            nrow(landscape$cells), cell_km, length(landscape$pixel_cell), nrow(landscape$units),
            nrow(landscape$points), proc.time()[["elapsed"]] - started))

# ------------------------------------------------------------------ 2. one data set

example <- simulate_first_detections(example_params, landscape, seed, summary = TRUE)

dir <- "output/pipeline/example"
dir.create(dir, recursive = TRUE, showWarnings = FALSE)
saveRDS(example$detections, file.path(dir, "first_detection.RDS"))
write.csv(example$detections, file.path(dir, "first_detection.csv"), row.names = FALSE)
write.csv(data.frame(parameter = names(example_params), value = example_params),
          file.path(dir, "parameters.csv"), row.names = FALSE)
write.csv(landscape$placeholders, file.path(dir, "placeholders.csv"), row.names = FALSE)

cat(sprintf("\nExample: %d months in %.1f s; %d of %d points detected\n", example$months,
            sum(example$seconds), sum(example$detections$ever_detected), nrow(example$detections)))
print(example$summary$annual, row.names = FALSE, digits = 4)
print(example$summary$country, row.names = FALSE)

figure <- sprintf("output/figures/pipeline/example_%s_%gkm.png", region_name, cell_km)
map_simulation(example, landscape, figure)
cat("Saved", figure, "\n")

# ------------------------------------------------------------------ 3. a batch from the prior

cat("\n")
dir <- sprintf("output/pipeline/batch_%s_%gkm", region_name, cell_km)
batch <- run_batch(n_runs, landscape, inputs, seed, cores, dir)
print_batch(batch)
cat("Saved", dir, "\n\n")

print_placeholders(batch$placeholders)
