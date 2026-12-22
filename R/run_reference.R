# Reference runs with one patch per pixel, saved so that later versions of the simulator can
# be compared with them (#34; #29, steps 3 and 5).
#
# THE OUTPUT IS NOT A RESULT: several inputs are placeholders (R/functions/placeholder_inputs.R),
# and the parameter values are made up. When a rule or an input changes, run this again.
#
# Inputs: as R/run_pipeline.R
# Outputs: output/pipeline/reference_runs/<region>_<set>.RDS (parameters, seed, result) and
#   output/figures/pipeline/reference_<region>_<set>.png
#
# Run from the project root:
#   Rscript R/run_reference.R          the Horn of Africa, 5 parameter sets, about 15 minutes
#   Rscript R/run_reference.R africa   the whole of Africa, the first set only, about 15 minutes
#                                      and 5 GB of memory

for (file in c("pixel_functions.R", "detection_records.R", "effective_growth_functions.R",
               "growth_simulation_functions.R",
               "dispersal_functions.R", "placeholder_inputs.R", "landscape_functions.R",
               "simulator_functions.R", "pipeline_map_functions.R")) {
  source(file.path("R/functions", file))
}

africa <- "africa" %in% commandArgs(trailingOnly = TRUE)
region_name <- if (africa) "africa" else "horn"
region <- if (africa) africa_iso3 else horn_iso3
seed <- 1

# Each set changes one or two values of the first. kappa stays at 0.3 km2 per adult or less, so
# that an average pixel has room for at least 40 adults.
inputs <- placeholder_inputs()
base <- c(s_J = 0.3, zeta_built_volume = 0.5, zeta_tcb = -0.2, zeta_tcw = 0.2, xi = 10, eps_A = 1e-5,
          kappa = 0.3, intro_year = 2005, intro_females = 50, rho = 0.01, inputs$fixed_parameters())
sets <- rbind(
  "1_base" = base,
  "2_short_creep" = replace(base, "xi", 5),
  "3_long_creep_no_jumps" = replace(base, c("xi", "eps_A"), c(20, 0)),
  "4_low_growth" = replace(base, "s_J", 0.15),
  "5_dense" = replace(base, "kappa", 0.1)
)
if (africa) sets <- sets[1, , drop = FALSE]

landscape <- get_landscape(pixel_km, region, region_name, inputs)
print_placeholders(landscape$placeholders)
dir.create("output/pipeline/reference_runs", recursive = TRUE, showWarnings = FALSE)

results <- parallel::mclapply(rownames(sets), function(set) {
  simulate_detections(sets[set, ], landscape, seed, summary = TRUE)
}, mc.cores = 3, mc.preschedule = FALSE)
names(results) <- rownames(sets)
finished <- vapply(results, is.list, logical(1))
if (!all(finished)) stop("runs that did not finish: ", paste(names(results)[!finished], collapse = ", "))

report <- lapply(names(results), function(set) {
  result <- results[[set]]
  name <- paste(region_name, set, sep = "_")
  saveRDS(list(params = sets[set, ], seed = seed, result = result, cell_km = landscape$cell_km,
               region = region, placeholders = landscape$placeholders,
               provisional_rules = provisional_rules()),
          sprintf("output/pipeline/reference_runs/%s.RDS", name))
  map_simulation(result, landscape, sprintf("output/figures/pipeline/reference_%s.png", name))
  last <- result$summary$annual[length(landscape$years), ]
  data.frame(set, months = result$months, minutes = sum(result$seconds) / 60,
             occupied_million_km2 = last$occupied_km2 / 1e6, million_adults = last$mean_adults / 1e6,
             searches_found = sum(result$detections$found))
})
print(do.call(rbind, report), digits = 3, row.names = FALSE)
