# Many runs of the simulator, for simulation-based inference (#32): draw parameters
# from a prior, run them in parallel, and save parameters and data together.
#
# Nothing is read when this file is sourced. It needs simulator_functions.R and
# landscape_functions.R. The priors come from the inputs (placeholder_inputs.R).

# ------------------------------------------------------------------ prior

# Draw n parameter sets.
#   priors: one row per inferred parameter: name, distribution, a, b
#   fixed:  named vector of the parameters that are not inferred
# Returns a matrix, runs x parameters, in the order of parameter_names.
sample_prior <- function(n, priors, fixed, seed) {
  drawn <- with_seed(seed, vapply(seq_len(nrow(priors)), function(i) {
    a <- priors$a[i]
    b <- priors$b[i]
    switch(priors$distribution[i],
           uniform = runif(n, a, b),
           loguniform = exp(runif(n, log(a), log(b))),
           normal = rnorm(n, a, b),
           halfnormal = abs(rnorm(n, 0, a)),
           stop("unknown distribution: ", priors$distribution[i]))
  }, numeric(n)))
  drawn <- matrix(drawn, nrow = n, dimnames = list(NULL, priors$name))
  params <- cbind(drawn, matrix(fixed, n, length(fixed), byrow = TRUE,
                                dimnames = list(NULL, names(fixed))))
  stopifnot(setequal(colnames(params), parameter_names))
  params[, parameter_names, drop = FALSE]
}

# The inferred parameters on unbounded scales, for training (#22).
unbounded_parameters <- function(params, priors) {
  out <- vapply(seq_len(nrow(priors)), function(i) {
    v <- params[, priors$name[i]]
    switch(priors$transform[i],
           none = v,
           log = log(v),
           logit = qlogis((v - priors$a[i]) / (priors$b[i] - priors$a[i])),
           stop("unknown transform: ", priors$transform[i]))
  }, numeric(nrow(params)))
  matrix(out, nrow = nrow(params), dimnames = list(NULL, priors$name))
}

# ------------------------------------------------------------------ batch

# Run a set of parameters, one run per row, in parallel.
#   params: matrix, runs x parameters
#   seed:   run i uses the seed seed + i
#   cores:  parallel processes, by forking, so the landscape is shared and not copied. On
#           Windows, where R cannot fork, use 1
# A run that fails is recorded with its error, and its data are NA.
# Returns a list:
#   year_first_detected, ever_detected: runs x detection points
#   runs: one row per run: seed, whether it finished, its error, run times in seconds, months
#         simulated, points and sites detected, and what happened by the end of the last year
#   arrival_year: runs x countries, NA if never reached
run_parameters <- function(params, landscape, seed, cores = 1) {
  one <- function(i) {
    tryCatch(simulate_first_detections(params[i, ], landscape, seed + i, summary = TRUE),
             error = function(e) conditionMessage(e))
  }
  results <- parallel::mclapply(seq_len(nrow(params)), one, mc.cores = cores,
                                mc.preschedule = FALSE)

  n_points <- nrow(landscape$points)
  countries <- sort(unique(landscape$cells$country))
  site <- landscape$points$type == "site"
  year <- ever <- matrix(NA_integer_, nrow(params), n_points)
  arrival <- matrix(NA_integer_, nrow(params), length(countries), dimnames = list(NULL, countries))
  runs <- data.frame(run = seq_len(nrow(params)), seed = seed + seq_len(nrow(params)),
                     finished = FALSE, error = NA_character_, seconds = NA_real_,
                     seconds_draw = NA_real_, seconds_months = NA_real_, months = NA_real_,
                     detected_points = NA_real_, detected_sites = NA_real_,
                     occupied_km2 = NA_real_, mean_adults = NA_real_)
  for (i in seq_along(results)) {
    r <- results[[i]]
    if (!is.list(r)) {
      # an error message, or nothing at all if the process died
      runs$error[i] <- if (is.null(r)) "the process died" else trimws(as.character(r)[1])
      next
    }
    runs$finished[i] <- TRUE
    runs$seconds[i] <- sum(r$seconds)
    runs$seconds_draw[i] <- r$seconds[["draw"]]
    runs$seconds_months[i] <- r$seconds[["months"]]
    runs$months[i] <- r$months
    year[i, ] <- as.integer(r$detections$year_first_detected)
    ever[i, ] <- as.integer(r$detections$ever_detected)
    runs$detected_points[i] <- sum(ever[i, ])
    runs$detected_sites[i] <- sum(ever[i, site])
    last <- r$summary$annual[nrow(r$summary$annual), ]
    runs$occupied_km2[i] <- last$occupied_km2
    runs$mean_adults[i] <- last$mean_adults
    arrival[i, ] <- as.integer(r$summary$country$arrival_year[match(countries, r$summary$country$country)])
  }
  list(year_first_detected = year, ever_detected = ever, runs = runs, arrival_year = arrival)
}

# Draw n parameter sets from the prior, run them, and save everything a training script
# needs.
#   inputs: the list the landscape was built with; its priors and fixed_parameters are used
#   dir:    folder to write to
# Files: batch.RDS (all of it), and the same tables as csv, for Python: parameters.csv,
#   parameters_unbounded.csv, year_first_detected.csv, ever_detected.csv (one row per run, one
#   column per point), points.csv (the points, with the observed data), runs.csv, priors.csv,
#   placeholders.csv and provisional_rules.csv. Runs that failed are NA in the data: drop
#   them by runs$finished.
run_batch <- function(n, landscape, inputs, seed, cores = 1, dir = NULL) {
  priors <- inputs$priors()
  params <- sample_prior(n, priors, inputs$fixed_parameters(), seed)
  started <- proc.time()[["elapsed"]]
  out <- run_parameters(params, landscape, seed, cores)
  batch <- c(
    list(parameters = params, parameters_unbounded = unbounded_parameters(params, priors)),
    out,
    list(priors = priors, points = landscape$points,
         settings = list(cell_km = landscape$cell_km, region = landscape$region,
                         years = landscape$years, seed = seed, cores = cores,
                         seconds = proc.time()[["elapsed"]] - started),
         # the landscape's list, plus the priors and fixed values used here
         placeholders = unique(rbind(landscape$placeholders, placeholder_table(inputs))),
         provisional_rules = provisional_rules())
  )
  if (!is.null(dir)) save_batch(batch, dir)
  batch
}

save_batch <- function(batch, dir) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  saveRDS(batch, file.path(dir, "batch.RDS"))
  write <- function(table, name) {
    write.csv(table, file.path(dir, paste0(name, ".csv")), row.names = FALSE)
  }
  by_point <- function(m) {
    colnames(m) <- sprintf("point_%d", seq_len(ncol(m)))
    m
  }
  write(batch$parameters, "parameters")
  write(batch$parameters_unbounded, "parameters_unbounded")
  write(by_point(batch$year_first_detected), "year_first_detected")
  write(by_point(batch$ever_detected), "ever_detected")
  write(batch$points[c("type", "x", "y", "native", "year_first_detected", "ever_detected",
                       "country")], "points")
  write(batch$runs, "runs")
  write(batch$priors, "priors")
  write(batch$placeholders, "placeholders")
  write(batch$provisional_rules, "provisional_rules")
}

# How the runs of a batch came out.
print_batch <- function(batch) {
  runs <- batch$runs
  done <- runs[runs$finished, ]
  n_points <- ncol(batch$ever_detected)
  n_sites <- sum(batch$points$type == "site")
  cat(sprintf("%d runs on %g km cells, %.0f s on %d cores; %d failed (%.0f%%)\n",
              nrow(runs), batch$settings$cell_km, batch$settings$seconds, batch$settings$cores,
              sum(!runs$finished), 100 * mean(!runs$finished)))
  if (any(!runs$finished)) print(table(error = runs$error[!runs$finished]))
  if (nrow(done) == 0) return(invisible())
  cat(sprintf("  seconds per run: median %.2f, longest %.2f\n", median(done$seconds), max(done$seconds)))
  outcome <- cut(done$detected_points / n_points, c(-Inf, 0, 0.1, 0.5, 0.9, 1 - 1e-9, Inf),
                 labels = c("none", "up to 10%", "10-50%", "50-90%", "90% to all but one", "all"))
  cat(sprintf("  points detected by the end, of %d, share of runs:\n", n_points))
  print(round(prop.table(table(outcome, dnn = NULL)), 2))
  cat(sprintf("  population extinct by the end: %.0f%% of runs\n", 100 * mean(done$mean_adults == 0)))
  cat(sprintf("  sites detected: median %g, middle 80%% %g to %g; observed %d of %d\n",
              median(done$detected_sites), quantile(done$detected_sites, 0.1),
              quantile(done$detected_sites, 0.9),
              sum(batch$points$ever_detected[batch$points$type == "site"]), n_sites))
}
