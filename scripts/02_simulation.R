library(cmdstanr)
source("R/scoring.R")
source("R/simulation.R")

args <- commandArgs(trailingOnly = TRUE)
experiment <- args[1]

settings <- list(
  n = 1000, chains = 4, warmup = 750, sampling = 1000,
  adapt_delta = 0.97, max_treedepth = 11, draws = 400, nodes = 200
)

if (experiment == "selection") {
  seed <- 20260915
  psi_values <- 1
  replicates <- 50
  fit_all <- TRUE
} else if (experiment == "retest") {
  seed <- 20260916
  psi_values <- c(0.1, 0.5, 0.8, 1)
  replicates <- 25
  fit_all <- FALSE
} else {
  stop("Usage: Rscript scripts/02_simulation.R selection|retest [replicates]")
}
if (length(args) > 1) replicates <- as.integer(args[2])

stan_models <- lapply(setNames(nm = models), function(m) {
  cmdstan_model(file.path("stan", "simulation", paste0("model_", m, ".stan")))
})

out_dir <- file.path("results", experiment)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

for (i in seq_along(psi_values)) {
  for (r in seq_len(replicates)) {
    file <- file.path(out_dir, sprintf("psi%03d_rep%03d.rds", 100 * psi_values[i], r))
    if (file.exists(file)) next
    cell_seed <- seed + 200000000 * i + 1000000 * r
    cell <- lapply(models, function(truth) {
      fitted <- if (fit_all) models else truth
      run_cell(truth, fitted, psi_values[i], cell_seed, stan_models, settings)
    })
    saveRDS(list(psi = psi_values[i], replicate = r, cells = cell), file)
    message(sprintf("psi = %.1f, replicate %d of %d done", psi_values[i], r, replicates))
  }
}
