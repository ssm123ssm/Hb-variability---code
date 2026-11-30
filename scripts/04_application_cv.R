library(cmdstanr)
source("R/scoring.R")
source("R/application.R")

data <- simulate_donors(10000, seed = 1)
data$fold <- assign_folds(data, 5, seed = 2)
rule <- gauss_hermite(200)

scores <- matrix(NA, nrow(data), length(models), dimnames = list(NULL, models))
diagnostics <- list()

for (m in models) {
  stan_model <- cmdstan_model(file.path("stan", "application", paste0("model_", m, ".stan")))
  for (k in 1:5) {
    held_out <- count_patterns(data[data$fold == k, ])
    fit <- fit_application(stan_model, m, data[data$fold != k, ], seed = 20261000 + 10 * match(m, models) + k)
    draws <- balanced_draws(fit, application_variables[[m]], 800)
    scores[data$fold == k, m] <- score_patterns(m, draws, held_out$patterns, rule)[held_out$index]
    summary <- fit$summary(application_variables[[m]])
    diagnostics[[length(diagnostics) + 1]] <- data.frame(model = m, fold = k, sampler_check(fit, summary))
    message("model ", m, ", fold ", k, " done")
  }
}
diagnostics <- do.call(rbind, diagnostics)

dir.create("results/application", recursive = TRUE, showWarnings = FALSE)
saveRDS(list(data = data, scores = scores, diagnostics = diagnostics), "results/application/cv.rds")

fold_elpd <- rbind(rowsum(scores, data$fold), Total = colSums(scores))
cat("Donors", nrow(data), "with", sum(data$R), "repeats\n")
cat("\nHeld-out elpd by fold (Table S4)\n")
print(round(t(fold_elpd), 2))
cat("\nDifference from the model with the largest elpd, with paired SE (Table S8)\n")
print(compare_models(scores), row.names = FALSE, digits = 4)
cat("\nSampler diagnostics\n")
print(diagnostics, row.names = FALSE, digits = 3)
