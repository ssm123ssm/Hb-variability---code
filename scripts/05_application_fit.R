library(cmdstanr)
source("R/scoring.R")
source("R/application.R")

data <- simulate_donors(50000, seed = 3)
stan_model <- cmdstan_model("stan/application/model_b.stan")
fit <- fit_application(stan_model, "b", data, seed = 20261101)

draws <- posterior::as_draws_df(fit$draws(application_variables$b))
dir.create("results/application", recursive = TRUE, showWarnings = FALSE)
saveRDS(draws, "results/application/model_b_draws.rds")

derived <- function(mu, sigma_pop, s, nu) {
  error_sd <- s * sqrt(nu / (nu - 2))
  list(
    mu_pop = mu, sigma_pop = sigma_pop, s = s, nu = nu,
    error_sd = error_sd,
    error_iqr = 2 * s * qt(0.75, nu),
    variance_fraction = 100 * error_sd^2 / (error_sd^2 + sigma_pop^2)
  )
}

table_2 <- do.call(rbind, lapply(1:2, function(sex) {
  p <- function(name) draws[[sprintf("%s[%d]", name, sex)]]
  estimate <- derived(p("mu"), p("sigma_pop"), p("s"), p("nu"))
  truth <- derived(donors$mu[sex], donors$sigma_pop[sex], donors$s[sex], donors$nu[sex])
  data.frame(
    sex = sexes[sex],
    parameter = names(estimate),
    truth = unlist(truth),
    mean = sapply(estimate, mean),
    q5 = sapply(estimate, quantile, 0.05),
    q95 = sapply(estimate, quantile, 0.95),
    row.names = NULL
  )
}))

cat("Donors", nrow(data), "with", sum(data$R), "repeats in", nrow(count_patterns(data)$patterns), "likelihood patterns\n")
cat("\nPosterior means with central 90% intervals (Table 2)\n")
print(table_2, row.names = FALSE, digits = 3)
cat("\nSampler diagnostics\n")
print(sampler_check(fit, fit$summary(application_variables$b)), row.names = FALSE, digits = 4)
