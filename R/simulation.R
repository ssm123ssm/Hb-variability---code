models <- c("a", "b", "c", "d")

sim <- list(
  mu_pop = 15, sigma_pop = 1, sigma_err = 0.6, cutoff = 14.4,
  nu_b = 3, nu_d = 5, w_out = 0.1, ratio = 6, alpha = 6
)
sim$t_scale_b <- sim$sigma_err * sqrt((sim$nu_b - 2) / sim$nu_b)
sim$t_scale_d <- sim$sigma_err * sqrt((sim$nu_d - 2) / sim$nu_d)
sim$sigma1 <- sim$sigma_err / sqrt((1 - sim$w_out) + sim$w_out * sim$ratio^2)
sim$sigma2 <- sim$ratio * sim$sigma1
sim$delta <- sim$alpha / sqrt(1 + sim$alpha^2)
sim$omega <- sim$sigma_pop / sqrt(1 - 2 * sim$delta^2 / pi)
sim$xi <- sim$mu_pop - sim$omega * sim$delta * sqrt(2 / pi)

simulate_population <- function(n, truth) {
  if (truth == "d") {
    z <- sim$delta * abs(rnorm(n)) + sqrt(1 - sim$delta^2) * rnorm(n)
    return(sim$xi + sim$omega * z)
  }
  rnorm(n, sim$mu_pop, sim$sigma_pop)
}

simulate_error <- function(n, truth) {
  if (truth == "a") return(rnorm(n, 0, sim$sigma_err))
  if (truth == "b") return(sim$t_scale_b * rt(n, sim$nu_b))
  if (truth == "d") return(sim$t_scale_d * rt(n, sim$nu_d))
  broad <- rbinom(n, 1, sim$w_out) == 1
  rnorm(n, 0, ifelse(broad, sim$sigma2, sim$sigma1))
}

simulate_trial <- function(n, truth, psi, seed) {
  set.seed(seed)
  latent <- simulate_population(n, truth)
  x1 <- latent + simulate_error(n, truth)
  retested <- x1 < sim$cutoff
  if (psi < 1) retested <- retested & runif(n) < psi
  x2 <- rep(NA, n)
  x2[retested] <- latent[retested] + simulate_error(sum(retested), truth)
  data.frame(id = seq_len(n), x1 = x1, R = as.integer(retested), x2 = x2)
}

simulation_stan_data <- function(data) {
  retested <- which(data$R == 1)
  list(
    N = nrow(data), M = length(retested), prior_mu = sim$mu_pop,
    x1 = data$x1, repeat_idx = retested, x2 = data$x2[retested]
  )
}

simulation_inits <- function(model, data, chains, seed) {
  total_sd <- max(sd(data$x1), 0.5)
  pop_sd <- max(sqrt(max(total_sd^2 - sim$sigma_err^2, 0.25)), 0.5)
  lapply(seq_len(chains), function(chain) {
    set.seed(seed + 7919 * chain + match(model, models))
    init <- list(mu_pop = mean(data$x1), sigma_pop = pop_sd, sigma_err = sim$sigma_err)
    if (model != "c") init$T <- data$x1 + rnorm(nrow(data), 0, 0.05)
    if (model %in% c("b", "d")) init$log_nu_minus_two <- log(2)
    if (model == "c") {
      init$w_out <- 0.15
      init$log_ratio_minus_one <- log(2)
    }
    if (model == "d") init$alpha <- seq(-2, 2, length.out = chains)[chain]
    init
  })
}

score_variables <- list(
  a = c("mu_pop", "sigma_pop", "sigma_err"),
  b = c("mu_pop", "sigma_pop", "nu", "t_scale"),
  c = c("mu_pop", "sigma_pop", "w_out", "sigma1", "sigma2"),
  d = c("xi", "omega", "alpha", "nu", "t_scale")
)

summary_variables <- list(
  a = c("mu_pop", "sigma_pop", "sigma_err"),
  b = c("mu_pop", "sigma_pop", "sigma_err", "nu", "log_nu_minus_two"),
  c = c("mu_pop", "sigma_pop", "sigma_err", "w_out", "ratio"),
  d = c("mu_pop", "sigma_pop", "alpha", "sigma_err", "nu", "log_nu_minus_two")
)

simulation_spec <- function(model, d) {
  population <- if (model == "d") {
    skew_normal_population(d[["xi"]], d[["omega"]], d[["alpha"]])
  } else {
    normal_population(d[["mu_pop"]], d[["sigma_pop"]])
  }
  error <- switch(model,
    a = normal_error(d[["sigma_err"]]),
    b = t_error(d[["nu"]], d[["t_scale"]]),
    c = mixture_error(d[["w_out"]], d[["sigma1"]], d[["sigma2"]]),
    d = t_error(d[["nu"]], d[["t_scale"]])
  )
  list(population = population, error = error)
}

run_cell <- function(truth, fitted, psi, seed, stan_models, settings) {
  k <- match(truth, models)
  train <- simulate_trial(settings$n, truth, psi, seed + 10000 * k + 1)
  test <- simulate_trial(settings$n, truth, psi, seed + 10000 * k + 2)
  rule <- gauss_hermite(settings$nodes)

  scores <- matrix(NA, nrow(test), length(fitted), dimnames = list(NULL, fitted))
  summaries <- list()
  diagnostics <- list()

  for (m in fitted) {
    fit <- stan_models[[m]]$sample(
      data = simulation_stan_data(train),
      init = simulation_inits(m, train, settings$chains, seed),
      seed = seed + 100000 * k + 1000 + 10 * match(m, models),
      chains = settings$chains,
      parallel_chains = settings$chains,
      iter_warmup = settings$warmup,
      iter_sampling = settings$sampling,
      adapt_delta = settings$adapt_delta,
      max_treedepth = settings$max_treedepth,
      refresh = 0,
      show_messages = FALSE
    )
    draws <- balanced_draws(fit, score_variables[[m]], settings$draws)
    scores[, m] <- log_predictive(
      draws, test$x1, test$x2, test$R, function(d) simulation_spec(m, d), rule
    )
    summary <- fit$summary(summary_variables[[m]])
    summaries[[m]] <- data.frame(truth = truth, model = m, summary)
    diagnostics[[m]] <- data.frame(truth = truth, model = m, sampler_check(fit, summary))
  }

  list(
    truth = truth,
    scores = scores,
    summaries = do.call(rbind, summaries),
    diagnostics = do.call(rbind, diagnostics),
    repeat_rate = mean(train$R)
  )
}
