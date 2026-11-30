models <- c("a", "b", "c", "d")
sexes <- c("Male", "Female")

donors <- list(
  cutoff = c(13, 12.5),
  mu = c(15.7, 13.8),
  sigma_pop = c(1.3, 1.1),
  s = c(0.36, 0.36),
  nu = c(2.6, 3.1),
  retest = 0.9
)

simulate_donors <- function(n_per_sex, seed) {
  set.seed(seed)
  sex <- rep(1:2, each = n_per_sex)
  latent <- rnorm(length(sex), donors$mu[sex], donors$sigma_pop[sex])
  measure <- function() round(latent + donors$s[sex] * rt(length(sex), donors$nu[sex]), 1)
  x1 <- measure()
  x2 <- measure()
  cutoff <- donors$cutoff[sex]
  R <- as.integer(x1 < cutoff & runif(length(sex)) < donors$retest)
  x2[R == 0] <- NA
  data.frame(id = seq_along(sex), sex = sex, cutoff = cutoff, x1 = x1, R = R, x2 = x2)
}

assign_folds <- function(data, k, seed) {
  set.seed(seed)
  stratum <- interaction(data$sex, data$R, data$x1 < data$cutoff, drop = TRUE)
  fold <- integer(nrow(data))
  for (s in levels(stratum)) {
    i <- which(stratum == s)
    fold[i] <- sample(rep(seq_len(k), length.out = length(i)))
  }
  fold
}

count_patterns <- function(data) {
  key <- paste(data$sex, data$R, data$x1, data$x2)
  first <- !duplicated(key)
  patterns <- data[first, c("sex", "R", "x1", "x2")]
  index <- match(key, key[first])
  patterns$frequency <- tabulate(index, nrow(patterns))
  list(patterns = patterns, index = index)
}

application_stan_data <- function(patterns, model, nodes = 100) {
  data <- list(
    N = nrow(patterns),
    x1 = patterns$x1,
    x2 = ifelse(patterns$R == 1, patterns$x2, 0),
    R = patterns$R,
    sex = patterns$sex,
    frequency = patterns$frequency
  )
  if (model %in% c("b", "d")) {
    rule <- gauss_hermite(nodes)
    data$Q <- nodes
    data$gh_nodes <- rule$nodes
    data$gh_log_weights <- rule$log_weights
  }
  data
}

application_inits <- function(model, data) {
  mu <- as.vector(tapply(data$x1, data$sex, mean))
  sd <- as.vector(tapply(data$x1, data$sex, sd))
  sigma_pop <- pmax(sqrt(pmax(sd^2 - 0.5^2, 0.5^2)), 0.5)
  switch(model,
    a = list(mu = mu, sigma_pop = sigma_pop, sigma_meas = c(0.5, 0.5)),
    b = list(mu = mu, sigma_pop = sigma_pop, s = c(0.5, 0.5), nu = c(5, 5)),
    c = list(mu = mu, sigma_pop = sigma_pop, sigma_meas_1 = c(0.4, 0.4),
             gap_fraction = c(0.5, 0.5), w = 0.15),
    d = list(xi = mu, omega = pmax(sd, 0.5), alpha = c(0, 0), s = c(0.5, 0.5), nu = c(5, 5))
  )
}

application_variables <- list(
  a = c("mu", "sigma_pop", "sigma_meas"),
  b = c("mu", "sigma_pop", "s", "nu"),
  c = c("mu", "sigma_pop", "sigma_meas_1", "sigma_meas_2", "w"),
  d = c("xi", "omega", "alpha", "s", "nu")
)

application_spec <- function(model, d, sex) {
  p <- function(name) d[[sprintf("%s[%d]", name, sex)]]
  switch(model,
    a = list(population = normal_population(p("mu"), p("sigma_pop")),
             error = normal_error(p("sigma_meas"))),
    b = list(population = normal_population(p("mu"), p("sigma_pop")),
             error = t_error(p("nu"), p("s"))),
    c = list(population = normal_population(p("mu"), p("sigma_pop")),
             error = mixture_error(d[["w"]], p("sigma_meas_1"), p("sigma_meas_2"))),
    d = list(population = skew_normal_population(p("xi"), p("omega"), p("alpha")),
             error = t_error(p("nu"), p("s")))
  )
}

score_patterns <- function(model, draws, patterns, rule) {
  score <- numeric(nrow(patterns))
  for (sex in 1:2) {
    i <- which(patterns$sex == sex)
    score[i] <- log_predictive(
      draws, patterns$x1[i], patterns$x2[i], patterns$R[i],
      function(d) application_spec(model, d, sex), rule
    )
  }
  score
}

fit_application <- function(stan_model, model, data, seed) {
  counted <- count_patterns(data)
  stan_model$sample(
    data = application_stan_data(counted$patterns, model),
    init = function() application_inits(model, data),
    seed = seed,
    chains = 4,
    parallel_chains = 4,
    iter_warmup = 1000,
    iter_sampling = 1000,
    adapt_delta = 0.99,
    max_treedepth = 12,
    refresh = 0,
    show_messages = FALSE
  )
}
