library(matrixStats)

gauss_hermite <- function(n) {
  k <- seq_len(n - 1)
  J <- matrix(0, n, n)
  J[cbind(k, k + 1)] <- sqrt(k)
  J[cbind(k + 1, k)] <- sqrt(k)
  e <- eigen(J, symmetric = TRUE)
  o <- order(e$values)
  list(nodes = e$values[o], log_weights = log(e$vectors[1, o]^2))
}

balanced_draws <- function(fit, variables, n) {
  draws <- unclass(fit$draws(variables))
  keep <- unique(round(seq(1, dim(draws)[1], length.out = n %/% dim(draws)[2])))
  draws <- draws[keep, , , drop = FALSE]
  matrix(draws, ncol = dim(draws)[3], dimnames = list(NULL, dimnames(draws)[[3]]))
}

normal_population <- function(mu, sd) list(family = "normal", mu = mu, sd = sd)

skew_normal_population <- function(xi, omega, alpha) {
  list(family = "skew_normal", xi = xi, omega = omega, alpha = alpha)
}

normal_error <- function(sd) list(family = "normal", sd = sd)

t_error <- function(nu, scale) list(family = "t", nu = nu, scale = scale)

mixture_error <- function(w, s1, s2) list(family = "mixture", w = w, s1 = s1, s2 = s2)

error_log_density <- function(e, error) {
  if (error$family == "normal") {
    return(dnorm(e, 0, error$sd, log = TRUE))
  }
  if (error$family == "t") {
    return(dt(e / error$scale, error$nu, log = TRUE) - log(error$scale))
  }
  narrow <- log1p(-error$w) + dnorm(e, 0, error$s1, log = TRUE)
  broad <- log(error$w) + dnorm(e, 0, error$s2, log = TRUE)
  top <- pmax(narrow, broad)
  top + log(exp(narrow - top) + exp(broad - top))
}

normal_pair_log_density <- function(x1, x2, mean, var1, var2, cov) {
  det <- var1 * var2 - cov^2
  d1 <- x1 - mean
  d2 <- x2 - mean
  -log(2 * pi) - 0.5 * log(det) - 0.5 * (var2 * d1^2 - 2 * cov * d1 * d2 + var1 * d2^2) / det
}

exact_log_q <- function(x1, x2, R, population, error) {
  if (error$family == "normal") {
    scales <- error$sd
    log_w <- 0
  } else {
    scales <- c(error$s1, error$s2)
    log_w <- c(log1p(-error$w), log(error$w))
  }
  v <- population$sd^2 + scales^2
  first <- sapply(seq_along(v), function(k) {
    log_w[k] + dnorm(x1, population$mu, sqrt(v[k]), log = TRUE)
  })
  out <- rowLogSumExps(matrix(first, nrow = length(x1)))
  r <- which(R == 1)
  if (length(r)) {
    pairs <- expand.grid(k1 = seq_along(v), k2 = seq_along(v))
    terms <- sapply(seq_len(nrow(pairs)), function(j) {
      k1 <- pairs$k1[j]
      k2 <- pairs$k2[j]
      log_w[k1] + log_w[k2] +
        normal_pair_log_density(x1[r], x2[r], population$mu, v[k1], v[k2], population$sd^2)
    })
    out[r] <- rowLogSumExps(matrix(terms, nrow = length(r)))
  }
  out
}

quadrature_log_q <- function(x1, x2, R, population, error, rule) {
  if (population$family == "normal") {
    t <- population$mu + population$sd * rule$nodes
    log_w <- rule$log_weights
  } else {
    t <- population$xi + population$omega * rule$nodes
    log_w <- rule$log_weights + log(2) + pnorm(population$alpha * rule$nodes, log.p = TRUE)
  }
  ll <- error_log_density(outer(x1, t, "-"), error)
  r <- which(R == 1)
  if (length(r)) {
    ll[r, ] <- ll[r, ] + error_log_density(outer(x2[r], t, "-"), error)
  }
  rowLogSumExps(sweep(ll, 2, log_w, "+"))
}

log_q <- function(x1, x2, R, population, error, rule) {
  if (population$family == "normal" && error$family != "t") {
    exact_log_q(x1, x2, R, population, error)
  } else {
    quadrature_log_q(x1, x2, R, population, error, rule)
  }
}

log_predictive <- function(draws, x1, x2, R, spec, rule) {
  lq <- vapply(seq_len(nrow(draws)), function(s) {
    model <- spec(draws[s, ])
    log_q(x1, x2, R, model$population, model$error, rule)
  }, numeric(length(x1)))
  lq <- matrix(lq, nrow = length(x1))
  rowLogSumExps(lq) - log(nrow(draws))
}

compare_models <- function(scores) {
  elpd <- colSums(scores)
  best <- which.max(elpd)
  se <- apply(scores, 2, function(score) sqrt(nrow(scores) * var(score - scores[, best])))
  data.frame(
    model = colnames(scores),
    elpd = elpd,
    difference = elpd - elpd[best],
    se = se,
    within_one_se = elpd[best] - elpd <= se,
    row.names = NULL
  )
}

sampler_check <- function(fit, summary) {
  diagnostics <- fit$diagnostic_summary(quiet = TRUE)
  energy <- posterior::extract_variable_matrix(fit$sampler_diagnostics(), "energy__")
  data.frame(
    max_rhat = max(summary$rhat),
    min_ess_bulk = min(summary$ess_bulk),
    min_ess_tail = min(summary$ess_tail),
    divergences = sum(diagnostics$num_divergent),
    max_treedepth_hits = sum(diagnostics$num_max_treedepth),
    min_ebfmi = min(apply(energy, 2, function(x) mean(diff(x)^2) / var(x)))
  )
}
