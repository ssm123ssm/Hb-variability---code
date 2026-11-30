gauss_legendre <- function(n) {
  k <- seq_len(n - 1)
  J <- matrix(0, n, n)
  J[cbind(k, k + 1)] <- k / sqrt(4 * k^2 - 1)
  J[cbind(k + 1, k)] <- k / sqrt(4 * k^2 - 1)
  e <- eigen(J, symmetric = TRUE)
  o <- order(e$values)
  list(nodes = e$values[o], weights = 2 * e$vectors[1, o]^2)
}

on_interval <- function(rule, lower, upper) {
  list(
    nodes = (lower + upper) / 2 + (upper - lower) / 2 * rule$nodes,
    weights = (upper - lower) / 2 * rule$weights
  )
}

theta_at <- function(draws, i, sex) {
  p <- function(name) draws[[sprintf("%s[%d]", name, sex)]][i]
  list(mu = p("mu"), sigma_pop = p("sigma_pop"), s = p("s"), nu = p("nu"))
}

posterior_mean_theta <- function(draws, sex) {
  p <- function(name) mean(draws[[sprintf("%s[%d]", name, sex)]])
  list(mu = p("mu"), sigma_pop = p("sigma_pop"), s = p("s"), nu = p("nu"))
}

latent_grid <- function(theta, cutoff, rule) {
  p <- pnorm(cutoff, theta$mu, theta$sigma_pop)
  below <- on_interval(rule, 0, p)
  above <- on_interval(rule, p, 1)
  list(
    t = qnorm(c(below$nodes, above$nodes), theta$mu, theta$sigma_pop),
    w = c(below$weights, above$weights),
    eligible = rep(c(FALSE, TRUE), each = length(rule$nodes))
  )
}

eligibility <- function(theta, cutoff, rule) {
  g <- latent_grid(theta, cutoff, rule)
  log_density <- function(x) dt(outer(x, g$t, "-") / theta$s, theta$nu, log = TRUE)
  function(x1, x2 = NULL) {
    ll <- log_density(x1)
    if (!is.null(x2)) ll <- sweep(log_density(x2), 2, ll[1, ], "+")
    w <- exp(ll - rowMaxs(ll)) * rep(g$w, each = nrow(ll))
    rowSums(w[, g$eligible, drop = FALSE]) / rowSums(w)
  }
}

error_cdf <- function(x, t, theta) pt((x - t) / theta$s, theta$nu)

prob_in <- function(intervals, t, theta) {
  p <- 0
  for (k in seq_len(nrow(intervals))) {
    p <- p + error_cdf(intervals$upper[k], t, theta) - error_cdf(intervals$lower[k], t, theta)
  }
  p
}

crossings <- function(f, level, grid) {
  v <- f(grid) - level
  j <- which(v[-1] * v[-length(v)] < 0)
  vapply(j, function(i) {
    uniroot(function(x) f(x) - level, grid[c(i, i + 1)], tol = 1e-10)$root
  }, numeric(1))
}

intervals_where <- function(keep, breaks, center) {
  lower <- c(-Inf, breaks)
  upper <- c(breaks, Inf)
  probe <- (lower + upper) / 2
  probe[1] <- if (length(breaks)) breaks[1] - 1 else center
  if (length(breaks)) probe[length(probe)] <- breaks[length(breaks)] + 1
  ok <- keep(probe)
  data.frame(lower = lower[ok], upper = upper[ok])
}

adaptive_rule <- function(theta, cutoff, band) {
  q <- eligibility(theta, cutoff, gauss_legendre(160))
  x1_grid <- cutoff + c(-10^(6:2), seq(-50, 50, by = 0.02), 10^(2:6))
  x2_grid <- cutoff + c(-10^(6:2), seq(-20, 20, by = 0.05), 10^(2:6))
  breaks <- sort(c(crossings(q, band[1], x1_grid), crossings(q, band[2], x1_grid)))
  accept <- intervals_where(function(x) q(x) >= band[2], breaks, cutoff)
  retest <- intervals_where(function(x) q(x) > band[1] & q(x) < band[2], breaks, cutoff)

  second <- lapply(seq_len(nrow(retest)), function(k) {
    x1 <- on_interval(gauss_legendre(40), retest$lower[k], retest$upper[k])
    accept2 <- lapply(x1$nodes, function(x) {
      f <- function(x2) q(x, x2)
      intervals_where(function(x2) f(x2) >= 0.5, crossings(f, 0.5, x2_grid), x)
    })
    list(x1 = x1$nodes, w = x1$weights, accept = accept2)
  })
  list(accept = accept, retest = retest, second = second)
}

adaptive_accept <- function(rule, t, theta) {
  p <- prob_in(rule$accept, t, theta)
  for (part in rule$second) {
    for (j in seq_along(part$x1)) {
      density <- dt((part$x1[j] - t) / theta$s, theta$nu) / theta$s
      p <- p + part$w[j] * density * prob_in(part$accept[[j]], t, theta)
    }
  }
  p
}

mean_of_two_accept <- function(t, theta, cutoff) {
  u <- on_interval(gauss_legendre(120), 0, 1)
  e1 <- qt(u$nodes, theta$nu)
  z <- 2 * (cutoff - t) / theta$s
  1 - as.vector(pt(outer(z, e1, "-"), theta$nu) %*% u$weights)
}

operating_characteristics <- function(theta, cutoff, rules, thresholds) {
  g <- latent_grid(theta, cutoff, gauss_legendre(80))
  errors <- function(accept) {
    c(fd = sum(g$w[g$eligible] * (1 - accept[g$eligible])),
      fb = sum(g$w[!g$eligible] * accept[!g$eligible]))
  }
  low <- error_cdf(cutoff, g$t, theta)

  policies <- list(
    single = c(errors(1 - low), measurements = 1),
    mean_of_two = c(errors(mean_of_two_accept(g$t, theta, cutoff)), measurements = 2),
    maximum_of_two = c(errors(1 - low^2), measurements = 2),
    conditional_maximum = c(errors(1 - low^2), measurements = 1 + sum(g$w * low))
  )
  for (name in names(rules)) {
    retest <- sum(g$w * prob_in(rules[[name]]$retest, g$t, theta))
    policies[[name]] <- c(errors(adaptive_accept(rules[[name]], g$t, theta)), measurements = 1 + retest)
  }

  curve <- sapply(thresholds, function(x) errors(1 - error_cdf(x, g$t, theta)))
  list(policies = do.call(rbind, policies), curve = curve)
}
