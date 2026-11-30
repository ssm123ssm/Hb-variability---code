set.seed(1)

mu <- 15
sigma_pop <- 1
sigma_meas <- 0.6
sigma_total <- sqrt(sigma_pop^2 + sigma_meas^2)
n <- 1000
replicates <- 2000
cutoffs <- c(13.4, 14.4, 15, 15.6)

expected_naive <- function(cutoff) {
  a <- (cutoff - mu) / sigma_total
  lambda <- dnorm(a) / pnorm(a)
  sigma_meas^2 - sigma_meas^4 / (2 * sigma_total^2) * lambda * (a + lambda)
}

expected_mean_square <- function(cutoff) {
  a <- (cutoff - mu) / sigma_total
  lambda <- dnorm(a) / pnorm(a)
  sigma_meas^2 - sigma_meas^4 / (2 * sigma_total^2) * a * lambda
}

two_stage_rho <- function(z1, z2) {
  r <- mean(z1 * z2)
  q <- mean(z1^2 + z2^2)
  roots <- polyroot(c(-r, q - 1, -r, 1))
  roots <- Re(roots[abs(Im(roots)) < 1e-8 & abs(Re(roots)) < 1])
  loglik <- function(rho) {
    -length(z1) / 2 * log(1 - rho^2) - sum(z1^2 - 2 * rho * z1 * z2 + z2^2) / (2 * (1 - rho^2))
  }
  roots[which.max(sapply(roots, loglik))]
}

estimate <- function(cutoff) {
  latent <- rnorm(n, mu, sigma_pop)
  x1 <- latent + rnorm(n, 0, sigma_meas)
  x2 <- latent + rnorm(n, 0, sigma_meas)
  retested <- x1 < cutoff
  d <- x1[retested] - x2[retested]
  z1 <- (x1[retested] - mean(x1)) / sd(x1)
  z2 <- (x2[retested] - mean(x1)) / sd(x1)
  c(
    retested = mean(retested),
    naive = var(d) / 2,
    mean_square = mean(d^2) / 2,
    two_stage = (1 - two_stage_rho(z1, z2)) * var(x1)
  )
}

results <- do.call(rbind, lapply(cutoffs, function(cutoff) {
  runs <- replicate(replicates, estimate(cutoff))
  data.frame(
    cutoff = cutoff,
    retested = mean(runs["retested", ]),
    naive = mean(runs["naive", ]),
    naive_expected = expected_naive(cutoff),
    mean_square = mean(runs["mean_square", ]),
    mean_square_expected = expected_mean_square(cutoff),
    two_stage = mean(runs["two_stage", ]),
    two_stage_mcse = sd(runs["two_stage", ]) / sqrt(replicates)
  )
}))

cat("Measurement variance estimates, true value", sigma_meas^2, "\n")
print(results, row.names = FALSE, digits = 4)
