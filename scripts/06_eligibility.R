library(matrixStats)
source("R/decisions.R")

args <- commandArgs(trailingOnly = TRUE)
draws_file <- if (length(args)) args[1] else "results/application/model_b_draws.rds"
draws <- as.data.frame(readRDS(draws_file))
n_draws <- nrow(draws)

cutoff <- 13
examples <- list(A = 12.8, B = c(12.8, 12.4), C = c(12.8, 13.2))
rule <- gauss_legendre(200)

probabilities <- sapply(examples, function(x) {
  sapply(seq_len(n_draws), function(i) {
    q <- eligibility(theta_at(draws, i, 1), cutoff, rule)
    if (length(x) == 1) q(x[1]) else q(x[1], x[2])
  })
})

eligibility_table <- data.frame(
  example = names(examples),
  measurements = sapply(examples, paste, collapse = ", "),
  probability = colMeans(probabilities),
  q5 = colQuantiles(probabilities, probs = 0.05),
  q95 = colQuantiles(probabilities, probs = 0.95),
  row.names = NULL
)
cat("Posterior probability that latent Hb is at least 13 g/dL for a male donor\n")
print(eligibility_table, row.names = FALSE, digits = 3)

grid <- seq(8, 20, by = 0.01)
normalize <- function(y) y / (0.01 * (sum(y) - (y[1] + y[length(y)]) / 2))
population <- sapply(seq_len(n_draws), function(i) dnorm(grid, draws[["mu[1]"]][i], draws[["sigma_pop[1]"]][i]))

curves <- lapply(examples, function(x) {
  likelihood <- posterior <- matrix(NA, length(grid), n_draws)
  for (i in seq_len(n_draws)) {
    s <- draws[["s[1]"]][i]
    nu <- draws[["nu[1]"]][i]
    ll <- rowSums(sapply(x, function(xj) dt((xj - grid) / s, nu, log = TRUE)))
    l <- exp(ll - max(ll))
    likelihood[, i] <- normalize(l)
    posterior[, i] <- normalize(population[, i] * l)
  }
  list(
    likelihood = rowMeans(likelihood),
    posterior = rowMeans(posterior),
    q5 = rowQuantiles(posterior, probs = 0.05),
    q95 = rowQuantiles(posterior, probs = 0.95)
  )
})

dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
png("results/figures/eligibility_examples.png", width = 2400, height = 900, res = 220)
par(mfrow = c(1, 3), mar = c(4.2, 4.3, 2.4, 1))
shown <- grid >= 10.5 & grid <= 16.5
y_max <- 1.05 * max(sapply(curves, function(k) max(k$likelihood[shown], k$q95[shown])), rowMeans(population))
for (name in names(examples)) {
  x <- examples[[name]]
  k <- curves[[name]]
  plot(grid, k$posterior, type = "n", xlim = c(10.5, 16.5), ylim = c(0, y_max),
       xlab = "Latent true Hb (g/dL)", ylab = if (name == "A") "Density" else "",
       main = paste0(name, ". ", paste0("x", seq_along(x), " = ", x, collapse = ", ")))
  polygon(c(grid, rev(grid)), c(k$q5, rev(k$q95)), border = NA, col = adjustcolor("#D55E00", 0.18))
  lines(grid, rowMeans(population), col = "#555555", lty = 2, lwd = 2)
  lines(grid, k$likelihood, col = "#0072B2", lty = 3, lwd = 2)
  lines(grid, k$posterior, col = "#D55E00", lwd = 2.5)
  abline(v = cutoff, col = "#CC0000", lty = 2, lwd = 1.5)
  abline(v = x, lty = 3)
  probability <- eligibility_table$probability[eligibility_table$example == name]
  legend("topleft", sprintf("Pr(T >= %g | data) = %.1f%%", cutoff, 100 * probability),
         bty = "o", bg = "white", box.col = "white", cex = 0.78)
  if (name == "A") {
    legend("topright", bty = "n", cex = 0.75,
           legend = c("Population", "Measurement likelihood", "Posterior", "Measurement", "Cutoff"),
           col = c("#555555", "#0072B2", "#D55E00", "black", "#CC0000"),
           lty = c(2, 3, 1, 3, 2), lwd = c(2, 2, 2.5, 1, 1.5))
  }
}
invisible(dev.off())
