library(matrixStats)
source("R/decisions.R")

args <- commandArgs(trailingOnly = TRUE)
draws_file <- if (length(args)) args[1] else "results/application/model_b_draws.rds"
draws <- as.data.frame(readRDS(draws_file))

sexes <- c("Male", "Female")
cutoffs <- c(13, 12.5)
half_widths <- seq(0.05, 0.35, by = 0.05)
bands <- setNames(lapply(half_widths, function(h) 0.5 + c(-h, h)),
                  sprintf("posterior_%.0f_%.0f", 100 * (0.5 - half_widths), 100 * (0.5 + half_widths)))
offsets <- seq(-2, 2, by = 0.01)

summarise <- function(x) c(mean = mean(x), q5 = quantile(x, 0.05, names = FALSE), q95 = quantile(x, 0.95, names = FALSE))

results <- lapply(1:2, function(sex) {
  cutoff <- cutoffs[sex]
  theta_bar <- posterior_mean_theta(draws, sex)
  rules <- lapply(bands, function(band) adaptive_rule(theta_bar, cutoff, band))
  runs <- lapply(seq_len(nrow(draws)), function(i) {
    operating_characteristics(theta_at(draws, i, sex), cutoff, rules, cutoff + offsets)
  })
  list(
    policies = simplify2array(lapply(runs, `[[`, "policies")),
    curve = simplify2array(lapply(runs, `[[`, "curve"))
  )
})

policy_table <- do.call(rbind, lapply(1:2, function(sex) {
  p <- results[[sex]]$policies
  do.call(rbind, lapply(rownames(p), function(policy) {
    data.frame(
      sex = sexes[sex], policy = policy,
      fd = rbind(100 * summarise(p[policy, "fd", ])),
      fb = rbind(100 * summarise(p[policy, "fb", ])),
      measurements = rbind(summarise(p[policy, "measurements", ]))
    )
  }))
}))

matched_table <- do.call(rbind, lapply(1:2, function(sex) {
  p <- results[[sex]]$policies
  curve <- results[[sex]]$curve
  thresholds <- cutoffs[sex] + offsets
  do.call(rbind, lapply(c("mean_of_two", "maximum_of_two"), function(policy) {
    do.call(rbind, lapply(c("fd", "fb"), function(matched) {
      other <- setdiff(c("fd", "fb"), matched)
      threshold <- approx(rowMeans(curve[matched, , ]), thresholds, mean(p[policy, matched, ]))$y
      single_other <- apply(curve[other, , ], 2, function(y) approx(thresholds, y, threshold)$y)
      data.frame(
        sex = sexes[sex], policy = policy, matched = matched, threshold = threshold,
        single = 100 * mean(single_other),
        policy_value = 100 * mean(p[policy, other, ]),
        excess = rbind(100 * summarise(single_other - p[policy, other, ]))
      )
    }))
  }))
}))

dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
write.csv(policy_table, "results/tables/table_3_policies.csv", row.names = FALSE)
write.csv(matched_table, "results/tables/matched_single_threshold.csv", row.names = FALSE)

rounded <- function(x) {
  numeric <- sapply(x, is.numeric)
  x[numeric] <- lapply(x[numeric], round, 3)
  x
}

cat("Operating characteristics, FD and FB in per cent of donors (Table 3)\n")
print(rounded(policy_table), row.names = FALSE)
cat("\nSingle threshold matched to the false deferral or false bleed rate of a two-measurement policy\n")
print(rounded(matched_table), row.names = FALSE)

dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
pdf("results/figures/policy_tradeoff.pdf", width = 10, height = 5.3)
layout(matrix(c(1, 1, 2, 3), nrow = 2, byrow = TRUE), heights = c(0.1, 0.9))
par(mar = c(0, 0, 0, 0))
plot.new()
legend("center", horiz = TRUE, bty = "n", cex = 0.67,
       legend = c("Single-threshold curve", "Posterior uncertainty band", "Single at c",
                  "Always-two mean", "Always-two maximum"),
       col = c("grey35", "#0072B2", "black", "#009E73", "#D55E00"),
       lty = c(1, 1, NA, NA, NA), pch = c(NA, 21, 16, 17, 15))
par(mar = c(4.3, 4.6, 2.2, 1.2))
for (sex in 1:2) {
  p <- apply(results[[sex]]$policies, c(1, 2), mean)
  curve <- apply(results[[sex]]$curve, c(1, 2), mean)
  fixed <- c("single", "mean_of_two", "maximum_of_two")
  adaptive <- names(bands)
  x_max <- 1.25 * max(p[c(fixed, adaptive), "fb"])
  y_max <- 1.25 * max(p[c(fixed, adaptive), "fd"])
  plot(100 * curve["fb", ], 100 * curve["fd", ], type = "l", lwd = 2, col = "grey35",
       xlim = c(0, 100 * x_max), ylim = c(0, 100 * y_max), main = sexes[sex],
       xlab = "False bleeds (% of donors)", ylab = "False deferrals (% of donors)")
  lines(100 * p[adaptive, "fb"], 100 * p[adaptive, "fd"], col = "#0072B2", lwd = 2)
  points(100 * p[adaptive, "fb"], 100 * p[adaptive, "fd"], pch = 21, bg = "white", col = "#0072B2", cex = 1.45)
  text(100 * p[adaptive, "fb"], 100 * p[adaptive, "fd"], seq_along(adaptive), col = "#005A8D", cex = 0.52)
  points(100 * p[fixed, "fb"], 100 * p[fixed, "fd"], pch = c(16, 17, 15),
         col = c("black", "#009E73", "#D55E00"), cex = 1.2)
  if (sex == 1) {
    legend("bottomleft", title = "Posterior uncertainty band", ncol = 2, bty = "n", cex = 0.64,
           text.col = "#005A8D", legend = paste0(seq_along(adaptive), ":  ",
           sprintf("%.0f-%.0f%%", 100 * (0.5 - half_widths), 100 * (0.5 + half_widths))))
  }
}
invisible(dev.off())
