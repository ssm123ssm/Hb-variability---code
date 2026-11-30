source("R/scoring.R")
source("R/simulation.R")

read_runs <- function(experiment) {
  lapply(list.files(file.path("results", experiment), full.names = TRUE), readRDS)
}

stack_cells <- function(runs, part) {
  do.call(rbind, lapply(runs, function(run) {
    do.call(rbind, lapply(run$cells, function(cell) {
      data.frame(psi = run$psi, replicate = run$replicate, cell[[part]])
    }))
  }))
}

out_dir <- file.path("results", "tables")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

selection <- read_runs("selection")
complexity <- c(a = 3, b = 4, c = 5, d = 5)

picks <- do.call(rbind, lapply(selection, function(run) {
  do.call(rbind, lapply(run$cells, function(cell) {
    comparison <- compare_models(cell$scores)
    tied <- comparison$model[comparison$within_one_se]
    data.frame(
      replicate = run$replicate,
      truth = cell$truth,
      largest = comparison$model[which.max(comparison$elpd)],
      truth_within_one_se = comparison$within_one_se[comparison$model == cell$truth],
      one_se_rule = tied[order(complexity[tied], tied)][1]
    )
  }))
}))

table_1 <- do.call(rbind, lapply(split(picks, picks$truth), function(p) {
  hit <- mean(p$largest == p$truth)
  data.frame(
    truth = p$truth[1],
    datasets = nrow(p),
    largest_elpd = hit,
    mcse = sqrt(hit * (1 - hit) / nrow(p)),
    within_one_se = mean(p$truth_within_one_se)
  )
}))
selection_largest <- table(truth = picks$truth, selected = factor(picks$largest, models))
selection_one_se <- table(truth = picks$truth, selected = factor(picks$one_se_rule, models))

alpha <- stack_cells(selection, "summaries")
alpha <- alpha[alpha$model == "d" & alpha$variable == "alpha", ]
alpha$contains_zero <- alpha$q5 < 0 & alpha$q95 > 0
b_as_d <- merge(picks[picks$truth == "b" & picks$largest == "d", ], alpha)

cat("Table 1. Fraction of datasets in which the generating model was selected\n")
print(table_1, row.names = FALSE, digits = 3)
cat("\nTable S5. Model with the largest elpd\n")
print(selection_largest)
cat("\nTable S6. Model chosen by the one-standard-error rule\n")
print(selection_one_se)
cat("\nOne-standard-error rule recovered", sum(picks$one_se_rule == picks$truth), "of", nrow(picks), "\n")
cat("Truth b, model d selected, 90% interval for alpha contains zero in",
    sum(b_as_d$contains_zero), "of", nrow(b_as_d), "\n")
cat("Truth d, 90% interval for alpha excludes zero in",
    sum(!alpha$contains_zero[alpha$truth == "d"]), "of", sum(alpha$truth == "d"), "\n")

write.csv(table_1, file.path(out_dir, "table_1_selection.csv"), row.names = FALSE)
write.csv(as.data.frame.matrix(selection_largest), file.path(out_dir, "table_s5_largest_elpd.csv"))
write.csv(as.data.frame.matrix(selection_one_se), file.path(out_dir, "table_s6_one_se_rule.csv"))

retest <- read_runs("retest")
recovery <- stack_cells(retest, "summaries")
recovery <- recovery[recovery$variable %in% c("sigma_err", "nu", "log_nu_minus_two"), ]

true_value <- function(variable, truth) {
  nu <- if (truth == "b") sim$nu_b else sim$nu_d
  switch(variable, sigma_err = sim$sigma_err, nu = nu, log_nu_minus_two = log(nu - 2))
}
recovery$true_value <- mapply(true_value, recovery$variable, recovery$truth)

recovery_table <- do.call(rbind, lapply(
  split(recovery, list(recovery$variable, recovery$truth, recovery$psi), drop = TRUE),
  function(x) {
    error <- x$mean - x$true_value
    median_error <- x$median - x$true_value
    data.frame(
      variable = x$variable[1],
      truth = x$truth[1],
      psi = x$psi[1],
      datasets = nrow(x),
      bias = mean(error),
      mcse = sd(error) / sqrt(nrow(x)),
      median_bias = mean(median_error),
      median_mcse = sd(median_error) / sqrt(nrow(x)),
      rmse = sqrt(mean(error^2)),
      coverage = mean(x$q5 <= x$true_value & x$true_value <= x$q95)
    )
  }
))
recovery_table <- recovery_table[order(recovery_table$variable, recovery_table$truth, recovery_table$psi), ]

sigma <- recovery_table[recovery_table$variable == "sigma_err", ]
mcse_ratio <- tapply(sigma$mcse, sigma$truth, function(x) x[1] / x[length(x)])

diagnostics <- stack_cells(retest, "diagnostics")
energy <- aggregate(
  cbind(low_ebfmi = min_ebfmi < 0.3, divergences = divergences) ~ psi,
  data = diagnostics, FUN = mean
)

cat("\nTables S2 and S7. Recovery by retest probability\n")
print(recovery_table, row.names = FALSE, digits = 3)
cat("\nMeasurement SD within two Monte Carlo SEs of the truth in",
    sum(abs(sigma$bias) <= 2 * sigma$mcse), "of", nrow(sigma), "combinations\n")
cat("Ratio of Monte Carlo SE at psi = 0.1 to psi = 1\n")
print(round(mcse_ratio, 2))
cat("\nShare of fits with E-BFMI below 0.3, and mean divergences per fit\n")
print(energy, row.names = FALSE, digits = 3)

write.csv(recovery_table, file.path(out_dir, "tables_s2_s7_retest_recovery.csv"), row.names = FALSE)
