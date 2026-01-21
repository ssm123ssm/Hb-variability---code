args <- commandArgs(trailingOnly = FALSE)
file_arg <- sub("^--file=", "", args[grep("^--file=", args)])
script_dir <- if (length(file_arg)) dirname(normalizePath(file_arg[1])) else getwd()
source(file.path(script_dir, "scripts/utils.R"))

set.seed(1)

root <- get_repo_root()
setwd(root)

out_dir <- file.path(root, "data")
ensure_dirs(out_dir)
out_figs <- file.path(root, "output", "figs")
ensure_dirs(out_figs)

settings <- list(
  N_total = 2000,
  cutoff = 13.0,
  p_female = 0.5
)

truth <- list(
  mu = c(14.8, 13.8),
  sigma_trues = c(0.55, 0.60),
  sigma_X = c(0.55, 0.55),
  df = c(5, 5)
)

simulate_model2_data <- function(N_total, cutoff, p_female, truth) {
  obs_sex_all <- rbinom(N_total, 1, p_female)
  trues_all <- numeric(N_total)

  for (i in seq_len(N_total)) {
    s <- obs_sex_all[i] + 1L
    trues_all[i] <- rnorm(1, truth$mu[s], truth$sigma_trues[s])
  }

  X1_all <- numeric(N_total)
  for (i in seq_len(N_total)) {
    s <- obs_sex_all[i] + 1L
    X1_all[i] <- trues_all[i] + truth$sigma_X[s] * rt(1, df = truth$df[s])
  }

  idx_pairs <- which(X1_all < cutoff)
  idx_single <- setdiff(seq_len(N_total), idx_pairs)

  X2_pairs <- numeric(length(idx_pairs))
  for (j in seq_along(idx_pairs)) {
    i <- idx_pairs[j]
    s <- obs_sex_all[i] + 1L
    X2_pairs[j] <- trues_all[i] + truth$sigma_X[s] * rt(1, df = truth$df[s])
  }

  list(
    N = length(idx_pairs),
    N_single = length(idx_single),
    X1 = X1_all[idx_pairs],
    X2 = X2_pairs,
    X1_single = X1_all[idx_single],
    obs_sex = obs_sex_all[idx_pairs],
    single_sex = obs_sex_all[idx_single]
  )
}

data <- simulate_model2_data(
  N_total = settings$N_total,
  cutoff = settings$cutoff,
  p_female = settings$p_female,
  truth = truth
)

saveRDS(data, file.path(out_dir, "synthetic_hb.rds"))

pairs_df <- tibble(
  X1 = data$X1,
  X2 = data$X2,
  sex = data$obs_sex
)

single_df <- tibble(
  X1 = data$X1_single,
  sex = data$single_sex
)

write_csv(pairs_df, file.path(out_dir, "synthetic_pairs.csv"))
write_csv(single_df, file.path(out_dir, "synthetic_single.csv"))

sex_labels <- c("Male", "Female")

pairs_plot <- ggplot(pairs_df, aes(x = X1, y = X2, color = factor(sex, labels = sex_labels))) +
  geom_point(alpha = 0.4, size = 1.2) +
  labs(x = "X1 (g/dL)", y = "X2 (g/dL)", color = "Sex") +
  theme_minimal()

ggsave(file.path(out_figs, "synthetic_pairs_scatter.png"), pairs_plot, width = 6, height = 5, dpi = 300)

long_pairs <- pairs_df %>%
  pivot_longer(cols = c(X1, X2), names_to = "measurement", values_to = "value")

pair_density <- ggplot(long_pairs, aes(x = value, fill = measurement)) +
  geom_density(alpha = 0.5) +
  labs(x = "Hb (g/dL)", y = "Density", fill = "Measure") +
  theme_minimal()

ggsave(file.path(out_figs, "synthetic_pairs_density.png"), pair_density, width = 6, height = 4, dpi = 300)

single_density <- ggplot(single_df, aes(x = X1, fill = factor(sex, labels = sex_labels))) +
  geom_density(alpha = 0.5) +
  labs(x = "Hb (g/dL)", y = "Density", fill = "Sex") +
  theme_minimal()

ggsave(file.path(out_figs, "synthetic_single_density.png"), single_density, width = 6, height = 4, dpi = 300)

message("Saved synthetic data to data/synthetic_hb.rds and CSVs.")
