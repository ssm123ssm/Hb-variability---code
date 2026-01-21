args <- commandArgs(trailingOnly = FALSE)
file_arg <- sub("^--file=", "", args[grep("^--file=", args)])
script_dir <- if (length(file_arg)) dirname(normalizePath(file_arg[1])) else getwd()
source(file.path(script_dir, "utils.R"))

suppressPackageStartupMessages({
  library(ggplot2)
  library(posterior)
  library(cowplot)
  library(RColorBrewer)
})

root <- get_repo_root()
setwd(root)

out_figs <- file.path(root, "output", "figs")
ensure_dirs(out_figs)

read_draws <- function(path) {
  posterior::as_draws_df(readRDS(path))
}

draws_matrix <- read_draws("app/m.85.all_high_draws.rds")
mu_samples <- data.frame(draws_matrix$`mu[1]`, draws_matrix$`mu[2]`)
sigma_trues_samples <- data.frame(draws_matrix$`sigma_trues[1]`, draws_matrix$`sigma_trues[2]`)
sigma_X_samples <- data.frame(draws_matrix$`sigma_X[1]`, draws_matrix$`sigma_X[2]`)
df_samples <- data.frame(draws_matrix$`df[1]`, draws_matrix$`df[2]`)
S <- nrow(draws_matrix)

theme_set(theme_minimal())
pal <- RColorBrewer::brewer.pal(8, "Set2")

posterior_samples <- function(y1, y2 = NA, sex_new = 1, cutoff = 13, seed = 123) {
  set.seed(seed)
  theta_samples <- rnorm(S, mu_samples[, sex_new + 1], sigma_trues_samples[, sex_new + 1])
  if (is.na(y2)) {
    weights <- dt((y1 - theta_samples) / sigma_X_samples[, sex_new + 1],
                  df = df_samples[, sex_new + 1]) / sigma_X_samples[, sex_new + 1]
  } else {
    weights <- exp(log(dt((y1 - theta_samples) / sigma_X_samples[, sex_new + 1],
                          df = df_samples[, sex_new + 1]) / sigma_X_samples[, sex_new + 1]) +
                     log(dt((y2 - theta_samples) / sigma_X_samples[, sex_new + 1],
                            df = df_samples[, sex_new + 1]) / sigma_X_samples[, sex_new + 1]))
  }
  weights <- weights / sum(weights)
  theta_resampled <- sample(theta_samples, size = S, replace = TRUE, prob = weights)
  list(samples = theta_resampled, prob = mean(theta_resampled > cutoff))
}

make_plot <- function(samples, y1, y2 = NA, cutoff = 13, label = "") {
  df <- data.frame(theta = samples)
  prob <- mean(samples > cutoff)
  meas <- if (is.na(y2)) {
    sprintf("y_1 = %.1f", y1)
  } else {
    sprintf("y_1 = %.1f, y_2 = %.1f", y1, y2)
  }
  p <- ggplot(df, aes(x = theta)) +
    geom_density(fill = pal[2], alpha = 0.35, linewidth = 0.6) +
    geom_vline(xintercept = cutoff, color = pal[5], linetype = "dashed") +
    geom_vline(xintercept = y1, color = "black", linetype = "dashed") +
    labs(
      title = label,
      subtitle = sprintf("Cutoff = %.1f; %s", cutoff, meas),
      x = "True Hb (g/dL)",
      y = "Density"
    ) +
    annotate(
      "text",
      x = cutoff + 0.05,
      y = Inf,
      label = sprintf("P(True Hb > cutoff) = %.1f%%", 100 * prob),
      hjust = 0,
      vjust = 1.2,
      size = 3.2
    )
  if (!is.na(y2)) {
    p <- p + geom_vline(xintercept = y2, color = "black", linetype = "dashed")
  }
  p
}

scenarios <- list(
  A = list(y1 = 12.8, y2 = NA, label = "Scenario A"),
  B = list(y1 = 12.8, y2 = 12.4, label = "Scenario B"),
  C = list(y1 = 12.8, y2 = 13.2, label = "Scenario C")
)

results <- lapply(scenarios, function(sc) {
  posterior_samples(sc$y1, sc$y2)
})

all_samples <- unlist(lapply(results, function(res) res$samples))
range_x <- range(all_samples)

plots <- Map(function(sc, res) {
  make_plot(res$samples, sc$y1, sc$y2, label = sc$label) +
    coord_cartesian(xlim = range_x)
}, scenarios, results)

panel <- plot_grid(plots$A, plots$B, plots$C, ncol = 1, align = "v")

ggsave(file.path(out_figs, "app_example_panel.png"), panel, width = 6, height = 10.5, dpi = 300)
