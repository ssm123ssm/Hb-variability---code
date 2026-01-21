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

compute_components <- function(y1, y2 = NA, sex_new = 1, cutoff = 13, seed = 123) {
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
  weights_norm <- weights / sum(weights)
  theta_resampled <- sample(theta_samples, size = S, replace = TRUE, prob = weights_norm)
  list(theta = theta_samples, weights = weights, posterior = theta_resampled,
       prob = mean(theta_resampled > cutoff))
}

make_prior_plot <- function(theta_samples, cutoff, y1, y2 = NA, title = "", subtitle = "") {
  df <- data.frame(theta = theta_samples)
  p <- ggplot(df, aes(x = theta)) +
    geom_density(fill = pal[1], alpha = 0.4, linewidth = 0.6) +
    geom_vline(xintercept = cutoff, color = "red", linetype = "dashed") +
    geom_vline(xintercept = y1, color = "black", linetype = "dashed") +
    labs(title = title, subtitle = subtitle, x = "True Hb (g/dL)", y = "Prior density")
  if (!is.na(y2)) {
    p <- p + geom_vline(xintercept = y2, color = "black", linetype = "dashed")
  }
  p
}

make_like_plot <- function(theta_samples, weights, cutoff, y1, y2 = NA) {
  df <- data.frame(theta = theta_samples, weight = weights)
  df$weight <- df$weight / max(df$weight)
  p <- ggplot(df, aes(x = theta, y = weight)) +
    geom_point(alpha = 0.4, size = 0.7, color = pal[2]) +
    geom_vline(xintercept = cutoff, color = "red", linetype = "dashed") +
    geom_vline(xintercept = y1, color = "black", linetype = "dashed") +
    labs(x = "True Hb (g/dL)", y = "Relative weight")
  if (!is.na(y2)) {
    p <- p + geom_vline(xintercept = y2, color = "black", linetype = "dashed")
  }
  p
}

make_post_plot <- function(theta_samples, cutoff, y1, y2 = NA, prob = NA_real_) {
  df <- data.frame(theta = theta_samples)
  p <- ggplot(df, aes(x = theta)) +
    geom_density(fill = pal[2], alpha = 0.35, linewidth = 0.6) +
    geom_vline(xintercept = cutoff, color = "red", linetype = "dashed") +
    geom_vline(xintercept = y1, color = "black", linetype = "dashed") +
    labs(x = "True Hb (g/dL)", y = "Posterior density")
  if (!is.na(y2)) {
    p <- p + geom_vline(xintercept = y2, color = "black", linetype = "dashed")
  }
  if (!is.na(prob)) {
    p <- p + annotate(
      "text",
      x = cutoff + 0.35,
      y = Inf,
      label = sprintf("P(True Hb > cutoff) = %.1f%%", 100 * prob),
      hjust = 0,
      vjust = 1.2,
      size = 3.0
    )
  }
  p
}

scenarios <- list(
  A = list(y1 = 12.8, y2 = NA, label = "Scenario A"),
  B = list(y1 = 12.8, y2 = 12.4, label = "Scenario B"),
  C = list(y1 = 12.8, y2 = 13.2, label = "Scenario C")
)

components <- lapply(scenarios, function(sc) {
  compute_components(sc$y1, sc$y2)
})

all_theta <- unlist(lapply(components, function(res) res$theta))
all_post <- unlist(lapply(components, function(res) res$posterior))
range_x <- range(c(all_theta, all_post))

plots <- Map(function(sc, res) {
  meas <- if (is.na(sc$y2)) {
    sprintf("Cutoff = 13.0; y_1 = %.1f", sc$y1)
  } else {
    sprintf("Cutoff = 13.0; y_1 = %.1f, y_2 = %.1f", sc$y1, sc$y2)
  }
  prior <- make_prior_plot(res$theta, 13, sc$y1, sc$y2,
                           title = sc$label, subtitle = meas) +
    coord_cartesian(xlim = range_x)
  like <- make_like_plot(res$theta, res$weights, 13, sc$y1, sc$y2) +
    coord_cartesian(xlim = range_x)
  post <- make_post_plot(res$posterior, 13, sc$y1, sc$y2, prob = res$prob) +
    coord_cartesian(xlim = range_x)
  plot_grid(prior, like, post, ncol = 1, align = "v")
}, scenarios, components)

panel <- plot_grid(plots$A, plots$B, plots$C, ncol = 3, align = "h")

ggsave(file.path(out_figs, "app_example_prior_likelihood_posterior_panel.png"), panel, width = 12, height = 9, dpi = 300)
