suppressPackageStartupMessages({
  library(cmdstanr)
  library(posterior)
  library(sn)
  library(tidyverse)
})

prior_set_default <- "priors_1"

priors_1 <- list(
  model1 = list(
    mu_prior_mean = 15, mu_prior_sd = 2,
    sigma_trues_prior_mean = 0, sigma_trues_prior_sd = 2,
    sigma_X_prior_mean = 0, sigma_X_prior_sd = 2
  ),
  model2 = list(
    mu_prior_mean = 15, mu_prior_sd = 2,
    sigma_trues_prior_mean = 0, sigma_trues_prior_sd = 2,
    sigma_X_prior_mean = 0, sigma_X_prior_sd = 2,
    df_prior_shape = 2, df_prior_rate = 0.1
  ),
  model3 = list(
    mu_prior_mean = 15, mu_prior_sd = 2,
    sigma_trues_prior_mean = 0, sigma_trues_prior_sd = 2,
    sigma_X1_prior_mean = 0, sigma_X1_prior_sd = 2,
    sigma_X2_prior_mean = 2, sigma_X2_prior_sd = 2,
    mix_prop_prior_alpha = 2, mix_prop_prior_beta = 2
  ),
  model4 = list(
    mu_location_prior_mean = 15, mu_location_prior_sd = 2,
    mu_scale_prior_mean = 1, mu_scale_prior_sd = 2,
    mu_skew_prior_mean = 0, mu_skew_prior_sd = 2,
    sigma_X_prior_mean = 1, sigma_X_prior_sd = 2,
    df_prior_shape = 2, df_prior_rate = 0.1
  )
)

# User-configurable priors (edit as needed before setting prior_set to "priors_2").
priors_2 <- list(
  model1 = list(
    mu_prior_mean = 14.5, mu_prior_sd = 1.0,
    sigma_trues_prior_mean = 0, sigma_trues_prior_sd = 0.5,
    sigma_X_prior_mean = 0, sigma_X_prior_sd = 0.5
  ),
  model2 = list(
    mu_prior_mean = 14.5, mu_prior_sd = 1.0,
    sigma_trues_prior_mean = 0, sigma_trues_prior_sd = 0.5,
    sigma_X_prior_mean = 0, sigma_X_prior_sd = 0.5,
    df_prior_shape = 4, df_prior_rate = 1
  ),
  model3 = list(
    mu_prior_mean = 14.5, mu_prior_sd = 1.0,
    sigma_trues_prior_mean = 0, sigma_trues_prior_sd = 0.5,
    sigma_X1_prior_mean = 0, sigma_X1_prior_sd = 0.5,
    sigma_X2_prior_mean = 0, sigma_X2_prior_sd = 2.0,
    mix_prop_prior_alpha = 8, mix_prop_prior_beta = 2
  ),
  model4 = list(
    mu_location_prior_mean = 14.5, mu_location_prior_sd = 1.0,
    mu_scale_prior_mean = 0, mu_scale_prior_sd = 0.5,
    mu_skew_prior_mean = 0, mu_skew_prior_sd = 5,
    sigma_X_prior_mean = 0, sigma_X_prior_sd = 0.5,
    df_prior_shape = 4, df_prior_rate = 1
  )
)

get_prior_data <- function(model_id, prior_set = Sys.getenv("HB_PRIOR_SET", prior_set_default)) {
  priors <- if (prior_set == "priors_2") priors_2 else priors_1
  key <- paste0("model", model_id)
  if (!key %in% names(priors)) {
    stop("Unknown model_id for priors.")
  }
  priors[[key]]
}

merge_data_with_priors <- function(dat, model_id, prior_set = Sys.getenv("HB_PRIOR_SET", prior_set_default)) {
  c(dat, get_prior_data(model_id, prior_set))
}

get_repo_root <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- sub("^--file=", "", args[grep("^--file=", args)])
  if (length(file_arg)) {
    return(normalizePath(file.path(dirname(file_arg[1]), "..")))
  }
  normalizePath(getwd())
}

ensure_dirs <- function(paths) {
  for (p in paths) {
    dir.create(p, showWarnings = FALSE, recursive = TRUE)
  }
}

log_mean_exp <- function(x) {
  m <- max(x)
  m + log(mean(exp(x - m)))
}

log_dt_loc_scale <- function(y, df, loc, scale) {
  dt((y - loc) / scale, df = df, log = TRUE) - log(scale)
}

log_mix_norm <- function(y, loc, sd1, sd2, mix) {
  a <- log(mix) + dnorm(y, mean = loc, sd = sd1, log = TRUE)
  b <- log(1 - mix) + dnorm(y, mean = loc, sd = sd2, log = TRUE)
  m <- pmax(a, b)
  m + log(exp(a - m) + exp(b - m))
}
