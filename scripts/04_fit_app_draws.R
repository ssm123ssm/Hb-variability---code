args <- commandArgs(trailingOnly = FALSE)
file_arg <- sub("^--file=", "", args[grep("^--file=", args)])
script_dir <- if (length(file_arg)) dirname(normalizePath(file_arg[1])) else getwd()
source(file.path(script_dir, "utils.R"))

set.seed(1)

root <- get_repo_root()
setwd(root)

prior_set <- Sys.getenv("HB_PRIOR_SET", prior_set_default) # Set to "priors_2" to use editable priors.

out_dir <- file.path(root, "app")
ensure_dirs(out_dir)

truth <- list(
  mu = c(14.8, 13.8),
  sigma_trues = c(0.55, 0.60),
  sigma_X = c(0.55, 0.55),
  df = c(5, 5)
)

settings <- list(
  N = 400,
  N_single = 150,
  iter_warmup = 400,
  iter_sampling = 400,
  chains = 2,
  parallel_chains = 2
)

simulate_model2_data <- function(N, N_single, p_female = 0.5, truth) {
  obs_sex <- rbinom(N, 1, p_female)
  single_sex <- rbinom(N_single, 1, p_female)

  trues_pairs <- numeric(N)
  trues_single <- numeric(N_single)

  for (i in seq_len(N)) {
    s <- obs_sex[i] + 1L
    trues_pairs[i] <- rnorm(1, truth$mu[s], truth$sigma_trues[s])
  }
  for (i in seq_len(N_single)) {
    s <- single_sex[i] + 1L
    trues_single[i] <- rnorm(1, truth$mu[s], truth$sigma_trues[s])
  }

  X1 <- X2 <- numeric(N)
  X1_single <- numeric(N_single)

  for (i in seq_len(N)) {
    s <- obs_sex[i] + 1L
    X1[i] <- trues_pairs[i] + truth$sigma_X[s] * rt(1, df = truth$df[s])
    X2[i] <- trues_pairs[i] + truth$sigma_X[s] * rt(1, df = truth$df[s])
  }
  for (i in seq_len(N_single)) {
    s <- single_sex[i] + 1L
    X1_single[i] <- trues_single[i] + truth$sigma_X[s] * rt(1, df = truth$df[s])
  }

  list(
    N = N,
    N_single = N_single,
    X1 = X1,
    X2 = X2,
    X1_single = X1_single,
    obs_sex = obs_sex,
    single_sex = single_sex
  )
}

synthetic_path <- file.path(root, "data", "synthetic_hb.rds")
if (file.exists(synthetic_path)) {
  dat <- readRDS(synthetic_path)
} else {
  dat <- simulate_model2_data(settings$N, settings$N_single, truth = truth)
}

mod <- cmdstan_model("stan/model2_t_meas.stan")

fit <- mod$sample(
  data = merge_data_with_priors(dat, 2, prior_set),
  seed = 123,
  chains = settings$chains,
  parallel_chains = settings$parallel_chains,
  iter_warmup = settings$iter_warmup,
  iter_sampling = settings$iter_sampling,
  refresh = 0
)

vars <- c("mu[1]", "mu[2]",
          "sigma_trues[1]", "sigma_trues[2]",
          "sigma_X[1]", "sigma_X[2]",
          "df[1]", "df[2]")

draws <- fit$draws(variables = vars)

saveRDS(draws, file.path(out_dir, "m.85.all_high_draws.rds"))

message("Saved app posterior draws to app/m.85.all_high_draws.rds")
