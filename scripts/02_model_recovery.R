args <- commandArgs(trailingOnly = FALSE)
file_arg <- sub("^--file=", "", args[grep("^--file=", args)])
script_dir <- if (length(file_arg)) dirname(normalizePath(file_arg[1])) else getwd()
source(file.path(script_dir, "scripts/utils.R"))

set.seed(1)

root <- get_repo_root()
setwd(root)

prior_set <- Sys.getenv("HB_PRIOR_SET", prior_set_default) # Set to "priors_2" to use editable priors.

out_tables <- file.path(root, "output", "tables")
out_figs <- file.path(root, "output", "figs")
ensure_dirs(c(out_tables, out_figs))

quick_mode <- TRUE

settings <- list(
  N_total = 4000,
  cutoff = 13.0,
  iter_warmup = 1000,
  iter_sampling = 1000,
  chains = 4,
  parallel_chains = 4
)

quick_settings <- list(
  N_total = 400,
  cutoff = 13.0,
  iter_warmup = 300,
  iter_sampling = 300,
  chains = 2,
  parallel_chains = 2
)

if (quick_mode) {
  settings <- quick_settings
}

truths <- list(
  model1 = list(
    mu = c(14.8, 13.8),
    sigma_trues = c(0.55, 0.60),
    sigma_X = c(0.55, 0.55)
  ),
  model2 = list(
    mu = c(14.8, 13.8),
    sigma_trues = c(0.55, 0.60),
    sigma_X = c(0.55, 0.55),
    df = c(5, 5)
  ),
  model3 = list(
    mu = c(14.8, 13.8),
    sigma_trues = c(0.55, 0.60),
    sigma_X1 = c(0.45, 0.45),
    sigma_X2 = c(2.0, 2.2),
    mix_prop = 0.80
  ),
  model4 = list(
    mu_location = c(14.8, 13.8),
    mu_scale = c(0.55, 0.60),
    mu_skew = c(5, -5),
    sigma_X = c(0.55, 0.55),
    df = c(5, 5)
  )
)

stan_files <- list(
  model1 = "stan/model1_normal_meas.stan",
  model2 = "stan/model2_t_meas.stan",
  model3 = "stan/model3_mix_meas.stan",
  model4 = "stan/model4_skew_t_meas.stan"
)

mods <- list(
  model1 = cmdstan_model(stan_files$model1),
  model2 = cmdstan_model(stan_files$model2),
  model3 = cmdstan_model(stan_files$model3),
  model4 = cmdstan_model(stan_files$model4)
)

simulate_model1_data <- function(N_total, cutoff, p_female = 0.5, truth) {
  obs_sex_all <- rbinom(N_total, 1, p_female)
  trues_all <- numeric(N_total)

  for (i in seq_len(N_total)) {
    s <- obs_sex_all[i] + 1L
    trues_all[i] <- rnorm(1, truth$mu[s], truth$sigma_trues[s])
  }

  X1_all <- numeric(N_total)
  for (i in seq_len(N_total)) {
    s <- obs_sex_all[i] + 1L
    X1_all[i] <- rnorm(1, trues_all[i], truth$sigma_X[s])
  }

  idx_pairs <- which(X1_all < cutoff)
  idx_single <- setdiff(seq_len(N_total), idx_pairs)

  X2_pairs <- numeric(length(idx_pairs))
  for (j in seq_along(idx_pairs)) {
    i <- idx_pairs[j]
    s <- obs_sex_all[i] + 1L
    X2_pairs[j] <- rnorm(1, trues_all[i], truth$sigma_X[s])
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

simulate_model2_data <- function(N_total, cutoff, p_female = 0.5, truth) {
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

simulate_model3_data <- function(N_total, cutoff, p_female = 0.5, truth) {
  obs_sex_all <- rbinom(N_total, 1, p_female)
  trues_all <- numeric(N_total)

  for (i in seq_len(N_total)) {
    s <- obs_sex_all[i] + 1L
    trues_all[i] <- rnorm(1, truth$mu[s], truth$sigma_trues[s])
  }

  draw_mix <- function(x_true, s) {
    if (runif(1) < truth$mix_prop) rnorm(1, x_true, truth$sigma_X1[s]) else rnorm(1, x_true, truth$sigma_X2[s])
  }

  X1_all <- numeric(N_total)
  for (i in seq_len(N_total)) {
    s <- obs_sex_all[i] + 1L
    X1_all[i] <- draw_mix(trues_all[i], s)
  }

  idx_pairs <- which(X1_all < cutoff)
  idx_single <- setdiff(seq_len(N_total), idx_pairs)

  X2_pairs <- numeric(length(idx_pairs))
  for (j in seq_along(idx_pairs)) {
    i <- idx_pairs[j]
    s <- obs_sex_all[i] + 1L
    X2_pairs[j] <- draw_mix(trues_all[i], s)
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

simulate_model4_data <- function(N_total, cutoff, p_female = 0.5, truth) {
  obs_sex_all <- rbinom(N_total, 1, p_female)
  trues_all <- numeric(N_total)

  for (i in seq_len(N_total)) {
    s <- obs_sex_all[i] + 1L
    trues_all[i] <- sn::rsn(1, xi = truth$mu_location[s], omega = truth$mu_scale[s], alpha = truth$mu_skew[s])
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

extract_draws_df <- function(fit, model_id) {
  if (model_id == 1) {
    vars <- c("mu[1]", "mu[2]",
              "sigma_trues[1]", "sigma_trues[2]",
              "sigma_X[1]", "sigma_X[2]")
  } else if (model_id == 2) {
    vars <- c("mu[1]", "mu[2]",
              "sigma_trues[1]", "sigma_trues[2]",
              "sigma_X[1]", "sigma_X[2]",
              "df[1]", "df[2]")
  } else if (model_id == 3) {
    vars <- c("mu[1]", "mu[2]",
              "sigma_trues[1]", "sigma_trues[2]",
              "sigma_X1[1]", "sigma_X1[2]",
              "sigma_X2[1]", "sigma_X2[2]",
              "mix_prop")
  } else if (model_id == 4) {
    vars <- c("mu_location[1]", "mu_location[2]",
              "mu_scale[1]", "mu_scale[2]",
              "mu_skew[1]", "mu_skew[2]",
              "sigma_X[1]", "sigma_X[2]",
              "df[1]", "df[2]")
  } else stop("model_id must be 1..4")

  as_draws_df(fit$draws(variables = vars))
}

summ_draws <- function(draws_df, truth_named) {
  pars <- intersect(names(truth_named), colnames(draws_df))
  map_dfr(pars, function(p) {
    v <- draws_df[[p]]
    lo <- quantile(v, 0.025)
    hi <- quantile(v, 0.975)
    tibble(
      param = p,
      truth = truth_named[[p]],
      mean = mean(v),
      med = median(v),
      lo95 = lo,
      hi95 = hi,
      cover95 = (truth_named[[p]] >= lo && truth_named[[p]] <= hi),
      err_mean = mean(v) - truth_named[[p]]
    )
  })
}

truth_for_model <- function(model_id, truth) {
  if (model_id == 1) {
    list(
      "mu[1]" = truth$mu[1],
      "mu[2]" = truth$mu[2],
      "sigma_trues[1]" = truth$sigma_trues[1],
      "sigma_trues[2]" = truth$sigma_trues[2],
      "sigma_X[1]" = truth$sigma_X[1],
      "sigma_X[2]" = truth$sigma_X[2]
    )
  } else if (model_id == 2) {
    list(
      "mu[1]" = truth$mu[1],
      "mu[2]" = truth$mu[2],
      "sigma_trues[1]" = truth$sigma_trues[1],
      "sigma_trues[2]" = truth$sigma_trues[2],
      "sigma_X[1]" = truth$sigma_X[1],
      "sigma_X[2]" = truth$sigma_X[2],
      "df[1]" = truth$df[1],
      "df[2]" = truth$df[2]
    )
  } else if (model_id == 3) {
    list(
      "mu[1]" = truth$mu[1],
      "mu[2]" = truth$mu[2],
      "sigma_trues[1]" = truth$sigma_trues[1],
      "sigma_trues[2]" = truth$sigma_trues[2],
      "sigma_X1[1]" = truth$sigma_X1[1],
      "sigma_X1[2]" = truth$sigma_X1[2],
      "sigma_X2[1]" = truth$sigma_X2[1],
      "sigma_X2[2]" = truth$sigma_X2[2],
      "mix_prop" = truth$mix_prop
    )
  } else if (model_id == 4) {
    list(
      "mu_location[1]" = truth$mu_location[1],
      "mu_location[2]" = truth$mu_location[2],
      "mu_scale[1]" = truth$mu_scale[1],
      "mu_scale[2]" = truth$mu_scale[2],
      "mu_skew[1]" = truth$mu_skew[1],
      "mu_skew[2]" = truth$mu_skew[2],
      "sigma_X[1]" = truth$sigma_X[1],
      "sigma_X[2]" = truth$sigma_X[2],
      "df[1]" = truth$df[1],
      "df[2]" = truth$df[2]
    )
  } else stop("model_id must be 1..4")
}

run_recovery <- function(model_id, settings, truth, prior_set) {
  dat <- if (model_id == 1) {
    simulate_model1_data(settings$N_total, settings$cutoff, truth = truth)
  } else if (model_id == 2) {
    simulate_model2_data(settings$N_total, settings$cutoff, truth = truth)
  } else if (model_id == 3) {
    simulate_model3_data(settings$N_total, settings$cutoff, truth = truth)
  } else if (model_id == 4) {
    simulate_model4_data(settings$N_total, settings$cutoff, truth = truth)
  } else stop("model_id must be 1..4")

  fit <- mods[[paste0("model", model_id)]]$sample(
    data = merge_data_with_priors(dat, model_id, prior_set),
    seed = 123 + model_id,
    chains = settings$chains,
    parallel_chains = settings$parallel_chains,
    iter_warmup = settings$iter_warmup,
    iter_sampling = settings$iter_sampling,
    refresh = 0
  )

  draws_df <- extract_draws_df(fit, model_id)
  truth_named <- truth_for_model(model_id, truth)
  rec_table <- summ_draws(draws_df, truth_named)

  list(table = rec_table, fit = fit)
}

results <- list(
  model1 = run_recovery(1, settings, truths$model1, prior_set),
  model2 = run_recovery(2, settings, truths$model2, prior_set),
  model3 = run_recovery(3, settings, truths$model3, prior_set),
  model4 = run_recovery(4, settings, truths$model4, prior_set)
)

walk2(results, names(results), function(res, nm) {
  write_csv(res$table, file.path(out_tables, paste0(nm, "_recovery_table.csv")))

  rec_plot <- ggplot(res$table, aes(x = param, y = mean)) +
    geom_hline(aes(yintercept = truth), linetype = 2) +
    geom_errorbar(aes(ymin = lo95, ymax = hi95), width = 0.2) +
    geom_point(size = 2) +
    coord_flip() +
    labs(x = NULL, y = "Posterior mean (95% interval); dashed = truth") +
    theme_minimal() +
    theme(panel.grid.minor = element_blank())

  ggsave(file.path(out_figs, paste0(nm, "_recovery_plot.png")), rec_plot, width = 7, height = 4, dpi = 300)
})

message("Saved recovery tables and plots to output/. ")
