args <- commandArgs(trailingOnly = FALSE)
file_arg <- sub("^--file=", "", args[grep("^--file=", args)])
script_dir <- if (length(file_arg)) dirname(normalizePath(file_arg[1])) else getwd()
source(file.path(script_dir, "utils.R"))

set.seed(1)

root <- get_repo_root()
setwd(root)

prior_set <- Sys.getenv("HB_PRIOR_SET", prior_set_default) # Set to "priors_2" to use editable priors.

out_tables <- file.path(root, "output", "tables")
out_figs <- file.path(root, "output", "figs")
ensure_dirs(c(out_tables, out_figs))

quick_mode <- TRUE

settings <- list(
  N_total = 2000,
  cutoff = 13.0,
  K = 5,
  iter_warmup = 1000,
  iter_sampling = 1000,
  chains = 4,
  parallel_chains = 4,
  S_draws = 200,
  R_latent = 200
)

quick_settings <- list(
  N_total = 400,
  cutoff = 13.0,
  K = 3,
  iter_warmup = 300,
  iter_sampling = 300,
  chains = 2,
  parallel_chains = 2,
  S_draws = 80,
  R_latent = 80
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

make_units <- function(dat) {
  units <- vector("list", length = dat$N + dat$N_single)
  k <- 1

  for (i in seq_len(dat$N)) {
    units[[k]] <- list(
      type = "pair",
      sex = dat$obs_sex[i] + 1L,
      y1 = dat$X1[i],
      y2 = dat$X2[i]
    )
    k <- k + 1
  }

  for (i in seq_len(dat$N_single)) {
    units[[k]] <- list(
      type = "single",
      sex = dat$single_sex[i] + 1L,
      y1 = dat$X1_single[i]
    )
    k <- k + 1
  }
  units
}

split_data_by_units <- function(dat_full, idx_units_train) {
  idx_pairs_train <- idx_units_train[idx_units_train <= dat_full$N]
  idx_sing_train <- idx_units_train[idx_units_train > dat_full$N] - dat_full$N

  idx_pairs_valid <- setdiff(seq_len(dat_full$N), idx_pairs_train)
  idx_sing_valid <- setdiff(seq_len(dat_full$N_single), idx_sing_train)

  dat_train <- list(
    N = length(idx_pairs_train),
    N_single = length(idx_sing_train),
    X1 = if (length(idx_pairs_train)) dat_full$X1[idx_pairs_train] else numeric(0),
    X2 = if (length(idx_pairs_train)) dat_full$X2[idx_pairs_train] else numeric(0),
    X1_single = if (length(idx_sing_train)) dat_full$X1_single[idx_sing_train] else numeric(0),
    obs_sex = if (length(idx_pairs_train)) dat_full$obs_sex[idx_pairs_train] else integer(0),
    single_sex = if (length(idx_sing_train)) dat_full$single_sex[idx_sing_train] else integer(0)
  )

  dat_valid <- list(
    N = length(idx_pairs_valid),
    N_single = length(idx_sing_valid),
    X1 = if (length(idx_pairs_valid)) dat_full$X1[idx_pairs_valid] else numeric(0),
    X2 = if (length(idx_pairs_valid)) dat_full$X2[idx_pairs_valid] else numeric(0),
    X1_single = if (length(idx_sing_valid)) dat_full$X1_single[idx_sing_valid] else numeric(0),
    obs_sex = if (length(idx_pairs_valid)) dat_full$obs_sex[idx_pairs_valid] else integer(0),
    single_sex = if (length(idx_sing_valid)) dat_full$single_sex[idx_sing_valid] else integer(0)
  )

  list(train = dat_train, valid = dat_valid)
}

simulate_dataset <- function(true_model, N_total, cutoff, p_female = 0.5, truth) {
  obs_sex_all <- rbinom(N_total, 1, p_female)
  trues_all <- numeric(N_total)

  if (true_model %in% c(1, 2, 3)) {
    for (i in seq_len(N_total)) {
      s <- obs_sex_all[i] + 1L
      trues_all[i] <- rnorm(1, truth$mu[s], truth$sigma_trues[s])
    }
  } else if (true_model == 4) {
    for (i in seq_len(N_total)) {
      s <- obs_sex_all[i] + 1L
      trues_all[i] <- sn::rsn(1, xi = truth$mu_location[s], omega = truth$mu_scale[s], alpha = truth$mu_skew[s])
    }
  } else stop("true_model must be 1..4")

  X1_all <- numeric(N_total)
  for (i in seq_len(N_total)) {
    s <- obs_sex_all[i] + 1L
    if (true_model == 1) {
      X1_all[i] <- rnorm(1, trues_all[i], truth$sigma_X[s])
    } else if (true_model == 2) {
      X1_all[i] <- trues_all[i] + truth$sigma_X[s] * rt(1, df = truth$df[s])
    } else if (true_model == 3) {
      if (runif(1) < truth$mix_prop) {
        X1_all[i] <- rnorm(1, trues_all[i], truth$sigma_X1[s])
      } else {
        X1_all[i] <- rnorm(1, trues_all[i], truth$sigma_X2[s])
      }
    } else if (true_model == 4) {
      X1_all[i] <- trues_all[i] + truth$sigma_X[s] * rt(1, df = truth$df[s])
    }
  }

  idx_pairs <- which(X1_all < cutoff)
  idx_single <- setdiff(seq_len(N_total), idx_pairs)

  X2_pairs <- numeric(length(idx_pairs))
  for (j in seq_along(idx_pairs)) {
    i <- idx_pairs[j]
    s <- obs_sex_all[i] + 1L
    if (true_model == 1) {
      X2_pairs[j] <- rnorm(1, trues_all[i], truth$sigma_X[s])
    } else if (true_model == 2) {
      X2_pairs[j] <- trues_all[i] + truth$sigma_X[s] * rt(1, df = truth$df[s])
    } else if (true_model == 3) {
      if (runif(1) < truth$mix_prop) {
        X2_pairs[j] <- rnorm(1, trues_all[i], truth$sigma_X1[s])
      } else {
        X2_pairs[j] <- rnorm(1, trues_all[i], truth$sigma_X2[s])
      }
    } else if (true_model == 4) {
      X2_pairs[j] <- trues_all[i] + truth$sigma_X[s] * rt(1, df = truth$df[s])
    }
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

log_p_unit_given_theta <- function(unit, theta, model_id, R_latent = 200) {
  sex <- unit$sex

  if (model_id %in% c(1, 2, 3)) {
    x_draws <- rnorm(R_latent, theta$mu[sex], theta$sigma_trues[sex])
  } else if (model_id == 4) {
    x_draws <- sn::rsn(R_latent,
                       xi = theta$mu_location[sex],
                       omega = theta$mu_scale[sex],
                       alpha = theta$mu_skew[sex])
  } else stop("model_id must be 1..4")

  ll_r <- numeric(R_latent)
  for (r in seq_len(R_latent)) {
    x <- x_draws[r]

    if (model_id == 1) {
      sig <- theta$sigma_X[sex]
      l1 <- dnorm(unit$y1, mean = x, sd = sig, log = TRUE)
      if (unit$type == "pair") {
        l2 <- dnorm(unit$y2, mean = x, sd = sig, log = TRUE)
        ll_r[r] <- l1 + l2
      } else {
        ll_r[r] <- l1
      }
    } else if (model_id == 2) {
      df <- theta$df[sex]
      sig <- theta$sigma_X[sex]
      l1 <- log_dt_loc_scale(unit$y1, df = df, loc = x, scale = sig)
      if (unit$type == "pair") {
        l2 <- log_dt_loc_scale(unit$y2, df = df, loc = x, scale = sig)
        ll_r[r] <- l1 + l2
      } else {
        ll_r[r] <- l1
      }
    } else if (model_id == 3) {
      sig1 <- theta$sigma_X1[sex]
      sig2 <- theta$sigma_X2[sex]
      mix <- theta$mix_prop
      l1 <- log_mix_norm(unit$y1, loc = x, sd1 = sig1, sd2 = sig2, mix = mix)
      if (unit$type == "pair") {
        l2 <- log_mix_norm(unit$y2, loc = x, sd1 = sig1, sd2 = sig2, mix = mix)
        ll_r[r] <- l1 + l2
      } else {
        ll_r[r] <- l1
      }
    } else if (model_id == 4) {
      df <- theta$df[sex]
      sig <- theta$sigma_X[sex]
      l1 <- log_dt_loc_scale(unit$y1, df = df, loc = x, scale = sig)
      if (unit$type == "pair") {
        l2 <- log_dt_loc_scale(unit$y2, df = df, loc = x, scale = sig)
        ll_r[r] <- l1 + l2
      } else {
        ll_r[r] <- l1
      }
    }
  }

  log_mean_exp(ll_r)
}

clppd_validation <- function(units_valid, draws_df, model_id, S_draws = 200, R_latent = 200) {
  n_draws <- nrow(draws_df)
  if (n_draws < 10) stop("Too few posterior draws; increase iter_sampling.")
  S <- min(S_draws, n_draws)
  idx <- sample.int(n_draws, size = S, replace = FALSE)

  get2 <- function(d, nm) c(d[[paste0(nm, "[1]")]], d[[paste0(nm, "[2]")]])

  clppd_sum <- 0.0
  for (unit in units_valid) {
    log_p_s <- numeric(S)

    for (s in seq_len(S)) {
      d <- draws_df[idx[s], ]

      theta <- list()
      if (model_id %in% c(1, 2, 3)) {
        theta$mu <- get2(d, "mu")
        theta$sigma_trues <- get2(d, "sigma_trues")
      }
      if (model_id %in% c(1, 2)) {
        theta$sigma_X <- get2(d, "sigma_X")
      }
      if (model_id == 2) {
        theta$df <- get2(d, "df")
      }
      if (model_id == 3) {
        theta$sigma_X1 <- get2(d, "sigma_X1")
        theta$sigma_X2 <- get2(d, "sigma_X2")
        theta$mix_prop <- as.numeric(d[["mix_prop"]])
      }
      if (model_id == 4) {
        theta$mu_location <- get2(d, "mu_location")
        theta$mu_scale <- get2(d, "mu_scale")
        theta$mu_skew <- get2(d, "mu_skew")
        theta$sigma_X <- get2(d, "sigma_X")
        theta$df <- get2(d, "df")
      }

      log_p_s[s] <- log_p_unit_given_theta(unit, theta, model_id, R_latent = R_latent)
    }

    clppd_sum <- clppd_sum + log_mean_exp(log_p_s)
  }

  clppd_sum
}

fit_model_on_training <- function(model_id, dat_train, settings, seed, prior_set) {
  mods[[paste0("model", model_id)]]$sample(
    data = merge_data_with_priors(dat_train, model_id, prior_set),
    seed = seed,
    chains = settings$chains,
    parallel_chains = settings$parallel_chains,
    iter_warmup = settings$iter_warmup,
    iter_sampling = settings$iter_sampling,
    refresh = 0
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

run_cv_once <- function(dat_full, settings) {
  n_units <- dat_full$N + dat_full$N_single
  folds <- sample(rep(seq_len(settings$K), length.out = n_units))

  clppd_mat <- matrix(NA_real_, nrow = settings$K, ncol = 4,
                      dimnames = list(paste0("fold", seq_len(settings$K)), paste0("fit_model", 1:4)))

  for (k in seq_len(settings$K)) {
    idx_train <- which(folds != k)
    split <- split_data_by_units(dat_full, idx_units_train = idx_train)

    dat_train <- split$train
    dat_valid <- split$valid
    units_valid <- make_units(dat_valid)

    for (m in 1:4) {
      fit <- fit_model_on_training(
        model_id = m,
        dat_train = dat_train,
        settings = settings,
        seed = 100 + 10 * k + m,
        prior_set = prior_set
      )

      draws_df <- extract_draws_df(fit, model_id = m)

      clppd_mat[k, m] <- clppd_validation(
        units_valid = units_valid,
        draws_df = draws_df,
        model_id = m,
        S_draws = settings$S_draws,
        R_latent = settings$R_latent
      )

      message(sprintf("Fold %d, fit model %d: cLPPD = %.1f", k, m, clppd_mat[k, m]))
    }
  }

  list(
    clppd_by_fold = clppd_mat,
    clppd_total = colSums(clppd_mat)
  )
}

run_cv_all <- function(settings, truths) {
  results <- vector("list", 4)

  for (true_m in 1:4) {
    message(sprintf("Simulating TRUE model = %d", true_m))

    dat <- simulate_dataset(
      true_model = true_m,
      N_total = settings$N_total,
      cutoff = settings$cutoff,
      truth = truths[[paste0("model", true_m)]]
    )

    cv <- run_cv_once(dat, settings)
    results[[true_m]] <- cv

    message("\nTotal cLPPD (higher is better):")
    print(cv$clppd_total)
    message(sprintf("Winner: fit model %d", which.max(cv$clppd_total)))
  }

  names(results) <- paste0("true_model", 1:4)
  results
}

results <- run_cv_all(settings, truths)

summary_tbl <- map_dfr(results, function(res) {
  tibble(
    fit_model = paste0("fit_model", 1:4),
    clppd = as.numeric(res$clppd_total)
  )
}, .id = "true_model") %>%
  group_by(true_model) %>%
  mutate(winner = fit_model[which.max(clppd)]) %>%
  ungroup()

write_csv(summary_tbl, file.path(out_tables, "cv_clppd_summary.csv"))

summary_tbl_plot <- summary_tbl %>%
  group_by(true_model) %>%
  mutate(delta = clppd - max(clppd)) %>%
  ungroup() %>%
  mutate(
    fit_model = factor(fit_model,
                       levels = paste0("fit_model", 1:4),
                       labels = paste0("Model ", letters[1:4])),
    true_model = factor(true_model,
                        levels = paste0("true_model", 1:4),
                        labels = paste0("Model ", letters[1:4]))
  )

clppd_plot <- ggplot(summary_tbl_plot,
                     aes(x = fit_model, y = true_model, fill = delta)) +
  geom_tile(color = "white") +
  geom_text(aes(label = sprintf("%.1f", delta)), size = 3) +
  scale_fill_gradient(low = "#D73027", high = "white",
                      limits = c(min(summary_tbl_plot$delta), 0)) +
  labs(x = "Fitted model", y = "True model",
       fill = "cLPPD\n(Delta vs best)") +
  theme_minimal() +
  theme(panel.grid = element_blank())


ggsave(file.path(out_figs, "cv_clppd_regret_heatmap.png"), clppd_plot, width = 7, height = 4, dpi = 300)

message("Saved CV outputs to output/. ")
