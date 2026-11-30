functions {
  real normal_pair_log_density(real y1, real y2, real mean,
                               real variance1, real variance2,
                               real covariance) {
    real determinant = variance1 * variance2 - square(covariance);
    real d1 = y1 - mean;
    real d2 = y2 - mean;
    real quadratic = (
      variance2 * square(d1) - 2 * covariance * d1 * d2 +
      variance1 * square(d2)
    ) / determinant;
    return -log(2 * pi()) - 0.5 * log(determinant) - 0.5 * quadratic;
  }
}

data {
  int<lower=1> N;
  int<lower=0> M;
  real prior_mu;
  vector[N] x1;
  array[M] int<lower=1, upper=N> repeat_idx;
  vector[M] x2;
}

transformed data {
  array[N] int is_repeated;
  for (i in 1:N) is_repeated[i] = 0;
  for (m in 1:M) is_repeated[repeat_idx[m]] = 1;
}

parameters {
  real mu_pop;
  real<lower=0.02, upper=5> sigma_pop;
  real<lower=0.02, upper=5> sigma_err;
  real<lower=0, upper=0.5> w_out;
  real<lower=-2.995732, upper=2.995732> log_ratio_minus_one;
}

transformed parameters {
  real<lower=1> ratio = 1 + exp(log_ratio_minus_one);
  real<lower=0> sigma1 = sigma_err /
    sqrt((1 - w_out) + w_out * square(ratio));
  real<lower=0> sigma2 = ratio * sigma1;
}

model {
  real population_variance = square(sigma_pop);
  real narrow_variance = population_variance + square(sigma1);
  real broad_variance = population_variance + square(sigma2);

  mu_pop ~ normal(prior_mu, 2);
  sigma_pop ~ normal(0, 1.5);
  sigma_err ~ normal(0, 1);
  w_out / 0.5 ~ beta(2, 8);
  log_ratio_minus_one ~ normal(log(2), 0.8);

  for (i in 1:N) {
    if (is_repeated[i] == 0) {
      target += log_mix(
        w_out,
        normal_lpdf(x1[i] | mu_pop, sqrt(broad_variance)),
        normal_lpdf(x1[i] | mu_pop, sqrt(narrow_variance))
      );
    }
  }

  for (m in 1:M) {
    vector[4] pair_component;
    pair_component[1] = 2 * log1m(w_out) + normal_pair_log_density(
      x1[repeat_idx[m]], x2[m], mu_pop,
      narrow_variance, narrow_variance, population_variance
    );
    pair_component[2] = log1m(w_out) + log(w_out) +
      normal_pair_log_density(
        x1[repeat_idx[m]], x2[m], mu_pop,
        narrow_variance, broad_variance, population_variance
      );
    pair_component[3] = log(w_out) + log1m(w_out) +
      normal_pair_log_density(
        x1[repeat_idx[m]], x2[m], mu_pop,
        broad_variance, narrow_variance, population_variance
      );
    pair_component[4] = 2 * log(w_out) + normal_pair_log_density(
      x1[repeat_idx[m]], x2[m], mu_pop,
      broad_variance, broad_variance, population_variance
    );
    target += log_sum_exp(pair_component);
  }
}
