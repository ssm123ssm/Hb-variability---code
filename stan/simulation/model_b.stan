data {
  int<lower=1> N;
  int<lower=0> M;
  real prior_mu;
  vector[N] x1;
  array[M] int<lower=1, upper=N> repeat_idx;
  vector[M] x2;
}

parameters {
  real mu_pop;
  real<lower=0.02, upper=5> sigma_pop;
  real<lower=0.02, upper=5> sigma_err;
  real<lower=-2.302585, upper=3.871201> log_nu_minus_two;
  vector[N] T;
}

transformed parameters {
  real<lower=2> nu = 2 + exp(log_nu_minus_two);
  real<lower=0> t_scale = sigma_err * sqrt((nu - 2) / nu);
}

model {
  mu_pop ~ normal(prior_mu, 2);
  sigma_pop ~ normal(0, 1.5);
  sigma_err ~ normal(0, 1);
  log_nu_minus_two ~ normal(log(4), 1);
  T ~ normal(mu_pop, sigma_pop);

  x1 ~ student_t(nu, T, t_scale);
  for (m in 1:M) {
    x2[m] ~ student_t(nu, T[repeat_idx[m]], t_scale);
  }
}
