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
  vector[N] T;
}

model {
  mu_pop ~ normal(prior_mu, 2);
  sigma_pop ~ normal(0, 1.5);
  sigma_err ~ normal(0, 1);
  T ~ normal(mu_pop, sigma_pop);

  x1 ~ normal(T, sigma_err);
  for (m in 1:M) {
    x2[m] ~ normal(T[repeat_idx[m]], sigma_err);
  }
}
