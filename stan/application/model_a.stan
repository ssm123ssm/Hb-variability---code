data {
  int<lower=1> N;
  vector[N] x1;
  vector[N] x2;
  array[N] int<lower=0, upper=1> R;
  array[N] int<lower=1, upper=2> sex;
  array[N] int<lower=1> frequency;
}

parameters {
  vector<lower=0>[2] mu;
  vector<lower=0.2, upper=20>[2] sigma_pop;
  vector<lower=0.2, upper=20>[2] sigma_meas;
}

model {
  mu ~ normal(15, 2);
  sigma_pop ~ normal(0, 2);
  sigma_meas ~ normal(0, 2);

  for (i in 1:N) {
    int sx = sex[i];
    real var_x = square(sigma_pop[sx]) + square(sigma_meas[sx]);
    real rho = square(sigma_pop[sx]) / var_x;
    real lp_i = normal_lpdf(x1[i] | mu[sx], sqrt(var_x));
    if (R[i] == 1) {
      real conditional_mean = mu[sx] + rho * (x1[i] - mu[sx]);
      real conditional_sd = sqrt(var_x * (1 - square(rho)));
      lp_i += normal_lpdf(x2[i] | conditional_mean, conditional_sd);
    }
    target += frequency[i] * lp_i;
  }
}

