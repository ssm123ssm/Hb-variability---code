functions {
  real individual_normal_mixture_lpdf(
      real x1_i, real x2_i, int R_i,
      real mu, real sigma_pop, real s1, real s2, real w) {
    vector[2] log_component_weight;
    log_component_weight[1] = log1m(w);
    log_component_weight[2] = log(w);

    if (R_i == 0) {
      vector[2] terms;
      terms[1] = log_component_weight[1]
                 + normal_lpdf(x1_i | mu, sqrt(square(sigma_pop) + square(s1)));
      terms[2] = log_component_weight[2]
                 + normal_lpdf(x1_i | mu, sqrt(square(sigma_pop) + square(s2)));
      return log_sum_exp(terms);
    } else {
      vector[4] terms;
      int pos = 1;
      array[2] real scale;
      scale[1] = s1;
      scale[2] = s2;
      for (k1 in 1:2) {
        for (k2 in 1:2) {
          real var1 = square(sigma_pop) + square(scale[k1]);
          real var2 = square(sigma_pop) + square(scale[k2]);
          real cov12 = square(sigma_pop);
          real conditional_mean = mu + cov12 / var1 * (x1_i - mu);
          real conditional_sd = sqrt(var2 - square(cov12) / var1);
          terms[pos] = log_component_weight[k1] + log_component_weight[k2]
                       + normal_lpdf(x1_i | mu, sqrt(var1))
                       + normal_lpdf(x2_i | conditional_mean, conditional_sd);
          pos += 1;
        }
      }
      return log_sum_exp(terms);
    }
  }
}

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
  array[2] real<lower=0.2, upper=2> sigma_meas_1;
  array[2] real<lower=0, upper=1> gap_fraction;
  real<lower=0, upper=1> w;
}

transformed parameters {
  array[2] real sigma_meas_2;
  for (sx in 1:2) {
    sigma_meas_2[sx] = sigma_meas_1[sx]
                       + gap_fraction[sx] * (2 - sigma_meas_1[sx]);
  }
}

model {
  mu ~ normal(15, 2);
  sigma_pop ~ normal(0, 2);
  sigma_meas_1 ~ normal(0, 2);
  sigma_meas_2 ~ normal(2, 2);
  w ~ beta(2, 2);
  for (sx in 1:2) target += log(2 - sigma_meas_1[sx]);

  for (i in 1:N) {
    int sx = sex[i];
    target += frequency[i] * individual_normal_mixture_lpdf(
      x1[i] | x2[i], R[i], mu[sx], sigma_pop[sx],
      sigma_meas_1[sx], sigma_meas_2[sx], w
    );
  }
}

