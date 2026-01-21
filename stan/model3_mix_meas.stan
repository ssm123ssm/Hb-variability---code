data {
  int N;
  int N_single;
  array[N] real X1;
  array[N] real X2;
  array[N_single] real X1_single;
  array[N] int obs_sex;
  array[N_single] int single_sex;
  real mu_prior_mean;
  real<lower=0> mu_prior_sd;
  real sigma_trues_prior_mean;
  real<lower=0> sigma_trues_prior_sd;
  real sigma_X1_prior_mean;
  real<lower=0> sigma_X1_prior_sd;
  real sigma_X2_prior_mean;
  real<lower=0> sigma_X2_prior_sd;
  real<lower=0> mix_prop_prior_alpha;
  real<lower=0> mix_prop_prior_beta;
}
parameters {
  array[2] real<lower=0> mu;
  array[2] real<lower=0.05, upper=3> sigma_trues;
  array[2] real<lower=0.05, upper=3> sigma_X1;
  array[2] real<lower=0.05, upper=3> sigma_X2;
  array[N + N_single] real trues;
  real<lower=0, upper=1> mix_prop;
}
model {
  mu ~ normal(mu_prior_mean, mu_prior_sd);
  sigma_trues ~ normal(sigma_trues_prior_mean, sigma_trues_prior_sd);
  sigma_X1 ~ normal(sigma_X1_prior_mean, sigma_X1_prior_sd);
  sigma_X2 ~ normal(sigma_X2_prior_mean, sigma_X2_prior_sd);
  mix_prop ~ beta(mix_prop_prior_alpha, mix_prop_prior_beta);

  for (i in 1:N) {
    int sex = obs_sex[i] + 1;
    trues[i] ~ normal(mu[sex], sigma_trues[sex]);

    target += log_mix(
      mix_prop,
      normal_lpdf(X1[i] | trues[i], sigma_X1[sex]),
      normal_lpdf(X1[i] | trues[i], sigma_X2[sex])
    );
    target += log_mix(
      mix_prop,
      normal_lpdf(X2[i] | trues[i], sigma_X1[sex]),
      normal_lpdf(X2[i] | trues[i], sigma_X2[sex])
    );
  }

  for (i in 1:N_single) {
    int sex = single_sex[i] + 1;
    trues[i + N] ~ normal(mu[sex], sigma_trues[sex]);

    target += log_mix(
      mix_prop,
      normal_lpdf(X1_single[i] | trues[i + N], sigma_X1[sex]),
      normal_lpdf(X1_single[i] | trues[i + N], sigma_X2[sex])
    );
  }
}
