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
  real sigma_X_prior_mean;
  real<lower=0> sigma_X_prior_sd;
  real<lower=0> df_prior_shape;
  real<lower=0> df_prior_rate;
}
parameters {
  array[2] real<lower=0> mu;
  array[2] real<lower=0.2, upper=2> sigma_trues;
  array[2] real<lower=0.2, upper=2> sigma_X;
  array[2] real<lower=2, upper=8> df;
  array[N + N_single] real trues;
}
model {
  mu ~ normal(mu_prior_mean, mu_prior_sd);
  sigma_trues ~ normal(sigma_trues_prior_mean, sigma_trues_prior_sd);
  sigma_X ~ normal(sigma_X_prior_mean, sigma_X_prior_sd);
  df ~ gamma(df_prior_shape, df_prior_rate);

  for (i in 1:N) {
    int sex = obs_sex[i] + 1;
    trues[i] ~ normal(mu[sex], sigma_trues[sex]);
    X1[i] ~ student_t(df[sex], trues[i], sigma_X[sex]);
    X2[i] ~ student_t(df[sex], trues[i], sigma_X[sex]);
  }

  for (i in 1:N_single) {
    int sex = single_sex[i] + 1;
    trues[i + N] ~ normal(mu[sex], sigma_trues[sex]);
    X1_single[i] ~ student_t(df[sex], trues[i + N], sigma_X[sex]);
  }
}
