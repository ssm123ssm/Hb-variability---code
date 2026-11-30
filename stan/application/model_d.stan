functions {
  real individual_skewnormal_t_lpdf(
      real x1_i, real x2_i, int R_i,
      real xi, real omega, real alpha, real s, real nu,
      vector gh_nodes, vector gh_log_weights) {
    int Q = num_elements(gh_nodes);
    vector[Q] terms;
    for (q in 1:Q) {
      real z = gh_nodes[q];
      real latent_t = xi + omega * z;
      terms[q] = gh_log_weights[q] + log(2)
                 + normal_lcdf(alpha * z | 0, 1)
                 + student_t_lpdf(x1_i | nu, latent_t, s);
      if (R_i == 1) {
        terms[q] += student_t_lpdf(x2_i | nu, latent_t, s);
      }
    }
    return log_sum_exp(terms);
  }
}

data {
  int<lower=1> N;
  vector[N] x1;
  vector[N] x2;
  array[N] int<lower=0, upper=1> R;
  array[N] int<lower=1, upper=2> sex;
  array[N] int<lower=1> frequency;
  int<lower=10> Q;
  vector[Q] gh_nodes;
  vector[Q] gh_log_weights;
}

parameters {
  vector<lower=0>[2] xi;
  vector<lower=0.2, upper=20>[2] omega;
  vector<lower=-5, upper=5>[2] alpha;
  vector<lower=0.2, upper=2>[2] s;
  vector<lower=2.01, upper=30>[2] nu;
}

model {
  xi ~ normal(15, 2);
  omega ~ normal(1, 2);
  alpha ~ normal(0, 2);
  s ~ normal(1, 2);
  nu ~ gamma(2, 0.1);

  for (i in 1:N) {
    int sx = sex[i];
    target += frequency[i] * individual_skewnormal_t_lpdf(
      x1[i] | x2[i], R[i], xi[sx], omega[sx], alpha[sx], s[sx], nu[sx],
      gh_nodes, gh_log_weights
    );
  }
}

