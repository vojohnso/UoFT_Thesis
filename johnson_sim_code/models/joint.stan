// Joint model: outcome + measurement + exposure model, true exposure A latent.
// The measurement error is parameterised by the conditional reliability ratio
//   lambda = sigma_A^2 / (sigma_A^2 + sigma_Z^2)
// and the total SD s of Z given X, so sigma_A^2 = lambda s^2, sigma_Z^2 = (1 - lambda) s^2.
// Only the uniform prior on lambda differs between fits (lambda_lower, lambda_upper).
data {
  int<lower=1> n;
  array[n] int<lower=0> Y;
  vector[n] log_N;
  matrix[n, 4] X;
  vector[n] Z;                       // error-prone exposure

  int<lower=1> nnz;
  vector[nnz] W_w;
  array[nnz] int W_v;
  array[n + 1] int W_u;
  vector[n] D;
  vector[n] eig;

  int<lower=1> K;
  vector[K] a_levels;

  real<lower=0, upper=1> lambda_lower;   // lambda ~ Uniform(lambda_lower, lambda_upper)
  real<lower=0, upper=1> lambda_upper;
}
transformed data {
  // centred confounders, for better mixing; beta0 and gamma0 are recovered below
  row_vector[4] X_mean;
  matrix[n, 4] Xc;
  for (j in 1:4) X_mean[j] = mean(X[, j]);
  Xc = X - rep_matrix(X_mean, n);
}
parameters {
  // outcome model
  real beta0_c;                      // intercept for centred X
  real beta_A1;
  real beta_A2;
  vector[4] beta_X;
  vector[n] eta;                     // log expected count of each area
  real<lower=0> tau;
  real<lower=0, upper=1> alpha;
  // exposure and measurement models
  real gamma0_c;                     // intercept for centred X
  vector[4] gamma;
  real<lower=0> s;
  real<lower=lambda_lower, upper=lambda_upper> lambda;   // bounds give the uniform prior
  vector[n] A;                       // latent true exposure
}
transformed parameters {
  real beta0 = beta0_c - X_mean * beta_X;
  real gamma0 = gamma0_c - X_mean * gamma;
}
model {
  real sigma_A = sqrt(lambda) * s;
  real sigma_Z = sqrt(1 - lambda) * s;
  // eta = log_N + beta0 + beta_A1 (A - 10) + beta_A2 (A - 10)^2 + X beta_X + phi.
  // The counts pin down eta almost exactly, so we sample eta and define phi as the
  // remainder (a shift, so no Jacobian); this mixes much better than sampling phi.
  vector[n] phi = eta - (log_N + beta0_c + beta_A1 * (A - 10) + beta_A2 * square(A - 10)
                         + Xc * beta_X);

  A ~ normal(gamma0_c + Xc * gamma, sigma_A);           // exposure model
  Z ~ normal(A, sigma_Z);                                // classical measurement error
  Y ~ poisson_log(eta);

  target += 0.5 * (n * log(tau) + sum(log1m(alpha * eig))
                   - tau * (dot_product(phi .* D, phi)
                            - alpha * dot_product(phi, csr_matrix_times_vector(n, n, W_w, W_v, W_u, phi))));

  // phi has mean 0 (soft sum-to-zero), so it does not trade off with the intercept
  sum(phi) ~ normal(0, 0.001 * n);

  // priors
  beta0 ~ normal(0, 10);
  beta_A1 ~ normal(0, 1);
  beta_A2 ~ normal(0, 1);
  beta_X ~ normal(0, 10);
  tau ~ gamma(0.01, 0.01);
  alpha ~ beta(2, 1);
  gamma0 ~ normal(0, 10);
  gamma ~ normal(0, 10);
  s ~ normal(0, 5);                  // half-normal because s > 0
}
generated quantities {
  real sigma_A = sqrt(lambda) * s;
  real sigma_Z = sqrt(1 - lambda) * s;
  vector[K] theta;
  real contrast_75_25;
  real contrast_50_25;
  {
    vector[n] phi = eta - (log_N + beta0_c + beta_A1 * (A - 10) + beta_A2 * square(A - 10)
                           + Xc * beta_X);
    vector[n] w = dirichlet_rng(rep_vector(1, n));
    vector[n] lin = log_N + beta0 + X * beta_X + phi;
    for (k in 1:K) {
      theta[k] = dot_product(w, exp(lin + beta_A1 * (a_levels[k] - 10)
                                        + beta_A2 * square(a_levels[k] - 10)));
    }
  }
  contrast_75_25 = theta[3] - theta[1];
  contrast_50_25 = theta[2] - theta[1];
}
