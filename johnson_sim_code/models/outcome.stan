// Poisson outcome model with a proper CAR spatial effect.
// Used for two analyses: oracle (E = true exposure A) and naive (E = observed Z).
data {
  int<lower=1> n;                    // number of areas
  array[n] int<lower=0> Y;           // outcome counts
  vector[n] log_N;                   // log population (offset)
  matrix[n, 4] X;                    // confounders
  vector[n] E;                       // exposure used in the outcome model

  // sparse adjacency matrix W (CSR form), number of neighbours D, and
  // eigenvalues of D^-1/2 W D^-1/2 (all computed once in R)
  int<lower=1> nnz;
  vector[nnz] W_w;
  array[nnz] int W_v;
  array[n + 1] int W_u;
  vector[n] D;
  vector[n] eig;

  // exposure levels for the g-computation
  int<lower=1> K;
  vector[K] a_levels;
}
transformed data {
  // For better mixing the regression is sampled on a centred, QR-decomposed design;
  // beta0, beta_A1, beta_A2 and beta_X are recovered exactly in transformed parameters.
  matrix[n, 6] Xd = append_col(append_col(E - 10, square(E - 10)), X);
  row_vector[6] Xd_mean;
  matrix[n, 6] Q_ast;
  matrix[6, 6] R_ast_inv;
  for (j in 1:6) Xd_mean[j] = mean(Xd[, j]);
  Q_ast = qr_thin_Q(Xd - rep_matrix(Xd_mean, n)) * sqrt(n - 1);
  R_ast_inv = inverse(qr_thin_R(Xd - rep_matrix(Xd_mean, n)) / sqrt(n - 1));
}
parameters {
  real c0;                           // intercept for the centred design
  vector[6] b_qr;                    // coefficients on the QR scale
  vector[n] eta;                     // log expected count of each area
  real<lower=0> tau;
  real<lower=0, upper=1> alpha;
}
transformed parameters {
  vector[6] b = R_ast_inv * b_qr;    // (beta_A1, beta_A2, beta_X)
  real beta_A1 = b[1];
  real beta_A2 = b[2];
  vector[4] beta_X = b[3:6];
  real beta0 = c0 - Xd_mean * b;
  // The counts are large, so they pin down eta almost exactly. Sampling eta and
  // defining phi as the remainder mixes much better than sampling phi directly.
  // (eta -> phi is a shift, so no Jacobian is needed.)
  vector[n] phi = eta - (log_N + c0 + Q_ast * b_qr);
}
model {
  // outcome model: eta = log_N + beta0 + beta_A1 (E - 10) + beta_A2 (E - 10)^2 + X beta_X + phi
  Y ~ poisson_log(eta);

  // proper CAR prior: phi ~ N(0, [tau (D - alpha W)]^-1), sparse form
  target += 0.5 * (n * log(tau) + sum(log1m(alpha * eig))
                   - tau * (dot_product(phi .* D, phi)
                            - alpha * dot_product(phi, csr_matrix_times_vector(n, n, W_w, W_v, W_u, phi))));

  // phi has mean 0 (soft sum-to-zero), so it does not trade off with the intercept
  sum(phi) ~ normal(0, 0.001 * n);

  // priors (b is a linear transform of b_qr, so no Jacobian is needed)
  beta0 ~ normal(0, 10);
  beta_A1 ~ normal(0, 1);
  beta_A2 ~ normal(0, 1);
  beta_X ~ normal(0, 10);
  tau ~ gamma(0.01, 0.01);
  alpha ~ beta(2, 1);
}
generated quantities {
  // Bayesian g-computation: expected count if every area had exposure a,
  // averaged over areas with Bayesian bootstrap (Dirichlet(1)) weights
  vector[K] theta;
  real contrast_75_25;
  real contrast_50_25;
  {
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
