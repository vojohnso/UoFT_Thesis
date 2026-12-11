// Z-scale spline model: natural cubic spline in A' = slope * A (the surrogate scale),
// reliability parameterisation, shift 0.
// The slope is not part of the fit: it is drawn from Uniform(beta_Z1_lo, beta_Z1_hi) in
// generated quantities, and theta(a) is the curve at A' = slope * a.
// With the slope fixed at 1 this is the same posterior as
// gcomp_latent_exposure_D_reliab_spline.stan. Initialise A = Z in R.
functions {
  // natural cubic spline basis, K knots give K - 1 columns, linear beyond the boundary knots
  matrix ns_basis(vector x, vector knots) {
    int n = rows(x);
    int K = num_elements(knots);
    matrix[n, K - 1] B;
    vector[n] d_last;
    B[, 1] = x;
    d_last = (pow(fmax(x - knots[K - 1], 0), 3) - pow(fmax(x - knots[K], 0), 3))
             / (knots[K] - knots[K - 1]);
    for (k in 1:(K - 2)) {
      B[, k + 1] = (pow(fmax(x - knots[k], 0), 3) - pow(fmax(x - knots[K], 0), 3))
                   / (knots[K] - knots[k]) - d_last;
    }
    return B;
  }
  // log density of phi ~ CAR(precision tau * (D - alpha * W)), up to a constant (the sum
  // of log D is dropped)
  real sparse_car_lpdf(vector phi, real tau, real alpha, array[,] int W_sparse,
                       vector D_sparse, vector lambda, int n, int W_n) {
    row_vector[n] phit_D = (phi .* D_sparse)';
    row_vector[n] phit_W = rep_row_vector(0, n);
    vector[n] ldet_terms;
    for (i in 1:W_n) {
      phit_W[W_sparse[i, 1]] += phi[W_sparse[i, 2]];
      phit_W[W_sparse[i, 2]] += phi[W_sparse[i, 1]];
    }
    for (i in 1:n) ldet_terms[i] = log1m(alpha * lambda[i]);
    return 0.5 * (n * log(tau) + sum(ldet_terms) - tau * (phit_D * phi - alpha * (phit_W * phi)));
  }
}

data {
  int<lower=1> N;
  int<lower=1> G;
  array[N] int<lower=0> Y;
  vector<lower=1>[N] pop;
  int<lower=0, upper=1> rate_est;
  matrix[N, 4] X;
  vector[N] Z;
  vector[N] D;
  vector[G] a_grid;
  int<lower=3> K;
  vector[K] knots;
  real centre;
  real<lower=0> scale;
  matrix[N, N] W;
  real<lower=0, upper=1> rel_lo;
  real<lower=rel_lo, upper=1> rel_hi;
  real<lower=0> sdZ;
  real<lower=0> beta_Z1_lo;
  real<lower=beta_Z1_lo> beta_Z1_hi;
}

transformed data {
  vector[N] log_pop = log(pop);
  real mean_Z = mean(Z);
  int W_n = to_int(sum(W) / 2);
  array[W_n, 2] int W_sparse;
  vector[N] D_sparse = W * rep_vector(1, N);
  row_vector[K - 1] B0 = ns_basis([0]', knots)[1];
  vector[N] lambda;
  {
    int counter = 1;
    for (i in 1:(N - 1)) {
      for (j in (i + 1):N) {
        if (W[i, j] == 1) {
          W_sparse[counter, 1] = i;
          W_sparse[counter, 2] = j;
          counter += 1;
        }
      }
    }
    lambda = eigenvalues_sym(quad_form(W, diag_matrix(inv_sqrt(D_sparse))));
  }
}

parameters {
  real beta0;
  vector[K - 1] beta_A;
  vector[4] beta_X;
  real gamma0;
  vector[4] gamma_A;
  vector[N] phi;
  real<lower=0> sigma_phi;
  real<lower=0, upper=1> rho;
  real beta_Z2;
  real<lower=0> tau;
  real<lower=rel_lo, upper=rel_hi> rel;
  vector[N] A;
}

transformed parameters {
  real sigma_A = sqrt(rel) * tau;
  real sigma_Z = sqrt(1 - rel) * tau;
}

model {
  matrix[N, K - 1] B = ns_basis((A - centre) / scale, knots);
  for (i in 1:N) B[i] -= B0;

  beta0 ~ normal(0, 10);
  beta_A ~ normal(0, 5);
  beta_X ~ normal(0, 1);
  gamma0 ~ normal(mean_Z, 2 * sdZ);
  gamma_A ~ normal(0, 2 * sdZ);
  sigma_phi ~ cauchy(0, 1);
  rho ~ beta(2, 1);
  beta_Z2 ~ normal(0, 2 * sdZ);
  tau ~ normal(0, 2 * sdZ);

  phi ~ sparse_car(inv_square(sigma_phi), rho, W_sparse, D_sparse, lambda, N, W_n);
  A ~ normal(gamma0 + X * gamma_A, sigma_A);
  Z ~ normal(A + beta_Z2 * D, sigma_Z);
  Y ~ poisson_log(log_pop + beta0 + B * beta_A + X * beta_X + phi);
}

generated quantities {
  real beta_Z1 = uniform_rng(beta_Z1_lo, beta_Z1_hi);
  vector[G] theta;
  {
    vector[N] w = dirichlet_rng(rep_vector(1, N));
    vector[N] xb = X * beta_X;
    matrix[G, K - 1] Bg = ns_basis((beta_Z1 * a_grid - centre) / scale, knots);
    for (g in 1:G) {
      vector[N] rate_g = exp(beta0 + (Bg[g] - B0) * beta_A + xb + phi);
      if (rate_est == 1) {
        theta[g] = dot_product(w, rate_g);
      } else {
        theta[g] = dot_product(w, pop .* rate_g);
      }
    }
  }
}
