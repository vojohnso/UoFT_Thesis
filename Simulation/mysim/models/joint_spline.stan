// Same as joint_slope.stan, with a natural cubic spline in A for the outcome model
// Joint model with a slope and intercept in the measurement model
//   exposure model:     A ~ N(gamma0 + X gamma, sigma_A^2)
//   measurement model:  Z ~ N(beta_Z0 + beta_Z1 A, sigma_Z^2)
// which gives, for what we observe,
//   Z | X ~ N(alpha0 + X alpha_X, s^2)      alpha0, alpha_X and s are learnt from the data
// The three bias parameters are beta_Z0, beta_Z1 and the reliability ratio
//   lambda = beta_Z1^2 sigma_A^2 / (beta_Z1^2 sigma_A^2 + sigma_Z^2)

functions {
  // natural cubic spline basis (linear beyond the outer knots): n_knots knots give
  // n_knots - 1 columns, as in the archived spline models
  matrix ns_basis(vector x, vector knots) {
    int n = rows(x);
    int n_knots = num_elements(knots);
    matrix[n, n_knots - 1] B;
    vector[n] d_last;
    B[, 1] = x;
    d_last = (pow(fmax(x - knots[n_knots - 1], 0), 3) - pow(fmax(x - knots[n_knots], 0), 3))
             / (knots[n_knots] - knots[n_knots - 1]);
    for (k in 1:(n_knots - 2)) {
      B[, k + 1] = (pow(fmax(x - knots[k], 0), 3) - pow(fmax(x - knots[n_knots], 0), 3))
                   / (knots[n_knots] - knots[k]) - d_last;
    }
    return B;
  }

  // sparse CAR prior from Joseph (2016), Exact sparse CAR models in Stan
  // phi ~ N(0, [tau * (D - alpha * W)]^-1)
  real sparse_car_lpdf(vector phi, real tau, real alpha, array[,] int W_sparse,
                       vector D_sparse, vector lambda, int n, int W_n) {
    row_vector[n] phit_D; // phi' * D
    row_vector[n] phit_W; // phi' * W
    vector[n] ldet_terms;

    phit_D = (phi .* D_sparse)';
    phit_W = rep_row_vector(0, n);
    for (i in 1:W_n) {
      phit_W[W_sparse[i, 1]] += phi[W_sparse[i, 2]];
      phit_W[W_sparse[i, 2]] += phi[W_sparse[i, 1]];
    }

    for (i in 1:n) ldet_terms[i] = log1m(alpha * lambda[i]);
    return 0.5 * (n * log(tau) + sum(ldet_terms) - tau * (phit_D * phi - alpha * (phit_W * phi)));
  }
}

data {
  int<lower=1> n;                  // areas
  int<lower=3> K;                  // exposure levels: 25th, 50th, 75th percentile, then a grid
  vector[K] a_levels;
  matrix<lower=0, upper=1>[n, n] W;  // adjacency matrix
  array[n] int<lower=0> Y;         // event counts
  vector[n] log_Ni;                // log population of each area
  matrix[n, 4] X;                  // the four confounders
  int<lower=3> n_knots;            // knots of the spline in A (scaled)
  vector[n_knots] knots;
  real<lower=0> spline_scale;      // A is scaled to (A - 10) / spline_scale
  vector[n] Z;                     // error-prone exposure

  // priors on the bias parameters
  real beta_Z0_mean;               // beta_Z0 ~ N(mean, sd)
  real<lower=0> beta_Z0_sd;
  real beta_Z1_mean;               // beta_Z1 ~ N(mean, sd), kept positive
  real<lower=0> beta_Z1_sd;
  real<lower=0, upper=1> lambda_lower;    // lambda ~ Uniform(lower, upper)
  real<lower=0, upper=1> lambda_upper;
}

transformed data {
  // spline basis at the exposure levels, with the value at A = 10 taken off
  row_vector[n_knots - 1] B0 = ns_basis([0]', knots)[1];
  matrix[K, n_knots - 1] B_levels = ns_basis((a_levels - 10) / spline_scale, knots);
  for (k in 1:K) B_levels[k] -= B0;
  int W_n = to_int(sum(W) / 2);    // number of neighbouring pairs
  array[W_n, 2] int W_sparse;      // the neighbouring pairs
  vector[n] D_sparse;              // number of neighbours of each area
  vector[n] eig;                   // eigenvalues of D^-1/2 * W * D^-1/2
  {
    int counter = 1;
    for (i in 1:(n - 1)) {
      for (j in (i + 1):n) {
        if (W[i, j] == 1) {
          W_sparse[counter, 1] = i;
          W_sparse[counter, 2] = j;
          counter += 1;
        }
      }
    }
  }
  for (i in 1:n) D_sparse[i] = sum(W[i]);
  {
    vector[n] invsqrtD;
    for (i in 1:n) invsqrtD[i] = 1 / sqrt(D_sparse[i]);
    eig = eigenvalues_sym(quad_form(W, diag_matrix(invsqrtD)));
  }
}

parameters {
  // outcome model
  real beta0;
  vector[n_knots - 1] beta_spline;  // effect of the exposure (spline coefficients)
  vector[4] beta_X;                // confounder effects on the outcome
  vector[n] eta;                   // log expected count of each area
  real<lower=0> tau;               // precision of the spatial effect
  real<lower=0, upper=1> alpha;    // strength of spatial correlation

  // bias parameters (the bounds give lambda its uniform prior)
  real beta_Z0;
  real<lower=0> beta_Z1;
  real<lower=lambda_lower, upper=lambda_upper> lambda;

  // Z given X (the data identify these)
  real alpha0;
  vector[4] alpha_X;
  real<lower=0> s;

  vector[n] A_std;                 // standardised latent exposure
}

transformed parameters {
  // the exposure model parameters follow from the two sets above
  real gamma0 = (alpha0 - beta_Z0) / beta_Z1;
  vector[4] gamma = alpha_X / beta_Z1;
  real sigma_A = sqrt(lambda) * s / beta_Z1;
  real sigma_Z = sqrt(1 - lambda) * s;
  vector[n] A;                     // the latent true exposure
  {
    vector[n] mean_Z = alpha0 + X * alpha_X;
    A = (mean_Z - beta_Z0 + lambda * (Z - mean_Z) + sqrt(lambda) * sigma_Z * A_std)
        / beta_Z1;
  }
  // the spatial effect is what is left of eta after the regression part
  vector[n] phi;
  {
    matrix[n, n_knots - 1] B = ns_basis((A - 10) / spline_scale, knots);
    for (i in 1:n) B[i] -= B0;
    phi = eta - (log_Ni + beta0 + B * beta_spline + X * beta_X);
  }
}

model {
  // priors
  beta0 ~ normal(0, 10);
  beta_spline ~ normal(0, 5);
  beta_X ~ normal(0, 10);
  tau ~ gamma(0.01, 0.01);
  alpha ~ beta(2, 1);
  alpha0 ~ normal(0, 10);
  alpha_X ~ normal(0, 10);
  beta_Z0 ~ normal(beta_Z0_mean, beta_Z0_sd);
  beta_Z1 ~ normal(beta_Z1_mean, beta_Z1_sd);

  // spatial effect: sparse CAR prior
  phi ~ sparse_car(tau, alpha, W_sparse, D_sparse, eig, n, W_n);

  s ~ normal(0, 5);                // positive, since s > 0

  // exposure and measurement models
  Z ~ normal(alpha0 + X * alpha_X, s);
  A_std ~ std_normal();

  // outcome model
  Y ~ poisson_log(eta);
}

// g-computation: average rate per 1000 if every area had exposure a_levels[k]
generated quantities {
  vector[K] theta;
  real contrast_75_25;
  real contrast_50_25;
  {
    // Bayesian bootstrap weights over the areas
    vector[n] w = dirichlet_rng(rep_vector(1, n));
    // everything in the log rate except the exposure
    vector[n] xb = beta0 + X * beta_X + phi;

    for (k in 1:K) {
      theta[k] = 1000 * dot_product(w, exp(xb + B_levels[k] * beta_spline));
    }
  }
  contrast_75_25 = theta[3] - theta[1];
  contrast_50_25 = theta[2] - theta[1];
}
