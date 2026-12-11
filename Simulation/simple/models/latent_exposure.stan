// Joint model: the true exposure A is not observed, only Z
//   exposure model:     A ~ N(gamma0 + X gamma, sigma_A^2)
//   measurement model:  Z ~ N(A, sigma_Z^2)      (slope 1, no intercept)

functions {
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
  int<lower=1> G;                  // exposure values on the curve
  vector[G] a_grid;
  matrix<lower=0, upper=1>[n, n] W;  // adjacency matrix
  array[n] int<lower=0> Y;         // event counts
  vector[n] log_Ni;                // log population of each area
  matrix[n, 4] X;                  // the four confounders
  vector[n] Z;                     // error-prone exposure

  // priors for the non-identifiable parameters
  // 1: non-informative, sigma_Z ~ inverse gamma(0.01, 0.01)
  // 0: informative, sigma_Z ~ N(sigma_Z_mean, sigma_Z_sd^2), positive
  int<lower=0, upper=1> sigma_Z_noninformative;
  real sigma_Z_mean;
  real<lower=0> sigma_Z_sd;
  real beta_A1_mean;               // beta_A1 ~ N(beta_A1_mean, beta_A1_sd^2)
  real<lower=0> beta_A1_sd;
  real beta_A2_mean;               // beta_A2 ~ N(beta_A2_mean, beta_A2_sd^2)
  real<lower=0> beta_A2_sd;
}

transformed data {
  int W_n = to_int(sum(W) / 2);    // number of neighbouring pairs
  array[W_n, 2] int W_sparse;      // the neighbouring pairs
  vector[n] D_sparse;              // number of neighbours of each area
  vector[n] lambda;                // eigenvalues of D^-1/2 * W * D^-1/2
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
    lambda = eigenvalues_sym(quad_form(W, diag_matrix(invsqrtD)));
  }
}

parameters {
  // outcome model
  real beta0;
  real beta_A1;
  real beta_A2;
  vector[4] beta_X;                // confounder effects on the outcome
  vector[n] phi;
  real<lower=0> tau;               // precision of the spatial effect
  real<lower=0, upper=1> alpha;    // strength of spatial correlation

  // measurement model (non-identifiable)
  real<lower=0> sigma_Z;

  // exposure model
  real gamma0;
  vector[4] gamma;                 // confounder effects on the exposure
  // SD of Z given X (the data identify this). It cannot be smaller than sigma_Z
  real<lower=sigma_Z> sd_total;

  vector[n] A_std;                 // standardised latent exposure
}

transformed parameters {
  // spread of the true exposure: what is left after removing the error
  real sigma_A = sqrt(square(sd_total) - square(sigma_Z));
  vector[n] A;                     // the latent true exposure
  {
    vector[n] mean_A = gamma0 + X * gamma;
    real share = square(sigma_A) / square(sd_total);
    A = mean_A + share * (Z - mean_A) + sqrt(share) * sigma_Z * A_std;
  }
}

model {
  // priors
  beta0 ~ normal(0, 10);
  beta_A1 ~ normal(beta_A1_mean, beta_A1_sd);
  beta_A2 ~ normal(beta_A2_mean, beta_A2_sd);
  beta_X ~ normal(0, 10);
  tau ~ gamma(0.01, 0.01);
  alpha ~ beta(2, 1);
  gamma0 ~ normal(0, 20);
  gamma ~ normal(0, 10);

  // spatial effect: sparse CAR prior
  phi ~ sparse_car(tau, alpha, W_sparse, D_sparse, lambda, n, W_n);

  // priors on the two SDs
  if (sigma_Z_noninformative == 1) {
    sigma_Z ~ inv_gamma(0.01, 0.01);
  } else {
    sigma_Z ~ normal(sigma_Z_mean, sigma_Z_sd);
  }
  sigma_A ~ inv_gamma(0.01, 0.01);
  // adjustment needed because we sample sd_total instead of sigma_A
  target += log(sd_total) - log(sigma_A);

  // exposure and measurement models
  Z ~ normal(gamma0 + X * gamma, sd_total);
  A_std ~ std_normal();

  // outcome model
  Y ~ poisson_log(log_Ni + beta0 + beta_A1 * (A - 10) + beta_A2 * square(A - 10)
                  + X * beta_X + phi);
}

// g-computation: the dose-response curve
generated quantities {
  vector[G] theta;                 // average rate if every area had exposure a_grid[g]
  {
    // Bayesian bootstrap weights over the areas
    vector[n] w = dirichlet_rng(rep_vector(1, n));
    // everything in the log rate except the exposure
    vector[n] xb = beta0 + X * beta_X + phi;

    for (g in 1:G) {
      real a = a_grid[g] - 10;
      theta[g] = dot_product(w, exp(xb + beta_A1 * a + beta_A2 * square(a)));
    }
  }
}
