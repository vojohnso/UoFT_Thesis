// DIAGNOSTIC COPY of gcomp_latent_exposure_D_reliab_zscale.stan with the outcome likelihood removed (Y is not used), to see how much of the
// reliability information comes from the outcome. Everything else is identical.
// reliability parameterisation, latent exposure on the surrogate's own scale
// A' = beta_Z1 * A is the true exposure expressed in the surrogate's units, so the surrogate is Z = A' + beta_Z2 * D + noise (slope exactly 1)
// and the fitted model has one bias parameter, the reliability rel (share of Var(Z | X, D) that is signal; not identified, bounded prior).
// The calibration slope beta_Z1 is not identified and is NOT fitted: the data identify beta_A_zs = beta_A / beta_Z1, the log rate ratio per unit of A',
// and beta_Z1 ~ uniform(beta_Z1_lo, beta_Z1_hi) is drawn from its prior afterwards (generated quantities): beta_A = beta_A_zs * beta_Z1,
// and theta(a) is the g-computation at the true exposure a, i.e. at A' = beta_Z1 * a. beta_Z1 is therefore never updated by the data.
// The location of A' is anchored by Z (offset 0).

functions {
  // log density of phi ~ CAR(precision tau * (D - alpha * W)), up to a constant (the sum of log D is dropped)
  real sparse_car_lpdf(vector phi, real tau, real alpha, array[,] int W_sparse, vector D_sparse, vector lambda, int n, int W_n) {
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
  int<lower=0, upper=1> rate_est;   // 1: theta is the average rate per person (no population weight); 0: average count per area
  matrix[N, 4] X;
  vector[N] Z;
  vector[N] D;                   // covariate that shifts the surrogate (mean 0, variance 1)
  vector[G] a_grid;
  matrix[N, N] W;                // adjacency matrix
  real<lower=0, upper=1> rel_lo;           // rel ~ uniform(rel_lo, rel_hi): plausible range for the reliability of Z
  real<lower=rel_lo, upper=1> rel_hi;      // (share of Var(Z | X, D) that is signal)
  real<lower=0> beta_Z1_lo;       // beta_Z1 ~ uniform(beta_Z1_lo, beta_Z1_hi): a bounded range, so posterior means of theta stay finite
  real<lower=beta_Z1_lo> beta_Z1_hi;
  real beta_A_mean;              // beta_A ~ normal(beta_A_mean, beta_A_sd)
  real<lower=0> beta_A_sd;
  real<lower=0> sdZ;             // SD of the observed surrogate: sets the scale of the weak priors below
}

transformed data {
  vector[N] log_pop = log(pop);
  real mean_Z = mean(Z);
  int W_n = to_int(sum(W) / 2);                 // number of neighbour pairs
  array[W_n, 2] int W_sparse;                   // neighbour pairs (i < j)
  vector[N] D_sparse = W * rep_vector(1, N);    // number of neighbours per area
  vector[N] lambda;                             // eigenvalues of D^-1/2 W D^-1/2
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
  real beta_A_zs;                          // log rate ratio per unit of A' (surrogate-scale exposure) = beta_A / beta_Z1
  vector[4] beta_X;
  real gamma0;
  vector[4] gamma_A;
  vector[N] phi;
  real<lower=0> sigma_phi;
  real<lower=0, upper=1> rho;
  real beta_Z2;
  real<lower=0> tau;                       // SD of Z given X and D (identified)
  real<lower=rel_lo, upper=rel_hi> rel;    // reliability (not identified)
  vector[N] A;
}

transformed parameters {
  real sigma_A = sqrt(rel) * tau;               // SD of A' given X
  real sigma_Z = sqrt(1 - rel) * tau;
}

model {
  // Weakly informative priors scaled to the observed data
  beta0 ~ normal(0, 10);                 // simulation truth -4 (rate at A = 0)
  beta_A_zs ~ normal(beta_A_mean, beta_A_sd);         // log rate ratio per unit of exposure; simulation truth 0.1
  beta_X ~ normal(0, 1);                 // X is standardised; simulation truth (-0.5, -0.25, 0.25, 0.5)
  gamma0 ~ normal(mean_Z, 2 * sdZ);      // simulation truth 10
  gamma_A ~ normal(0, 2 * sdZ);          // simulation truth (-0.75, 0.75, -0.75, 0.75)
  sigma_phi ~ cauchy(0, 1);              // simulation truth 0.446 at 100 areas
  rho ~ beta(2, 1);                      // simulation truth 0.9
  beta_Z2 ~ normal(0, 2 * sdZ);          // simulation truth 0.5
  tau ~ normal(0, 2 * sdZ);              // SD of Z given X and D (identified); simulation truth sqrt(1.5^2 + 1^2) = 1.80
  // Bias parameters (not identified): the priors carry the external information
  // rel ~ uniform(rel_lo, rel_hi) is implied by its bounds; reliability of Z; simulation truth 1.5^2 / (1.5^2 + 1^2) = 0.69
  // beta_Z1 (calibration slope of Z on A, simulation truth 1) is not in the fitted model: it is drawn from its prior in generated quantities

  phi ~ sparse_car(inv_square(sigma_phi), rho, W_sparse, D_sparse, lambda, N, W_n);
  A ~ normal(gamma0 + X * gamma_A, sigma_A);
  Z ~ normal(A + beta_Z2 * D, sigma_Z);
}

generated quantities {
  real beta_Z1 = uniform_rng(beta_Z1_lo, beta_Z1_hi);   // prior draw of the calibration slope (the data do not inform it)
  real beta_A = beta_A_zs * beta_Z1;             // log rate ratio per unit of the TRUE exposure
  vector[G] theta;
  {
    vector[N] w = dirichlet_rng(rep_vector(1, N));
    vector[N] xb = X * beta_X;
    for (g in 1:G) {
      // true exposure a_grid[g] corresponds to A' = beta_Z1 * a_grid[g], so beta_A_zs * (beta_Z1 * a) = beta_A * a
      vector[N] rate_g = exp(beta0 + beta_A * a_grid[g] + xb + phi);
      if (rate_est == 1) {
        theta[g] = dot_product(w, rate_g);
      } else {
        theta[g] = dot_product(w, pop .* rate_g);
      }
    }
  }
}
