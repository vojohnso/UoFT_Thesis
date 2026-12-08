// Spatially smooth exposure, on the surrogate's own scale. A' = beta_Z1 * A is the exposure in the surrogate's units (surrogate Z = A' + beta_Z2 * D + noise).
// A' = gamma0 + X gamma_A + s, with s ~ CAR(sigma_s, rho): the exposure has NO independent component of its own (this is the identifying assumption).
// Neighbouring areas' surrogates then agree only through s, while the measurement noise sigma_Z is independent across areas, so sigma_Z (and hence the
// reliability = Var(s) / (Var(s) + sigma_Z^2)) is identified by the spatial pattern, with no prior on the reliability.
// If A really has independent variation of its own, it is indistinguishable from measurement noise and is counted as noise (reliability underestimated).
// beta_Z1 is not identified: it is drawn from its prior in generated quantities (beta_A = beta_A_zs * beta_Z1), never updated.
// The outcome has no spatial effect here (the simulation puts the CAR effect in the exposure).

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
  vector[N] s;                             // spatially smooth part of the exposure (CAR)
  real<lower=0> sigma_s;
  real<lower=0, upper=1> rho;
  real beta_Z2;
  real<lower=0> sigma_Z;                   // measurement noise SD (identified through the spatial pattern)
}

transformed parameters {
  vector[N] A = gamma0 + X * gamma_A + s;  // exposure on the surrogate scale
}

model {
  beta0 ~ normal(0, 10);
  beta_A_zs ~ normal(beta_A_mean, beta_A_sd);
  beta_X ~ normal(0, 1);
  gamma0 ~ normal(mean_Z, 2 * sdZ);
  gamma_A ~ normal(0, 2 * sdZ);
  sigma_s ~ normal(0, 2 * sdZ);
  rho ~ beta(2, 1);
  beta_Z2 ~ normal(0, 2 * sdZ);
  sigma_Z ~ normal(0, 2 * sdZ);            // weak prior; the data identify it
  s ~ sparse_car(inv_square(sigma_s), rho, W_sparse, D_sparse, lambda, N, W_n);
  Z ~ normal(A + beta_Z2 * D, sigma_Z);
  Y ~ poisson_log(log_pop + beta0 + beta_A_zs * A + X * beta_X);
}

generated quantities {
  real beta_Z1 = uniform_rng(beta_Z1_lo, beta_Z1_hi);   // prior draw of the calibration slope (the data do not inform it)
  real beta_A = beta_A_zs * beta_Z1;
  real rel = variance(s) / (variance(s) + square(sigma_Z));   // reliability of Z given X and D
  vector[G] theta;
  {
    vector[N] w = dirichlet_rng(rep_vector(1, N));
    vector[N] xb = X * beta_X;
    for (g in 1:G) {
      vector[N] rate_g = exp(beta0 + beta_A * a_grid[g] + xb);
      if (rate_est == 1) {
        theta[g] = dot_product(w, rate_g);
      } else {
        theta[g] = dot_product(w, pop .* rate_g);
      }
    }
  }
}
