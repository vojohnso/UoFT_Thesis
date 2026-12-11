# Simple simulation: exposure measured with error, Poisson outcome, spatial effect.
# For each simulated dataset we fit four models: oracle, naive, joint (non-informative) and joint (informative)

library(rstan)
rstan_options(auto_write = TRUE)

# adjacency matrix for a square grid: W[i, j] = 1 if areas i and j share an edge
make_adj_matrix <- function(n_areas) {
  side <- sqrt(n_areas)
  if (side != floor(side)) stop("n_areas must be a square number (e.g. 100, 400, 2500)")
  id <- matrix(seq_len(n_areas), nrow = side)
  W <- matrix(0, n_areas, n_areas)
  for (i in seq_len(side)) {
    for (j in seq_len(side)) {
      # look up, down, left and right of area (i, j)
      for (d in list(c(-1, 0), c(1, 0), c(0, -1), c(0, 1))) {
        ii <- i + d[1]
        jj <- j + d[2]
        if (ii >= 1 && ii <= side && jj >= 1 && jj <= side) {
          W[id[i, j], id[ii, jj]] <- 1
        }
      }
    }
  }
  W
}

mysim <- function(name,                    # output model label
                  from = 1, to = 1,        # num of simulatied datasets
                  n_areas = 2500,          # number of areas (a square number)
                  out_form = "quadratic",  # exposure effect type: "quadratic" or "linear"
                  sigma_Z = 1,             # SD of the measurement error
                  spatial_rho = 0.9,       # spatial correlation, 0 to just under 1
                  spatial_sd = 0.3,        # SD of the spatial effect
                  pop_logmean = 8.5,       # log population: mean
                  pop_logsd = 1.2,         # log population: SD
                  n_iter = 4000,           # MCMC iterations per chain (half is warmup)
                  n_mc = 100000) {         # Monte Carlo sample size for the truth

  # the true exposure effect on the log rate, centred at 10
  if (out_form == "quadratic") {
    beta_A1 <- 0.30
    beta_A2 <- -0.05
    exposure_effect <- function(a) beta_A1 * (a - 10) + beta_A2 * (a - 10)^2
  } else if (out_form == "linear") {
    beta_A1 <- 0.10
    beta_A2 <- 0  
    exposure_effect <- function(a) beta_A1 * (a - 10)
  } else {
    stop("out_form must be 'quadratic' or 'linear'")
  }

  # how the confounders affect the exposure and the outcome
  gamma_X <- c(-0.75, 0.75, -0.75, 0.75)
  beta_X <- c(-0.5, -0.25, 0.25, 0.5)

  # two Normal, one right-skewed Gamma (mean 0, SD 1) and one binary
  draw_confounders <- function(n) {
    cbind(
      X1 = rnorm(n),
      X2 = (rgamma(n, shape = 2) - 2) / sqrt(2),
      X3 = rbinom(n, 1, 0.5),
      X4 = rnorm(n)
    )
  }

  # exposure values for the dose-response curve
  a_grid <- seq(5, 15, by = 1)
  at_8 <- which(a_grid == 8)
  at_12 <- which(a_grid == 12)

  # true average rate if everyone had exposure a, computed by Monte Carlo:
  # draw a large new population and average over it
  mytrue <- function(a_values) {
    X_sim <- draw_confounders(n_mc)
    phi_sim <- rnorm(n_mc, 0, spatial_sd)

    result <- numeric(length(a_values))
    for (k in seq_along(a_values)) {
      # set every area to this exposure
      log_rate <- -3 + exposure_effect(a_values[k]) + as.vector(X_sim %*% beta_X) + phi_sim
      # average the rate over all areas
      result[k] <- mean(exp(log_rate))
    }
    result
  }

  # The map: a square grid of areas
  W <- make_adj_matrix(n_areas)
  n_neighbours <- rowSums(W)

  # Compile the Stan models
  oracle_model <- stan_model("models/oracle.stan")
  naive_model <- stan_model("models/naive.stan")
  latent_model <- stan_model("models/latent_exposure.stan")
  dir.create("output", showWarnings = FALSE)

  # One iteration per simulated dataset
  for (i in from:to) {
    set.seed(1006092577 + i)
    cat("\n Dataset", i, "\n")

    # Data generating process
    X <- draw_confounders(n_areas)

    # population of each area
    N_i <- round(exp(rnorm(n_areas, pop_logmean, pop_logsd)))

    # spatial effect: CAR, then scaled to have SD spatial_sd
    Q <- diag(n_neighbours) - spatial_rho * W
    phi <- backsolve(chol(Q), rnorm(n_areas))
    phi <- spatial_sd * (phi - mean(phi)) / sd(phi)

    # true exposure
    A <- rnorm(n_areas, 10 + as.vector(X %*% gamma_X), 1.5)

    # observed exposure: the truth plus noise
    Z <- rnorm(n_areas, A, sigma_Z)

    # outcome
    log_mu <- log(N_i) - 3 + exposure_effect(A) + as.vector(X %*% beta_X) + phi
    Y <- rpois(n_areas, exp(log_mu))

    # True dose-response curve
    true_curve <- mytrue(a_grid)
    truth <- true_curve[at_12] - true_curve[at_8]

    # Fit the four models
    stan_data <- list(
      n = n_areas, G = length(a_grid), a_grid = a_grid, W = W,
      Y = Y, log_Ni = log(N_i), X = X
    )

    fit <- function(model, data, init) {
      sampling(model, data = data, chains = 4, cores = 4, iter = n_iter, seed = 1989 + i,
               init = function() init, refresh = 0)
    }

    start <- list(beta0 = -3, beta_A1 = 0, beta_A2 = 0, beta_X = rep(0, 4),
                  phi = rep(0, n_areas), tau = 1, alpha = 0.5)

    cat("Fitting oracle\n")
    fit_oracle <- fit(oracle_model, c(stan_data, list(A = A)), start)

    cat("Fitting naive\n")
    fit_naive <- fit(naive_model, c(stan_data, list(Z = Z)), start)

    # the two joint models differ only in the priors on the non-identifiable parameters
    prior_noninformative <- list(
      sigma_Z_noninformative = 1,
      sigma_Z_mean = 0, sigma_Z_sd = 5,    # not used when non-informative
      beta_A1_mean = 0, beta_A1_sd = 5,
      beta_A2_mean = 0, beta_A2_sd = 5
    )
    # informative priors are centred on the truth with small variance
    prior_informative <- list(
      sigma_Z_noninformative = 0,
      sigma_Z_mean = sigma_Z, sigma_Z_sd = 0.15,
      beta_A1_mean = beta_A1, beta_A1_sd = 0.1,
      beta_A2_mean = beta_A2, beta_A2_sd = 0.1
    )

    start_joint <- c(start, list(sigma_Z = sigma_Z, gamma0 = 10, gamma = rep(0, 4),
                                 sd_total = sqrt(sigma_Z^2 + 1.5^2),
                                 A_std = rep(0, n_areas)))

    cat("Fitting joint model, non-informative prior\n")
    fit_noninf <- fit(latent_model, c(stan_data, list(Z = Z), prior_noninformative),
                      start_joint)

    cat("Fitting joint model, informative prior\n")
    fit_inf <- fit(latent_model, c(stan_data, list(Z = Z), prior_informative), start_joint)

    fits <- list(
      "oracle" = fit_oracle,
      "naive" = fit_naive,
      "joint, non-informative" = fit_noninf,
      "joint, informative" = fit_inf
    )

    # Results
    results <- NULL
    curves <- NULL
    for (model_name in names(fits)) {
      this_fit <- fits[[model_name]]

      # g-computation is done in Stan: one row per posterior draw, one column per
      # exposure. Shown per 1000 people
      curve <- 1000 * rstan::extract(this_fit, "theta")$theta
      effect <- curve[, at_12] - curve[, at_8]
      main <- c("beta0", "beta_A1", "beta_A2", "tau", "alpha")

      # median and 95% interval
      probs <- c(0.5, 0.025, 0.975)
      effect_q <- quantile(effect, probs, names = FALSE)
      curve_q <- apply(curve, 2, quantile, probs)

      results <- rbind(results, data.frame(
        iteration = i,
        analysis = model_name,
        truth = 1000 * truth,
        estimate = effect_q[1],
        lower = effect_q[2],
        upper = effect_q[3],
        worst_rhat = max(summary(this_fit, pars = main)$summary[, "Rhat"])
      ))

      curves <- rbind(curves, data.frame(
        iteration = i,
        analysis = model_name,
        a = a_grid,
        truth = 1000 * true_curve,
        estimate = curve_q[1, ],
        lower = curve_q[2, ],
        upper = curve_q[3, ]
      ))
    }

    cat("\nEffect of exposure 12 vs 8 (events per 1000 people)\n")
    print(results[, -1], row.names = FALSE, digits = 3)

    for (model_name in c("joint, non-informative", "joint, informative")) {
      cat("\n", model_name, "\n", sep = "")
      cat("truth: sigma_Z", sigma_Z, " beta_A1", beta_A1, " beta_A2", beta_A2,
          " sigma_A 1.5\n")
      pars <- c("sigma_Z", "beta_A1", "beta_A2", "sigma_A")
      tab <- summary(fits[[model_name]], pars = pars)$summary
      print(tab[, c("50%", "2.5%", "97.5%", "n_eff", "Rhat")], digits = 3)
    }

    # saved after every dataset, so nothing is lost if the run is stopped
    write.csv(results, paste0("output/", name, "_", i, "_results.csv"), row.names = FALSE)
    write.csv(curves, paste0("output/", name, "_", i, "_curves.csv"), row.names = FALSE)
  }
}

# Run
mysim("quadratic", from = 1, to = 1, n_areas = 2500, out_form = "quadratic", sigma_Z = 1)
