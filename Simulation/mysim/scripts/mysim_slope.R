# Same simulation as mysim.R, but the measurement model has an intercept and slope:
#   Z = beta_Z0 + beta_Z1 * A + error
# Two joint fits with priors of the same spread: one centred on no bias (beta_Z0 = 0,
# beta_Z1 = 1) and one centred on the true values.
# Stan models: models/oracle.stan, models/naive.stan and models/joint_slope.stan.

source("scripts/mysim.R")   # for mytruth(), make_adj_matrix() and rbind_fill()


mysim_slope <- function(scenario,                    # label, also the output folder name
                  from = 1, to = 1000,         # which simulated datasets
                  n_areas = 2500,              # number of areas (a square number)
                  lambda = 2.25 / 3.25,        # true reliability ratio (0.69 gives sigma_Z = 1)
                  beta_A = c(0.30, -0.05),     # linear and quadratic effect of (A - 10)
                  conf_scale = 1,              # confounding strength: 1 weak, 2 strong
                  beta_Z0 = 1,                 # true intercept of the measurement model
                  beta_Z1 = 0.8,               # true slope of the measurement model
                  priors = list(               # one joint fit per set of priors
                    "no-bias" = list(beta_Z0 = c(0, 0.5), beta_Z1 = c(1, 0.1),
                                     lambda = c(0, 1)),
                    "true-centred" = list(beta_Z0 = c(1, 0.5), beta_Z1 = c(0.8, 0.1),
                                          lambda = c(0.6, 0.8))),
                  truth_from_prior = FALSE,    # TRUE: each dataset draws its true beta_Z0, beta_Z1
                                               # and lambda from the first prior (coverage check,
                                               # one prior only)
                  fit_oracle_naive = TRUE,     # FALSE for a priors-only rerun
                  n_iter = 8000,               # MCMC iterations incl. warmup, one chain per fit
                  n_warmup = 2000,
                  adapt_delta = 0.9,           # higher: smaller steps, fewer divergences
                  n_workers = 4,               # datasets run in parallel
                  out_dir = "output") {

  side <- sqrt(n_areas)
  if (side != floor(side)) stop("n_areas must be a square number (e.g. 900, 2500)")

  # fixed settings
  sigma_A <- 1.5
  sigma_Z <- beta_Z1 * sigma_A * sqrt((1 - lambda) / lambda)
  gamma_X <- conf_scale * c(-0.75, 0.75, -0.75, 0.75)
  beta_X <- conf_scale * c(-0.5, -0.25, 0.25, 0.5)
  spatial_rho <- 0.9
  spatial_sd <- 0.3
  f <- function(a) beta_A[1] * (a - 10) + beta_A[2] * (a - 10)^2

  if (truth_from_prior && length(priors) != 1) {
    stop("use exactly one prior when truth_from_prior = TRUE")
  }

  # truth (computed once, then read from file)
  truth <- mytruth(beta_A = beta_A, conf_scale = conf_scale, sigma_A = sigma_A)
  true_values <- c(truth$values,
                   beta_A1 = beta_A[1], beta_A2 = beta_A[2],
                   lambda = lambda, sigma_Z = sigma_Z, s = sqrt(beta_Z1^2 * sigma_A^2 + sigma_Z^2),
                   beta_Z0 = beta_Z0, beta_Z1 = beta_Z1,
                   gamma0 = 10, setNames(gamma_X, paste0("gamma[", 1:4, "]")))

  # The map: a square grid of areas
  W <- make_adj_matrix(n_areas)
  n_neighbours <- rowSums(W)

  # compile the Stan models once (saved as .rds next to the .stan files)
  oracle_file <- normalizePath("models/oracle.stan")
  naive_file <- normalizePath("models/naive.stan")
  joint_file <- normalizePath("models/joint_slope.stan")
  stan_model(oracle_file)
  stan_model(naive_file)
  stan_model(joint_file)

  scen_dir <- file.path(out_dir, scenario)
  dir.create(scen_dir, recursive = TRUE, showWarnings = FALSE)
  scen_dir <- normalizePath(scen_dir)
  log_file <- file.path(scen_dir, "log.txt")
  saveRDS(list(scenario = scenario, n_areas = n_areas, lambda = lambda, sigma_Z = sigma_Z,
               beta_A = beta_A, conf_scale = conf_scale, beta_Z0 = beta_Z0, beta_Z1 = beta_Z1,
               priors = priors,
               n_iter = n_iter, n_warmup = n_warmup, truth = truth),
          file.path(scen_dir, "settings.rds"))

  # One simulated dataset ------------------------------------------------------
  one_dataset <- function(i) {
    out_file <- file.path(scen_dir, sprintf("iter_%04d.rds", i))
    t_start <- Sys.time()

    # true bias parameters for this dataset: fixed, or drawn from the prior (own seed, so
    # the rest of the data is the same as in the fixed-truth runs)
    beta_Z0_i <- beta_Z0
    beta_Z1_i <- beta_Z1
    lambda_i <- lambda
    if (truth_from_prior) {
      pr <- priors[[1]]
      set.seed(2024 + i)
      beta_Z0_i <- rnorm(1, pr$beta_Z0[1], pr$beta_Z0[2])
      beta_Z1_i <- rnorm(1, pr$beta_Z1[1], pr$beta_Z1[2])
      lambda_i <- runif(1, pr$lambda[1], pr$lambda[2])
    }
    sigma_Z_i <- beta_Z1_i * sigma_A * sqrt((1 - lambda_i) / lambda_i)
    true_values[c("lambda", "sigma_Z", "s", "beta_Z0", "beta_Z1")] <-
      c(lambda_i, sigma_Z_i, sqrt(beta_Z1_i^2 * sigma_A^2 + sigma_Z_i^2), beta_Z0_i, beta_Z1_i)

    # Data generating process (same seeds in every scenario: common random numbers)
    set.seed(1006092577 + i)
    X <- cbind(X1 = rnorm(n_areas),
               X2 = (rgamma(n_areas, shape = 2) - 2) / sqrt(2),
               X3 = rbinom(n_areas, 1, 0.5),
               X4 = rnorm(n_areas))
    N_i <- round(exp(rnorm(n_areas, 8.5, 1.2)))
    phi <- backsolve(chol(diag(n_neighbours) - spatial_rho * W), rnorm(n_areas))
    phi <- spatial_sd * (phi - mean(phi)) / sd(phi)
    A <- rnorm(n_areas, 10 + as.vector(X %*% gamma_X), sigma_A)
    Z <- rnorm(n_areas, beta_Z0_i + beta_Z1_i * A, sigma_Z_i)
    Y <- rpois(n_areas, exp(log(N_i) - 3 + f(A) + as.vector(X %*% beta_X) + phi))

    stan_data <- list(n = n_areas, W = W, Y = Y, log_Ni = log(N_i), X = X,
                      K = length(truth$a_levels), a_levels = as.vector(truth$a_levels))

    # one set of starting values; each model skips the ones it does not have
    start <- list(beta0 = log(sum(Y) / sum(N_i)), beta_A1 = 0, beta_A2 = 0, beta_X = rep(0, 4),
                  eta = log(Y + 0.5), tau = 1, alpha = 0.5,
                  s = sd(Z), gamma0 = mean(Z), gamma = rep(0, 4), A_std = rep(0, n_areas))

    # parameters kept in the output (eta, phi and the latent A are not saved)
    keep_outcome <- c("beta0", "beta_A1", "beta_A2", "beta_X", "tau", "alpha",
                      "theta", "contrast_75_25", "contrast_50_25")
    keep_joint <- c(keep_outcome, "beta_Z0", "beta_Z1", "lambda", "s",
                    "gamma0", "gamma", "sigma_Z", "sigma_A")

    # one chain per fit; rstan's own ESS/Rhat warnings are silenced because the
    # diagnostics are saved for every fit and summarised in combine.R
    fit <- function(file, data, init, pars) {
      suppressWarnings(sampling(stan_model(file), data = data, pars = pars,
               chains = 1, cores = 1, iter = n_iter, warmup = n_warmup,
               control = list(adapt_delta = adapt_delta),
               seed = 1989 + i, init = list(init), refresh = 0))
    }

    # posterior summary and single-chain diagnostics for one fit
    summarise_fit <- function(this_fit, analysis, prior, runtime) {
      draws <- as.array(this_fit)[, 1, , drop = TRUE]   # iterations x parameters
      new_names <- paste0("theta_", names(truth$a_levels))
      old_names <- paste0("theta[", seq_along(new_names), "]")
      colnames(draws)[match(old_names, colnames(draws))] <- new_names
      est <- intersect(names(true_values), colnames(draws))
      sp <- get_sampler_params(this_fit, inc_warmup = FALSE)[[1]]
      energy <- sp[, "energy__"]

      data.frame(
        scenario = scenario, iter = i, analysis = analysis, prior = prior,
        estimand = est,
        truth = unname(true_values[est]),
        median = apply(draws[, est, drop = FALSE], 2, median),
        mean = colMeans(draws[, est, drop = FALSE]),
        sd = apply(draws[, est, drop = FALSE], 2, sd),
        lower = apply(draws[, est, drop = FALSE], 2, quantile, 0.025),
        upper = apply(draws[, est, drop = FALSE], 2, quantile, 0.975),
        rhat = apply(draws[, est, drop = FALSE], 2, Rhat),            # split-Rhat, one chain
        ess_bulk = apply(draws[, est, drop = FALSE], 2, ess_bulk),
        ess_tail = apply(draws[, est, drop = FALSE], 2, ess_tail),
        n_divergent = sum(sp[, "divergent__"]),
        n_max_treedepth = sum(sp[, "treedepth__"] >= 10),
        ebfmi = sum(diff(energy)^2) / sum((energy - mean(energy))^2),
        runtime_sec = runtime,
        row.names = NULL
      )
    }

    # fit one analysis; a failed fit is recorded, not fatal
    run <- function(file, data, init, pars, analysis, prior) {
      t0 <- Sys.time()
      res <- tryCatch({
        this_fit <- fit(file, data, init, pars)
        summarise_fit(this_fit, analysis, prior,
                      as.numeric(difftime(Sys.time(), t0, units = "secs")))
      }, error = function(e) {
        data.frame(scenario = scenario, iter = i, analysis = analysis, prior = prior,
                   estimand = NA, error = conditionMessage(e))
      })
      cat(format(Sys.time()), " dataset", i, analysis, prior, "done\n", file = log_file, append = TRUE)
      res
    }

    results <- list()
    if (fit_oracle_naive) {
      results$oracle <- run(oracle_file, c(stan_data, list(A = A)), start,
                            keep_outcome, "oracle", "none")
      results$naive <- run(naive_file, c(stan_data, list(Z = Z)), start,
                           keep_outcome, "naive", "none")
    }
    for (p in names(priors)) {
      pr <- priors[[p]]
      prior_data <- list(beta_Z0_mean = pr$beta_Z0[1], beta_Z0_sd = pr$beta_Z0[2],
                         beta_Z1_mean = pr$beta_Z1[1], beta_Z1_sd = pr$beta_Z1[2],
                         lambda_lower = pr$lambda[1], lambda_upper = pr$lambda[2])
      prior_start <- list(beta_Z0 = pr$beta_Z0[1], beta_Z1 = pr$beta_Z1[1],
                          lambda = mean(pr$lambda))
      results[[p]] <- run(joint_file, c(stan_data, list(Z = Z), prior_data),
                          c(start, prior_start), keep_joint, "joint", p)
    }

    results <- do.call(rbind_fill, unname(results))
    rownames(results) <- NULL
    results$dataset_runtime_sec <- as.numeric(difftime(Sys.time(), t_start, units = "secs"))
    saveRDS(results, out_file)
    invisible(NULL)
  }

  # skip datasets already saved, so a stopped run can be resumed
  todo <- Filter(function(i) !file.exists(file.path(scen_dir, sprintf("iter_%04d.rds", i))), from:to)
  cat("Scenario", scenario, ":", length(todo), "datasets to run, progress in", log_file, "\n")
  if (length(todo) == 0) return(invisible(NULL))

  if (n_workers > 1) {
    oplan <- plan(multisession, workers = n_workers)
    on.exit(plan(oplan), add = TRUE)
    future_lapply(todo, one_dataset, future.seed = TRUE, future.chunk.size = 1,
                  future.packages = "rstan")
  } else {
    lapply(todo, one_dataset)
  }
  cat("Scenario", scenario, "finished\n")
  invisible(NULL)
}
