# Simulation: exposure measured with error, Poisson outcome, spatial (CAR) effect.
# For each simulated dataset we fit: oracle (true A), naive (Z in place of A),
# and the joint model (A latent) once per prior on the reliability ratio lambda.
# Stan models: models/outcome.stan (oracle and naive) and models/joint.stan.
#
# Two functions:
#   mytruth()  the true expected counts, by Monte Carlo, run once per data-generating setting
#   mysim()    the simulation loop, run in parallel over datasets on a local PC

library(rstan)
library(Matrix)
library(future.apply)
rstan_options(auto_write = TRUE)


# ---------------------------------------------------------------------------
# True values, computed once per data-generating setting
# ---------------------------------------------------------------------------
# The estimand theta(a) is the expected count if every area had exposure a:
#   theta(a) = E[ N exp(-3 + f(a) + X beta_X + phi) ]
# It depends on beta_A and the confounding strength, but not on sigma_Z (lambda)
# or on the number of areas, so those scenarios share one truth file.
# phi is drawn iid N(0, spatial_sd^2): phi is independent of X and A, so this gives
# the same marginal truth as the CAR draw and needs no big grid.
mytruth <- function(beta_A = c(0.30, -0.05),  # linear and quadratic effect of (A - 10)
                    conf_scale = 1,           # multiplies gamma_X and beta_X (1 weak, 2 strong)
                    sigma_A = 1.5,            # SD of A given X
                    M = 1e6,                  # Monte Carlo size
                    seed = 1006092577,
                    truth_dir = "truth") {

  file <- file.path(truth_dir, sprintf("truth_bA%g_%g_conf%g.rds", beta_A[1], beta_A[2], conf_scale))
  if (file.exists(file)) return(readRDS(file))

  set.seed(seed)
  gamma_X <- conf_scale * c(-0.75, 0.75, -0.75, 0.75)
  beta_X <- conf_scale * c(-0.5, -0.25, 0.25, 0.5)
  f <- function(a) beta_A[1] * (a - 10) + beta_A[2] * (a - 10)^2

  X <- cbind(rnorm(M), (rgamma(M, shape = 2) - 2) / sqrt(2), rbinom(M, 1, 0.5), rnorm(M))
  N <- round(exp(rnorm(M, 8.5, 1.2)))
  phi <- rnorm(M, 0, 0.3)
  A <- rnorm(M, 10 + as.vector(X %*% gamma_X), sigma_A)

  # fixed exposure levels: quartiles and median of the true exposure
  a_levels <- quantile(A, c(0.25, 0.50, 0.75), names = FALSE)
  base <- N * exp(-3 + as.vector(X %*% beta_X) + phi)
  theta <- sapply(a_levels, function(a) mean(base * exp(f(a))))

  truth <- list(
    a_levels = setNames(a_levels, c("a25", "a50", "a75")),
    values = c(theta_a25 = theta[1], theta_a50 = theta[2], theta_a75 = theta[3],
               contrast_75_25 = theta[3] - theta[1],
               contrast_50_25 = theta[2] - theta[1]),
    # Monte Carlo SE of each theta, as a check that M is large enough
    mc_se = sapply(a_levels, function(a) sd(base * exp(f(a))) / sqrt(M)),
    beta_A = beta_A, conf_scale = conf_scale, M = M
  )
  dir.create(truth_dir, showWarnings = FALSE)
  saveRDS(truth, file)
  truth
}


# ---------------------------------------------------------------------------
# The simulation
# ---------------------------------------------------------------------------
mysim <- function(scenario,                    # label, also the output folder name
                  from = 1, to = 1000,         # which simulated datasets
                  n_areas = 2500,              # number of areas (a square number)
                  lambda = 2.25 / 3.25,        # true reliability ratio (0.69 gives sigma_Z = 1)
                  beta_A = c(0.30, -0.05),     # linear and quadratic effect of (A - 10)
                  conf_scale = 1,              # confounding strength: 1 weak, 2 strong
                  lambda_priors = list(        # one joint fit per uniform range for lambda
                    "non-informative" = c(0, 1),
                    "informative" = c(0.6, 0.8)),
                  fit_oracle_naive = TRUE,     # FALSE for a priors-only rerun
                  n_iter = 4000,               # MCMC iterations incl. warmup, one chain per fit
                  n_warmup = 1000,
                  n_workers = 4,               # datasets run in parallel
                  out_dir = "output") {

  side <- sqrt(n_areas)
  if (side != floor(side)) stop("n_areas must be a square number (e.g. 900, 2500)")

  # fixed settings
  sigma_A <- 1.5
  sigma_Z <- sigma_A * sqrt((1 - lambda) / lambda)
  gamma_X <- conf_scale * c(-0.75, 0.75, -0.75, 0.75)
  beta_X <- conf_scale * c(-0.5, -0.25, 0.25, 0.5)
  spatial_rho <- 0.9
  spatial_sd <- 0.3
  f <- function(a) beta_A[1] * (a - 10) + beta_A[2] * (a - 10)^2

  # truth (computed once, then read from file)
  truth <- mytruth(beta_A = beta_A, conf_scale = conf_scale, sigma_A = sigma_A)
  true_values <- c(truth$values,
                   beta_A1 = beta_A[1], beta_A2 = beta_A[2],
                   lambda = lambda, sigma_Z = sigma_Z, s = sqrt(sigma_A^2 + sigma_Z^2),
                   gamma0 = 10, setNames(gamma_X, paste0("gamma[", 1:4, "]")))

  # The map: a square grid, neighbours share an edge (sparse)
  id <- matrix(seq_len(n_areas), side)
  edges <- rbind(cbind(as.vector(id[-side, ]), as.vector(id[-1, ])),   # vertical neighbours
                 cbind(as.vector(id[, -side]), as.vector(id[, -1])))   # horizontal neighbours
  W <- sparseMatrix(i = c(edges[, 1], edges[, 2]), j = c(edges[, 2], edges[, 1]),
                    x = 1, dims = c(n_areas, n_areas))
  n_neighbours <- rowSums(W)

  # for simulating phi from the CAR: Q = D - rho W, phi = R^-1 z with Q = R'R
  R_car <- chol(forceSymmetric(Diagonal(x = n_neighbours) - spatial_rho * W))

  # for the CAR in Stan: W in CSR form (W is symmetric, so its CSC form is its CSR form)
  # and the eigenvalues of D^-1/2 W D^-1/2 for the log determinant
  D_half <- Diagonal(x = 1 / sqrt(n_neighbours))
  car_data <- list(
    nnz = length(W@x), W_w = W@x, W_v = W@i + 1L, W_u = W@p + 1L,
    D = n_neighbours,
    eig = eigen(as.matrix(D_half %*% W %*% D_half), symmetric = TRUE, only.values = TRUE)$values
  )

  # compile the Stan models once (saved as .rds next to the .stan files, so the
  # parallel workers load them instead of recompiling)
  outcome_file <- normalizePath("models/outcome.stan")
  joint_file <- normalizePath("models/joint.stan")
  stan_model(outcome_file)
  stan_model(joint_file)

  scen_dir <- file.path(out_dir, scenario)
  dir.create(scen_dir, recursive = TRUE, showWarnings = FALSE)
  scen_dir <- normalizePath(scen_dir)
  log_file <- file.path(scen_dir, "log.txt")
  saveRDS(list(scenario = scenario, n_areas = n_areas, lambda = lambda, sigma_Z = sigma_Z,
               beta_A = beta_A, conf_scale = conf_scale, lambda_priors = lambda_priors,
               n_iter = n_iter, n_warmup = n_warmup, truth = truth),
          file.path(scen_dir, "settings.rds"))

  # One simulated dataset ------------------------------------------------------
  one_dataset <- function(i) {
    out_file <- file.path(scen_dir, sprintf("iter_%04d.rds", i))
    t_start <- Sys.time()

    # Data generating process (same seeds in every scenario: common random numbers)
    set.seed(1006092577 + i)
    X <- cbind(X1 = rnorm(n_areas),
               X2 = (rgamma(n_areas, shape = 2) - 2) / sqrt(2),
               X3 = rbinom(n_areas, 1, 0.5),
               X4 = rnorm(n_areas))
    N_i <- round(exp(rnorm(n_areas, 8.5, 1.2)))
    phi <- as.vector(solve(R_car, rnorm(n_areas)))
    phi <- spatial_sd * (phi - mean(phi)) / sd(phi)
    A <- rnorm(n_areas, 10 + as.vector(X %*% gamma_X), sigma_A)
    Z <- rnorm(n_areas, A, sigma_Z)
    Y <- rpois(n_areas, exp(log(N_i) - 3 + f(A) + as.vector(X %*% beta_X) + phi))

    stan_data <- c(list(n = n_areas, Y = Y, log_N = log(N_i), X = X,
                        K = 3, a_levels = as.vector(truth$a_levels)), car_data)

    # starting values close to sensible values
    ols <- lm(Z ~ X)
    log_rate <- log(sum(Y) / sum(N_i))
    start <- list(c0 = log_rate, b_qr = rep(0, 6), eta = log(Y + 0.5), tau = 10, alpha = 0.5)
    start_joint <- list(beta0_c = log_rate, beta_A1 = 0, beta_A2 = 0, beta_X = rep(0, 4),
                        eta = log(Y + 0.5), tau = 10, alpha = 0.5,
                        gamma0_c = mean(Z), gamma = unname(coef(ols)[-1]),
                        s = sigma(ols),
                        A = unname(fitted(ols) + 0.7 * residuals(ols)))  # roughly E[A | Z, X]

    # parameters kept in the output (eta, phi and the latent A are not saved)
    keep_outcome <- c("beta0", "beta_A1", "beta_A2", "beta_X", "tau", "alpha",
                      "theta", "contrast_75_25", "contrast_50_25")
    keep_joint <- c(keep_outcome, "gamma0", "gamma", "s", "lambda", "sigma_Z", "sigma_A")

    # one chain per fit; rstan's own ESS/Rhat warnings are silenced because the
    # diagnostics are saved for every fit and summarised in combine.R
    fit <- function(file, data, init, pars) {
      suppressWarnings(sampling(stan_model(file), data = data, pars = pars,
               chains = 1, cores = 1, iter = n_iter, warmup = n_warmup,
               seed = 1989 + i, init = list(init), refresh = 0))
    }

    # posterior summary and single-chain diagnostics for one fit
    summarise_fit <- function(this_fit, analysis, prior, runtime) {
      draws <- as.array(this_fit)[, 1, , drop = TRUE]   # iterations x parameters
      new_names <- c("theta[1]" = "theta_a25", "theta[2]" = "theta_a50", "theta[3]" = "theta_a75")
      hit <- colnames(draws) %in% names(new_names)
      colnames(draws)[hit] <- new_names[colnames(draws)[hit]]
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
      results$oracle <- run(outcome_file, c(stan_data, list(E = A)), start,
                            keep_outcome, "oracle", "none")
      results$naive <- run(outcome_file, c(stan_data, list(E = Z)), start,
                           keep_outcome, "naive", "none")
    }
    for (p in names(lambda_priors)) {
      ab <- lambda_priors[[p]]
      prior_label <- sprintf("%s Uniform(%.2f, %.2f)", p, ab[1], ab[2])
      results[[p]] <- run(joint_file,
                          c(stan_data, list(Z = Z, lambda_lower = ab[[1]], lambda_upper = ab[[2]])),
                          c(start_joint, list(lambda = mean(ab))), keep_joint, "joint", prior_label)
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
                  future.packages = c("rstan", "Matrix"))
  } else {
    lapply(todo, one_dataset)
  }
  cat("Scenario", scenario, "finished\n")
  invisible(NULL)
}

# rbind for data frames that may have different columns (a failed fit has fewer)
rbind_fill <- function(...) {
  dfs <- list(...)
  cols <- unique(unlist(lapply(dfs, names)))
  do.call(rbind, lapply(dfs, function(d) {
    for (cc in setdiff(cols, names(d))) d[[cc]] <- NA
    d[cols]
  }))
}
