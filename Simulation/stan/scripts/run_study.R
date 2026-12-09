# All results in the thesis update, from one runner: same datasets, priors, spline basis,
# sampler settings and diagnostics.
#   linear study: linear truth, linear exposure effect (oracle, naive, joint over five
#   reliability ranges and three slope ranges)
#   spline study: the same with a natural cubic spline, for a linear and a quadratic truth
# Usage (from Simulation/): Rscript stan/scripts/run_study.R <linear|spline> <first_rep>
# <last_rep> [iter=6000] [out_root=output/stan/study] [benchmarks]
# Passing "benchmarks" as the sixth argument refits only oracle and naive in existing
# result files (used after fixing ns_basis)
# Summarise with: Rscript stan/scripts/summarise_study.R

library(rstan)
source("gen_data.R")
source("stan/R/prep_data.R")
source("stan/R/compile_model.R")
source("stan/R/diagnostics.R")

# ---- Settings ----------------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
study <- match.arg(args[1], c("linear", "spline"))
first_rep <- as.integer(args[2])
last_rep <- as.integer(args[3])
n_iter <- if (length(args) >= 4) as.integer(args[4]) else 6000L
out_root <- if (length(args) >= 5) args[5] else "output/stan/study"
out_dir <- file.path(out_root, study)
benchmarks_only <- length(args) >= 6 && args[6] == "benchmarks"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

n_areas <- 100
a_grid <- seq(5, 15, by = 1)
# positions in a_grid of the two exposures whose difference is the ATE (theta(12) - theta(8))
ate_cols <- match(c(8, 12), a_grid)
n_basis <- 5   # spline columns

# one fixed list of seeds, so replicate r is always the same dataset
set.seed(1006092577)
seeds <- sample.int(.Machine$integer.max, 100)

# reliability prior ranges (Uniform) for the joint model
reliability_ranges <- list(informative = c(0.6, 0.8), wide = c(0.4, 0.95), vague = c(0.05, 1),
                           "wrong low" = c(0.3, 0.55), "wrong high" = c(0.85, 1))
# slope prior ranges (Uniform): "fixed" is a tiny interval around the true slope of 1
slope_ranges <- list(fixed = c(0.999, 1.001), "0.8 to 1.2" = c(0.8, 1.2),
                     "0.6 to 1.4" = c(0.6, 1.4))
# true exposure-response curves the data are generated from
truth_forms <- if (study == "linear") "linear" else c("linear", "quadratic")

benchmark_model <- compile_model("gcomp_known_exposure_car_matched")
joint_model <- compile_model(
  if (study == "linear") "gcomp_latent_exposure_D_reliab_zscale"
  else "gcomp_latent_exposure_D_reliab_spline_zscale"
)

# ---- Helpers -----------------------------------------------------------------------------

# natural cubic spline basis, the R copy of ns_basis() in the spline Stan model
# x: exposure values, knots: knot locations. Returns length(x) rows and length(knots) - 1 columns
ns_basis <- function(x, knots) {
  n_knots <- length(knots)
  cube_part <- function(u) pmax(u, 0)^3
  # d_k(x): cubic part for knot k, rescaled by the gap to the last knot
  d_k <- function(k) {
    (cube_part(x - knots[k]) - cube_part(x - knots[n_knots])) / (knots[n_knots] - knots[k])
  }
  curved_cols <- lapply(1:(n_knots - 2), function(k) d_k(k) - d_k(n_knots - 1))
  cbind(x, do.call(cbind, curved_cols))
}

# Stan data for the oracle or naive fit, where `exposure` is the true A (oracle) or Z (naive)
# Spline study: same basis as the joint model (knots from Z, centred at the mean of Z)
benchmark_data <- function(sim, exposure) {
  stan_base <- make_stan_data_latent_D_priors(sim, a_grid)
  if (study == "linear") {
    basis_obs <- matrix(exposure)
    basis_grid <- matrix(a_grid)
    beta_A_sd <- 0.5
  } else {
    knot_info <- spline_knots_data(sim$Zi, n_basis)
    basis_at_centre <- ns_basis(0, knot_info$knots)
    standardise <- function(x) (x - knot_info$centre) / knot_info$scale
    basis_obs <- sweep(ns_basis(standardise(exposure), knot_info$knots), 2, basis_at_centre)
    basis_grid <- sweep(ns_basis(standardise(a_grid), knot_info$knots), 2, basis_at_centre)
    beta_A_sd <- 5
  }
  shared <- stan_base[c("N", "G", "Y", "pop", "rate_est", "X", "W")]
  c(shared, list(K = ncol(basis_obs), B = unname(basis_obs), Bg = unname(basis_grid),
                 beta_A_sd = beta_A_sd))
}

# one place for the sampler settings, so every fit is run the same way
fit_model <- function(model, data, seed, init = "random") {
  sampling(model, data = data, chains = 4, iter = n_iter, warmup = n_iter / 2, cores = 4,
           seed = seed, refresh = 0, init = init, control = list(adapt_delta = 0.9))
}

# theta draws as an array: iterations x chains x grid values
extract_theta <- function(fit) rstan::extract(fit, "theta", permuted = FALSE)

# Main loop: one dataset per truth form and replicate

for (truth_form in truth_forms) for (rep_id in first_rep:last_rep) {
  result_file <- file.path(out_dir, sprintf("rep%02d_%s.rds", rep_id, truth_form))
  if (file.exists(result_file) && !benchmarks_only) next
  seed <- seeds[rep_id]
  set.seed(seed)
  sim <- data.generate(seed = seed, n_areas = n_areas, out_form = truth_form,
                       spatial_in = "outcome", bZ1 = 1, bZ2 = 0.5, sigma_Z = 1)
  true_curve <- true_erf_pop(a_grid, truth_form, spatial_in = "outcome", n_areas = n_areas)
  true_ate <- true_curve[ate_cols[2]] - true_curve[ate_cols[1]]

  # results collected for this dataset: one ATE row and one block of curve rows per fit
  ate_rows <- list()
  curve_rows <- list()
  ate_draws <- list()

  # adds one fit to the results: the ATE, the whole curve, and convergence of the underlying
  # fit (R-hat, Geweke, divergences, ESS). The same columns for every method
  record_result <- function(fit, theta_draws, method, slope) {
    ate_chains <- theta_draws[, , ate_cols[2]] - theta_draws[, , ate_cols[1]]
    ate_vec <- as.vector(ate_chains)
    theta_flat <- matrix(theta_draws, ncol = length(a_grid))
    ate_rows[[length(ate_rows) + 1]] <<- data.frame(
      rep = rep_id, dgp = truth_form, method = method, slope = slope,
      ate_median = median(ate_vec),
      ate_lo = quantile(ate_vec, .025),
      ate_hi = quantile(ate_vec, .975),
      ate_truth = true_ate,
      ate_rhat = rstan::Rhat(ate_chains),
      ate_ess = rstan::ess_bulk(ate_chains),
      convergence_summary(fit),
      row.names = NULL
    )
    curve_rows[[length(curve_rows) + 1]] <<- data.frame(
      rep = rep_id, dgp = truth_form, method = method, slope = slope, a = a_grid,
      med = apply(theta_flat, 2, median),
      lo = apply(theta_flat, 2, quantile, .025),
      hi = apply(theta_flat, 2, quantile, .975),
      truth = true_curve,
      row.names = NULL
    )
    ate_draws[[paste(method, slope)]] <<- ate_chains
  }

  # oracle (true exposure A) and naive (surrogate Z used as if it were the exposure)
  for (method in c("oracle", "naive")) {
    exposure <- if (method == "oracle") sim$Ai else sim$Zi
    fit <- fit_model(benchmark_model, benchmark_data(sim, exposure), seed)
    record_result(fit, extract_theta(fit), method, "fixed")
  }

  # benchmarks only: swap the new oracle and naive results into the existing file
  if (benchmarks_only) {
    old <- readRDS(result_file)
    old_is_joint <- !old$wide$method %in% c("oracle", "naive")
    old_curve_is_joint <- !old$curve$method %in% c("oracle", "naive")
    old_draws_are_joint <- !grepl("^(oracle|naive) ", names(old$ate_draws))
    saveRDS(list(
      wide = rbind(do.call(rbind, ate_rows), old$wide[old_is_joint, ]),
      curve = rbind(do.call(rbind, curve_rows), old$curve[old_curve_is_joint, ]),
      ate_draws = c(ate_draws, old$ate_draws[old_draws_are_joint]),
      meta = old$meta
    ), result_file)
    cat(sprintf("rep %d %s benchmarks refitted\n", rep_id, truth_form))
    next
  }

  # joint model: one fit per reliability range
  joint_base <- if (study == "linear") {
    make_stan_data_latent_D_priors(sim, a_grid)
  } else {
    make_stan_data_latent_D_spline(sim, a_grid, df = n_basis)
  }
  for (rel_name in names(reliability_ranges)) {
    rel_range <- reliability_ranges[[rel_name]]
    joint_data <- c(joint_base, list(
      rel_lo = rel_range[1], rel_hi = rel_range[2], sdZ = sd(sim$Zi),
      beta_Z1_lo = slope_ranges$fixed[1], beta_Z1_hi = slope_ranges$fixed[2]
    ))
    if (study == "linear") joint_data <- c(joint_data, list(beta_A_mean = 0, beta_A_sd = 0.5))
    # starting values: the latent exposure A starts at the surrogate Z
    init_values <- c(
      list(beta0 = -3, beta_X = rep(0, 4), gamma0 = mean(sim$Zi), gamma_A = rep(0, 4),
           A = sim$Zi, phi = rep(0, n_areas), sigma_phi = 1, rho = 0.5, beta_Z2 = 0,
           tau = 1.5, rel = mean(rel_range)),
      if (study == "linear") list(beta_A_zs = 0) else list(beta_A = rep(0, n_basis))
    )
    fit <- fit_model(joint_model, joint_data, seed, init = function() init_values)
    record_result(fit, extract_theta(fit), rel_name, "fixed")

    # other slope ranges: no refit, theta is recomputed from the same posterior draws
    for (slope_name in names(slope_ranges)[-1]) {
      joint_data$beta_Z1_lo <- slope_ranges[[slope_name]][1]
      joint_data$beta_Z1_hi <- slope_ranges[[slope_name]][2]
      gq <- gqs(joint_model, data = joint_data, draws = as.matrix(fit), seed = seed)
      # as.matrix keeps the chain order
      theta_draws <- array(as.matrix(gq, pars = "theta"), dim = dim(extract_theta(fit)))
      record_result(fit, theta_draws, rel_name, slope_name)
    }
    cat(sprintf("rep %d %s %s done\n", rep_id, truth_form, rel_name))
  }

  saveRDS(list(
    wide = do.call(rbind, ate_rows),
    curve = do.call(rbind, curve_rows),
    ate_draws = ate_draws,
    meta = list(seed = seed, iter = n_iter, R = R.version.string,
                rstan = as.character(packageVersion("rstan")), date = Sys.time())
  ), result_file)
}
cat("ALL DONE\n")
