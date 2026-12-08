# All results in the thesis update, from one runner: same datasets, priors, spline basis, sampler settings and diagnostics.
#   linear study: linear truth, linear exposure effect (oracle, naive, joint over five reliability ranges and three slope ranges)
#   spline study: the same with a natural cubic spline, for a linear and a quadratic truth
# Usage (from Simulation/): Rscript stan/scripts/run_study.R <linear|spline> <first_rep> <last_rep> [iter=6000] [out_root=output/stan/study]
# Summarise with: Rscript stan/scripts/summarise_study.R
library(rstan)
source("gen_data.R")
source("stan/R/prep_data.R")
source("stan/R/compile_model.R")
source("stan/R/diagnostics.R")
args <- commandArgs(trailingOnly = TRUE)
study <- match.arg(args[1], c("linear", "spline"))
r1 <- as.integer(args[2])
r2 <- as.integer(args[3])
iter <- if (length(args) >= 4) as.integer(args[4]) else 6000L
out_dir <- file.path(if (length(args) >= 5) args[5] else "output/stan/study", study)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
n_areas <- 100
a_grid <- seq(5, 15, by = 1)
ia <- match(c(8, 12), a_grid)
df <- 5
set.seed(1006092577)
seeds <- sample.int(.Machine$integer.max, 100)
rels <- list(informative = c(0.6, 0.8), wide = c(0.4, 0.95), vague = c(0.05, 1), "wrong low" = c(0.3, 0.55), "wrong high" = c(0.85, 1))
slopes <- list(fixed = c(0.999, 1.001), "0.8 to 1.2" = c(0.8, 1.2), "0.6 to 1.4" = c(0.6, 1.4))
dgps <- if (study == "linear") "linear" else c("linear", "quadratic")
mod_k <- compile_model("gcomp_known_exposure_car_matched")
mod <- compile_model(if (study == "linear") "gcomp_latent_exposure_D_reliab_zscale" else "gcomp_latent_exposure_D_reliab_spline_zscale")

# natural cubic spline basis, the R copy of ns_basis() in the spline Stan model
ns_basis <- function(x, knots) {
  K <- length(knots)
  p3 <- function(v) pmax(v, 0)^3
  d <- function(k) (p3(x - knots[k]) - p3(x - knots[K])) / (knots[K] - knots[k])
  cbind(x, sapply(1:(K - 2), function(k) d(k) - d(K - 1)))
}
# exposure basis for the oracle and naive fits: identical to the joint model (knots from Z, centred at the mean of Z)
bench_data <- function(sim, expo) {
  base <- make_stan_data_latent_D_priors(sim, a_grid)
  if (study == "linear") {
    B <- matrix(expo)
    Bg <- matrix(a_grid)
    beta_sd <- 0.5
  } else {
    k <- spline_knots_data(sim$Zi, df)
    b0 <- ns_basis(0, k$knots)
    B <- sweep(ns_basis((expo - k$centre) / k$scale, k$knots), 2, b0)
    Bg <- sweep(ns_basis((a_grid - k$centre) / k$scale, k$knots), 2, b0)
    beta_sd <- 5
  }
  c(base[c("N", "G", "Y", "pop", "rate_est", "X", "W")], list(K = ncol(B), B = unname(B), Bg = unname(Bg), beta_A_sd = beta_sd))
}
run <- function(model, dat, seed, init = "random") sampling(model, data = dat, chains = 4, iter = iter, warmup = iter / 2, cores = 4, seed = seed, refresh = 0, init = init, control = list(adapt_delta = 0.9))

for (of in dgps) for (r in r1:r2) {
  f <- file.path(out_dir, sprintf("rep%02d_%s.rds", r, of))
  if (file.exists(f)) next
  s <- seeds[r]
  set.seed(s)
  sim <- data.generate(seed = s, n_areas = n_areas, out_form = of, spatial_in = "outcome", bZ1 = 1, bZ2 = 0.5, sigma_Z = 1)
  truth <- true_erf_pop(a_grid, of, spatial_in = "outcome", n_areas = n_areas)
  wide <- list()
  curve <- list()
  draws <- list()
  # one set of columns for every method: estimates, then convergence of the underlying fit (R-hat, Geweke, divergences, ESS)
  add <- function(fit, theta_arr, method, slope) {
    ate <- theta_arr[, , ia[2]] - theta_arr[, , ia[1]]
    th <- matrix(theta_arr, ncol = length(a_grid))
    v <- as.vector(ate)
    wide[[length(wide) + 1]] <<- data.frame(rep = r, dgp = of, method = method, slope = slope, ate_median = median(v), ate_lo = quantile(v, .025), ate_hi = quantile(v, .975),
      ate_truth = truth[ia[2]] - truth[ia[1]], ate_rhat = rstan::Rhat(ate), ate_ess = rstan::ess_bulk(ate), convergence_summary(fit), row.names = NULL)
    curve[[length(curve) + 1]] <<- data.frame(rep = r, dgp = of, method = method, slope = slope, a = a_grid, med = apply(th, 2, median), lo = apply(th, 2, quantile, .025), hi = apply(th, 2, quantile, .975), truth = truth, row.names = NULL)
    draws[[paste(method, slope)]] <<- ate
  }
  theta_of <- function(fit) rstan::extract(fit, "theta", permuted = FALSE)
  for (m in c("oracle", "naive")) {
    fit <- run(mod_k, bench_data(sim, if (m == "oracle") sim$Ai else sim$Zi), s)
    add(fit, theta_of(fit), m, "fixed")
  }
  base <- if (study == "linear") make_stan_data_latent_D_priors(sim, a_grid) else make_stan_data_latent_D_spline(sim, a_grid, df = df)
  for (rn in names(rels)) {
    rl <- rels[[rn]]
    d <- c(base, list(rel_lo = rl[1], rel_hi = rl[2], sdZ = sd(sim$Zi), beta_Z1_lo = slopes$fixed[1], beta_Z1_hi = slopes$fixed[2]))
    if (study == "linear") d <- c(d, list(beta_A_mean = 0, beta_A_sd = 0.5))
    start <- c(list(beta0 = -3, beta_X = rep(0, 4), gamma0 = mean(sim$Zi), gamma_A = rep(0, 4), A = sim$Zi, phi = rep(0, n_areas), sigma_phi = 1, rho = 0.5, beta_Z2 = 0, tau = 1.5, rel = mean(rl)),
               if (study == "linear") list(beta_A_zs = 0) else list(beta_A = rep(0, df)))
    fit <- run(mod, d, s, init = function() start)
    add(fit, theta_of(fit), rn, "fixed")
    for (sn in names(slopes)[-1]) {   # other slope ranges: applied to the same posterior draws
      d$beta_Z1_lo <- slopes[[sn]][1]
      d$beta_Z1_hi <- slopes[[sn]][2]
      g <- gqs(mod, data = d, draws = as.matrix(fit), seed = s)
      add(fit, array(as.matrix(g, pars = "theta"), dim = dim(theta_of(fit))), rn, sn)   # as.matrix keeps chain order
    }
    cat(sprintf("rep %d %s %s done\n", r, of, rn))
  }
  saveRDS(list(wide = do.call(rbind, wide), curve = do.call(rbind, curve), ate_draws = draws,
               meta = list(seed = s, iter = iter, R = R.version.string, rstan = as.character(packageVersion("rstan")), date = Sys.time())), f)
}
cat("ALL DONE\n")
