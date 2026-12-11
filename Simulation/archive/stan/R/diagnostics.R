# Convergence diagnostics for one stanfit: R-hat (maximum and which parameter) and
# Geweke z-scores, per chain, for the scalar parameters and the estimand theta
#
# Geweke compares the first 10% and last 50% of each chain. Under convergence the
# z-score is approximately standard normal, so |z| >= 1.96 flags non-stationarity

library(coda)

# Parameters checked (those present in the fitted model are used)
key_pars <- c(
  "beta0", "beta_A", "beta_A_zs", "beta_X", "gamma0", "gamma_A", "sigma_A", "sigma_phi", "rho",
  # beta_Z1 is left out: in the Z-scale models it is an independent prior draw
  "beta_Z2", "sigma_Z", "tau", "rel", "theta"
)

convergence_summary <- function(fit) {
  pars <- intersect(key_pars, fit@model_pars)
  mc <- As.mcmc.list(fit, pars = pars)

  # Geweke z-scores for every parameter in every chain (finite values only)
  z <- unlist(lapply(mc, function(ch) {
    g <- geweke.diag(ch, frac1 = 0.1, frac2 = 0.5)$z
    g[is.finite(g)]
  }))

  # R-hat for all parameters, and for the key parameters only
  sm <- summary(fit)$summary
  rh <- sm[, "Rhat"]
  rh_key <- rh[sub("\\[.*", "", names(rh)) %in% pars]

  # Divergent transitions after warm-up
  sp <- get_sampler_params(fit, inc_warmup = FALSE)

  list(
    div = sum(sapply(sp, function(m) sum(m[, "divergent__"]))),
    max_rhat = max(rh, na.rm = TRUE),
    rhat_key = max(rh_key, na.rm = TRUE),
    worst_param = names(rh_key)[which.max(rh_key)],
    geweke_max_abs_z = max(abs(z)),
    geweke_frac_flag = mean(abs(z) > 1.96)
  )
}

# Posterior mean and sd of the scalar parameters that carry the error and spatial
# structure (NA when the model lacks one).
# sigma_Z and sigma_N are barely identified, so comparing their posterior with their prior
# shows whether the data inform them
scalar_pars <- c("sigma_Z", "sigma_N", "sigma_A", "sigma_phi", "rho")

posterior_scalars <- function(fit) {
  out <- list()
  for (p in scalar_pars) {
    v <- if (p %in% fit@model_pars) as.numeric(rstan::extract(fit, p)[[1]]) else NA_real_
    out[[paste0(p, "_mean")]] <- mean(v)
    out[[paste0(p, "_sd")]] <- sd(v)
  }
  as.data.frame(out)
}

# Saves a trace plot (post-warmup draws, one line per chain) of the main scalar parameters
# of a fit to
# output/stan/traces/<study>/rep<rep>_<label>.png. Traces live in their own folder, apart
# from the result files.
save_trace <- function(fit, study, rep, label, extra = c("theta[1]", "theta[11]")) {
  dir <- file.path("output", "stan", "traces", study)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  main <- c("sigma_Z", "sigma_N", "rho", "sigma_phi", "beta0", "beta_A")
  pars <- c(intersect(main, fit@model_pars), extra)
  pars <- intersect(pars, c(fit@model_pars, rownames(rstan::summary(fit)$summary)))
  tag <- gsub("^_|_$", "", gsub("[^A-Za-z0-9.]+", "_", label))
  p <- rstan::traceplot(fit, pars = pars, inc_warmup = FALSE) +
    ggplot2::theme(legend.position = "bottom")
  file <- file.path(dir, sprintf("rep%d_%s.png", rep, tag))
  ggplot2::ggsave(file, p, width = 10, height = 7, dpi = 100)
}
