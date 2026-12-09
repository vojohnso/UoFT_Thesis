# Builds the data lists for the latent exposure Stan models (the true exposure is never
# passed to Stan).
# The oracle and naive data are built from these in stan/scripts/run_study.R.
# sim:    one dataset from data.generate()
# a_grid: exposure values at which theta(a) is evaluated

# Outcome, covariates and surrogate
make_stan_data_latent <- function(sim, a_grid = seq(5, 15, by = 1)) {
  list(
    N = nrow(sim),
    G = length(a_grid),
    Y = as.integer(sim$Yi),
    pop = as.numeric(sim$Ni),
    rate_est = as.integer(isTRUE(getOption("theta_rate", TRUE))),   # 1: theta is the average rate
    X = as.matrix(sim[, c("Xi1", "Xi2", "Xi3", "Xi4")]),
    Z = as.numeric(sim$Zi),
    a_grid = as.numeric(a_grid)
  )
}

# Adjacency matrix for the CAR spatial effect. Areas are the cells of the rook grid used by
# data.generate(), in the same order (area_id)
# The CAR dependence parameter rho is estimated in the Stan model (the simulation uses rho_A = 0.9)
car_structure <- function(n_areas) {
  list(W = make_adj_matrix(n_areas))
}

# Linear joint model: adds the neighbour matrix and the calibration covariate D
make_stan_data_latent_D_priors <- function(sim, a_grid = seq(5, 15, by = 1)) {
  c(make_stan_data_latent(sim, a_grid), car_structure(nrow(sim)), list(D = as.numeric(sim$Di)))
}

# Spline knots on the standardised surrogate scale: boundary knots at the 5% / 95%
# quantiles of Z, interior knots at
# equal-spaced quantiles
# df = number of basis columns (df + 1 knots)
# Returns the Stan data entries K (number of knots), knots, centre, scale
spline_knots_data <- function(Z, df = 5) {
  centre <- mean(Z)
  scale <- sd(Z)
  q <- quantile(Z, c(0.05, seq(0, 1, length.out = df + 1)[-c(1, df + 1)], 0.95), names = FALSE)
  list(K = df + 1L, knots = (q - centre) / scale, centre = centre, scale = scale)
}

# Spline joint model: the basis is built in Stan from the latent exposure, so only the
# knots are passed
make_stan_data_latent_D_spline <- function(sim, a_grid = seq(5, 15, by = 1), df = 5) {
  d <- make_stan_data_latent_D_priors(sim, a_grid)
  c(d, spline_knots_data(d$Z, df))
}
