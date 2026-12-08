library(splines)

# Builds the data list for the Stan models.
# sim:      one dataset from data.generate()
# exposure: "oracle" uses the true exposure Ai, "naive" uses the surrogate Zi
# df:       degrees of freedom of the natural cubic spline for the exposure effect
# a_grid:   exposure values at which theta(a) is evaluated
#
# The spline basis is built here (not in Stan): knots sit at quantiles of the observed exposure, and the
# same basis is evaluated at the grid values, so "set the exposure to a for everyone" is a row of Bg 
make_stan_data <- function(sim, exposure = c("oracle", "naive"), df = 5,
                           a_grid = seq(5, 15, by = 1)) {
  exposure <- match.arg(exposure)
  a_obs <- if (exposure == "oracle") sim$Ai else sim$Zi
  basis <- ns(a_obs, df = df)
  B <- matrix(as.numeric(basis), ncol = df)
  Bg <- matrix(as.numeric(predict(basis, a_grid)), ncol = df)
  centre <- colMeans(B)
  list(
    N = nrow(sim),
    K = df,
    G = length(a_grid),
    Y = as.integer(sim$Yi),
    pop = as.numeric(sim$Ni),
    rate_est = as.integer(isTRUE(getOption("theta_rate", TRUE))),
    X = as.matrix(sim[, c("Xi1", "Xi2", "Xi3", "Xi4")]),
    B = sweep(B, 2, centre),
    Bg = sweep(Bg, 2, centre)
  )
}

# Latent exposure model: the true exposure is not given to Stan, only the surrogate Z.
# sigma_Z is the known error SD (the fitted model is told the error model)
# The exposure effect is a straight line in A, so no spline basis is needed (a spline basis would
# have to be rebuilt inside Stan from the latent A)
make_stan_data_latent <- function(sim, sigma_Z, a_grid = seq(5, 15, by = 1)) {
  list(
    N = nrow(sim),
    G = length(a_grid),
    Y = as.integer(sim$Yi),
    pop = as.numeric(sim$Ni),
    rate_est = as.integer(isTRUE(getOption("theta_rate", TRUE))),
    X = as.matrix(sim[, c("Xi1", "Xi2", "Xi3", "Xi4")]),
    Z = as.numeric(sim$Zi),
    sigma_Z = sigma_Z,
    a_grid = as.numeric(a_grid)
  )
}

# Adjacency matrix for the CAR spatial effect. Areas are the cells of the rook grid used by
# data.generate(), in the same order (area_id). Stan gets the dense matrix.
# The CAR dependence parameter rho is estimated in the Stan model (the simulation uses rho_A = 0.9).
car_structure <- function(n_areas) {
  W <- make_adj_matrix(n_areas)
  list(W = W)
}

# Latent exposure model with the Option A error model Z = bZ1 * A + bZ2 * D + noise.
# Known version: bZ1, bZ2 and sigma_Z are data (the fitted model is told the error model); no spatial term.
make_stan_data_latent_D <- function(sim, bZ1 = 1, bZ2 = 0.5, sigma_Z = 1, a_grid = seq(5, 15, by = 1)) {
  c(make_stan_data_latent(sim, sigma_Z, a_grid), list(D = as.numeric(sim$Di), beta_Z1 = bZ1, beta_Z2 = bZ2))
}

# Reduced version: the slope of Z on A is fixed at 1 (it sets the scale of A and is not identified by the data);
# beta_Z2 and sigma_Z are parameters with priors written in the Stan file.
# The neighbour structure is included for the CAR spatial effect (rho estimated).
make_stan_data_latent_D_priors <- function(sim, a_grid = seq(5, 15, by = 1)) {
  d <- make_stan_data_latent(sim, sigma_Z = 1, a_grid = a_grid)
  d$sigma_Z <- NULL
  c(d, car_structure(nrow(sim)), list(D = as.numeric(sim$Di)))
}

# Berkson latent model: Z, X, outcomes and the adjacency matrix; no D (the Berkson surrogate has no D shift).
# The prior for sigma_N (sigma_N_mean, sigma_N_sd) is added by the caller
make_stan_data_berkson <- function(sim, a_grid = seq(5, 15, by = 1)) {
  d <- make_stan_data_latent(sim, sigma_Z = 1, a_grid = a_grid)
  d$sigma_Z <- NULL
  c(d, car_structure(nrow(sim)))
}

# Spline knots on the standardised surrogate scale: boundary knots at the 5% / 95% quantiles of Z, interior knots at
# equal-spaced quantiles; df = number of basis columns (df + 1 knots). Returns the Stan data entries K, knots, centre, scale
spline_knots_data <- function(Z, df) {
  centre <- mean(Z)
  scale <- sd(Z)
  q <- quantile(Z, c(0.05, seq(0, 1, length.out = df + 1)[-c(1, df + 1)], 0.95), names = FALSE)
  list(K = df + 1L, knots = (q - centre) / scale, centre = centre, scale = scale)
}

# Spline version of the reduced model: the basis is built in Stan from the latent A, so only the knots are passed.
make_stan_data_latent_D_spline <- function(sim, a_grid = seq(5, 15, by = 1), df = 3) {
  d <- make_stan_data_latent_D_priors(sim, a_grid)
  c(d, spline_knots_data(d$Z, df))
}

# Spline version of the Berkson latent model (same knots as the classical spline model)
make_stan_data_berkson_spline <- function(sim, a_grid = seq(5, 15, by = 1), df = 3) {
  d <- make_stan_data_berkson(sim, a_grid)
  c(d, spline_knots_data(d$Z, df))
}
