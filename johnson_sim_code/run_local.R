# Run the simulation on a local PC.
# Needs: rstan (with a working C++ toolchain, e.g. Rtools on Windows), Matrix,
# future.apply and, for combine.R, dplyr.
# Set the working directory to the folder that holds mysim.R and models/.
source("mysim.R")

# Step 0: quick test that everything runs (100 areas, short chains, a few minutes).
# The first call compiles the two Stan models (a few minutes, once only).
mysim("test", from = 1, to = 4, n_areas = 100, n_iter = 600, n_warmup = 300,
      n_workers = 4, out_dir = "output_test")
# then: source("combine.R") with out_dir <- "output_test", or Rscript combine.R output_test

# Step 1: pilot. Run a few datasets of the base scenario with the full settings and
# check ESS and run time in output/pilot (ESS for beta_A1 and lambda is the bottleneck).
# Timing on one core, 2500 areas, 1000 iterations: ~25 s each for oracle and naive,
# ~2.3 min for each joint fit. So the default 4000 iterations (1000 warmup) is about
# 20 min per dataset per core.
# mysim("pilot", from = 1, to = 4)

# Step 2: the six scenarios, one lever changed at a time from the base case,
# 1000 datasets each. Each call can be stopped and rerun: finished datasets are skipped.
# The truth is computed once per beta_A / confounding setting and saved in truth/.
# mysim("base",          to = 1000)                                   # lambda 0.69, n 2500
# mysim("lambda_0.5",    to = 1000, lambda = 0.5)
# mysim("lambda_0.9",    to = 1000, lambda = 0.9)
# mysim("weak_effect",   to = 1000, beta_A = c(0.15, -0.025))
# mysim("strong_conf",   to = 1000, conf_scale = 2)
# mysim("n_900",         to = 1000, n_areas = 900)

# Step 3 (sensitivity, separate run): misspecified informative priors on lambda,
# joint model only, same datasets as the base scenario
# mysim("base_misspecified", to = 1000, fit_oracle_naive = FALSE,
#       lambda_priors = list("too low" = c(0.45, 0.65), "too high" = c(0.75, 0.95)))
