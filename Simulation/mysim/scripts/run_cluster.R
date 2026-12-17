# Run one scenario from scenarios.csv, using every core the job was given.
#   Rscript scripts/run_cluster.R B1            all datasets of scenario B1
#   Rscript scripts/run_cluster.R B1 1 4        only datasets 1 to 4 (for a test)
# Run from the mysim folder. Saved datasets are skipped, so a stopped job can be resubmitted.

args <- commandArgs(trailingOnly = TRUE)
id <- args[1]
scenarios <- read.csv("scripts/scenarios.csv", stringsAsFactors = FALSE)
row <- scenarios[scenarios$id == id, ]
if (nrow(row) != 1) stop("scenario ", id, " is not in scripts/scenarios.csv")

from <- if (length(args) >= 3) as.numeric(args[2]) else 1
to <- if (length(args) >= 3) as.numeric(args[3]) else row$n_datasets
n_workers <- as.numeric(Sys.getenv("SLURM_CPUS_PER_TASK", "4"))
prior_names <- strsplit(row$priors, ";")[[1]]

# uniform ranges for lambda: informative is the truth +- 0.1, wrong ones are shifted by about 0.2
lambda_range <- function(name, lambda) {
  switch(name,
    "non-informative" = c(0, 1),
    "informative" = c(max(0, lambda - 0.1), min(1, lambda + 0.1)),
    "wrong-low" = c(lambda - 0.25, lambda - 0.05),
    "wrong-high" = c(lambda + 0.05, min(1, lambda + 0.25)))
}

if (row$model == "lambda") {
  source("scripts/mysim.R")
  lambda_priors <- lapply(prior_names, lambda_range, lambda = row$lambda)
  names(lambda_priors) <- prior_names
  mysim(id, from = from, to = to, n_areas = row$n_areas, lambda = row$lambda,
        beta_A = c(row$beta_A1, row$beta_A2), conf_scale = row$conf_scale,
        lambda_priors = lambda_priors, truth_from_prior = row$truth_from_prior == 1,
        n_workers = n_workers)
} else {
  source("scripts/mysim_slope.R")
  # centre on no bias (beta_Z0 = 0, beta_Z1 = 1) or on the true values, tight or wide spread
  slope_prior <- function(name) {
    centre_truth <- grepl("true", name)
    tight <- grepl("tight", name)
    list(beta_Z0 = c(if (centre_truth) row$beta_Z0 else 0, if (tight) 0.25 else 0.5),
         beta_Z1 = c(if (centre_truth) row$beta_Z1 else 1, if (tight) 0.05 else 0.1),
         lambda = if (centre_truth) lambda_range("informative", row$lambda) else c(0, 1))
  }
  priors <- lapply(prior_names, slope_prior)
  names(priors) <- prior_names
  mysim_slope(id, from = from, to = to, n_areas = row$n_areas, lambda = row$lambda,
              beta_A = c(row$beta_A1, row$beta_A2), conf_scale = row$conf_scale,
              beta_Z0 = row$beta_Z0, beta_Z1 = row$beta_Z1,
              priors = priors, truth_from_prior = row$truth_from_prior == 1,
              n_workers = n_workers)
}
