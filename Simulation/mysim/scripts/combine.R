# Combine the saved iterations and compute the performance measures.
suppressPackageStartupMessages(library(dplyr))

args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args) > 0) args[1] else "output"   # "output_test" for the test run
rhat_max <- 1.01        # use 1.05 for the looser rule
ess_min <- 400
max_divergent <- 5     # 0.1% of the 6000 draws kept per fit

# all fits, one row per fit and estimand
res <- list.files(out_dir, pattern = "^iter_\\d+\\.rds$", recursive = TRUE, full.names = TRUE) |>
  lapply(readRDS) |>
  bind_rows()

if ("error" %in% names(res)) {
  failed <- filter(res, !is.na(error))
  if (nrow(failed) > 0) {
    cat(nrow(failed), "fits failed:\n")
    print(count(failed, scenario, analysis, prior, error))
  }
  res <- filter(res, is.na(error))
}

# Convergence, per fit: every key parameter passes split-Rhat and ESS, and at most
# max_divergent divergent draws.
# Key parameters: the dose-response (beta_A, theta contrasts) and, for the joint
# model, the exposure and measurement models (gamma0, gamma, s, lambda, sigma_Z, beta_Z0, beta_Z1)
key <- c("beta_A1", "beta_A2", "contrast_75_25", "contrast_50_25",
         "gamma0", "gamma[1]", "gamma[2]", "gamma[3]", "gamma[4]", "s", "lambda", "sigma_Z",
         "beta_Z0", "beta_Z1")
res <- res |>
  group_by(scenario, iter, analysis, prior) |>
  mutate(converged = all((rhat < rhat_max & ess_bulk > ess_min & ess_tail > ess_min)[estimand %in% key]) &
           n_divergent[1] <= max_divergent) |>
  ungroup()

# proportion of converged fits
convergence <- res |>
  distinct(scenario, iter, analysis, prior, converged, n_divergent, n_max_treedepth, ebfmi, runtime_sec) |>
  group_by(scenario, analysis, prior) |>
  summarise(n_fits = n(),
            prop_converged = mean(converged),
            prop_any_divergent = mean(n_divergent > 0),
            prop_max_treedepth = mean(n_max_treedepth > 0),
            prop_low_ebfmi = mean(ebfmi < 0.3),
            median_runtime_min = median(runtime_sec) / 60,
            .groups = "drop")

# bias, RMSE, coverage and interval width (posterior median as the point estimate)
performance <- function(d) {
  d |>
    group_by(scenario, analysis, prior, estimand) |>
    summarise(n = n(),
              truth = mean(truth),
              mean_estimate = mean(median),
              bias = mean(median - truth),
              rel_bias_pct = 100 * mean(median - truth) / mean(truth),
              mc_se_bias = sd(median - truth) / sqrt(n()),
              empirical_se = sd(median),
              mean_post_sd = mean(sd),
              rmse = sqrt(mean((median - truth)^2)),
              coverage = mean(lower <= truth & truth <= upper),
              mc_se_coverage = sqrt(coverage * (1 - coverage) / n()),
              ci_width = mean(upper - lower),
              .groups = "drop")
}

perf_all <- performance(res)                              # main results: all fits
perf_converged <- performance(filter(res, converged))     # sensitivity: converged fits only

main <- c("theta_a25", "theta_a50", "theta_a75", "contrast_75_25", "contrast_50_25",
          paste0("theta_", 6:14), "beta_A1", "beta_A2", "lambda", "sigma_Z", "beta_Z0", "beta_Z1")
options(width = 200)
print(as.data.frame(convergence), digits = 3)
print(as.data.frame(filter(perf_all, estimand %in% main)), digits = 3)

saveRDS(list(results = res, convergence = convergence,
             perf_all = perf_all, perf_converged = perf_converged),
        file.path(out_dir, "summary.rds"))
write.csv(perf_all, file.path(out_dir, "performance_all.csv"), row.names = FALSE)
write.csv(perf_converged, file.path(out_dir, "performance_converged.csv"), row.names = FALSE)
write.csv(convergence, file.path(out_dir, "convergence.csv"), row.names = FALSE)
