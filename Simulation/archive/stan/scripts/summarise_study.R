# Tables for the thesis update from run_study.R output. Usage (from Simulation/): Rscript
# stan/scripts/summarise_study.R [out_root=output/stan/study]

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args)) args[1] else "output/stan/study"
for (study in c("linear", "spline")) {
  fs <- list.files(file.path(root, study), "rds$", full.names = TRUE)
  if (!length(fs)) next
  res <- lapply(fs, readRDS)
  W <- do.call(rbind, lapply(res, `[[`, "wide"))
  C <- do.call(rbind, lapply(res, `[[`, "curve"))
  C <- C[C$a >= 7 & C$a <= 13, ]
  key <- function(x) paste(x$dgp, x$method, x$slope, sep = " | ")
  tab <- do.call(rbind, lapply(unique(key(W)), function(k) {
    w <- W[key(W) == k, ]
    cv <- C[key(C) == k, ]
    inside <- cv$lo <= cv$truth & cv$truth <= cv$hi
    covered <- w$ate_lo <= w$ate_truth & w$ate_truth <= w$ate_hi
    data.frame(
      run = k,
      n = nrow(w),
      ate_err = 100 * mean(w$ate_median / w$ate_truth - 1),
      contains = 100 * mean(covered),
      width = 100 * mean((w$ate_hi - w$ate_lo) / w$ate_truth),
      curve_pointwise = mean(inside),
      whole_curve = 100 * mean(tapply(inside, cv$rep, all)),
      worst_rhat = max(w$rhat_key),
      fits_rhat_over_1.05 = sum(w$rhat_key > 1.05),
      worst_ate_rhat = max(w$ate_rhat),
      min_ate_ess = min(w$ate_ess),
      geweke_frac_flag = mean(w$geweke_frac_flag),
      divergences = sum(w$div)
    )
  }))
  cat("\n=====", toupper(study), "=====\n")
  options(width = 220)
  print(tab, row.names = FALSE, digits = 3)
}
