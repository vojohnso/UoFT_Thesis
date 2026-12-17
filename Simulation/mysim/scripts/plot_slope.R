# Dose-response curves from the slope scenario: average over datasets of the posterior
# median and 95% interval, with the true curve
results <- do.call(rbind, lapply(list.files("output/slope_n400", "iter_.*rds", full.names = TRUE),
                                 readRDS))
results$fit <- ifelse(results$analysis == "joint", results$prior, results$analysis)
curve <- results[grepl("^theta_[0-9]+$", results$estimand), ]
curve$exposure <- as.numeric(sub("theta_", "", curve$estimand))
average <- aggregate(cbind(truth, median, lower, upper) ~ fit + exposure, curve, mean)

colours <- c(oracle = "grey30", naive = "orange3",
             "no-bias" = "firebrick", "true" = "steelblue")
draw_panel <- function(spread, title) {
  plot(NA, xlim = c(6, 14), ylim = c(0, 150), xlab = "True exposure A",
       ylab = "Rate per 1000", main = title)
  truth <- average[average$fit == "oracle", ]
  fits <- list(naive = "naive", "no-bias" = paste(spread, "no-bias"), "true" = paste(spread, "true"))
  for (name in names(fits)) {
    d <- average[average$fit == fits[[name]], ]
    d <- d[order(d$exposure), ]
    polygon(c(d$exposure, rev(d$exposure)), c(d$lower, rev(d$upper)),
            col = adjustcolor(colours[[name]], 0.2), border = NA)
    lines(d$exposure, d$median, col = colours[[name]], lwd = 2)
  }
  lines(truth$exposure, truth$truth, lwd = 2, lty = 2)
  legend("topleft", bty = "n", lwd = 2, lty = c(2, 1, 1, 1),
         col = c("black", colours[["naive"]], colours[["no-bias"]], colours[["true"]]),
         legend = c("truth", "naive", "centred on no bias", "centred on the truth"))
}

pdf("output/slope_curves.pdf", width = 10, height = 4.5)
par(mfrow = c(1, 2))
draw_panel("tight", "Tight priors (spread 0.25 and 0.05)")
draw_panel("wide", "Wide priors (spread 0.5 and 0.1)")
dev.off()
