# Run one scenario from scenarios.csv on a local PC, a few datasets at a time.
# Needs: rstan (with a working C++ toolchain), future.apply and, for combine.R, dplyr.
# Run from the mysim folder (the one that holds scripts/ and models/), in a terminal:
#   Rscript scripts/run_cluster.R B1 1 4       datasets 1 to 4 of scenario B1
#   Rscript scripts/combine.R output
# The first run compiles the Stan models (a few minutes, once only). Finished datasets
# are skipped, so a stopped run can be started again. n_workers comes from SLURM_CPUS_PER_TASK
# and is 4 on a PC, or set it first:  SLURM_CPUS_PER_TASK=2 Rscript scripts/run_cluster.R B1 1 4
