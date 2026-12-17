#!/bin/bash
# After the jobs finish, summarise every scenario (run from the mysim folder):
#   bash scripts/combine_cluster.sh
# Writes performance_all.csv and performance_converged.csv in output/ (see combine.R).
module load StdEnv/2023 gcc r
Rscript scripts/combine.R output
