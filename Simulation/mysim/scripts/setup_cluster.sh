#!/bin/bash
# Run once on the login node, from the mysim folder:
#   bash scripts/setup_cluster.sh
# Installs the R packages and compiles the Stan models, so the array jobs do not all
# compile (and write the same .rds files) at the same time.
# Placeholders to check: module names (see the cluster's R documentation).
set -e
module load StdEnv/2023 gcc r

# compiler flags for rstan (only written if you have no ~/.R/Makevars yet)
mkdir -p ~/.R
if [ ! -f ~/.R/Makevars ]; then
  cat > ~/.R/Makevars <<'MAKEVARS'
CXXFLAGS = -O3 -march=native -mtune=native -fPIC
CXX17FLAGS = -O3 -march=native -mtune=native -fPIC
MAKEVARS
fi

Rscript -e 'install.packages(c("rstan", "future.apply", "dplyr"), repos = "https://cloud.r-project.org")'

# compile the models used by scenarios.csv (saved as .rds next to each .stan file)
Rscript -e 'library(rstan); for (f in c("oracle", "naive", "joint", "joint_slope")) stan_model(file.path("models", paste0(f, ".stan")))'

mkdir -p output
echo "setup done"
