#!/bin/bash
# One job per scenario, each using a whole block of cores. Submit all scenarios with
#   sbatch scripts/submit.sbatch
# or a few, for example the cluster test of A1, B1 and A2 (array tasks 1, 7 and 2):
#   sbatch --array=1,7,2 scripts/submit.sbatch
# Array task k runs row k of scripts/scenarios.csv (1 = A1, ..., 12 = B6, 13-15 = C1-C3).
# Run from the mysim folder, after bash scripts/setup_cluster.sh. Resubmitting a scenario
# continues where it stopped. When all jobs are done: bash scripts/combine_cluster.sh
# Placeholders to set or check: account, time, memory, R module names.
#SBATCH --job-name=mysim
#SBATCH --account=def-CHANGEME
#SBATCH --array=1-15
#SBATCH --cpus-per-task=32
#SBATCH --mem-per-cpu=3G
#SBATCH --time=08:00:00
#SBATCH --output=output/slurm_%A_%a.out

module load StdEnv/2023 gcc r
export OMP_NUM_THREADS=1

ID=$(Rscript -e 'cat(read.csv("scripts/scenarios.csv")$id[as.numeric(commandArgs(TRUE)[1])])' $SLURM_ARRAY_TASK_ID)
echo "scenario $ID with $SLURM_CPUS_PER_TASK cores"
Rscript scripts/run_cluster.R $ID
