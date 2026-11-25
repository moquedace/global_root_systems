#!/bin/bash
#SBATCH --job-name=root_systems_setup
#SBATCH --partition=PARTITION_NAME
#SBATCH --account=ACCOUNT_NAME
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=20
#SBATCH --mem=30G
#SBATCH --time=01:00:00
#SBATCH --output=logs/setup_%j.out

# Prepares and checks the cluster environment for the model jobs
# (hpc/setup.R). Run it ONCE, alone, before any job of hpc/job_slurm.sh, and
# read the whole .out. From the repository root (create logs/ first):
#
#   sbatch hpc/setup.sh
#
# The same cores and memory as the model jobs, to check that the 20
# workers open. Put the source archive of quantregForest 1.4-0
# (quantregForest_1.4-0.tar.gz, from the CRAN archive) in hpc/ before:
# compute nodes usually have no internet.

# placeholders: adapt to the cluster (the same values as hpc/job_slurm.sh) ----
PROJECT_ROOT="/path/to/global_root_systems"
R_MODULE="R/4.5.0"
R_LIBRARY="/path/to/global_root_systems/hpc/rlib"

cd "$PROJECT_ROOT" || exit 1
mkdir -p "$R_LIBRARY"
export R_LIBS="$R_LIBRARY"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
module load "$R_MODULE"

echo "job $SLURM_JOB_ID | $(hostname) | $SLURM_CPUS_PER_TASK cores | start $(date '+%Y-%m-%d %H:%M:%S')"
srun --cpus-per-task="$SLURM_CPUS_PER_TASK" Rscript hpc/setup.R
STATUS=$?
echo "end $(date '+%Y-%m-%d %H:%M:%S') | exit code $STATUS"
exit $STATUS
