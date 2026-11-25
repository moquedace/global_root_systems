#!/bin/bash
#SBATCH --job-name=root_systems
#SBATCH --partition=PARTITION_NAME
#SBATCH --account=ACCOUNT_NAME
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=20
#SBATCH --mem=30G
#SBATCH --time=8-00:00:00
#SBATCH --output=logs/%x_%A_%a.out

# SLURM array job of the two heavy modeling steps of the three root
# properties. Each array task reads its line of a task table (first
# argument) and runs its steps in order; a step with an error ends the task.
# Submit from the repository root (run hpc/setup.sh once before, and create
# logs/):
#
#   sbatch --array=1-21 hpc/job_slurm.sh hpc/tasks.tsv
#
# Task table: TSV with the header "task<TAB>steps"; the steps of a task are
# separated by spaces:
#   final:<response>              Rscript scripts/03_modeling/02_fit_final_model.R <response>
#                                 (the map model of one response)
#   holdout:<response>:<a>-<b>    Rscript scripts/03_modeling/03_spatial_holdout.R <response> <a> <b>
#                                 (runs a to b of the spatial hold-out)
# The R scripts take the response and the runs from the command line and
# the cores from SLURM_CPUS_PER_TASK. Every hold-out run writes its own
# result file (model/run_NNN_result.rds) in the folder of the response, so
# the chunks need no merge: the chunk that completes the last run of a
# response consolidates it.
#
# A task that failed (time limit, node) can be submitted again with
# --array=<id>: a final model whose bundle exists and a run whose result
# file exists are skipped. Remove the --account line if the cluster does not
# use accounts.

# placeholders: adapt to the cluster ------------------------------------------
PROJECT_ROOT="/path/to/global_root_systems"
R_MODULE="R/4.5.0"
R_VERSION="4.5.0"
# project library with quantregForest 1.4-0 (hpc/setup.R installs it there);
# empty to use the module library only
R_LIBRARY=""

TABLE="${1:-}"
TASK="${SLURM_ARRAY_TASK_ID:?submit as an array job (--array)}"

cd "$PROJECT_ROOT" || exit 1
if [ -z "$TABLE" ] || [ ! -f "$TABLE" ]; then
  echo "task table not found: '$TABLE'"
  exit 1
fi
STEPS=$(awk -F'\t' -v id="$TASK" 'NR > 1 && $1 == id { print $2 }' "$TABLE")
if [ -z "$STEPS" ]; then
  echo "task '$TASK' is not in $TABLE"
  exit 1
fi

module load "$R_MODULE"
# a node without the module runs the system R, without the packages: check
# the version before any step
if ! Rscript --version 2>&1 | grep -q "version $R_VERSION"; then
  echo "node $(hostname -s) did not load R $R_VERSION; submit the task again excluding this node (--exclude)"
  exit 1
fi
if [ -n "$R_LIBRARY" ]; then
  # the parallel workers are new R processes: R_LIBS makes them see it too
  export R_LIBS="$R_LIBRARY"
fi
# one BLAS thread per R process, so R and its workers stay within the cores
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

echo "task ${SLURM_ARRAY_JOB_ID}_${TASK} | $(hostname) | $SLURM_CPUS_PER_TASK cores | start $(date '+%Y-%m-%d %H:%M:%S')"
echo "steps: $STEPS"

for STEP in $STEPS; do
  IFS=':' read -r KIND RESPONSE RUNS <<< "$STEP"
  case "$KIND" in
    final)
      SCRIPT="scripts/03_modeling/02_fit_final_model.R"
      ARGS=("$RESPONSE")
      ;;
    holdout)
      SCRIPT="scripts/03_modeling/03_spatial_holdout.R"
      ARGS=("$RESPONSE" "${RUNS%-*}" "${RUNS#*-}")
      ;;
    *)
      echo "unknown step: $STEP"
      exit 1
      ;;
  esac
  echo
  echo "=== step $STEP | start $(date '+%Y-%m-%d %H:%M:%S')"
  # explicit --cpus-per-task: recent SLURM versions no longer pass it from
  # sbatch to srun; the R scripts read SLURM_CPUS_PER_TASK for their workers
  srun --cpus-per-task="$SLURM_CPUS_PER_TASK" Rscript "$SCRIPT" "${ARGS[@]}"
  STATUS=$?
  echo "=== step $STEP | end $(date '+%Y-%m-%d %H:%M:%S') | exit code $STATUS"
  if [ "$STATUS" -ne 0 ]; then
    exit "$STATUS"
  fi
done
echo
echo "task done $(date '+%Y-%m-%d %H:%M:%S')"
