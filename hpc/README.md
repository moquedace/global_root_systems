# Running the heavy steps on an HPC cluster

The final models (`scripts/03_modeling/02_fit_final_model.R`) and the spatial hold-out (`scripts/03_modeling/03_spatial_holdout.R`) are the expensive steps: recursive feature elimination and quantile regression forest tuning by spatial block cross-validation, once per response for the map model and 100 times per response for the hold-out (medians per hold-out run on 20 cores: 73 min for rooting depth, 21 min for the root:shoot ratio, 1.3 min for D95).

In the article they ran on a SLURM cluster as array jobs, with R 4.5.0, caret 7.0-1, randomForest 4.7-1.2 and quantregForest 1.4-0, 20 cores and 30 GB per task, at most 8 days per task. The maps, the area of applicability and the accumulated local effects were then computed on the analysis machine with the fitted models (R 4.6.2, caret 7.1-0, quantregForest 1.4-0, randomForest 4.7-1.2, CAST 1.1.2, terra 1.9-60; Supplementary Note 13).

| file | what it does |
|---|---|
| [`job_slurm.sh`](job_slurm.sh) | array job: each task reads its line of a task table and runs its steps |
| [`tasks.tsv`](tasks.tsv) | the 21 tasks of the article |
| [`setup.sh`](setup.sh), [`setup.R`](setup.R) | installs quantregForest 1.4-0 in a project library and checks versions, model tables and workers |

## Tasks

| tasks | step | response | sites | covariates |
|---|---|---|---|---|
| 1 to 3 | final model | rooting_depth, d95_extrapolated, root_shoot_ratio | 1,843, 202, 701 | 147, 147, 145 |
| 4 to 13 | hold-out runs 1 to 100, 10 chunks of 10 runs | rooting_depth | 1,843 | 147 |
| 14 to 17 | hold-out runs 1 to 100, 4 chunks of 25 runs | root_shoot_ratio | 701 | 145 |
| 18 to 21 | hold-out runs 1 to 100, 4 chunks of 25 runs | d95_extrapolated | 202 | 147 |

The split of the runs into chunks is a run-time choice, made to fit the time limit and the job quota of the cluster: the results do not depend on it nor on the number of cores. Every run has its own seed, drawn once from seed 666 for all 100, and caret draws the resampling seeds from it. Every run writes its own result file, so the chunks need no merge: the chunk that completes the last run of a response consolidates it. In the article the D95 hold-out was first submitted as one task of 100 runs, then cancelled and split into the four chunks of tasks 18 to 21 (the table keeps only the chunks that ran); nodes without the R module were excluded at submission.

## Steps

1. Copy the repository to the cluster with the inputs of the models, keeping the layout of `scripts/00_config.R`: `derived/responses_chapter.csv`, `derived/covariates_chapter_250m.csv`, `derived/responses_candidates.csv`, `derived/covariates_candidates_250m.csv`, `data/stack_250m/catalog.csv` and `data/stack_250m/catalog_added.csv`.
2. Edit the placeholders at the top of `job_slurm.sh` and `setup.sh`: partition, account, project root, R module and the project library (`R_LIBRARY`).
3. Put `quantregForest_1.4-0.tar.gz` (CRAN archive) in `hpc/`, create `logs/` and run `sbatch hpc/setup.sh` from the repository root; read the whole `.out` (the counts of sites, blocks and covariates and the md5 of the inputs must match those of the analysis machine).
4. Submit `sbatch --array=1-21 hpc/job_slurm.sh hpc/tasks.tsv`. A task that failed can be submitted again with `--array=<id>`: a final model whose bundle exists and a run whose result file exists are skipped.
5. When every task has finished, copy `outputs/spatial_models_final/` and `outputs/performance_models_final/` back to the analysis machine. A response whose last run finished in a chunk that ended before another of its chunks is consolidated by running the hold-out once more for it, e.g. `Rscript scripts/03_modeling/03_spatial_holdout.R d95_extrapolated` (every run exists, so it only consolidates).

The scripts take the response and the runs from the command line (`Rscript scripts/03_modeling/03_spatial_holdout.R <response|all> [from] [to]`, `Rscript scripts/03_modeling/02_fit_final_model.R <response>`) and the cores from `SLURM_CPUS_PER_TASK`; without them they run every response and every run with the cores of `options(root_systems.cores)`.
