# the three root models: start-up, model tables and consolidation of the runs --
#
# Sourced at the top of the model scripts (final model, spatial hold-out,
# prediction, area of applicability, ALE):
#   source(file.path(getOption("root_systems.root", "."), "scripts/functions/roots_model.R"))
# It sources 00_config.R (when not yet sourced), attaches the packages of the
# models, sources model_common.R (the protocol) and defines what is of the
# roots: the job settings, the model table of each response and the
# consolidation of the hold-out runs (scripts/03_modeling/03_spatial_holdout.R).
#
# Job settings (hpc/job_slurm.sh): the command line
# "Rscript <script> <response> [<from> <to>]" and the cores of
# SLURM_CPUS_PER_TASK, in hpc and on_hpc. Without them on_hpc is FALSE and
# the cores are n_cores.
#
# Software of the article: selection, fitting and validation ran on the
# cluster with R 4.5.0, caret 7.0-1, randomForest 4.7-1.2 and
# quantregForest 1.4-0; prediction, AOA and ALE ran on the analysis machine
# with caret 7.1-0 and the same quantregForest and randomForest.
#
# This file never clears the workspace (it is sourced by other scripts).

if (!exists("paths") || !exists("protocol")) {
  source(file.path(getOption("root_systems.root", "."), "scripts/00_config.R"))
}

# packages and protocol ---------------------------------------------------------

model_packages <- c("caret", "quantregForest", "DescTools", "dplyr", "tidyr", "purrr", "readr", "tibble",
                    "ggplot2", "foreach", "doParallel")
invisible(lapply(model_packages, function(p) suppressPackageStartupMessages(library(p, character.only = TRUE))))
# the models were fitted and applied with quantregForest 1.4-0; on a cluster
# whose R module has another version, install 1.4-0 in a project library
# (hpc/setup.R) and give it through R_LIBS
if (as.character(utils::packageVersion("quantregForest")) != "1.4.0") {
  warning("quantregForest ", as.character(utils::packageVersion("quantregForest")),
          " loaded; the models of the article used 1.4-0")
}
source(file.path(project_root, "scripts/functions/model_common.R"))
options(scipen = 999)

# job settings ------------------------------------------------------------------

env_int <- function(v) suppressWarnings(as.integer(Sys.getenv(v, NA_character_)))
hpc <- list(target = "", cores = env_int("SLURM_CPUS_PER_TASK"), run_from = NA_integer_,
            run_to = NA_integer_)
# the response and the runs from the command line (only a response name is
# taken as a target)
job_args <- commandArgs(trailingOnly = TRUE)
if (length(job_args) >= 1 && job_args[1] %in% responses) {
  hpc$target <- job_args[1]
  if (length(job_args) >= 3) {
    hpc$run_from <- suppressWarnings(as.integer(job_args[2]))
    hpc$run_to <- suppressWarnings(as.integer(job_args[3]))
  }
}
if (is.na(hpc$cores) || hpc$cores < 1) hpc$cores <- as.integer(n_cores)
# TRUE when the command line names the response to run
on_hpc <- nzchar(hpc$target)

# model table --------------------------------------------------------------------

# columns that never enter as predictors (no quality flags in the root tables)
cols_flag <- character(0)

# columns of the run table of the spatial hold-out
perf_cols <- c(
  "n_train", "n_train_blocks", "n_selected", "mtry", "ccc_train", "r2_train", "nse_train", "mae_train",
  "rmse_train", "mqi_train", "n_test", "n_test_blocks", "ccc_test", "r2_test", "nse_test", "mae_test",
  "rmse_test", "mqi_test", "ccc_test_w", "nse_test_w", "mae_test_w", "rmse_test_w", "cov50_test",
  "cov90_test", "width50_test", "width90_test", "mae_null_train", "rmse_null_train", "mae_null_test",
  "rmse_null_test", "run_minutes"
)

# input files of one response: responses, covariates at the sites and the
# two catalogs of the stack (the layers come from them, so their md5 goes in
# the record of the run)
final_files <- function(target_var) {
  tb <- final_targets$table[final_targets$target_var == target_var]
  if (length(tb) != 1) stop("not a final response: ", target_var)
  c(responses = file.path(paths$derived, paste0("responses_", tb, ".csv")),
    covariates = file.path(paths$derived, paste0("covariates_", tb, "_250m.csv")),
    catalog = file.path(paths$stack, "catalog.csv"),
    catalog_added = file.path(paths$stack, "catalog_added.csv"))
}

# covariates of one response: the stack minus the layers made from root data
# and minus its own drop_extra (147 layers; 145 for the ratio)
final_layers <- function(target_var) {
  layers <- read_stack_catalog(250)$layer
  extra <- final_targets$drop_extra[final_targets$target_var == target_var]
  drop <- c(root_data_layers, if (nzchar(extra)) strsplit(extra, ";", fixed = TRUE)[[1]])
  miss <- setdiff(drop, layers)
  if (length(miss) > 0) stop("layers to drop not in the stack: ", paste(miss, collapse = ", "))
  setdiff(layers, drop)
}

# model table of one response: data (keys, the response, covariates),
# support (coordinates, block, cell, w_decluster), covariates, protected,
# input_md5. Only sites with the response and with covariates. The
# declustering weight is that of the response: 1 / its sites in the
# 0.5-degree cell, mean 1 over its sites (each response has its own sites).
# test_n draws that many sites (a quick check of the code; NULL in the
# article)
read_model_data_final <- function(target_var, test_n = NULL) {
  f <- final_files(target_var)
  stop_if_missing(f)
  layers <- final_layers(target_var)
  y <- readr::read_csv2(f[["responses"]], show_col_types = FALSE, guess_max = 10000)
  x <- readr::read_csv2(f[["covariates"]], show_col_types = FALSE)
  miss <- c(setdiff(target_var, names(y)), setdiff(layers, names(x)))
  if (length(miss) > 0) stop("columns missing in the input tables: ", paste(miss, collapse = ", "))
  d <- y %>%
    dplyr::select(sample_id, longitude, latitude, dplyr::all_of(target_var)) %>%
    dplyr::filter(!is.na(.data[[target_var]])) %>%
    dplyr::inner_join(x %>% dplyr::select(sample_id, cell_250m, dplyr::all_of(layers)), by = "sample_id") %>%
    dplyr::filter(!is.na(cell_250m)) %>%
    dplyr::mutate(
      spatial_block = paste0(floor(latitude / spatial_block_size_deg), "_",
                             floor(longitude / spatial_block_size_deg)),
      thin_cell_05 = paste0(floor(latitude / decluster_cell_deg), "_", floor(longitude / decluster_cell_deg))
    )
  if (anyDuplicated(d$sample_id)) stop("duplicated sample_id in the model table of ", target_var)
  if (!is.null(test_n) && nrow(d) > test_n) {
    set.seed(nseed)
    d <- d %>% dplyr::slice_sample(n = test_n)
  }
  d <- d %>%
    dplyr::group_by(thin_cell_05) %>%
    dplyr::mutate(w_decluster = 1 / dplyr::n()) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(w_decluster = w_decluster / mean(w_decluster))
  list(
    data = d %>% dplyr::select(dplyr::all_of(c(col_row_id, col_kfold, target_var, layers))),
    support = d %>% dplyr::select(sample_id, longitude, latitude, spatial_block, thin_cell_05, w_decluster),
    covariates = layers,
    protected = layers[grepl(paste(protected_patterns, collapse = "|"), layers)],
    input_md5 = unname(tools::md5sum(f))
  )
}

# consolidation of the runs --------------------------------------------------------

# the folder of one response after all its hold-out runs: selections, RFE
# metrics, importance and predictions of every run, the summary over the
# runs and the bundle. dir_t: outputs/performance_models_final/qrf/<response>;
# protocol: the record of the runs (settings, covariates, input_md5, ...);
# pf: the result of prefilter_predictors. Returns the runs done
consolidate_target <- function(dir_t, target_var, protocol, dfperf, lrfepred, lrferes, lpredimp, pred_obs_list,
                               pf) {
  done <- which(!is.na(dfperf$model))
  if (length(done) == 0) return(done)
  n_max <- max(lengths(lrfepred[done]))
  select_full <- as.data.frame(lapply(lrfepred[done], function(p) p[seq_len(n_max)]))
  names(select_full) <- paste0("run_", done)
  write_csv_project(select_full, file.path(dir_t, "select/rfe/select", "select_full.csv"))
  write_csv_project(dplyr::bind_rows(lrferes), file.path(dir_t, "select/rfe/metric", "rfe_metrics_full.csv"))
  write_csv_project(dplyr::bind_rows(lpredimp), file.path(dir_t, "performance/imp_pred", "imp_pred_full.csv"))
  pred_obs_full <- dplyr::bind_rows(pred_obs_list)
  write_csv_project(pred_obs_full, file.path(dir_t, "performance/pred_obs", "pred_obs_full.csv"))
  perf_summary <- dfperf %>%
    dplyr::filter(!is.na(model)) %>%
    dplyr::select(ccc_test, nse_test, mae_test, rmse_test, ccc_test_w, nse_test_w, mae_test_w, rmse_test_w,
                  cov50_test, cov90_test, width50_test, width90_test, mae_null_test, run_minutes) %>%
    tidyr::pivot_longer(dplyr::everything(), names_to = "metric", values_to = "value") %>%
    dplyr::group_by(metric) %>%
    dplyr::summarise(
      n_runs = sum(!is.na(value)),
      median = stats::median(value, na.rm = TRUE),
      q25 = stats::quantile(value, 0.25, na.rm = TRUE, names = FALSE),
      q75 = stats::quantile(value, 0.75, na.rm = TRUE, names = FALSE),
      # share of runs above zero (for the NSE: runs better than the mean)
      share_pos = mean(value > 0, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::mutate(target_var = target_var, .before = 1)
  write_csv_project(perf_summary, file.path(dir_t, "performance/csv", paste0(target_var, "_performance_summary.csv")))
  saveRDS(
    list(protocol = protocol, dfperf = dfperf, lrfepred = lrfepred, lrferes = lrferes, lpredimp = lpredimp,
         pred_obs_full = pred_obs_full, nzv_removed = pf$nzv, cor_removed = pf$cor,
         model_files = file.path(dir_t, "model", sprintf("run_%03d.rds", done))),
    file.path(dir_t, "model", paste0(target_var, "_bundle_full.rds"))
  )
  done
}
