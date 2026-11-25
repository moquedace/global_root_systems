rm(list = ls()); gc()

# check of the cluster environment before the model jobs -----------------------
#
# Run once, as a job (hpc/setup.sh), before any job of hpc/job_slurm.sh:
# - installs quantregForest 1.4-0 (the version that fitted and applied the
#   models) in the project library given by R_LIBS, from
#   hpc/quantregForest_1.4-0.tar.gz, without internet (the R module of a
#   cluster may bring another version);
# - compares the versions of the model packages, in the main process, with
#   those of the article (R 4.5.0, caret 7.0-1, randomForest 4.7-1.2,
#   quantregForest 1.4-0, DescTools 0.99.60, foreach 1.5.2, doParallel
#   1.0.17, iterators 1.0.14); another version is reported, not refused,
#   except quantregForest;
# - sources functions/roots_model.R as the jobs do and reads the three model
#   tables (sites, blocks, covariates, md5 of the inputs), to compare with
#   the same reading on the analysis machine;
# - opens the parallel workers and checks that each loads quantregForest
#   1.4-0.
# Writes only in the project library. Exit code 1 when a check fails.
#
# usage: sbatch hpc/setup.sh (from the repository root)

rlib <- Sys.getenv("R_LIBS")
if (!nzchar(rlib) || !dir.exists(rlib)) stop("R_LIBS must be an existing project library (hpc/setup.sh)")
.libPaths(unique(c(rlib, .libPaths())))
options(root_systems.root = getwd())

cat("R     :", R.version.string, "\n")
cat("node  :", Sys.info()[["nodename"]], "| job", Sys.getenv("SLURM_JOB_ID"), "\n")

failures <- character(0)
check <- function(name, cond, info = "", hard = TRUE) {
  cond <- isTRUE(cond)
  if (!cond && hard) failures <<- c(failures, name)
  status <- if (cond) "ok   " else if (hard) "FAIL " else "note "
  cat(sprintf("  %-42s %s %s\n", name, status, info))
  invisible(cond)
}

# quantregForest 1.4-0 in the project library -----------------------------------

cat("\n--- quantregForest 1.4-0 ---\n")
tar_qrf <- file.path("hpc", "quantregForest_1.4-0.tar.gz")
v_rlib <- tryCatch(as.character(utils::packageVersion("quantregForest", lib.loc = rlib)),
                   error = function(e) NA_character_)
if (!identical(v_rlib, "1.4.0")) {
  if (!file.exists(tar_qrf)) stop("put ", tar_qrf, " (CRAN archive of quantregForest) before running")
  # md5 of the archive used in the article
  md5_tar <- unname(tools::md5sum(tar_qrf))
  check("md5 of the quantregForest archive", identical(md5_tar, "34e622675f242960755403d6064109f3"), md5_tar,
        hard = FALSE)
  utils::install.packages(tar_qrf, lib = rlib, repos = NULL, type = "source")
}

# the same start as the jobs -----------------------------------------------------

cat("\n--- functions/roots_model.R ---\n")
source(file.path("scripts", "functions", "roots_model.R"))
check("R version", identical(paste(R.version$major, R.version$minor, sep = "."), "4.5.0"),
      R.version.string, hard = FALSE)
article <- c(caret = "7.0.1", quantregForest = "1.4.0", randomForest = "4.7.1.2", DescTools = "0.99.60",
             foreach = "1.5.2", doParallel = "1.0.17", iterators = "1.0.14")
for (p in names(article)) {
  v <- as.character(utils::packageVersion(p))
  check(paste("version of", p), v == article[[p]], paste0(v, " (article ", article[[p]], ")"),
        hard = p == "quantregForest")
}
lib_qrf <- normalizePath(find.package("quantregForest"))
check("quantregForest loaded from R_LIBS", startsWith(lib_qrf, normalizePath(rlib)), lib_qrf)

# model tables of the three responses ----------------------------------------------

cat("\n--- model tables ---\n")
for (v in responses) {
  md <- read_model_data_final(v)
  check(paste("table", v), nrow(md$data) > 0,
        paste0(nrow(md$data), " sites, ", dplyr::n_distinct(md$data[[col_kfold]]), " blocks, ",
               length(md$covariates), " covariates, md5 ", paste(substr(md$input_md5, 1, 8), collapse = " ")))
}

# cores and workers ------------------------------------------------------------------

cat("\n--- cores and workers ---\n")
cores <- hpc$cores
check("SLURM_CPUS_PER_TASK", isTRUE(cores >= 1), cores)
n_proc <- suppressWarnings(as.integer(system("env -u OMP_NUM_THREADS -u OMP_THREAD_LIMIT nproc", intern = TRUE)))
check("cores seen by R (nproc)", isTRUE(n_proc >= cores), n_proc)
cl <- setup_parallel_backend(
  use_parallel = TRUE,
  cores = cores,
  packages = parallel_packages,
  objects_to_export = c("metric_otm", "pst_res_mqi", "custom_rcaretFuncs")
)
w <- do.call(rbind, parallel::clusterCall(cl, function() {
  data.frame(pid = Sys.getpid(), qrf = as.character(utils::packageVersion("quantregForest")))
}))
close_parallel_backend(cl)
check("workers opened", length(unique(w$pid)) == cores, paste(length(unique(w$pid)), "of", cores))
check("workers with quantregForest 1.4.0", all(w$qrf == "1.4.0"), paste(unique(w$qrf), collapse = ","))

cat("\n")
if (length(failures) == 0) {
  cat("SETUP OK: every check passed\n")
} else {
  cat("SETUP FAILED:", paste(failures, collapse = "; "), "\n")
  quit(save = "no", status = 1)
}
