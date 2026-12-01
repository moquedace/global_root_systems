rm(list = ls()); gc()

# importance of the predictors of the three maps, by predictor and by
# SCORPAN group, and the accumulated local effects (ALE) of the most
# important ones
#
# importance: the permutation importance of the forest (%IncMSE, unscaled)
# as a share of the sum of the positive ones, for the final model (all the
# sites) and for each of the 100 hold-out runs (a run that did not select a
# predictor gives it 0). SCORPAN group by prefix of the layer name
# (scorpan_rules of functions/figure_common.R, with the three layers added
# for the roots placed first in functions/roots_figure.R).
# ALE (first order, Apley and Zhu 2020, as ALEPlot::ALEPlot), for the
# n_top predictors of each property by final-model importance:
# - grid = quantiles of the predictor at all the sites of the property
#   (n_intervals + 1 values, rounded to the 4 decimals the models were fitted
#   on, duplicates dropped); each site falls in one interval (z[k-1], z[k]]
#   (the first closed); its effect is the predicted median with the
#   predictor at z[k] minus at z[k-1], the other predictors as they are;
#   mean per interval, accumulated, centred so that the mean over the sites
#   is 0
# - on the predicted median on the log scale, read as a factor exp(ALE)
# - the same grid and the same sites (the model table, prepared as in the
#   fit) for the final model and for every run of the hold-out; a run enters
#   a predictor only when its RFE selected it
# - prediction = the predict of the saved caret model (median of the QRF,
#   valuesNodes padded)
# - Spearman correlation among the top predictors at the sites, to read
#   strongly correlated layers as a group (the ALE describes the model, not
#   a cause)
#
# usage: source() it after 02_fit_final_model.R and 03_spatial_holdout.R
# cost: 10 to 30 min on n_cores processes (the ALE of 300 run models)
#
# inputs: paths$outputs/spatial_models_final/qrf/<property>/performance/
#   imp_pred/imp_pred.csv and model/<property>_model_bundle.rds
#   (02_fit_final_model.R); paths$outputs/performance_models_final/qrf/
#   <property>/performance/imp_pred/imp_pred_full.csv, pred_obs/
#   pred_obs_full.csv and model/run_NNN.rds (03_spatial_holdout.R); the model
#   tables (read_model_data_final); paths$stack/catalog.csv (labels)
# outputs (paths$tables):
#   importance_predictors.csv  property, predictor, name, scorpan, rank,
#                              importance and share (%) in the final model,
#                              runs selecting it (of 100), share over the runs
#                              (median, P25, P75; 0 when not selected)
#   importance_groups.csv      property, scorpan, share (%) in the final
#                              model, over the runs (median, P25, P75), and
#                              predictors of the group in the final model
#   ale_curves.csv             property, predictor, model (final, run_NNN),
#                              k, x, ale_log
#   ale_summary.csv            property, predictor, name, scorpan, rank, k, x,
#                              n_interval, share_below, final (log and
#                              factor), runs_selected, median, P05 and P95
#                              over the runs (log and factor)
#   ale_correlation.csv        Spearman among the top predictors at the sites
# supports: Methods "Models and maps" (permutation importance by SCORPAN
#   group, stability over the 100 runs, ALE); Extended Data Fig. 1 and the
#   importance column of Supplementary Table 5 (through 07_figures_tables)

library(caret)
library(quantregForest)
library(dplyr)
library(tidyr)
library(readr)
library(tibble)

source(file.path(getOption("root_systems.root", "."), "scripts/00_config.R"))
source(file.path(project_root, "scripts/functions/model_common.R"))
source(file.path(project_root, "scripts/functions/roots_model.R"))
source(file.path(project_root, "scripts/functions/roots_figure.R"))

# settings -------------------------------------------------------------------

targets <- resp_info$target_var
runs <- seq_len(protocol$holdout_runs)
n_top <- 8
n_intervals <- 20
# runs whose saved models are checked against the test predictions
n_check_runs <- 3
n_workers <- n_cores
dir_final <- file.path(paths$outputs, "spatial_models_final", "qrf")
dir_holdout <- file.path(paths$outputs, "performance_models_final", "qrf")
file_catalog <- file.path(paths$stack, "catalog.csv")
# predictors of the final models (Methods)
n_selected_expected <- c(rooting_depth = 66, d95_extrapolated = 18, root_shoot_ratio = 48)

f_imp_final <- function(t) file.path(dir_final, t, "performance", "imp_pred", "imp_pred.csv")
f_imp_runs <- function(t) file.path(dir_holdout, t, "performance", "imp_pred", "imp_pred_full.csv")
f_bundle <- function(t) file.path(dir_final, t, "model", paste0(t, "_model_bundle.rds"))
f_run <- function(t, n) file.path(dir_holdout, t, "model", sprintf("run_%03d.rds", n))
f_po <- function(t) file.path(dir_holdout, t, "performance", "pred_obs", "pred_obs_full.csv")
abbrev_of <- function(t) resp_info$abbrev[match(t, resp_info$target_var)]
share_of <- function(imp) pmax(imp, 0) / sum(pmax(imp, 0))

stop_if_missing(c(vapply(targets, f_imp_final, character(1)), vapply(targets, f_imp_runs, character(1)),
                  file_catalog, vapply(targets, f_bundle, character(1)), vapply(targets, f_po, character(1)),
                  unlist(lapply(targets, function(t) f_run(t, runs)))))
t1 <- Sys.time()

# importance -----------------------------------------------------------------

imp_final <- dplyr::bind_rows(lapply(targets, function(t) {
  read_csv_pt(f_imp_final(t)) %>%
    dplyr::mutate(target_var = t, share = share_of(importance))
}))
imp_runs <- dplyr::bind_rows(lapply(targets, function(t) {
  read_csv_pt(f_imp_runs(t)) %>%
    dplyr::group_by(run) %>%
    dplyr::mutate(share = share_of(importance)) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(target_var = t)
}))
n_runs <- imp_runs %>% dplyr::distinct(target_var, run) %>% dplyr::count(target_var, name = "runs")
all_pred <- unique(c(imp_final$predictor, imp_runs$predictor))
no_group <- all_pred[is.na(scorpan_of(all_pred))]
if (length(no_group) > 0) stop("predictors without a SCORPAN rule: ", paste(no_group, collapse = ", "))
catalog <- read_csv_pt(file_catalog) %>% dplyr::select(layer, label)

# by predictor: final model, with the spread over the runs (0 when a run did
# not select it)
spread <- imp_final %>%
  dplyr::select(target_var, predictor) %>%
  dplyr::left_join(n_runs, by = "target_var") %>%
  dplyr::left_join(imp_runs %>% dplyr::select(target_var, predictor, run, share_run = share),
                   by = c("target_var", "predictor")) %>%
  dplyr::group_by(target_var, predictor, runs) %>%
  dplyr::summarise(
    runs_selected = sum(!is.na(share_run)),
    v = list(c(share_run[!is.na(share_run)], rep(0, runs[1] - sum(!is.na(share_run))))),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    share_runs_median = 100 * vapply(v, stats::median, numeric(1)),
    share_runs_p25 = 100 * vapply(v, stats::quantile, numeric(1), probs = 0.25, names = FALSE),
    share_runs_p75 = 100 * vapply(v, stats::quantile, numeric(1), probs = 0.75, names = FALSE)
  ) %>%
  dplyr::select(-v)
tab_pred <- imp_final %>%
  dplyr::group_by(target_var) %>%
  dplyr::mutate(rank = rank(-share, ties.method = "first")) %>%
  dplyr::ungroup() %>%
  dplyr::left_join(spread, by = c("target_var", "predictor")) %>%
  dplyr::mutate(
    response = abbrev_of(target_var),
    name = predictor_label(predictor, catalog),
    scorpan = scorpan_of(predictor),
    share = 100 * share
  ) %>%
  dplyr::select(response, target_var, predictor, name, scorpan, rank, importance, share, runs,
                runs_selected, share_runs_median, share_runs_p25, share_runs_p75) %>%
  dplyr::arrange(match(target_var, targets), rank)
write_table(tab_pred, "importance_predictors.csv", digits = 4)

# by SCORPAN group: final model and each run
grp_final <- imp_final %>%
  dplyr::mutate(scorpan = scorpan_of(predictor)) %>%
  dplyr::group_by(target_var, scorpan) %>%
  dplyr::summarise(share_final = 100 * sum(share), predictors = dplyr::n(), .groups = "drop")
grp_runs <- imp_runs %>%
  dplyr::mutate(scorpan = scorpan_of(predictor)) %>%
  dplyr::group_by(target_var, run, scorpan) %>%
  dplyr::summarise(share = sum(share), .groups = "drop") %>%
  # a group absent from a run counts as 0
  tidyr::complete(tidyr::nesting(target_var, run), scorpan = scorpan_order, fill = list(share = 0)) %>%
  dplyr::group_by(target_var, scorpan) %>%
  dplyr::summarise(share_runs_median = 100 * stats::median(share),
                   share_runs_p25 = 100 * stats::quantile(share, 0.25, names = FALSE),
                   share_runs_p75 = 100 * stats::quantile(share, 0.75, names = FALSE), .groups = "drop")
tab_grp <- tidyr::expand_grid(target_var = targets, scorpan = scorpan_order) %>%
  dplyr::left_join(grp_final, by = c("target_var", "scorpan")) %>%
  dplyr::left_join(grp_runs, by = c("target_var", "scorpan")) %>%
  dplyr::mutate(share_final = dplyr::coalesce(share_final, 0), predictors = dplyr::coalesce(predictors, 0L),
                response = abbrev_of(target_var), .before = 1)
write_table(tab_grp, "importance_groups.csv", digits = 4)

# ale functions --------------------------------------------------------------

# grid of one predictor: quantiles at the sites, rounded to the 4 decimals
# the models were fitted on (prepare_target) and the map was predicted with,
# duplicates dropped
ale_grid <- function(x, n_int) {
  unique(round(stats::quantile(x, probs = seq(0, 1, length.out = n_int + 1), names = FALSE, type = 7), 4))
}
# interval of each site: (z[k-1], z[k]], the first closed; 1..K
ale_interval <- function(x, z) {
  findInterval(x, z, left.open = TRUE, rightmost.closed = TRUE)
}
# predictors of a saved caret QRF: the names the forest was grown on
model_predictors <- function(fit) {
  p <- fit$finalModel$xNames
  if (is.null(p)) p <- rownames(fit$finalModel$importance)
  if (is.null(p)) p <- setdiff(colnames(fit$trainingData), ".outcome")
  p
}
# centred first-order ALE of predictor j on the grid z (length K + 1), with
# the predicted median of fit; X holds only the predictors of the model
ale_1d <- function(fit, X, j, z) {
  k <- ale_interval(X[[j]], z)
  K <- length(z) - 1
  lo <- X
  hi <- X
  lo[[j]] <- z[k]
  hi[[j]] <- z[k + 1]
  p <- as.numeric(stats::predict(fit, rbind(lo, hi)))
  n <- nrow(X)
  d <- p[(n + 1):(2 * n)] - p[seq_len(n)]
  n_k <- tabulate(k, K)
  delta <- as.numeric(tapply(d, factor(k, levels = seq_len(K)), mean))
  delta[is.na(delta)] <- 0
  f <- c(0, cumsum(delta))
  f - sum((f[-1] + f[-(K + 1)]) / 2 * n_k) / sum(n_k)
}

# top predictors and data ----------------------------------------------------

# read back from the table just written (shares as published, 4 decimals)
top <- read_csv_pt(file.path(paths$tables, "importance_predictors.csv")) %>%
  dplyr::filter(rank <= n_top) %>%
  dplyr::select(response, target_var, predictor, name, scorpan, rank, share, runs_selected)

data_of <- list()
grids <- list()
for (t in targets) {
  md <- read_model_data_final(t)
  # the table as the models saw it: prepare_target rounds every covariate to
  # 4 decimals before the fit (without it, sites on a split get other
  # predictions)
  X <- as.data.frame(prepare_target(md$data, t, md$covariates))
  data_of[[t]] <- X
  for (p in top$predictor[top$target_var == t]) {
    z <- ale_grid(X[[p]], n_intervals)
    if (length(z) < 2) stop("predictor without variation at the sites: ", t, " / ", p)
    grids[[t]][[p]] <- z
  }
  message(format(Sys.time(), "%H:%M:%S"), " ", t, ": ", nrow(X), " sites, top ", sum(top$target_var == t),
          " predictors")
}

# ale of the final model -----------------------------------------------------

curves <- list()
for (t in targets) {
  b <- readRDS(f_bundle(t))
  preds <- model_predictors(b$model_fit)
  if (!setequal(preds, b$predictors)) stop("predictors of the final model differ from the bundle: ", t)
  Xm <- data_of[[t]][, preds, drop = FALSE]
  for (p in top$predictor[top$target_var == t]) {
    if (!p %in% preds) stop("top predictor not in the final model: ", t, " / ", p)
    z <- grids[[t]][[p]]
    curves[[length(curves) + 1]] <- tibble::tibble(target_var = t, predictor = p, model = "final",
                                                   k = seq_along(z) - 1, x = z,
                                                   ale_log = ale_1d(b$model_fit, Xm, p, z))
  }
  rm(b)
  gc()
  message(format(Sys.time(), "%H:%M:%S"), " ", t, ": final model done")
}

# ale of the hold-out runs, one run per process ------------------------------

tasks <- tidyr::expand_grid(target_var = targets, run = runs)
cl <- parallel::makeCluster(min(n_workers, nrow(tasks)))
run_out <- tryCatch({
  parallel::clusterEvalQ(cl, {
    suppressPackageStartupMessages({
      library(caret)
      library(quantregForest)
    })
    NULL
  })
  parallel::clusterExport(cl, c("tasks", "top", "grids", "data_of", "dir_holdout", "f_run", "ale_1d",
                                "ale_interval", "model_predictors"))
  parallel::parLapplyLB(cl, seq_len(nrow(tasks)), function(i) {
    t <- tasks$target_var[i]
    n <- tasks$run[i]
    fit <- readRDS(f_run(t, n))
    preds <- model_predictors(fit)
    Xm <- data_of[[t]][, preds, drop = FALSE]
    out <- list()
    for (p in intersect(top$predictor[top$target_var == t], preds)) {
      z <- grids[[t]][[p]]
      out[[length(out) + 1]] <- data.frame(target_var = t, predictor = p, model = sprintf("run_%03d", n),
                                           k = seq_along(z) - 1, x = z, ale_log = ale_1d(fit, Xm, p, z))
    }
    list(curves = do.call(rbind, out), predictors = data.frame(target_var = t, run = n, predictor = preds))
  })
}, finally = parallel::stopCluster(cl))
message(format(Sys.time(), "%H:%M:%S"), " runs done")

curves <- dplyr::bind_rows(curves, dplyr::bind_rows(lapply(run_out, `[[`, "curves")))
write_table(curves %>% dplyr::mutate(response = abbrev_of(target_var), .before = 1), "ale_curves.csv", digits = 6)

# ale summary ----------------------------------------------------------------

dist <- dplyr::bind_rows(lapply(targets, function(t) {
  dplyr::bind_rows(lapply(names(grids[[t]]), function(p) {
    z <- grids[[t]][[p]]
    x <- data_of[[t]][[p]]
    k <- ale_interval(x, z)
    tibble::tibble(target_var = t, predictor = p, k = seq_along(z) - 1,
                   n_interval = c(0L, tabulate(k, length(z) - 1)),
                   share_below = vapply(z, function(v) mean(x <= v), numeric(1)))
  }))
}))
q <- function(x, p) stats::quantile(x, p, names = FALSE)
summ <- curves %>%
  dplyr::filter(model != "final") %>%
  dplyr::group_by(target_var, predictor, k) %>%
  dplyr::summarise(runs_with_ale = dplyr::n(), runs_median = stats::median(ale_log),
                   runs_p05 = q(ale_log, 0.05), runs_p95 = q(ale_log, 0.95), .groups = "drop") %>%
  dplyr::right_join(curves %>%
                      dplyr::filter(model == "final") %>%
                      dplyr::select(target_var, predictor, k, x, final = ale_log),
                    by = c("target_var", "predictor", "k")) %>%
  dplyr::left_join(dist, by = c("target_var", "predictor", "k")) %>%
  dplyr::left_join(top, by = c("target_var", "predictor")) %>%
  dplyr::mutate(final_factor = exp(final), runs_median_factor = exp(runs_median),
                runs_p05_factor = exp(runs_p05), runs_p95_factor = exp(runs_p95)) %>%
  dplyr::select(response, target_var, predictor, name, scorpan, rank, share, runs_selected, runs_with_ale, k, x,
                n_interval, share_below, final, final_factor, runs_median, runs_p05, runs_p95,
                runs_median_factor, runs_p05_factor, runs_p95_factor) %>%
  dplyr::arrange(match(target_var, targets), rank, k)
write_table(summ, "ale_summary.csv", digits = 6)

# correlation among the top predictors at the sites
cors <- dplyr::bind_rows(lapply(targets, function(t) {
  p <- top$predictor[top$target_var == t]
  m <- stats::cor(data_of[[t]][, p], method = "spearman")
  idx <- which(upper.tri(m), arr.ind = TRUE)
  tibble::tibble(target_var = t, predictor_a = p[idx[, 1]], predictor_b = p[idx[, 2]],
                 spearman = m[idx])
})) %>%
  dplyr::left_join(top %>% dplyr::select(target_var, predictor_a = predictor, name_a = name),
                   by = c("target_var", "predictor_a")) %>%
  dplyr::left_join(top %>% dplyr::select(target_var, predictor_b = predictor, name_b = name),
                   by = c("target_var", "predictor_b")) %>%
  dplyr::mutate(response = abbrev_of(target_var), .before = 1) %>%
  dplyr::arrange(match(target_var, targets), dplyr::desc(abs(spearman)))
write_table(cors, "ale_correlation.csv", digits = 6)

# check ----------------------------------------------------------------------
# expected: 66, 18 and 48 predictors in the final models, 100 runs each,
# shares summing to 1 in the final model and in every run; the saved run
# models reproduce the test predictions of the hold-out (largest difference
# ~1e-16, with the table prepared as in the fit); runs with ALE equal to the
# runs that selected the predictor; the centred ALE with mean ~0 over the
# sites

chk_imp <- imp_final %>%
  dplyr::group_by(target_var) %>%
  dplyr::summarise(predictors_final = dplyr::n(), sum_share_final = sum(share),
                   negative_importance = sum(importance < 0), .groups = "drop") %>%
  dplyr::mutate(expected = unname(n_selected_expected[target_var])) %>%
  dplyr::left_join(n_runs, by = "target_var") %>%
  dplyr::left_join(imp_runs %>%
                     dplyr::group_by(target_var, run) %>%
                     dplyr::summarise(s = sum(share), n = dplyr::n(), .groups = "drop") %>%
                     dplyr::group_by(target_var) %>%
                     dplyr::summarise(max_off_100_runs = max(abs(s - 1)), selected_runs_median = stats::median(n),
                                      .groups = "drop"), by = "target_var")
message("importance (expected: predictors_final = expected, runs ", length(runs), ", sums 1):")
print(chk_imp, width = Inf)
chk_pred <- dplyr::bind_rows(lapply(targets, function(t) {
  po_t <- read_csv_pt(f_po(t)) %>% dplyr::filter(data == "test", run <= n_check_runs)
  dplyr::bind_rows(lapply(seq_len(n_check_runs), function(n) {
    fit <- readRDS(f_run(t, n))
    a <- po_t %>% dplyr::filter(run == n)
    X <- data_of[[t]]
    rows <- match(as.character(a$sample_id), as.character(X$sample_id))
    p <- as.numeric(stats::predict(fit, X[rows, model_predictors(fit), drop = FALSE]))
    tibble::tibble(target_var = t, run = n, n_test = nrow(a), max_abs_diff = max(abs(p - a$pred)))
  }))
}))
message("saved run models against the test predictions of the hold-out:")
print(chk_pred, n = Inf)
chk_runs <- curves %>%
  dplyr::filter(model != "final") %>%
  dplyr::distinct(target_var, predictor, model) %>%
  dplyr::count(target_var, predictor, name = "runs_with_ale") %>%
  dplyr::right_join(top %>% dplyr::select(target_var, predictor, rank, runs_selected),
                    by = c("target_var", "predictor"))
message("runs with ALE equal to the runs that selected the predictor: ",
        all(chk_runs$runs_with_ale == chk_runs$runs_selected, na.rm = TRUE) && !anyNA(chk_runs$runs_with_ale))
chk_centre <- dplyr::bind_rows(lapply(targets, function(t) {
  dplyr::bind_rows(lapply(names(grids[[t]]), function(p) {
    z <- grids[[t]][[p]]
    f <- curves %>% dplyr::filter(target_var == t, predictor == p, model == "final") %>% dplyr::pull(ale_log)
    k <- ale_interval(data_of[[t]][[p]], z)
    tibble::tibble(target_var = t, predictor = p, mean_over_locations = mean((f[k] + f[k + 1]) / 2))
  }))
}))
message("largest |mean of the centred ALE over the sites|: ", signif(max(abs(chk_centre$mean_over_locations)), 3))
message("share of the final-model importance by SCORPAN group (%), with the median over the runs:")
print(tab_grp %>% dplyr::select(response, scorpan, share_final, share_runs_median, predictors), n = Inf)
message("effect of each top predictor: range of the final ALE as a factor and its direction (Spearman of x ",
        "and the final ALE):")
print(summ %>%
        dplyr::group_by(response, rank, name, scorpan, runs_selected) %>%
        dplyr::summarise(range_final = exp(max(final) - min(final)),
                         range_runs = exp(max(runs_median, na.rm = TRUE) - min(runs_median, na.rm = TRUE)),
                         direction = round(suppressWarnings(stats::cor(x, final, method = "spearman")), 2),
                         .groups = "drop") %>%
        dplyr::arrange(match(response, abbrev_of(targets)), rank),
      n = Inf, width = Inf)
message("tables: ", paths$tables)
message("elapsed: ", format(Sys.time() - t1))
