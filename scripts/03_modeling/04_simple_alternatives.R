rm(list = ls()); gc()

# two simple alternatives to the maps, scored on the same test points of the
# 100 hold-out runs: a biome table and a model of the coordinates only
#
# A map adds predictive value only if it predicts sites it has not seen
# better than the measurements arranged in the simplest way. Both
# alternatives are recomputed in each run from the training sites of that
# run (the rows "train" of pred_obs_full.csv of 03_spatial_holdout.R).
#
# biome table (the logic of inventory default values, one value per zone):
# - biome of a site: its WWF biome (holdout_location_biomes.csv of
#   05_holdout_metrics.R)
# - value at a test point: the median of the training observations of its
#   biome (log scale). With fewer than min_locations training sites in the
#   biome, the median of its biome group, then that of all the training
#   sites of the run (also for sites outside every polygon); the level used
#   is counted. The mean of the same observations is a second version (it
#   minimizes the squared error, so the NSE of the table is not handicapped)
# - 90 % interval of the table: the 5 and 95 % quantiles of the same
#   training observations
# - metrics: Spearman, MAE on the log scale, bias factor, NSE plain and
#   weighted (w_decluster of the run renormalized in the set), coverage and
#   interval score of the 90 % interval, plain and weighted; on all the test
#   points of each run ("all"), on the common set of the global
#   representations ("common": test points where every main product of the
#   property has a value) and on the points of the products scored on their
#   own points ("pairwise_fan"); a run enters a set with >= min_points points
# - paired per run: ours minus table (Spearman, NSE, weighted NSE) and table
#   minus ours (MAE, interval score), positive = ours better; skill (%) =
#   100 x (1 - ours / table) for the MAE and the interval score
# coordinates-only model (what spatial autocorrelation gives on its own):
# - predictors: the site on the unit sphere (x, y, z from latitude and
#   longitude: no break at the antimeridian, no stretching at the poles)
# - quantile regression forest (quantregForest), 500 trees, mtry 1 to 3
#   chosen by the out-of-bag error; median, 5 and 95 % quantiles at the test
#   points; seed 20261118 + run
# - metrics as the hold-out on the log scale: MAE and its skill against the
#   training mean of the run, NSE plain and weighted, coverage of the 90 %
#   interval plain and weighted; ours recomputed from the same
#   pred_obs_full.csv
#
# usage: source() it after 05_holdout_metrics.R (holdout_location_biomes.csv)
#   and part 1 of scripts/05_representations/02_benchmark.R
#   (benchmark_points.csv, benchmark_by_run.csv); then run 02_benchmark.R
#   again for its part 2 (Ma et al. 2021), which reads
#   biome_baseline_points.csv written here
# cost: a few minutes (300 coordinates-only forests on n_cores processes)
#
# inputs: paths$outputs/performance_models_final/qrf/<property>/performance/
#   pred_obs/pred_obs_full.csv and csv/<property>_performance.csv
#   (03_spatial_holdout.R); paths$tables/holdout_location_biomes.csv,
#   benchmark_points.csv, benchmark_by_run.csv
# outputs (paths$tables):
#   biome_baseline_levels.csv   property, level of the table (biome, group,
#                               all), test predictions and share
#   biome_baseline_points.csv   property, run, sample_id, level, the table
#                               value (median and mean, log) and its 90 %
#                               interval at each test point
#   biome_baseline_by_run.csv   property, run, set, estimate (ours,
#                               biome_median, biome_mean), n, spearman,
#                               mae_log, bias_factor, nse, nse_w, cov90,
#                               is90, is90_w
#   biome_baseline_summary.csv  property, set, baseline, metric, runs,
#                               medians of ours and of the table, median and
#                               P05-P95 of the paired difference and of the
#                               skill, runs with ours better
#   spatial_null_by_run.csv     property, run, model (ours, coordinates), n,
#                               mae, mae_null, mae_skill, nse, nse_w, cov90,
#                               cov90_w, mtry of the null
#   spatial_null_summary.csv    medians and P05-P95 over the runs, paired
#                               differences, runs with ours better
#   spatial_null_points.csv     property, run, sample_id, q05, q50 and q95 of
#                               the null at each test point (log scale)
# supports: Methods "Biome table and coordinates-only model" (substitutions
#   in 1 to 8 % of the predictions); Results (rooting depth better than both
#   in all 100 runs, about three times the NSE; D95 better than the table in
#   four of five runs, than the coordinates in just over half; ratio tied;
#   interval score of the ratio better than the table in 86 of 100 runs);
#   Fig. 1 and Fig. 3a-c (through 07_figures_tables); Supplementary Note 10

library(dplyr)
library(tidyr)
library(readr)
library(tibble)
library(quantregForest)

source(file.path(getOption("root_systems.root", "."), "scripts/00_config.R"))
source(file.path(project_root, "scripts/functions/roots_figure.R"))

# settings -------------------------------------------------------------------

targets <- resp_info$target_var
dir_holdout <- file.path(paths$outputs, "performance_models_final", "qrf")
f_po <- function(t) file.path(dir_holdout, t, "performance", "pred_obs", "pred_obs_full.csv")
f_perf <- function(t) file.path(dir_holdout, t, "performance", "csv", paste0(t, "_performance.csv"))
f_loc <- file.path(paths$tables, "holdout_location_biomes.csv")
f_bench_pts <- file.path(paths$tables, "benchmark_points.csv")
f_bench_run <- file.path(paths$tables, "benchmark_by_run.csv")

# biome table: fewest training sites for a value of a biome or of a group
# (the rule of the dashes of Extended Data Fig. 6), fewest test points for a
# run to enter a set (as the benchmark), alpha of the 90 % interval
min_locations <- 5
min_points <- 10
alpha <- 0.1
# main products of each property in the benchmark: a test point with all of
# them is in the common set
main_products <- list(rooting_depth = c("lusk", "stocker", "han"), d95_extrapolated = "islscp",
                      root_shoot_ratio = c("huang", "spawn"))
# products scored on their own points, set "pairwise_<product>": Fan et al.
# 2017 covers 95.1 % of the common rooting-depth sites, below the 99 % rule
# of the common set, so it has a set of its own
own_products <- list(rooting_depth = "fan")

# coordinates-only model
n_tree <- 500
seed_null <- 20261118

abbrev_of <- function(t) resp_info$abbrev[match(t, resp_info$target_var)]
q <- function(x, p) stats::quantile(x, p, na.rm = TRUE, names = FALSE)

stop_if_missing(c(vapply(targets, f_po, character(1)), vapply(targets, f_perf, character(1)), f_loc,
                  f_bench_pts, f_bench_run))
t1 <- Sys.time()

# test predictions of the hold-out -------------------------------------------

loc <- read_csv_pt(f_loc) %>%
  dplyr::transmute(target_var, sample_id = as.character(sample_id), latitude, longitude, biome_code, biome_group)
po <- dplyr::bind_rows(lapply(targets, function(t) {
  read_csv_pt(f_po(t)) %>%
    dplyr::transmute(target_var = t, run, sample_id = as.character(sample_id), data, obs, pred, q05, q95,
                     w_decluster)
}))
miss <- po %>%
  dplyr::distinct(target_var, sample_id) %>%
  dplyr::anti_join(loc, by = c("target_var", "sample_id"))
if (nrow(miss) > 0) stop(nrow(miss), " sites of the hold-out without a row in holdout_location_biomes.csv")
po <- po %>% dplyr::left_join(loc, by = c("target_var", "sample_id"))
if (anyNA(po$latitude)) stop("sites of the hold-out without coordinates")

# biome table: values of each run --------------------------------------------

# point metrics; the interval score of the 90 % interval (width plus the
# penalties of the misses), plain and weighted; the Spearman of a table
# without spread inside the set is NA
metrics_of <- function(obs, pred, w, lo, up) {
  w <- w / sum(w)
  m_w <- sum(w * obs)
  # is_pt, not is90: inside tibble() a column of that name would shadow the
  # vector in is90_w
  is_pt <- (up - lo) + (2 / alpha) * pmax(lo - obs, 0) + (2 / alpha) * pmax(obs - up, 0)
  tibble::tibble(
    n = length(obs),
    spearman = suppressWarnings(stats::cor(obs, pred, method = "spearman")),
    mae_log = mean(abs(pred - obs)),
    bias_factor = exp(mean(pred - obs)),
    nse = 1 - sum((pred - obs)^2) / sum((obs - mean(obs))^2),
    nse_w = 1 - sum(w * (pred - obs)^2) / sum(w * (obs - m_w)^2),
    cov90 = 100 * mean(obs >= lo & obs <= up),
    is90 = mean(is_pt),
    is90_w = sum(w * is_pt)
  )
}
stats_by <- function(d, ...) {
  d %>%
    dplyr::group_by(target_var, run, ...) %>%
    dplyr::summarise(n_train = dplyr::n(), med = stats::median(obs), avg = mean(obs),
                     lo = stats::quantile(obs, 0.05, names = FALSE), up = stats::quantile(obs, 0.95, names = FALSE),
                     .groups = "drop")
}
tr <- po %>% dplyr::filter(data == "train")
s_biome <- stats_by(tr %>% dplyr::filter(!is.na(biome_code)), biome_code) %>% dplyr::filter(n_train >= min_locations)
s_group <- stats_by(tr %>% dplyr::filter(!is.na(biome_group)), biome_group) %>% dplyr::filter(n_train >= min_locations)
s_all <- stats_by(tr)
cols <- c("med", "avg", "lo", "up")
suffix <- function(d, s) dplyr::rename_with(d, ~ paste0(.x, s), dplyr::all_of(cols))
te <- po %>%
  dplyr::filter(data == "test") %>%
  dplyr::left_join(suffix(s_biome %>% dplyr::select(-n_train), "_b"), by = c("target_var", "run", "biome_code")) %>%
  dplyr::left_join(suffix(s_group %>% dplyr::select(-n_train), "_g"), by = c("target_var", "run", "biome_group")) %>%
  dplyr::left_join(suffix(s_all %>% dplyr::select(-n_train), "_a"), by = c("target_var", "run")) %>%
  dplyr::mutate(level = dplyr::case_when(!is.na(med_b) ~ "biome", !is.na(med_g) ~ "group", TRUE ~ "all"),
                base_med = dplyr::coalesce(med_b, med_g, med_a),
                base_avg = dplyr::coalesce(avg_b, avg_g, avg_a),
                base_lo = dplyr::coalesce(lo_b, lo_g, lo_a),
                base_up = dplyr::coalesce(up_b, up_g, up_a))
if (anyNA(te$base_med) || anyNA(te$q05) || anyNA(te$q95)) stop("test points without a table value or an interval")
levels_used <- te %>%
  dplyr::count(target_var, level, name = "test_predictions") %>%
  dplyr::group_by(target_var) %>%
  dplyr::mutate(share_pct = 100 * test_predictions / sum(test_predictions)) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(response = abbrev_of(target_var), .before = 1)
write_table(levels_used, "biome_baseline_levels.csv", digits = 4)

# the common set of the representations
bp <- read_csv_pt(f_bench_pts) %>% dplyr::mutate(sample_id = as.character(sample_id))
common <- dplyr::bind_rows(lapply(targets, function(t) {
  pc <- paste0(main_products[[t]], "_log")
  miss <- setdiff(pc, names(bp))
  if (length(miss) > 0) stop("benchmark_points.csv without ", paste(miss, collapse = ", "))
  b <- bp %>% dplyr::filter(target_var == t)
  tibble::tibble(target_var = t, sample_id = b$sample_id[stats::complete.cases(b[, pc])], in_common = TRUE)
}))
te <- te %>%
  dplyr::left_join(common, by = c("target_var", "sample_id")) %>%
  dplyr::mutate(in_common = dplyr::coalesce(in_common, FALSE))
# the points of the products with a set of their own
pair <- dplyr::bind_rows(lapply(names(own_products), function(t) {
  dplyr::bind_rows(lapply(own_products[[t]], function(p) {
    pl <- paste0(p, "_log")
    if (!pl %in% names(bp)) stop("benchmark_points.csv without ", pl)
    b <- bp %>% dplyr::filter(target_var == t)
    tibble::tibble(target_var = t, sample_id = b$sample_id[!is.na(b[[pl]])], set = paste0("pairwise_", p))
  }))
}))
write_table(te %>%
              dplyr::transmute(response = abbrev_of(target_var), target_var, run, sample_id, level, base_med,
                               base_avg, base_lo, base_up),
            "biome_baseline_points.csv", digits = 4)

# biome table: metrics per run and paired summary ----------------------------

by_run <- dplyr::bind_rows(lapply(c("all", "common", unique(pair$set)), function(s) {
  d <- if (s == "all") {
    te
  } else if (s == "common") {
    dplyr::filter(te, in_common)
  } else {
    dplyr::semi_join(te, pair %>% dplyr::filter(set == s), by = c("target_var", "sample_id"))
  }
  d %>%
    dplyr::group_by(target_var, run) %>%
    dplyr::filter(dplyr::n() >= min_points) %>%
    dplyr::group_modify(function(x, k) {
      dplyr::bind_rows(
        ours = metrics_of(x$obs, x$pred, x$w_decluster, x$q05, x$q95),
        biome_median = metrics_of(x$obs, x$base_med, x$w_decluster, x$base_lo, x$base_up),
        biome_mean = metrics_of(x$obs, x$base_avg, x$w_decluster, x$base_lo, x$base_up),
        .id = "estimate")
    }) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(set = s)
})) %>%
  dplyr::mutate(response = abbrev_of(target_var), .before = 1) %>%
  dplyr::relocate(set, .after = run)
write_table(by_run, "biome_baseline_by_run.csv", digits = 4)

lower_better <- c("mae_log", "is90", "is90_w")
paired <- by_run %>%
  dplyr::select(response, target_var, run, set, estimate, spearman, nse, nse_w, mae_log, is90, is90_w) %>%
  tidyr::pivot_longer(c(spearman, nse, nse_w, mae_log, is90, is90_w), names_to = "metric", values_to = "v") %>%
  tidyr::pivot_wider(names_from = estimate, values_from = v) %>%
  tidyr::pivot_longer(c(biome_median, biome_mean), names_to = "baseline", values_to = "table") %>%
  dplyr::mutate(diff = ifelse(metric %in% lower_better, table - ours, ours - table),
                skill_pct = ifelse(metric %in% lower_better, 100 * (1 - ours / table), NA_real_))
summ_biome <- paired %>%
  dplyr::group_by(response, target_var, set, baseline, metric) %>%
  dplyr::summarise(runs = dplyr::n(), runs_na = sum(is.na(diff)),
                   ours_median = stats::median(ours, na.rm = TRUE), table_median = stats::median(table, na.rm = TRUE),
                   diff_median = stats::median(diff, na.rm = TRUE), diff_p05 = q(diff, 0.05), diff_p95 = q(diff, 0.95),
                   skill_median = stats::median(skill_pct, na.rm = TRUE), skill_p05 = q(skill_pct, 0.05),
                   skill_p95 = q(skill_pct, 0.95), runs_ours_better = sum(diff > 0, na.rm = TRUE), .groups = "drop") %>%
  dplyr::arrange(match(target_var, targets), set, baseline, match(metric, c("nse_w", "nse", "mae_log", "spearman",
                                                                            "is90_w", "is90")))
write_table(summ_biome, "biome_baseline_summary.csv", digits = 4)

# coordinates-only model: one job per property and run -----------------------

# metrics of the hold-out on the test points of one run
metrics_run <- function(obs, pred, lo, up, w, null) {
  w <- w / sum(w)
  m_w <- sum(w * obs)
  hit <- obs >= lo & obs <= up
  mae <- mean(abs(pred - obs))
  mae_null <- mean(abs(null - obs))
  c(n = length(obs), mae = mae, mae_null = mae_null, mae_skill = 100 * (1 - mae / mae_null),
    nse = 1 - sum((pred - obs)^2) / sum((obs - mean(obs))^2),
    nse_w = 1 - sum(w * (pred - obs)^2) / sum(w * (obs - m_w)^2),
    cov90 = 100 * mean(hit), cov90_w = 100 * sum(w * hit))
}
on_sphere <- function(lat, lon) {
  r <- pi / 180
  cbind(x = cos(lat * r) * cos(lon * r), y = cos(lat * r) * sin(lon * r), z = sin(lat * r))
}
run_job <- function(job) {
  d <- po[po$target_var == job$target_var & po$run == job$run, ]
  tr <- d[d$data == "train", ]
  te <- d[d$data == "test", ]
  x_tr <- on_sphere(tr$latitude, tr$longitude)
  x_te <- on_sphere(te$latitude, te$longitude)
  set.seed(seed_null + job$run)
  fits <- lapply(1:3, function(m) quantregForest::quantregForest(x_tr, tr$obs, ntree = n_tree, mtry = m))
  # out-of-bag error of each mtry (randomForest keeps it in mse; from the
  # out-of-bag predictions if a version does not)
  oob <- vapply(fits, function(f) {
    if (!is.null(f$mse)) utils::tail(f$mse, 1) else mean((tr$obs - f$predicted)^2)
  }, numeric(1))
  best <- fits[[which.min(oob)]]
  qp <- predict(best, x_te, what = c(0.05, 0.5, 0.95))
  null <- mean(tr$obs)
  m <- rbind(
    c(metrics_run(te$obs, te$pred, te$q05, te$q95, te$w_decluster, null), mtry = NA),
    c(metrics_run(te$obs, qp[, 2], qp[, 1], qp[, 3], te$w_decluster, null), mtry = which.min(oob))
  ) %>%
    tibble::as_tibble() %>%
    dplyr::mutate(target_var = job$target_var, run = job$run, model = c("ours", "coordinates"), .before = 1)
  # the null at each test point (read by scripts/09_checks)
  p <- tibble::tibble(target_var = job$target_var, run = job$run, sample_id = te$sample_id,
                      q05 = unname(qp[, 1]), q50 = unname(qp[, 2]), q95 = unname(qp[, 3]))
  list(metrics = m, points = p)
}

jobs <- po %>% dplyr::distinct(target_var, run)
jobs <- lapply(seq_len(nrow(jobs)), function(k) list(target_var = jobs$target_var[k], run = jobs$run[k]))
n_workers <- min(n_cores, length(jobs))
message(format(Sys.time(), "%H:%M:%S"), " ", length(jobs), " coordinates-only jobs (properties x runs), ",
        n_workers, " processes")
cl <- parallel::makeCluster(n_workers, type = "PSOCK")
res <- tryCatch({
  parallel::clusterExport(cl, c("po", "run_job", "metrics_run", "on_sphere", "seed_null", "n_tree"))
  parallel::clusterEvalQ(cl, {
    library(magrittr)
    NULL
  })
  parallel::parLapplyLB(cl, jobs, run_job)
}, finally = parallel::stopCluster(cl))
null_by_run <- dplyr::bind_rows(lapply(res, `[[`, "metrics")) %>%
  dplyr::mutate(response = abbrev_of(target_var), .before = 1) %>%
  dplyr::arrange(match(target_var, targets), run, model)
pts_null <- dplyr::bind_rows(lapply(res, `[[`, "points")) %>%
  dplyr::mutate(response = abbrev_of(target_var), .before = 1) %>%
  dplyr::arrange(match(target_var, targets), run, sample_id)
write_table(pts_null, "spatial_null_points.csv", digits = 4)
write_table(null_by_run, "spatial_null_by_run.csv", digits = 4)

wide <- null_by_run %>%
  tidyr::pivot_longer(c(mae, mae_skill, nse, nse_w, cov90, cov90_w), names_to = "metric", values_to = "v") %>%
  tidyr::pivot_wider(id_cols = c(response, target_var, run, metric), names_from = model, values_from = v)
summ_null <- wide %>%
  # positive = ours better; none for the coverage (closer to 90 % is better,
  # not higher)
  dplyr::mutate(diff = dplyr::case_when(metric == "mae" ~ coordinates - ours,
                                        metric %in% c("nse", "nse_w", "mae_skill") ~ ours - coordinates,
                                        TRUE ~ NA_real_)) %>%
  dplyr::group_by(response, target_var, metric) %>%
  dplyr::summarise(runs = dplyr::n(), ours_median = stats::median(ours), ours_p05 = q(ours, 0.05),
                   ours_p95 = q(ours, 0.95), null_median = stats::median(coordinates),
                   null_p05 = q(coordinates, 0.05), null_p95 = q(coordinates, 0.95),
                   diff_median = stats::median(diff, na.rm = TRUE), diff_p05 = q(diff, 0.05), diff_p95 = q(diff, 0.95),
                   runs_ours_better = sum(diff > 0, na.rm = TRUE), .groups = "drop") %>%
  dplyr::arrange(match(target_var, targets), match(metric, c("nse_w", "nse", "mae_skill", "mae", "cov90_w", "cov90")))
write_table(summ_null, "spatial_null_summary.csv", digits = 4)

# check ----------------------------------------------------------------------
# expected: our metrics on the common and own-product sets equal to those of
# the benchmark for the same runs, and on all test points equal to those of
# the hold-out (weighted NSE 0.205, 0.180 and 0.144 at the median);
# differences only from the 4 decimals of the CSVs. Most test points with a
# biome value (biome level); the 90 % interval of the table covering near
# 90 %; the coordinates-only model near 0 or below in weighted NSE.

chk_sets <- c("common", unique(pair$set))
b_bench <- read_csv_pt(f_bench_run) %>%
  dplyr::filter(set %in% chk_sets, estimate == "ours") %>%
  dplyr::select(target_var, run, set, n_b = n, spearman_b = spearman, mae_b = mae_log, nse_w_b = nse_w)
chk_b <- by_run %>%
  dplyr::filter(set %in% chk_sets, estimate == "ours") %>%
  dplyr::inner_join(b_bench, by = c("target_var", "run", "set"))
message("common and own-product sets against the benchmark: ", nrow(chk_b), " runs matched of ",
        sum(by_run$set %in% chk_sets & by_run$estimate == "ours"), "; runs with another n: ", sum(chk_b$n != chk_b$n_b),
        "; largest difference: Spearman ", signif(max(abs(chk_b$spearman - chk_b$spearman_b)), 2),
        ", MAE ", signif(max(abs(chk_b$mae_log - chk_b$mae_b)), 2),
        ", weighted NSE ", signif(max(abs(chk_b$nse_w - chk_b$nse_w_b)), 2))
perf_h <- dplyr::bind_rows(lapply(targets, function(t) {
  read_csv_pt(f_perf(t)) %>% dplyr::transmute(target_var = t, run, nse_w_h = nse_test_w, mae_h = mae_test)
}))
chk_h <- null_by_run %>% dplyr::filter(model == "ours") %>% dplyr::inner_join(perf_h, by = c("target_var", "run"))
message("ours against the hold-out: ", nrow(chk_h), " runs; largest difference of the weighted NSE ",
        signif(max(abs(chk_h$nse_w - chk_h$nse_w_h)), 2), ", of the MAE ", signif(max(abs(chk_h$mae - chk_h$mae_h)), 2))
chk_pts <- pts_null %>%
  dplyr::count(target_var, run) %>%
  dplyr::inner_join(null_by_run %>% dplyr::filter(model == "coordinates") %>% dplyr::select(target_var, run, n),
                    by = c("target_var", "run"))
message("points of the null: ", nrow(pts_null), "; runs whose count differs from n: ",
        sum(chk_pts$n.x != chk_pts$n.y), " (expected 0); mtry of the null (runs): ",
        paste(names(table(null_by_run$mtry)), table(null_by_run$mtry), collapse = ", "))
message("level of the biome table (share of the test predictions, %):")
print(levels_used %>% dplyr::select(response, level, test_predictions, share_pct), n = Inf)
message("ours against the biome table (median baseline): paired difference and runs with ours better:")
print(summ_biome %>%
        dplyr::filter(baseline == "biome_median") %>%
        dplyr::select(response, set, metric, runs, ours_median, table_median, diff_median, diff_p05, diff_p95,
                      skill_median, runs_ours_better),
      n = Inf, width = Inf)
message("ours against the coordinates-only model:")
print(summ_null %>%
        dplyr::select(response, metric, runs, ours_median, null_median, null_p05, null_p95, diff_median,
                      runs_ours_better),
      n = Inf, width = Inf)
message("tables: ", paths$tables)
message("elapsed: ", format(Sys.time() - t1))
