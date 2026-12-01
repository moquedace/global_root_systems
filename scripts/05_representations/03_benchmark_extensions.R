rm(list = ls()); gc()

# the global representations of Fig. 1 scored again on the same runs and
# test points, to separate their level from their pattern
#
# The target (median of the plants of a site) and the representations
# measure different quantities, and the weighted NSE punishes the level.
# Four extensions of 02_benchmark.R, with nothing extracted again:
#   part 1, recalibration: each of the eleven representation rows of Fig. 1
#     (Ma and the IPCC values in two versions each), as published,
#     with its level corrected and with a linear correction, both fitted on
#     the training sites of each run, against the mean, the biome table and
#     this study
#   part 2, the runs in which the biome table beats each representation as
#     published (paired weighted NSE)
#   part 3, Fan et al. 2017 and Stocker et al. 2023, which estimate the
#     water access of the community, set by its deepest roots, scored
#     against the deepest root of the complete sites beside the median of
#     the plants
#   part 4, Ma et al. 2021 pooled at the 49 sites outside its training data,
#     with 90 % intervals from resamples of the blocks, beside this study and
#     the biome table out of sample
# benchmark_points.csv of 02_benchmark.R holds the product values at all the
# 2,746 sites (1,843 + 202 + 701): every site of the models was a test point
# in some run, so the training sites of each run already have their values
# (the script stops if a site of the runs has no row)
#
# rules (fixed before the run):
# - blocks, runs and test points of Fig. 1: maximum rooting depth, common
#   set of Han, Lusk and Stocker; Fan on its own points (set pairwise_fan);
#   D95, ISLSCP II; root:shoot ratio, common set of Huang and Spawn; Ma et
#   al. 2021 on all its points and on those outside its training data; IPCC
#   Tier 1, strict and expanded, on the forest sites with a value; a run
#   enters a block with >= 10 test points
# - values of the representations: the log values of benchmark_points.csv
#   for the seven products; Ma as part 2 of 02_benchmark.R reads it (RMF in
#   % to ratio, the forest map where it has a value, else the shrub map);
#   IPCC from ipcc_points.csv (06_applications/05_carbon_at_sites.R), forest
#   sites (ESA tree cell) only, because Table 4.4 is for forest land
# - recalibration: ordinary least squares, unweighted, on the log scale, on
#   the training sites of the run (rows "train" of pred_obs_full.csv) where
#   the representation has a value; never on a test point of the run. Level
#   only, ln obs = a + ln rep with a = mean(ln obs - ln rep); linear, ln obs
#   = a + b ln rep. The training sites are all those with a value of the
#   representation (the forest ones for the IPCC), whatever the test set of
#   the block, so the recalibration is the one a user of the product would
#   make with all the data at hand; for Ma outside its training data, the
#   fit uses every training site with a Ma value (in and out of the Ma
#   training data)
# - metrics of 02_benchmark.R: Spearman, Pearson and MAE on the log scale,
#   bias factor exp(mean(pred - obs)), NSE plain and weighted (w_decluster of
#   the run normalized in the set; 0 = the weighted mean of the test points)
# - "beats": weighted NSE strictly greater in the same run on the same test
#   points; "above the mean": weighted NSE > 0. Compared with the biome table
#   (median and mean of the training observations of the biome,
#   03_modeling/04_simple_alternatives.R) and with this study, whose values
#   at these points are those of Fig. 1
# - deepest root: obs_max_m of stocker_depth_points.csv (the deepest record
#   of the site); median of the plants: the response of the model; complete
#   sites: pit "complete" (every record reached the end of the roots;
#   06_applications/01_water_balance.R). Sets per run: the Fig. 4 set
#   (complete sites with a Stocker value) for Stocker; complete sites with a
#   Fan value for Fan; complete sites with both, for the two on the same
#   points. Metrics as above, the NSE around the weighted mean of the target
#   at the test points
# - Ma outside its training data: the ratio sites with a Ma value and
#   in_ma2021 FALSE (no row of the Ma tables within 0.01 degree;
#   01_products_at_sites.R), each once, pooled; Spearman, NSE plain and
#   weighted (w_decluster), bias factor and MAE on the log scale; 90 %
#   intervals from 1,000 resamples of the 2-degree blocks with the seed of
#   the intervals of the water balance. Beside, on the same sites and
#   resamples: this study and the biome table out of sample (each site: the
#   median over the runs in which it was a test point) and the paired
#   difference of the weighted NSE (Ma minus each). The 453 sites in the Ma
#   training data and all 502 sites with a Ma value with the same statistics
# discarded: a recalibration weighted by w_decluster (the models and the
#   biome table are fitted without weights; the weights go with the
#   metrics); the median of the log difference for the level (the mean is
#   the least-squares level, which the NSE scores); a fit on the common
#   training set of a block (fewer sites for the products with full cover;
#   the recalibration belongs to the product); for Ma outside its training
#   data, a fit on the ~37 training sites outside the Ma training data only
#   (11 of the 49 sites are one study: a noisy fit)
#
# usage: source("scripts/05_representations/03_benchmark_extensions.R") from
#   the project root, after 02_benchmark.R (benchmark_points.csv),
#   03_modeling/04_simple_alternatives.R and 05_holdout_metrics.R,
#   06_applications/01_water_balance.R and 05_carbon_at_sites.R
# cost: about a minute (~1,100 small linear fits; 3 x 1,000 block resamples
#   of at most 502 sites); always rebuilt
#
# inputs:  paths$outputs/performance_models_final/qrf/<target_var>/
#            performance/pred_obs/pred_obs_full.csv
#            (03_modeling/03_spatial_holdout.R)
#          paths$tables/benchmark_points.csv (02_benchmark.R),
#            biome_baseline_points.csv (03_modeling/04_simple_alternatives.R),
#            ipcc_points.csv (06_applications/05_carbon_at_sites.R),
#            stocker_depth_points.csv (06_applications/01_water_balance.R),
#            holdout_location_biomes.csv (03_modeling/05_holdout_metrics.R)
#          paths$derived/rmf_benchmark/benchmark_points.csv
#            (01_products_at_sites.R: in_ma2021, sources, study)
#          paths$roots_raw/ma2021/ma2021_rmf_points.csv (Earth Engine export
#            of gee/ma2021_sample_points.js)
# outputs (paths$tables):
#   representations_recalibrated_by_run.csv  response, block, target_var,
#       representation, run, estimate (raw, level, linear, biome_median,
#       biome_mean, ours), n and metrics, the fit of the run (training sites
#       and blocks, level shift, intercept, slope) and label
#   representations_recalibrated_summary.csv  per block, representation and
#       version (raw, level, linear): runs, medians and P05-P95 over the runs
#       (Spearman, weighted NSE, bias factor, MAE), level factor and slope,
#       runs above the mean, above the biome tables and above this study, and
#       the median weighted NSE of the biome tables and of this study
#   representations_table_wins.csv  runs in which the biome table (median,
#       mean) beats each representation as published, and the paired
#       difference
#   representations_deepest_root_by_run.csv  set, run, product, target
#       (deepest, median), n and metrics
#   representations_deepest_root_summary.csv  medians and P05-P95 over the
#       runs, runs with weighted NSE above 0
#   ma2021_outside_training_intervals.csv  set (outside, inside the Ma
#       training data, all with a Ma value), sites, blocks, estimate,
#       statistic, value and 90 % interval
#   ma2021_outside_training_sites.csv  the 49 sites with source, study,
#       continent, biome, map used, ESA tree cell, runs as a test point and
#       the values
#   ma2021_outside_training_counts.csv  the 49 sites by source, study,
#       continent, biome, biome group, map and ESA tree cell
# supports: Methods "Global representations" (recalibration on the training
#   sites of each run, by the mean log difference and by a linear fit; Fan
#   and Stocker also against the deepest root; the 49 sites outside the
#   training data of Ma et al.); Results "Global representations tested
#   against field measurements" (Fan and Stocker against the deepest root
#   erred more than the mean in every run; at the 49 sites Ma lost its
#   advantage over the biome table and the map, rank correlation from 0.70
#   to 0.24; the biome table better than each of the eight representations
#   in most runs, five of them in all runs, and than Ma outside its training
#   data; with its level corrected, Han matched the rooting-depth map; the
#   hydrological depths after a linear correction and Huang stayed below the
#   table); Discussion (Ma away from its training data); Supplementary Note
#   13; Supplementary Table 9 (07_figures_tables/10_supplementary_tables.R
#   reads representations_recalibrated_summary.csv,
#   representations_table_wins.csv and
#   representations_deepest_root_summary.csv)

library(dplyr)
library(tidyr)
library(readr)
library(tibble)

source(file.path(getOption("root_systems.root", "."), "scripts/00_config.R"))
source(file.path(project_root, "scripts/functions/roots_figure.R"))

options(scipen = 999)

# settings -------------------------------------------------------------------

dir_perf <- file.path(paths$outputs, "performance_models_final", "qrf")
f_po <- function(t) file.path(dir_perf, t, "performance", "pred_obs", "pred_obs_full.csv")
f_bench_pts <- file.path(paths$tables, "benchmark_points.csv")
f_biome_pts <- file.path(paths$tables, "biome_baseline_points.csv")
f_ipcc_pts <- file.path(paths$tables, "ipcc_points.csv")
f_depth_pts <- file.path(paths$tables, "stocker_depth_points.csv")
f_loc <- file.path(paths$tables, "holdout_location_biomes.csv")
f_rmf <- file.path(paths$derived, "rmf_benchmark", "benchmark_points.csv")
f_ma_raw <- file.path(paths$roots_raw, "ma2021", "ma2021_rmf_points.csv")
targets <- resp_info$target_var
min_points <- 10
n_boot <- 1000
# seed of the block resamples of the water-balance intervals
# (06_applications/01_water_balance.R)
seed <- 20261119

# representations of Fig. 1: block (one set of test points), property,
# column of the representation in the site table, label
reps <- tibble::tribble(
  ~block,               ~target_var,         ~representation,  ~label,
  "rdmax_common",       "rooting_depth",     "han",            "Han et al. 2025",
  "rdmax_common",       "rooting_depth",     "lusk",           "Lusk et al. 2026",
  "rdmax_common",       "rooting_depth",     "stocker",        "Stocker et al. 2023",
  "rdmax_fan",          "rooting_depth",     "fan",            "Fan et al. 2017",
  "d95_common",         "d95_extrapolated",  "islscp",         "Schenk & Jackson 2009 (ISLSCP II)",
  "rs_common",          "root_shoot_ratio",  "huang",          "Huang et al. 2021",
  "rs_common",          "root_shoot_ratio",  "spawn",          "Spawn et al. 2020",
  "rs_ma2021",          "root_shoot_ratio",  "ma2021",         "Ma et al. 2021 (all its points)",
  "rs_ma2021_outside",  "root_shoot_ratio",  "ma2021",         "Ma et al. 2021 (outside its training data)",
  "rs_ipcc_strict",     "root_shoot_ratio",  "ipcc_strict",    "IPCC Tier 1, strict",
  "rs_ipcc_expanded",   "root_shoot_ratio",  "ipcc_expanded",  "IPCC Tier 1, expanded"
)
block_order <- unique(reps$block)
versions <- c("raw", "level", "linear")
# test points of each block (the sets of 02_benchmark.R,
# 04_simple_alternatives.R and 05_carbon_at_sites.R)
in_block <- function(b, x) {
  switch(b,
         rdmax_common = stats::complete.cases(x[, c("lusk", "stocker", "han")]),
         rdmax_fan = !is.na(x$fan),
         d95_common = !is.na(x$islscp),
         rs_common = stats::complete.cases(x[, c("huang", "spawn")]),
         rs_ma2021 = !is.na(x$ma2021),
         rs_ma2021_outside = !is.na(x$ma2021) & x$in_ma2021 %in% FALSE,
         rs_ipcc_strict = !is.na(x$ipcc_strict),
         rs_ipcc_expanded = !is.na(x$ipcc_expanded))
}

q <- function(x, p) stats::quantile(x, p, names = FALSE, na.rm = TRUE)
# a table of paths$tables, doubles rounded to 4 decimals, empty cells for NA
publish_table <- function(x, name) {
  x <- x %>% dplyr::mutate(dplyr::across(tidyselect::where(is.double), ~ round(.x, 4)))
  write_csv_project(x, file.path(paths$tables, name), na = "")
  message(format(Sys.time(), "%H:%M:%S"), " ", name, " (", nrow(x), " rows)")
}

stop_if_missing(c(vapply(targets, f_po, character(1)), f_bench_pts, f_biome_pts, f_ipcc_pts, f_depth_pts, f_loc,
                  f_rmf, f_ma_raw))
t1 <- Sys.time()

# metrics ----------------------------------------------------------------------

# metrics_of of 02_benchmark.R; the Spearman of a constant prediction (a
# biome table with one biome in the set) is NA, as in 04_simple_alternatives.R
metrics_of <- function(obs, pred, w) {
  w <- w / sum(w)
  m_w <- sum(w * obs)
  tibble::tibble(
    n = length(obs),
    spearman = suppressWarnings(stats::cor(obs, pred, method = "spearman")),
    pearson_log = suppressWarnings(stats::cor(obs, pred)),
    mae_log = mean(abs(pred - obs)),
    bias_factor = exp(mean(pred - obs)),
    nse = 1 - sum((pred - obs)^2) / sum((obs - mean(obs))^2),
    nse_w = 1 - sum(w * (pred - obs)^2) / sum(w * (obs - m_w)^2)
  )
}

# data -------------------------------------------------------------------------

# runs of the hold-out: training and test rows
po <- dplyr::bind_rows(lapply(targets, function(t) {
  read_csv_pt(f_po(t)) %>%
    dplyr::transmute(target_var = t, run = as.integer(run), sample_id = as.character(sample_id),
                     spatial_block = as.character(spatial_block), data, obs, pred, w_decluster)
}))

# the seven products on the log scale of the model, at every site
bp_raw <- read_csv_pt(f_bench_pts)
prod_cols <- paste0(c("han", "lusk", "stocker", "fan", "islscp", "huang", "spawn"), "_log")
not_num <- prod_cols[!vapply(prod_cols, function(v) v %in% names(bp_raw) && is.numeric(bp_raw[[v]]), logical(1))]
if (length(not_num) > 0) stop("benchmark_points.csv: columns missing or not numeric: ", paste(not_num, collapse = ", "))
loc <- bp_raw %>%
  dplyr::transmute(target_var, sample_id = as.character(sample_id), obs_csv = obs, han = han_log, lusk = lusk_log,
                   stocker = stocker_log, fan = fan_log, islscp = islscp_log, huang = huang_log, spawn = spawn_log)
if (anyDuplicated(loc[, c("target_var", "sample_id")]) > 0) stop("benchmark_points.csv: duplicated sites")

# Ma 2021 as part 2 of 02_benchmark.R reads it: ratio = RMF / (100 - RMF),
# the forest map where it has a value, else the shrub map; natural log
ma <- readr::read_csv(f_ma_raw, show_col_types = FALSE, col_types = readr::cols(sample_id = "c", .default = "d")) %>%
  dplyr::mutate(ma_map = dplyr::case_when(is.finite(forest_rmf) ~ "forest", is.finite(shrub_rmf) ~ "shrub",
                                          TRUE ~ NA_character_),
                rmf_pct = dplyr::coalesce(forest_rmf, shrub_rmf),
                ma2021 = log(rmf_pct / (100 - rmf_pct)))
if (nrow(ma) != 701 || anyDuplicated(ma$sample_id) > 0) stop("the Ma export should have the 701 ratio sites, once")
flag_ma <- read_csv_pt(f_rmf) %>%
  dplyr::transmute(sample_id = as.character(sample_id), in_ma2021 = as.logical(in_ma2021), sources, study)
# IPCC Tier 1: forest sites (ESA tree cell) with a value
ipcc <- read_csv_pt(f_ipcc_pts) %>%
  dplyr::transmute(sample_id = as.character(sample_id), esa_tree = as.logical(forest), continent,
                   ipcc_strict = ifelse(as.logical(forest) & is.finite(strict_r) & strict_r > 0, log(strict_r),
                                        NA_real_),
                   ipcc_expanded = ifelse(as.logical(forest) & is.finite(expanded_r) & expanded_r > 0,
                                          log(expanded_r), NA_real_))
# the base is the 701 ratio sites of the runs: the flag table of
# 01_products_at_sites.R has the 705 sites of the candidate table, 4 of them
# without covariates and so outside the models; a site of the runs missing
# in one of the three tables stops the script
rs_ids <- po %>%
  dplyr::filter(target_var == "root_shoot_ratio") %>%
  dplyr::distinct(sample_id)
gaps <- list(ma_export = setdiff(rs_ids$sample_id, ma$sample_id),
             flag_in_ma2021 = setdiff(rs_ids$sample_id, flag_ma$sample_id),
             ipcc_points = setdiff(rs_ids$sample_id, ipcc$sample_id))
if (any(lengths(gaps) > 0)) {
  stop("ratio sites of the runs missing in: ",
       paste(names(gaps), lengths(gaps), vapply(gaps, function(g) paste(utils::head(g, 5), collapse = "; "),
                                               character(1)), sep = " ", collapse = " | "))
}
rs_extra <- rs_ids %>%
  dplyr::left_join(ma %>% dplyr::select(sample_id, ma_map, ma2021), by = "sample_id") %>%
  dplyr::left_join(flag_ma, by = "sample_id") %>%
  dplyr::left_join(ipcc, by = "sample_id") %>%
  dplyr::mutate(target_var = "root_shoot_ratio", .before = 1)
if (nrow(rs_extra) != nrow(rs_ids)) stop("duplicated ids in the Ma export, the flag table or the IPCC points")

# biome table at the test points of each run
base <- read_csv_pt(f_biome_pts) %>%
  dplyr::transmute(target_var, run = as.integer(run), sample_id = as.character(sample_id), base_med, base_avg)

d_all <- po %>%
  dplyr::left_join(loc, by = c("target_var", "sample_id")) %>%
  dplyr::left_join(rs_extra, by = c("target_var", "sample_id")) %>%
  dplyr::left_join(base, by = c("target_var", "run", "sample_id"))

# every site of the runs (training ones included) has its row of
# benchmark_points.csv, with the same observation
miss_loc <- po %>%
  dplyr::distinct(target_var, sample_id) %>%
  dplyr::anti_join(loc, by = c("target_var", "sample_id"))
if (nrow(miss_loc) > 0) stop(nrow(miss_loc), " sites of the runs without a row in benchmark_points.csv")
d_obs <- max(abs(d_all$obs - d_all$obs_csv))
if (d_obs > 1e-3) stop("obs of the runs and of benchmark_points.csv differ by ", signif(d_obs, 3))
n_test_nobase <- sum(d_all$data == "test" & is.na(d_all$base_med))
if (n_test_nobase > 0) stop(n_test_nobase, " test points without the biome table")
rs_rows <- d_all$target_var == "root_shoot_ratio" & !is.na(d_all$ma2021)
if (anyNA(d_all$in_ma2021[rs_rows])) stop("ratio sites with a Ma value but without the flag of its training data")

# part 1: recalibration on the training sites of each run -----------------------

by_run_list <- list()
fit_list <- list()
for (i in seq_len(nrow(reps))) {
  b <- reps$block[i]
  tv <- reps$target_var[i]
  p <- reps$representation[i]
  d <- d_all[d_all$target_var == tv, ]
  d$x <- d[[p]]
  d$in_set <- in_block(b, d)
  for (dr in split(d, d$run)) {
    te <- dr[dr$data == "test" & dr$in_set, ]
    if (nrow(te) < min_points) next
    tr <- dr[dr$data == "train" & !is.na(dr$x), ]
    if (any(tr$sample_id %in% te$sample_id)) stop("a test point among the training sites, run ", dr$run[1])
    a_level <- mean(tr$obs - tr$x)
    cf <- unname(stats::coef(stats::lm(obs ~ x, data = tr)))
    preds <- list(raw = te$x, level = te$x + a_level, linear = cf[1] + cf[2] * te$x, biome_median = te$base_med,
                  biome_mean = te$base_avg, ours = te$pred)
    for (e in names(preds)) {
      by_run_list[[length(by_run_list) + 1]] <- metrics_of(te$obs, preds[[e]], te$w_decluster) %>%
        dplyr::mutate(block = b, target_var = tv, representation = p, run = dr$run[1], estimate = e, .before = 1)
    }
    fit_list[[length(fit_list) + 1]] <- tibble::tibble(block = b, representation = p, run = dr$run[1],
                                                       n_train = nrow(tr),
                                                       n_train_blocks = dplyr::n_distinct(tr$spatial_block),
                                                       level_shift = a_level, linear_intercept = cf[1],
                                                       linear_slope = cf[2])
  }
}
fits <- dplyr::bind_rows(fit_list)
by_run <- dplyr::bind_rows(by_run_list) %>%
  dplyr::left_join(fits, by = c("block", "representation", "run")) %>%
  dplyr::left_join(reps %>% dplyr::select(block, representation, label), by = c("block", "representation")) %>%
  dplyr::mutate(response = resp_info$abbrev[match(target_var, resp_info$target_var)], .before = 1)
publish_table(by_run, "representations_recalibrated_by_run.csv")

# paired by run: each version of the representation against the mean, the
# biome tables and this study
wide <- by_run %>%
  dplyr::select(block, representation, run, estimate, nse_w) %>%
  tidyr::pivot_wider(names_from = estimate, values_from = nse_w)
wins <- wide %>%
  tidyr::pivot_longer(dplyr::all_of(versions), names_to = "estimate", values_to = "nse_w_rep") %>%
  dplyr::group_by(block, representation, estimate) %>%
  dplyr::summarise(runs_above_mean = sum(nse_w_rep > 0, na.rm = TRUE),
                   runs_above_table_median = sum(nse_w_rep > biome_median, na.rm = TRUE),
                   runs_above_table_mean = sum(nse_w_rep > biome_mean, na.rm = TRUE),
                   runs_above_ours = sum(nse_w_rep > ours, na.rm = TRUE), .groups = "drop")
ref_med <- by_run %>%
  dplyr::filter(estimate %in% c("biome_median", "biome_mean", "ours")) %>%
  dplyr::group_by(block, representation, estimate) %>%
  dplyr::summarise(nse_w_med = stats::median(nse_w, na.rm = TRUE), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = estimate, values_from = nse_w_med, names_prefix = "nse_w_median_")
summ <- by_run %>%
  dplyr::filter(estimate %in% versions) %>%
  dplyr::group_by(response, block, target_var, representation, label, estimate) %>%
  dplyr::summarise(runs = dplyr::n(), n_median = stats::median(n), n_train_median = stats::median(n_train),
                   dplyr::across(c(spearman, nse_w, bias_factor, mae_log),
                                 list(median = ~ stats::median(.x, na.rm = TRUE), p05 = ~ q(.x, 0.05),
                                      p95 = ~ q(.x, 0.95))),
                   level_factor_median = exp(stats::median(level_shift)),
                   level_factor_p05 = exp(q(level_shift, 0.05)), level_factor_p95 = exp(q(level_shift, 0.95)),
                   slope_median = stats::median(linear_slope, na.rm = TRUE), slope_p05 = q(linear_slope, 0.05),
                   slope_p95 = q(linear_slope, 0.95), runs_slope_not_positive = sum(linear_slope <= 0, na.rm = TRUE),
                   .groups = "drop") %>%
  dplyr::left_join(wins, by = c("block", "representation", "estimate")) %>%
  dplyr::left_join(ref_med, by = c("block", "representation")) %>%
  dplyr::arrange(match(block, block_order), match(representation, reps$representation), match(estimate, versions))
publish_table(summ, "representations_recalibrated_summary.csv")

# part 2: runs in which the biome table beats each representation ---------------

wins_table <- wide %>%
  dplyr::mutate(d_median = biome_median - raw, d_mean = biome_mean - raw) %>%
  dplyr::group_by(block, representation) %>%
  dplyr::summarise(runs = dplyr::n(),
                   runs_table_median_better = sum(d_median > 0, na.rm = TRUE),
                   runs_table_mean_better = sum(d_mean > 0, na.rm = TRUE),
                   d_table_median_median = stats::median(d_median, na.rm = TRUE),
                   d_table_median_p05 = q(d_median, 0.05), d_table_median_p95 = q(d_median, 0.95),
                   d_table_mean_median = stats::median(d_mean, na.rm = TRUE),
                   d_table_mean_p05 = q(d_mean, 0.05), d_table_mean_p95 = q(d_mean, 0.95), .groups = "drop") %>%
  dplyr::left_join(reps %>% dplyr::select(block, representation, label), by = c("block", "representation")) %>%
  dplyr::relocate(label, .after = representation) %>%
  dplyr::arrange(match(block, block_order), match(representation, reps$representation))
publish_table(wins_table, "representations_table_wins.csv")

# part 3: Fan and Stocker against the deepest root at the complete sites -----------

flag_depth <- read_csv_pt(f_depth_pts) %>%
  dplyr::transmute(sample_id = as.character(sample_id), pit, obs_med_m, obs_max_m)
if (nrow(flag_depth) != 1843 || anyDuplicated(flag_depth$sample_id) > 0) {
  stop("stocker_depth_points.csv: expected 1,843 sites")
}
dep <- d_all %>%
  dplyr::filter(target_var == "rooting_depth", data == "test") %>%
  dplyr::left_join(flag_depth, by = "sample_id") %>%
  dplyr::mutate(complete = pit %in% "complete", deepest = log(obs_max_m * 100))
if (anyNA(dep$pit)) stop("depth test points without the flag of the water balance")
if (any(dep$complete & !is.finite(dep$deepest))) stop("complete sites without the deepest record")
r2_sets <- list(
  fig4_stocker = list(rows = function(x) x$complete & !is.na(x$stocker), products = "stocker"),
  complete_fan = list(rows = function(x) x$complete & !is.na(x$fan), products = "fan"),
  complete_fan_stocker = list(rows = function(x) x$complete & !is.na(x$fan) & !is.na(x$stocker),
                              products = c("fan", "stocker"))
)
r2_target <- c(deepest = "deepest", median = "obs")
r2_list <- list()
for (s in names(r2_sets)) {
  ds <- dep[r2_sets[[s]]$rows(dep), ]
  for (dr in split(ds, ds$run)) {
    if (nrow(dr) < min_points) next
    for (p in r2_sets[[s]]$products) {
      for (g in names(r2_target)) {
        r2_list[[length(r2_list) + 1]] <- metrics_of(dr[[r2_target[[g]]]], dr[[p]], dr$w_decluster) %>%
          dplyr::mutate(set = s, run = dr$run[1], product = p, target = g, .before = 1)
      }
    }
  }
}
r2_by_run <- dplyr::bind_rows(r2_list)
publish_table(r2_by_run, "representations_deepest_root_by_run.csv")
r2_summ <- r2_by_run %>%
  dplyr::group_by(set, product, target) %>%
  dplyr::summarise(runs = dplyr::n(), n_median = stats::median(n),
                   dplyr::across(c(nse_w, bias_factor, spearman, mae_log),
                                 list(median = ~ stats::median(.x, na.rm = TRUE), p05 = ~ q(.x, 0.05),
                                      p95 = ~ q(.x, 0.95))),
                   runs_nse_w_above_0 = sum(nse_w > 0, na.rm = TRUE), .groups = "drop") %>%
  dplyr::arrange(match(set, names(r2_sets)), product, match(target, names(r2_target)))
publish_table(r2_summ, "representations_deepest_root_summary.csv")

# part 4: Ma 2021 at the sites outside its training data, pooled --------------------

rs_loc <- d_all %>%
  dplyr::filter(target_var == "root_shoot_ratio", !is.na(ma2021)) %>%
  dplyr::group_by(sample_id) %>%
  dplyr::summarise(ln_obs = dplyr::first(obs), w_loc = dplyr::first(w_decluster), block = dplyr::first(spatial_block),
                   ln_ma = dplyr::first(ma2021), in_ma_training = dplyr::first(in_ma2021),
                   runs_test = sum(data == "test"), ln_ours = stats::median(pred[data == "test"]),
                   ln_table = stats::median(base_med[data == "test"]), .groups = "drop")
if (any(rs_loc$runs_test == 0)) stop("ratio sites with a Ma value never tested in the runs")
r3_est <- c(ma2021 = "ln_ma", ours = "ln_ours", biome_median = "ln_table")
r3_stats <- function(d) {
  w <- d$w_loc / sum(d$w_loc)
  o <- d$ln_obs
  m_w <- sum(w * o)
  out <- unlist(lapply(names(r3_est), function(e) {
    p <- d[[r3_est[[e]]]]
    stats::setNames(c(suppressWarnings(stats::cor(o, p, method = "spearman")),
                      1 - sum((p - o)^2) / sum((o - mean(o))^2),
                      1 - sum(w * (p - o)^2) / sum(w * (o - m_w)^2),
                      exp(mean(p - o)), mean(abs(p - o))),
                    paste0(e, ":", c("spearman", "nse", "nse_w", "bias_factor", "mae_log")))
  }))
  c(out,
    "ma2021 minus biome_median:nse_w" = out[["ma2021:nse_w"]] - out[["biome_median:nse_w"]],
    "ma2021 minus ours:nse_w" = out[["ma2021:nse_w"]] - out[["ours:nse_w"]])
}
# resamples of the 2-degree blocks, as the intervals of the water balance
boot_blocks <- function(d, fun) {
  idx <- split(seq_len(nrow(d)), d$block)
  t(vapply(seq_len(n_boot), function(i) {
    rows <- unlist(idx[sample.int(length(idx), length(idx), replace = TRUE)], use.names = FALSE)
    fun(d[rows, ])
  }, numeric(length(fun(d)))))
}
r3_sets <- list(outside_ma_training = rs_loc %>% dplyr::filter(!in_ma_training),
                inside_ma_training = rs_loc %>% dplyr::filter(in_ma_training),
                all_with_ma_value = rs_loc)
r3 <- dplyr::bind_rows(lapply(seq_along(r3_sets), function(k) {
  d <- r3_sets[[k]]
  set.seed(seed + k - 1)
  bt <- boot_blocks(d, r3_stats)
  est <- r3_stats(d)
  tibble::tibble(set = names(r3_sets)[k], n_sites = nrow(d), n_blocks = dplyr::n_distinct(d$block),
                 estimate = sub(":.*$", "", names(est)), statistic = sub("^.*:", "", names(est)),
                 value = unname(est), p05 = apply(bt, 2, q, 0.05), p95 = apply(bt, 2, q, 0.95))
}))
publish_table(r3, "ma2021_outside_training_intervals.csv")

hb <- read_csv_pt(f_loc) %>%
  dplyr::filter(target_var == "root_shoot_ratio") %>%
  dplyr::transmute(sample_id = as.character(sample_id), latitude, longitude, biome_code, biome, biome_group)
sites49 <- r3_sets$outside_ma_training %>%
  dplyr::left_join(hb, by = "sample_id") %>%
  dplyr::left_join(rs_extra %>% dplyr::select(sample_id, sources, study, continent, esa_tree, ma_map),
                   by = "sample_id") %>%
  dplyr::transmute(sample_id, latitude, longitude, block, sources, study, continent, biome_code, biome, biome_group,
                   ma_map, esa_tree, runs_test, obs_ratio = exp(ln_obs), ma_ratio = exp(ln_ma),
                   ours_ratio = exp(ln_ours), table_ratio = exp(ln_table), w_decluster = w_loc) %>%
  dplyr::arrange(sources, study, sample_id)
publish_table(sites49, "ma2021_outside_training_sites.csv")
count_by <- function(v) {
  sites49 %>%
    dplyr::count(class = as.character(.data[[v]]), name = "sites") %>%
    dplyr::mutate(what = v, .before = 1) %>%
    dplyr::arrange(dplyr::desc(sites))
}
counts49 <- dplyr::bind_rows(lapply(c("sources", "study", "continent", "biome", "biome_group", "ma_map", "esa_tree"),
                                    count_by))
publish_table(counts49, "ma2021_outside_training_counts.csv")

# results ----------------------------------------------------------------------

message("recalibration: Spearman and weighted NSE (median and P5 to P95 over the runs); runs above the mean, ",
        "above the median table, above the mean table and above this study:")
print(as.data.frame(summ %>%
                      dplyr::transmute(label, estimate, runs, n = n_median,
                                       spearman = sprintf("%.2f (%.2f to %.2f)", spearman_median, spearman_p05,
                                                          spearman_p95),
                                       nse_w = sprintf("%.3f (%.3f to %.3f)", nse_w_median, nse_w_p05, nse_w_p95),
                                       wins = paste(runs_above_mean, runs_above_table_median, runs_above_table_mean,
                                                    runs_above_ours, sep = " / "),
                                       slope = sprintf("%.2f, <= 0 in %d", slope_median, runs_slope_not_positive),
                                       ref = sprintf("table %.3f, ours %.3f", nse_w_median_biome_median,
                                                     nse_w_median_ours))),
      row.names = FALSE, right = FALSE)
message("runs in which the biome table beats each representation as published (paired weighted NSE):")
print(as.data.frame(wins_table %>%
                      dplyr::transmute(label, runs, runs_table_median_better, runs_table_mean_better,
                                       d_median = sprintf("%.3f (%.3f to %.3f)", d_table_median_median,
                                                          d_table_median_p05, d_table_median_p95))),
      row.names = FALSE, right = FALSE)
message("Fan and Stocker at the complete sites, against the deepest root and the median of the plants:")
print(as.data.frame(r2_summ %>%
                      dplyr::transmute(set, product, target, runs, n = n_median,
                                       nse_w = sprintf("%.3f (%.3f to %.3f)", nse_w_median, nse_w_p05, nse_w_p95),
                                       bias = sprintf("%.2f", bias_factor_median),
                                       spearman = sprintf("%.2f", spearman_median), runs_nse_w_above_0)),
      row.names = FALSE, right = FALSE)
message("Ma 2021 pooled at the sites outside its training data, with 90 % intervals from ", n_boot,
        " resamples of the 2-degree blocks:")
print(as.data.frame(r3 %>%
                      dplyr::transmute(set, n_sites, n_blocks, estimate, statistic,
                                       value = sprintf("%.3f (%.3f to %.3f)", value, p05, p95))),
      row.names = FALSE, right = FALSE)
message("the 49 sites: ", dplyr::n_distinct(sites49$study), " studies; runs as a test point per site, median ",
        stats::median(sites49$runs_test), " (", min(sites49$runs_test), " to ", max(sites49$runs_test), ")")
print(as.data.frame(counts49 %>% dplyr::filter(what != "study")), row.names = FALSE, right = FALSE)
message("results: ", paths$tables)
message("elapsed: ", format(Sys.time() - t1))
