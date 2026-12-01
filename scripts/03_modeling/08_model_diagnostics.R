rm(list = ls()); gc()

# diagnostics of the three models from the runs and tables that exist
# (nothing is fitted again, except the D95 curves of part 2): the 100
# hold-out runs scored on the test points of unseen studies (part 1), the
# D95 profiles kept and discarded by the 2 x rule (part 2), the test points
# and blocks in each class of distance to the training data (part 3), how
# often the runs select the main predictors of the final models and the
# weight of the water table depth (part 4), and the map medians by biome
# (part 5)
#
# part 1, unseen studies (after the fact: a validation by groups of studies
# with the whole protocol would need 100 new runs per property):
# - study of a site: D95 and ratio, the study of the sources tables
#   (02_responses/03_depth_d95_table.R and 04_root_shoot_ratio.R: the most
#   frequent reference of the units of the site). Rooting depth: the study
#   of each FRED and Mailloux site in test4/responses_test.csv (variant
#   fred_mailloux, 03_depth_d95_table.R; the study of the site table of
#   08_distribution/02_site_table.R); for the 42 sites of the new sources,
#   which have none there, the most frequent reference of their kept units
#   (02_new_sources.R)
# - a test point of run r is unseen when its study has no site among the
#   training sites of run r. Studies are compared by their label: the NEON
#   megapits (31 D95 sites) are one study, and a study published in two
#   compilations under two labels counts as two
# - sets: "all" (every test point, as published) and "unseen"; a run enters
#   a set with >= 10 points
# - estimates on the same points: this study, the biome table (median and
#   mean) and the coordinates-only model (04_simple_alternatives.R)
# - metrics of 09_checks/01_reported_checks.R (c): NSE with the w_decluster
#   of the run renormalized in the set (main), MAE factor exp(weighted MAE on
#   the log scale), coverage of the 90 % interval (weighted and plain), bias
#   factor, Spearman; paired per run, this study minus the other (weighted
#   NSE) and the other minus this study (weighted MAE factor), positive =
#   this study better; and this study on the unseen points minus all the
#   points of the same run
# part 2, the 2 x rule of the D95 (extrapolated D95 at most twice the
# interpolated):
# - the D95 units of the new sources fitted in this project (every source of
#   02_new_sources.R but Schenk and Jackson, whose D95 are published, and
#   Freycon et al. 2015, whose D95 come from the published curve parameters,
#   without an interpolated one), with the status of the fit: kept,
#   discarded by the 2 x rule, discarded by another rule (fewer than 3
#   increments, fit failed, no roots)
# - NEON at 150 cm: the 100 profiles of the 34 pits that reach 150 cm, cut at
#   150 cm (the reference of the truncation check,
#   09_checks/01_reported_checks.R (a)), fitted again here
# - per profile: sampled depth (bottom of the deepest increment), the
#   interpolated and extrapolated D95, the share of the fitted total below
#   the sampled depth (1 - 1 / rmax), the fraction of the measured roots in
#   the deepest increment, its thickness and its density relative to the
#   profile (fraction / (thickness / sampled depth); 1 = the mean density)
# - the increments are read from the raw files with the readers of
#   02_new_sources.R and of the truncation check, copied here (they live
#   inside those scripts), and fitted with functions/d95_fit.R. Costa et al.
#   2014 (layers transcribed in 02_new_sources.R): status, depth and D95 from
#   the units table, no fraction
# - FRED (paths$outputs/audit/d95_rows.csv) and Schenk and Jackson (through
#   the units table): rows with both D95, and those whose extrapolated D95 is
#   above twice the interpolated, among all the rows and among those of the
#   D95 of the chapter (dug >= 100 cm or complete)
# - summaries: median and P25-P75 by set and status; no test
# part 3, classes of distance:
# - distance of each test point to the nearest training site of its run
#   (06_error_with_distance.R), in the classes of that script (< 50 to >=
#   1600 km)
# - per run and class: test points and distinct 2-degree blocks among them
#   (0 when none); over the 100 runs: median, P5-P95, range, runs with
#   points; pooled: test points, distinct sites and blocks, and the share of
#   the 10,000 map cells; a class is shown (speaks) with test points from >=
#   10 blocks, the rule of Fig. 3
# part 4, predictor selection and the water table:
# - the 10 most important predictors of each final model
#   (02_fit_final_model.R; permutation importance as a share of the positive
#   ones, as 07_importance_ale.R); the runs whose RFE kept each
#   (select_full.csv), its median rank and median share in the runs (0 when
#   not selected, as 07_importance_ale.R)
# - size of the selected sets over the runs (min, P5, median, P95, max)
#   against the final model and the candidates after the filters (the same
#   in the final model and in the runs: the filters run on the full table);
#   the final predictors selected in >= 90 runs and their share of the final
#   importance
# - water_table_depth (Fan et al. 2017, a covariate of catalog_added.csv,
#   while the root uptake depth of the same study is a representation
#   tested in 05_representations): rank and share in each final model,
#   removed by the filters or not (select/nzv and select/cor), runs that
#   selected it, its median rank and share in them
# part 5, map medians by biome:
# - fig07_biome_contrasts.csv of 07_figures_tables/07_ed3_ed4_ed6_sites_biomes.R:
#   every 250 m cell of each WWF biome 1 to 14, P5 to P95 of the map in m, m
#   and ratio; the field median and n; the ratio map / field only with >= 5
#   field sites (the dashes of Extended Data Fig. 6)
# discarded: new runs by groups of studies (100 runs per property);
#   "unseen" as no site of the study within some distance of the training
#   data (the blocks already keep the test points 2 degrees apart; the label
#   is what a reader means by a study); the NSE by class of distance (left
#   out by 06_error_with_distance.R); a statistical test of kept against
#   discarded D95 profiles (the medians are the answer); the map medians
#   recomputed from the 250 m counts (the figure script already does it,
#   with the same function)
#
# usage: source("scripts/03_modeling/08_model_diagnostics.R") from the project
#   root, after 02_fit_final_model.R, 03_spatial_holdout.R,
#   04_simple_alternatives.R, 06_error_with_distance.R and
#   07_figures_tables/07_ed3_ed4_ed6_sites_biomes.R (fig07_biome_contrasts.csv)
# cost: a few minutes; always rebuilt
#
# inputs:  paths$outputs/performance_models_final/qrf/<target_var>/
#            performance/pred_obs/pred_obs_full.csv,
#            select/rfe/select/select_full.csv,
#            performance/imp_pred/imp_pred_full.csv (03_spatial_holdout.R)
#          paths$outputs/spatial_models_final/qrf/<target_var>/
#            performance/imp_pred/imp_pred.csv,
#            performance/csv/<target_var>_performance.csv,
#            select/nzv/<target_var>_nzv.csv, select/cor/<target_var>_cor.csv
#            (02_fit_final_model.R)
#          paths$outputs/test4/responses_test.csv and
#            paths$outputs/audit/d95_rows.csv
#            (02_responses/03_depth_d95_table.R)
#          paths$derived/responses_chapter_sources.csv,
#            responses_candidates_sources.csv (02_responses/03 and 04),
#            new_sources_units.csv, new_sources_papers_units.csv
#            (02_responses/02_new_sources.R)
#          paths$tables/biome_baseline_points.csv, spatial_null_points.csv
#            (04_simple_alternatives.R), distance_diagnostic_points.parquet
#            (06_error_with_distance.R)
#          paths$figures/fig07_biome_contrasts.csv
#            (07_figures_tables/07_ed3_ed4_ed6_sites_biomes.R)
#          paths$roots_raw/neon_dp1_10066, eight_mile_lake_2015,
#            kougarok_ngee, cordeiro_2024_panama, le_stradic_2025_cerrado,
#            giacom_2026_cerrado, werner_2026_abisko, anaktuvuk_fire_roots,
#            brunei_peat_swamp (raw D95 files of the new sources)
#          paths$stack/catalog.csv (labels)
# outputs (paths$tables):
#   unseen_studies_locations.csv  study of each site of the models and where
#                                 it comes from
#   unseen_studies_counts.csv     test points and studies per run, unseen
#   unseen_studies_by_run.csv     property, set, run, estimate, n, metrics
#   unseen_studies_summary.csv    medians and P05-P95 over the runs
#   unseen_studies_paired.csv     this study against the others; unseen
#                                 minus all
#   d95_filter_profiles.csv       one row per profile (set, group, source,
#                                 site, status, depth, D95, rmax, deepest
#                                 increment)
#   d95_filter_summary.csv        by set, group and status
#   d95_filter_published.csv      FRED and Schenk and Jackson, 2 x rule
#   distance_class_counts.csv     by property and class of distance
#   selection_frequency.csv       the 10 main predictors of each model
#   selection_sizes.csv           size of the selected sets
#   water_table_importance.csv    the water table depth, by property
#   map_biome_medians.csv         by property and biome
# supports: Abstract and Discussion ("even in unseen studies"); Methods
#   "Validation" (the RFE kept 32 to 131, 7 to 92 and 27 to 128 predictors,
#   5th to 95th percentiles; the ten most important predictors selected in at
#   least 82 runs for rooting depth and 96 for the ratio, eight of ten in at
#   least 75 runs for D95; the runs also scored at unseen studies); Results
#   "What the measurements can predict" (in unseen studies the rooting-depth
#   map kept 71 % of its NSE and outperformed the biome table in 88 runs,
#   while the coordinates-only model fell below zero; D95 shallowest in
#   boreal forests and tundra, in the map and in the field medians); Methods
#   "Field measurements" (in the FRED and Schenk and Jackson profiles used,
#   the extrapolated D95 stays below twice the interpolated one); Methods
#   "Error with distance, area of applicability and gaps" (the farthest class
#   kept for the ratio holds 115 test points from 19 blocks); Methods "Global
#   representations" (water table depth 31st of the 66 predictors of rooting
#   depth with 1 % of the importance); Supplementary Note 2 (last paragraph:
#   the 2 x rule in NEON at 150 cm and in the new sources; FRED and Schenk
#   and Jackson); Supplementary Note 3 (last paragraph: unseen studies);
#   Supplementary Table 10 (07_figures_tables/10_supplementary_tables.R reads
#   distance_class_counts.csv)

library(dplyr)
library(tidyr)
library(readr)
library(tibble)
library(arrow)
library(readxl)

source(file.path(getOption("root_systems.root", "."), "scripts/00_config.R"))
source(file.path(project_root, "scripts/functions/roots_figure.R"))
# the D95 fit of the chapter: fewest increments of a profile and largest
# extrapolated / interpolated D95, as in the D95 table (set before sourcing)
min_increments <- 3
ext_max_ratio <- 2
source(file.path(project_root, "scripts/functions/d95_fit.R"))

options(scipen = 999)

# settings -------------------------------------------------------------------

targets <- resp_info$target_var
dir_perf <- file.path(paths$outputs, "performance_models_final", "qrf")
dir_spatial <- file.path(paths$outputs, "spatial_models_final", "qrf")
dir_raw_roots <- paths$roots_raw
f_po <- function(t) file.path(dir_perf, t, "performance", "pred_obs", "pred_obs_full.csv")
f_sel28 <- function(t) file.path(dir_perf, t, "select", "rfe", "select", "select_full.csv")
f_imp28 <- function(t) file.path(dir_perf, t, "performance", "imp_pred", "imp_pred_full.csv")
f_imp27 <- function(t) file.path(dir_spatial, t, "performance", "imp_pred", "imp_pred.csv")
f_perf27 <- function(t) file.path(dir_spatial, t, "performance", "csv", paste0(t, "_performance.csv"))
f_filt27 <- function(t, k) file.path(dir_spatial, t, "select", k, paste0(t, "_", k, ".csv"))
f_depth_study <- file.path(paths$outputs, "test4", "responses_test.csv")
f_units <- file.path(paths$derived, c("new_sources_units.csv", "new_sources_papers_units.csv"))
f_src_chapter <- file.path(paths$derived, "responses_chapter_sources.csv")
f_src_cand <- file.path(paths$derived, "responses_candidates_sources.csv")
f_biome_pts <- file.path(paths$tables, "biome_baseline_points.csv")
f_null_pts <- file.path(paths$tables, "spatial_null_points.csv")
f_dist_pts <- file.path(paths$tables, "distance_diagnostic_points.parquet")
f_fig7 <- file.path(paths$figures, "fig07_biome_contrasts.csv")
f_d95_rows <- file.path(paths$outputs, "audit", "d95_rows.csv")
file_catalog <- file.path(paths$stack, "catalog.csv")

# part 1: fewest test points of a run in a set
min_points <- 10
# part 3: classes of 06_error_with_distance.R and its rule for a class that
# speaks
dist_breaks <- c(0, 50, 100, 200, 400, 800, 1600, Inf)
dist_labels <- c("< 50", "50-100", "100-200", "200-400", "400-800", "800-1600", ">= 1600")
min_blocks <- 10
# part 4
n_top <- 10
runs_stable <- 90
wt_layer <- "water_table_depth"
# part 5: fewest field sites for a ratio (Extended Data Fig. 6); area of a
# 250 m cell
min_obs <- 5
cell_km2 <- (250 / 1000)^2
# part 2: the reason of the 2 x rule in fit_profiles(), the reference of the
# truncation check and the dug depth of the D95 of the chapter; the sources
# whose D95 were not fitted here
rule_2x <- "extrapolated D95 > 2 x interpolated (Schenk and Jackson rule)"
neon_ref_cm <- 150
d95_min_dug_cm <- 100
not_fitted <- c("schenk_jackson_root_data", "freycon_2015")

stop_if_missing(c(vapply(targets, f_po, character(1)), vapply(targets, f_sel28, character(1)),
                  vapply(targets, f_imp28, character(1)), vapply(targets, f_imp27, character(1)),
                  vapply(targets, f_perf27, character(1)), vapply(targets, f_filt27, character(1), k = "nzv"),
                  vapply(targets, f_filt27, character(1), k = "cor"),
                  f_depth_study, f_units, f_src_chapter, f_src_cand, f_biome_pts, f_null_pts, f_dist_pts, f_fig7,
                  f_d95_rows, file_catalog))
t1 <- Sys.time()

# helpers --------------------------------------------------------------------

q <- function(x, p) stats::quantile(x, p, names = FALSE, na.rm = TRUE)
num <- function(x) suppressWarnings(as.numeric(gsub(",", ".", as.character(x))))
abbrev_of <- function(t) resp_info$abbrev[match(t, resp_info$target_var)]
# a table of paths$tables, doubles rounded to 4 decimals, empty cells for NA
publish_table <- function(x, name) {
  x <- x %>% dplyr::mutate(dplyr::across(tidyselect::where(is.double), ~ round(.x, 4)))
  write_csv_project(x, file.path(paths$tables, name), na = "")
  message(format(Sys.time(), "%H:%M:%S"), " ", name, " (", nrow(x), " rows)")
}
# every column as text: the units tables have columns empty in the first
# thousand rows and numeric after them
read_chr <- function(f) {
  readr::read_delim(f, delim = ";", col_types = readr::cols(.default = "c"), show_col_types = FALSE,
                    progress = FALSE)
}
# the most frequent value (the rule of the study of a site)
mode1 <- function(x) {
  x <- x[!is.na(x) & x != ""]
  if (length(x) == 0) NA_character_ else names(sort(table(x), decreasing = TRUE))[1]
}
# metrics of 09_checks/01_reported_checks.R (c): weighted NSE, MAE factor,
# coverage, bias, Spearman
metrics_of <- function(obs, pred, w, lo = NULL, up = NULL) {
  w <- w / sum(w)
  e <- pred - obs
  m_w <- sum(w * obs)
  hit <- if (is.null(lo)) rep(NA, length(obs)) else obs >= lo & obs <= up
  tibble::tibble(
    n = length(obs),
    nse_w = 1 - sum(w * e^2) / sum(w * (obs - m_w)^2),
    nse = 1 - sum(e^2) / sum((obs - mean(obs))^2),
    spearman = suppressWarnings(stats::cor(obs, pred, method = "spearman")),
    mae_log = mean(abs(e)),
    mae_w = sum(w * abs(e)),
    mae_factor_w = exp(sum(w * abs(e))),
    bias_factor = exp(mean(e)),
    bias_factor_w = exp(sum(w * e)),
    cov90 = if (is.null(lo)) NA_real_ else 100 * mean(hit),
    cov90_w = if (is.null(lo)) NA_real_ else 100 * sum(w * hit)
  )
}

# part 1: studies of the sites ---------------------------------------------------

st_test4 <- read_chr(f_depth_study) %>%
  dplyr::filter(response == "rooting_depth", variant == "fred_mailloux", !is.na(study), study != "") %>%
  dplyr::distinct(sample_id = loc, study)
if (anyDuplicated(st_test4$sample_id)) stop("rooting-depth sites with more than one study in responses_test.csv")
units_all <- dplyr::bind_rows(lapply(f_units, read_chr))
if (!"sensitivity_only" %in% names(units_all)) units_all$sensitivity_only <- NA_character_
st_units <- units_all %>%
  dplyr::filter(variable == "rooting_depth", as.logical(kept) %in% TRUE,
                !(as.logical(sensitivity_only) %in% TRUE), !is.na(loc), !is.na(value)) %>%
  dplyr::group_by(sample_id = loc) %>%
  dplyr::summarise(study_units = mode1(ref), .groups = "drop")
src_chapter <- read_chr(f_src_chapter)
src_cand <- read_chr(f_src_cand)
studies <- dplyr::bind_rows(
  src_chapter %>%
    dplyr::filter(response == "rooting_depth") %>%
    dplyr::select(sample_id, sources) %>%
    dplyr::left_join(st_test4, by = "sample_id") %>%
    dplyr::left_join(st_units, by = "sample_id") %>%
    # study_from first: study is replaced in the next argument. The labels
    # of study_from and the set labels of part 2 keep the numbers of the
    # working scripts (15: the FRED and Mailloux compilation of
    # 03_depth_d95_table.R; 19 and 25: the sources tables of 03 and 04; 21
    # and 22: 02_new_sources.R; 23: the truncation check), so that the
    # tables are the published ones
    dplyr::transmute(target_var = "rooting_depth", sample_id,
                     study_from = dplyr::case_when(!is.na(study) ~ "compilation of the 15 (FRED, Mailloux)",
                                                   !is.na(study_units) ~ "units of the new sources (21, 22)",
                                                   TRUE ~ "name of the source"),
                     study = dplyr::coalesce(study, study_units, sources)),
  src_chapter %>%
    dplyr::filter(response == "d95_extrapolated") %>%
    dplyr::transmute(target_var = "d95_extrapolated", sample_id, study_from = "sources table (19)", study),
  src_cand %>%
    dplyr::filter(response == "root_shoot_ratio") %>%
    dplyr::transmute(target_var = "root_shoot_ratio", sample_id, study_from = "sources table (25)", study)
)
if (anyDuplicated(studies[, c("target_var", "sample_id")])) stop("sites with more than one study")

# part 1: the test points of the runs and the other estimates ------------------------

po <- dplyr::bind_rows(lapply(targets, function(t) {
  read_csv_pt(f_po(t)) %>%
    dplyr::transmute(target_var = t, run = as.integer(run), sample_id = as.character(sample_id),
                     block = as.character(spatial_block), data, obs, pred, q05, q95, w_decluster)
})) %>%
  dplyr::left_join(studies %>% dplyr::select(target_var, sample_id, study), by = c("target_var", "sample_id"))
if (anyNA(po$study)) {
  stop(dplyr::n_distinct(po$sample_id[is.na(po$study)]), " sites of the runs without a study")
}
studies <- studies %>%
  dplyr::semi_join(po %>% dplyr::distinct(target_var, sample_id), by = c("target_var", "sample_id"))
in_train <- po %>%
  dplyr::filter(data == "train") %>%
  dplyr::distinct(target_var, run, study) %>%
  dplyr::mutate(seen = TRUE)
te <- po %>%
  dplyr::filter(data == "test") %>%
  dplyr::left_join(in_train, by = c("target_var", "run", "study")) %>%
  dplyr::mutate(unseen = is.na(seen)) %>%
  dplyr::select(-seen)
biome_pts <- read_csv_pt(f_biome_pts) %>%
  dplyr::transmute(target_var, run = as.integer(run), sample_id = as.character(sample_id), biome_median = base_med,
                   biome_mean = base_avg, biome_lo = base_lo, biome_up = base_up)
null_pts <- read_csv_pt(f_null_pts) %>%
  dplyr::transmute(target_var, run = as.integer(run), sample_id = as.character(sample_id), coordinates = q50,
                   coord_lo = q05, coord_up = q95)
d1 <- te %>%
  dplyr::left_join(biome_pts, by = c("target_var", "run", "sample_id")) %>%
  dplyr::left_join(null_pts, by = c("target_var", "run", "sample_id"))
if (anyNA(d1$biome_median) || anyNA(d1$coordinates)) {
  stop("test points without the biome table (", sum(is.na(d1$biome_median)), ") or the coordinates-only model (",
       sum(is.na(d1$coordinates)), ")")
}

# part 1: scores per set and run -------------------------------------------------

sets_m1 <- c(all = "every test point (as published)",
             unseen = "test points whose study has no location in the training of the run")
estimates <- c("ours", "biome_median", "biome_mean", "coordinates")
score <- function(dr, e) {
  switch(e,
         ours = metrics_of(dr$obs, dr$pred, dr$w_decluster, dr$q05, dr$q95),
         biome_median = metrics_of(dr$obs, dr$biome_median, dr$w_decluster, dr$biome_lo, dr$biome_up),
         biome_mean = metrics_of(dr$obs, dr$biome_mean, dr$w_decluster, dr$biome_lo, dr$biome_up),
         coordinates = metrics_of(dr$obs, dr$coordinates, dr$w_decluster, dr$coord_lo, dr$coord_up))
}
by_run1 <- list()
for (t in targets) {
  dt <- d1[d1$target_var == t, ]
  for (s in names(sets_m1)) {
    ds <- if (s == "all") dt else dt[dt$unseen, ]
    for (r in sort(unique(ds$run))) {
      dr <- ds[ds$run == r, ]
      if (nrow(dr) < min_points) next
      for (e in estimates) {
        by_run1[[length(by_run1) + 1]] <- score(dr, e) %>%
          dplyr::mutate(target_var = t, set = s, run = r, estimate = e, .before = 1)
      }
    }
  }
}
by_run1 <- dplyr::bind_rows(by_run1) %>%
  dplyr::mutate(response = abbrev_of(target_var), .before = 1)

counts1 <- te %>%
  dplyr::group_by(target_var, run) %>%
  dplyr::summarise(test_points = dplyr::n(), unseen_points = sum(unseen), test_studies = dplyr::n_distinct(study),
                   unseen_studies = dplyr::n_distinct(study[unseen]), .groups = "drop") %>%
  dplyr::mutate(unseen_share = 100 * unseen_points / test_points, response = abbrev_of(target_var), .before = 1)

metric_cols1 <- c("nse_w", "mae_factor_w", "cov90_w", "cov90", "bias_factor_w", "spearman", "nse", "mae_log")
summ1 <- by_run1 %>%
  dplyr::group_by(response, target_var, set, estimate) %>%
  dplyr::summarise(runs = dplyr::n(), n_median = stats::median(n), n_p05 = q(n, 0.05), n_p95 = q(n, 0.95),
                   n_min = min(n), n_max = max(n),
                   dplyr::across(dplyr::all_of(metric_cols1),
                                 list(median = ~ stats::median(.x, na.rm = TRUE), p05 = ~ q(.x, 0.05),
                                      p95 = ~ q(.x, 0.95))),
                   .groups = "drop") %>%
  dplyr::mutate(set_label = unname(sets_m1[set]), .after = set) %>%
  dplyr::arrange(match(target_var, targets), match(set, names(sets_m1)), match(estimate, estimates))

paired1 <- by_run1 %>%
  dplyr::select(response, target_var, set, run, estimate, nse_w, mae_factor_w) %>%
  dplyr::left_join(by_run1 %>%
                     dplyr::filter(estimate == "ours") %>%
                     dplyr::select(target_var, set, run, nse_w_ours = nse_w, mae_factor_w_ours = mae_factor_w),
                   by = c("target_var", "set", "run")) %>%
  dplyr::filter(estimate != "ours") %>%
  dplyr::mutate(d_nse_w = nse_w_ours - nse_w, d_mae_factor_w = mae_factor_w - mae_factor_w_ours) %>%
  dplyr::group_by(response, target_var, set, estimate) %>%
  dplyr::summarise(runs = dplyr::n(), d_nse_w_median = stats::median(d_nse_w), d_nse_w_p05 = q(d_nse_w, 0.05),
                   d_nse_w_p95 = q(d_nse_w, 0.95), runs_ours_better_nse_w = sum(d_nse_w > 0),
                   d_mae_factor_w_median = stats::median(d_mae_factor_w),
                   runs_ours_better_mae = sum(d_mae_factor_w > 0), .groups = "drop") %>%
  dplyr::mutate(comparison = paste0("this study minus ", estimate, " (same points)"), .after = estimate)
# this study on its unseen points against all its points, run by run
drop1 <- by_run1 %>%
  dplyr::filter(estimate == "ours") %>%
  dplyr::select(response, target_var, set, run, nse_w, mae_factor_w) %>%
  tidyr::pivot_wider(names_from = set, values_from = c(nse_w, mae_factor_w)) %>%
  dplyr::filter(!is.na(nse_w_unseen)) %>%
  dplyr::mutate(d_nse_w = nse_w_unseen - nse_w_all, d_mae_factor_w = mae_factor_w_unseen - mae_factor_w_all) %>%
  dplyr::group_by(response, target_var) %>%
  dplyr::summarise(runs = dplyr::n(), d_nse_w_median = stats::median(d_nse_w), d_nse_w_p05 = q(d_nse_w, 0.05),
                   d_nse_w_p95 = q(d_nse_w, 0.95), runs_unseen_lower_nse_w = sum(d_nse_w < 0),
                   d_mae_factor_w_median = stats::median(d_mae_factor_w), .groups = "drop") %>%
  dplyr::mutate(set = "unseen", estimate = "ours",
                comparison = "this study, unseen points minus all points (same run)")
paired1 <- dplyr::bind_rows(paired1, drop1) %>%
  dplyr::arrange(match(target_var, targets), set, estimate)

# studies per property (the single study of each site used by this test)
inv1 <- studies %>%
  dplyr::group_by(target_var) %>%
  dplyr::summarise(locations = dplyr::n(), studies = dplyr::n_distinct(study),
                   largest_study_locations = max(table(study)), single_location_studies = sum(table(study) == 1),
                   .groups = "drop") %>%
  dplyr::mutate(response = abbrev_of(target_var), .before = 1)

publish_table(studies %>% dplyr::mutate(response = abbrev_of(target_var), .before = 1) %>%
                dplyr::arrange(match(target_var, targets), sample_id),
              "unseen_studies_locations.csv")
publish_table(counts1, "unseen_studies_counts.csv")
publish_table(by_run1, "unseen_studies_by_run.csv")
publish_table(summ1, "unseen_studies_summary.csv")
publish_table(paired1, "unseen_studies_paired.csv")

# part 2: increments of the new D95 sources ------------------------------------------

rd2 <- function(file) {
  readr::read_csv2(file, col_types = readr::cols(.default = "c"), show_col_types = FALSE, progress = FALSE)
}
rdl <- function(f) {
  x <- utils::read.delim(f, check.names = FALSE, stringsAsFactors = FALSE, strip.white = TRUE)
  names(x) <- trimws(gsub('"', "", names(x)))
  x[] <- lapply(x, function(v) trimws(gsub('"', "", as.character(v))))
  x
}
# one reader per source: id, site, bottom_cm, mass; a failed one is reported
# and its units keep no fraction
safe_read <- function(label, expr) {
  out <- tryCatch(expr, error = function(e) {
    message("FAILED ", label, ": ", conditionMessage(e))
    NULL
  })
  if (!is.null(out)) message(format(Sys.time(), "%H:%M:%S"), " ", label, ": ", nrow(out), " increments")
  out
}
inc_list <- list()
# NEON megapit: live roots of every size per increment, an increment without
# live roots counts 0
inc_list[["neon_dp1_10066"]] <- safe_read("neon_dp1_10066", {
  dir_n66 <- file.path(dir_raw_roots, "neon_dp1_10066")
  neon_inc <- rd2(file.path(dir_n66, "mpr_perdepthincrement.csv")) %>%
    dplyr::transmute(siteID, pitProfileID, depthIncrementID, bottom = num(bottomDepth)) %>%
    dplyr::distinct(depthIncrementID, .keep_all = TRUE)
  neon_live <- rd2(file.path(dir_n66, "mpr_perrootsample.csv")) %>%
    dplyr::filter(rootStatus %in% "live") %>%
    dplyr::group_by(depthIncrementID) %>%
    dplyr::summarise(mass = sum(num(incrementRootBiomass), na.rm = TRUE), .groups = "drop")
  neon_inc %>%
    dplyr::left_join(neon_live, by = "depthIncrementID") %>%
    dplyr::transmute(id = pitProfileID, site = siteID, bottom_cm = bottom, mass = dplyr::coalesce(mass, 0))
})
# Eight Mile Lake: segments of each core from all rows, roots without
# rhizomes, 0 where a segment had none
inc_list[["eight_mile_lake_2015"]] <- safe_read("eight_mile_lake_2015", {
  em <- readr::read_csv(file.path(dir_raw_roots, "eight_mile_lake_2015", "DRP_EML_2015_root_012218.csv"),
                        col_types = readr::cols(.default = "c"), show_col_types = FALSE)
  seg <- em %>% dplyr::distinct(plot, bottom = num(max.depth.sample.cm))
  roots <- em %>%
    dplyr::filter(grepl("root", size.class), !grepl("rhizome", size.class)) %>%
    dplyr::group_by(plot, bottom = num(max.depth.sample.cm)) %>%
    dplyr::summarise(mass = sum(num(`dry_g_m-2`), na.rm = TRUE), .groups = "drop")
  seg %>%
    dplyr::left_join(roots, by = c("plot", "bottom")) %>%
    dplyr::transmute(id = plot, site = "Eight Mile Lake", bottom_cm = bottom, mass = dplyr::coalesce(mass, 0))
})
# Kougarok: live fine roots per core increment
inc_list[["kougarok_ngee"]] <- safe_read("kougarok_ngee", {
  readr::read_csv(file.path(dir_raw_roots, "kougarok_ngee", "NGEEArctic_Kougarok2016_FineRoots_v1.csv"),
                  col_types = readr::cols(.default = "c"), show_col_types = FALSE) %>%
    dplyr::transmute(id = paste(PlotID, CoreRep), site = "Kougarok hillslope", bottom_cm = num(DepthBottom_cm),
                     mass = num(FineRootBiomass_gperm2)) %>%
    dplyr::filter(!is.na(mass), mass >= 0)
})
# Cordeiro et al. 2024: live fine and coarse roots per 10-cm increment and
# plot
inc_list[["cordeiro_2024_panama"]] <- safe_read("cordeiro_2024_panama", {
  sites_cor <- readr::read_csv(file.path(dir_raw_roots, "cordeiro_2024_panama", "4__Sites_information.csv"),
                               skip = 1, col_types = readr::cols(.default = "c"), show_col_types = FALSE) %>%
    dplyr::filter(!is.na(Site), Site != "")
  readr::read_csv(file.path(dir_raw_roots, "cordeiro_2024_panama", "1__Dataset.csv"), skip = 1,
                  col_types = readr::cols(.default = "c"), show_col_types = FALSE) %>%
    dplyr::filter(!is.na(Site), Site %in% sites_cor$Site) %>%
    dplyr::transmute(id = paste(Site, Plot), site = Site,
                     bottom_cm = num(sub("^\\s*[0-9.]+\\s*-\\s*([0-9.]+).*$", "\\1", `Depth interval`)),
                     mass = dplyr::coalesce(num(`Live fine root biomass (g)`), 0) +
                       dplyr::coalesce(num(`Coarse root biomass (g)`), 0)) %>%
    dplyr::group_by(id, site, bottom_cm) %>%
    dplyr::summarise(mass = sum(mass), .groups = "drop")
})
# Le Stradic et al. 2025: non-invaded open savanna, absorptive and transport
# roots in 10-cm layers; id before site (site is replaced)
inc_list[["le_stradic_2025_cerrado"]] <- safe_read("le_stradic_2025_cerrado", {
  rdl(file.path(dir_raw_roots, "le_stradic_2025_cerrado", "root_along_depth.txt")) %>%
    dplyr::filter(vegetation == "campo_sujo") %>%
    dplyr::transmute(id = paste(tolower(site), gsub("_", "", plot)), site = tolower(site), bottom_cm = num(depth),
                     mass = rowSums(cbind(num(DW_abs_total_g_m3), num(DW_trans_total_g_m3)), na.rm = TRUE) * 0.1)
})
# Giacom et al. 2026: native savanna, all roots per layer
inc_list[["giacom_2026_cerrado"]] <- safe_read("giacom_2026_cerrado", {
  zf <- file.path(dir_raw_roots, "giacom_2026_cerrado", "eidc_fe698eec.zip")
  readr::read_csv(unz(zf, "data/root_biomass.csv"), col_types = readr::cols(.default = "c"),
                  show_col_types = FALSE) %>%
    dplyr::filter(vegetation == "NAT") %>%
    dplyr::group_by(id = paste(patch, plot), bottom_cm = num(sub("^.*-", "", depth))) %>%
    dplyr::summarise(mass = sum(num(biomass), na.rm = TRUE), .groups = "drop") %>%
    dplyr::mutate(site = "Itirapina")
})
# Abisko: total roots per 10-cm layer down to the frozen layer
inc_list[["werner_2026_abisko"]] <- safe_read("werner_2026_abisko", {
  zf <- file.path(dir_raw_roots, "werner_2026_abisko", "doi_10_5061_dryad_mw6m906cr__v20260910.zip")
  readr::read_delim(unz(zf, "rootsoil.csv"), delim = ";", col_types = readr::cols(.default = "c"),
                    show_col_types = FALSE) %>%
    dplyr::transmute(id = Plot, site = "Stordalen mire", bottom_cm = -num(Depth), mass = num(totrootm3) * 0.1) %>%
    dplyr::filter(!is.na(mass))
})
# Anaktuvuk River: unburned control, bottoms as the cumulative thickness,
# organic layer first
inc_list[["anaktuvuk_fire_roots"]] <- safe_read("anaktuvuk_fire_roots", {
  readxl::read_excel(file.path(dir_raw_roots, "anaktuvuk_fire_roots", "2011ARF_RootBiomassCN_ByDepth.xlsx"),
                     sheet = "Roots") %>%
    dplyr::filter(`Fire disturbance` %in% "Unburned") %>%
    dplyr::mutate(id = paste(Transect, Plot), layer_order = ifelse(Layer %in% "Organic", 1, 2),
                  bin_top = num(sub("^([0-9.]+).*$", "\\1", `Depth bin (cm)`)), thick = num(`Depth (cm)`),
                  mass = num(`Total root biomass (g/m2)`)) %>%
    dplyr::filter(!is.na(thick), thick > 0) %>%
    dplyr::arrange(id, layer_order, bin_top) %>%
    dplyr::group_by(id) %>%
    dplyr::mutate(bottom_cm = cumsum(thick)) %>%
    dplyr::ungroup() %>%
    dplyr::transmute(id, site = "unburned tundra", bottom_cm, mass)
})
# Brunei peat swamp: plots 1,900 m from the canal, layers 0-10, 10-50,
# 50-100 and 100-150 cm, live fine roots
inc_list[["brunei_peat_swamp"]] <- safe_read("brunei_peat_swamp", {
  zf <- file.path(dir_raw_roots, "brunei_peat_swamp", "doi_10_5061_dryad_qnk98sg0j__v20260925.zip")
  readr::read_csv(unz(zf, "allrootdata.csv"), col_types = readr::cols(.default = "c"), show_col_types = FALSE) %>%
    dplyr::filter(num(distancenum) == 1900) %>%
    dplyr::transmute(id = paste("transect", transect), site = "Brunei peat swamp",
                     bottom_cm = c(10, 50, 100, 150)[num(depth)], mass = num(fine))
})
inc_list <- inc_list[!vapply(inc_list, is.null, logical(1))]

# part 2: fits, the deepest increment and the status of each profile ----------------

# fraction of the measured roots in the deepest increment and its thickness
# (bottom minus the bottom above; the bottom itself for a single increment)
deepest_of <- function(x) {
  x %>%
    dplyr::filter(!is.na(bottom_cm), !is.na(mass)) %>%
    dplyr::arrange(id, bottom_cm) %>%
    dplyr::group_by(id) %>%
    dplyr::summarise(frac_deepest = dplyr::last(mass) / sum(mass),
                     thick_deepest_cm = dplyr::last(bottom_cm) - dplyr::nth(bottom_cm, -2, default = 0),
                     .groups = "drop")
}
status_of <- function(reason) {
  dplyr::case_when(is.na(reason) ~ "kept", reason == rule_2x ~ "discarded by the 2x rule",
                   TRUE ~ "discarded by another rule")
}
status_levels <- c("kept", "discarded by the 2x rule", "discarded by another rule")
fits3 <- dplyr::bind_rows(lapply(names(inc_list), function(s) {
  x <- inc_list[[s]]
  x %>%
    dplyr::select(id, bottom_cm, mass) %>%
    fit_profiles() %>%
    dplyr::left_join(deepest_of(x), by = "id") %>%
    dplyr::transmute(source = s, unit_id = as.character(id), depth_refit = depth_cm, d95_ext_refit = d95_ext,
                     d95_int_refit = d95_int, rmax_refit = rmax, reason_refit = reason, frac_deepest,
                     thick_deepest_cm)
}))
# the units fitted in this project: Schenk and Jackson (published D95) and
# Freycon et al. 2015 (D95 from the published c and D50, no interpolated D95)
# never met the 2 x rule
u3 <- units_all %>%
  dplyr::filter(variable == "d95_extrapolated", !source %in% not_fitted) %>%
  dplyr::transmute(source, site, unit_id, d95_ext = num(value), depth_cm = num(depth_cm), d95_int = num(d95_int),
                   rmax = num(rmax), reason_units = reason)
prof_new <- u3 %>%
  dplyr::left_join(fits3, by = c("source", "unit_id")) %>%
  dplyr::mutate(has_refit = !is.na(depth_refit),
                # the reason of the fit: the refit when there is one (the
                # units of Brunei also carry "coordinate pending" in the
                # units table)
                reason_fit = dplyr::if_else(has_refit, reason_refit, reason_units),
                status = status_of(reason_fit),
                set = "new sources, whole profiles (21, 22)",
                group = ifelse(source == "neon_dp1_10066", "NEON", "other new sources"))

# NEON at 150 cm: the profiles that reach it, cut there, as the truncation
# check
neon <- inc_list[["neon_dp1_10066"]]
if (is.null(neon)) stop("NEON could not be read: no profiles at 150 cm")
neon <- neon %>% dplyr::filter(!is.na(bottom_cm), !is.na(mass))
reach150 <- neon %>%
  dplyr::group_by(id, site) %>%
  dplyr::summarise(max_bottom = max(bottom_cm), .groups = "drop") %>%
  dplyr::filter(max_bottom >= neon_ref_cm)
cut150 <- neon %>% dplyr::filter(id %in% reach150$id, bottom_cm <= neon_ref_cm)
prof150 <- cut150 %>%
  dplyr::select(id, bottom_cm, mass) %>%
  fit_profiles() %>%
  dplyr::left_join(deepest_of(cut150), by = "id") %>%
  dplyr::left_join(reach150 %>% dplyr::select(id, site), by = "id") %>%
  dplyr::transmute(set = paste0("NEON pits cut at ", neon_ref_cm, " cm (reference of the 23)"), group = "NEON",
                   source = "neon_dp1_10066", site, unit_id = id, status = status_of(reason), depth_cm, d95_int,
                   d95_ext, rmax, frac_deepest, thick_deepest_cm)

prof3 <- dplyr::bind_rows(
  prof150,
  prof_new %>%
    dplyr::transmute(set, group, source, site, unit_id, status, depth_cm, d95_int, d95_ext, rmax, frac_deepest,
                     thick_deepest_cm)
) %>%
  dplyr::mutate(ext_over_int = d95_ext / d95_int,
                below_share = 1 - 1 / rmax,
                rel_density_deepest = ifelse(!is.na(thick_deepest_cm) & thick_deepest_cm > 0,
                                             frac_deepest / (thick_deepest_cm / depth_cm), NA_real_))
summ3_of <- function(d) {
  d %>%
    dplyr::summarise(profiles = dplyr::n(), sites = dplyr::n_distinct(site),
                     depth_cm_median = stats::median(depth_cm, na.rm = TRUE), depth_cm_p25 = q(depth_cm, 0.25),
                     depth_cm_p75 = q(depth_cm, 0.75),
                     d95_int_m_median = stats::median(d95_int, na.rm = TRUE), d95_int_m_p25 = q(d95_int, 0.25),
                     d95_int_m_p75 = q(d95_int, 0.75),
                     d95_ext_m_median = stats::median(d95_ext, na.rm = TRUE),
                     below_share_median = stats::median(below_share, na.rm = TRUE),
                     frac_deepest_median = stats::median(frac_deepest, na.rm = TRUE),
                     frac_deepest_p25 = q(frac_deepest, 0.25), frac_deepest_p75 = q(frac_deepest, 0.75),
                     thick_deepest_cm_median = stats::median(thick_deepest_cm, na.rm = TRUE),
                     rel_density_deepest_median = stats::median(rel_density_deepest, na.rm = TRUE),
                     with_fraction = sum(!is.na(frac_deepest)), .groups = "drop")
}
summ3 <- dplyr::bind_rows(
  prof3 %>% dplyr::group_by(set, group, status) %>% summ3_of(),
  prof3 %>%
    dplyr::filter(set == "new sources, whole profiles (21, 22)") %>%
    dplyr::mutate(group = "all new sources") %>%
    dplyr::group_by(set, group, status) %>%
    summ3_of()
) %>%
  dplyr::group_by(set, group) %>%
  dplyr::mutate(share_pct = 100 * profiles / sum(profiles), .after = sites) %>%
  dplyr::ungroup() %>%
  dplyr::arrange(dplyr::desc(grepl("^NEON pits", set)),
                 match(group, c("NEON", "other new sources", "all new sources")), match(status, status_levels))

# part 2: FRED and Schenk and Jackson, the published D95 ------------------------------

fred <- read_chr(f_d95_rows) %>%
  dplyr::transmute(loc, d95_int = num(d95_int), d95_ext = num(d95_ext), depth = num(depth_profile), sampled_max) %>%
  dplyr::filter(!is.na(d95_ext), d95_ext > 0) %>%
  dplyr::mutate(chapter = (!is.na(depth) & depth >= d95_min_dug_cm) | sampled_max %in% "yes")
sj <- units_all %>%
  dplyr::filter(variable == "d95_extrapolated", source == "schenk_jackson_root_data") %>%
  dplyr::transmute(loc, kept = as.logical(kept), d95_int = num(d95_int), d95_ext = num(value), depth = num(depth_cm),
                   complete = as.logical(complete)) %>%
  dplyr::filter(!is.na(d95_ext), d95_ext > 0) %>%
  dplyr::mutate(chapter = kept & ((!is.na(depth) & depth >= d95_min_dug_cm) | complete %in% TRUE))
fact_2x <- function(d, src, rows_label) {
  r <- d$d95_ext / d$d95_int
  tibble::tibble(source = src, rows = rows_label, units = nrow(d), locations = dplyr::n_distinct(d$loc),
                 with_both = sum(!is.na(r)), ratio_median = stats::median(r, na.rm = TRUE),
                 ratio_max = suppressWarnings(max(r, na.rm = TRUE)),
                 above_2x = sum(r > ext_max_ratio, na.rm = TRUE),
                 locations_above_2x = dplyr::n_distinct(d$loc[which(r > ext_max_ratio)]))
}
pub3 <- dplyr::bind_rows(
  fact_2x(fred, "FRED (F00958 interpolated, F00960 extrapolated)", "every row with an extrapolated D95"),
  fact_2x(fred %>% dplyr::filter(chapter), "FRED (F00958 interpolated, F00960 extrapolated)",
          "rows of the D95 of the chapter (dug >= 100 cm or complete)"),
  fact_2x(sj, "Schenk and Jackson outside FRED (D95, D95_extrapolated)", "every profile"),
  fact_2x(sj %>% dplyr::filter(chapter), "Schenk and Jackson outside FRED (D95, D95_extrapolated)",
          "profiles of the D95 of the chapter (kept, dug >= 100 cm or complete)")
)

publish_table(prof3 %>% dplyr::arrange(dplyr::desc(grepl("^NEON pits", set)), source, unit_id),
              "d95_filter_profiles.csv")
publish_table(summ3, "d95_filter_summary.csv")
publish_table(pub3, "d95_filter_published.csv")

# part 3: test points and blocks by class of distance ---------------------------------

dd <- arrow::read_parquet(f_dist_pts)
cvd <- dd %>%
  dplyr::filter(what == "CV-distances") %>%
  dplyr::transmute(target_var, run = as.integer(run), sample_id = as.character(sample_id), dist_km)
if (anyDuplicated(cvd[, c("target_var", "run", "sample_id")]) > 0) {
  stop("repeated test points in distance_diagnostic_points.parquet")
}
pts4 <- te %>%
  dplyr::select(target_var, run, sample_id, block) %>%
  dplyr::left_join(cvd, by = c("target_var", "run", "sample_id"))
if (anyNA(pts4$dist_km)) stop("test points of the runs without a distance (rerun 06_error_with_distance.R)")
pts4 <- pts4 %>% dplyr::mutate(group = cut(dist_km, dist_breaks, labels = dist_labels, right = FALSE))
per_run4 <- pts4 %>%
  dplyr::group_by(target_var, run, group) %>%
  dplyr::summarise(test_points = dplyr::n(), blocks = dplyr::n_distinct(block), .groups = "drop") %>%
  tidyr::complete(tidyr::nesting(target_var, run), group, fill = list(test_points = 0L, blocks = 0L))
pooled4 <- pts4 %>%
  dplyr::group_by(target_var, group) %>%
  dplyr::summarise(test_points_total = dplyr::n(), locations_total = dplyr::n_distinct(sample_id),
                   blocks_total = dplyr::n_distinct(block), .groups = "drop")
share_map4 <- dd %>%
  dplyr::filter(what == "prediction-to-sample") %>%
  dplyr::mutate(group = cut(dist_km, dist_breaks, labels = dist_labels, right = FALSE)) %>%
  dplyr::count(target_var, group) %>%
  tidyr::complete(target_var, group, fill = list(n = 0L)) %>%
  dplyr::group_by(target_var) %>%
  dplyr::mutate(share_map = 100 * n / sum(n)) %>%
  dplyr::ungroup() %>%
  dplyr::select(-n)
tab4 <- per_run4 %>%
  dplyr::group_by(target_var, group) %>%
  dplyr::summarise(runs = dplyr::n(), runs_with_points = sum(test_points > 0),
                   points_run_median = stats::median(test_points), points_run_p05 = q(test_points, 0.05),
                   points_run_p95 = q(test_points, 0.95), points_run_min = min(test_points),
                   points_run_max = max(test_points),
                   blocks_run_median = stats::median(blocks), blocks_run_p05 = q(blocks, 0.05),
                   blocks_run_p95 = q(blocks, 0.95), blocks_run_min = min(blocks), blocks_run_max = max(blocks),
                   .groups = "drop") %>%
  dplyr::left_join(pooled4, by = c("target_var", "group")) %>%
  dplyr::mutate(dplyr::across(c(test_points_total, locations_total, blocks_total), ~ dplyr::coalesce(.x, 0L))) %>%
  dplyr::group_by(target_var) %>%
  dplyr::mutate(share_test = 100 * test_points_total / sum(test_points_total)) %>%
  dplyr::ungroup() %>%
  dplyr::left_join(share_map4, by = c("target_var", "group")) %>%
  dplyr::mutate(speaks = blocks_total >= min_blocks, group = as.character(group),
                response = abbrev_of(target_var), .before = 1) %>%
  dplyr::arrange(match(target_var, targets), match(group, dist_labels))
publish_table(tab4, "distance_class_counts.csv")

# part 4: importance, selection and the water table -------------------------------------

catalog <- read_csv_pt(file_catalog) %>% dplyr::select(layer, label)
imp27 <- dplyr::bind_rows(lapply(targets, function(t) {
  read_csv_pt(f_imp27(t)) %>%
    dplyr::transmute(target_var = t, predictor, importance) %>%
    dplyr::mutate(share = 100 * pmax(importance, 0) / sum(pmax(importance, 0)),
                  rank = rank(-share, ties.method = "first"))
}))
sel28 <- dplyr::bind_rows(lapply(targets, function(t) {
  s <- read_csv_pt(f_sel28(t))
  dplyr::bind_rows(lapply(names(s), function(k) {
    v <- as.character(s[[k]])
    tibble::tibble(target_var = t, run = as.integer(sub("^run_", "", k)), predictor = v[!is.na(v) & v != ""])
  }))
}))
imp28 <- dplyr::bind_rows(lapply(targets, function(t) {
  read_csv_pt(f_imp28(t)) %>%
    dplyr::transmute(target_var = t, run = as.integer(run), predictor, importance) %>%
    dplyr::group_by(run) %>%
    dplyr::mutate(share_run = 100 * pmax(importance, 0) / sum(pmax(importance, 0)),
                  rank_run = rank(-share_run, ties.method = "first")) %>%
    dplyr::ungroup()
}))
n_runs <- sel28 %>% dplyr::distinct(target_var, run) %>% dplyr::count(target_var, name = "runs")
freq <- sel28 %>% dplyr::count(target_var, predictor, name = "runs_selected")
# median rank and share over the runs, a run without the predictor as 0 (as
# 07_importance_ale.R), for any set of predictors
spread_of <- function(keys) {
  keys %>%
    dplyr::left_join(n_runs, by = "target_var") %>%
    dplyr::left_join(imp28 %>% dplyr::select(target_var, predictor, run, share_run, rank_run),
                     by = c("target_var", "predictor")) %>%
    dplyr::group_by(target_var, predictor, runs) %>%
    dplyr::summarise(runs_in_importance = sum(!is.na(share_run)),
                     rank_runs_median = stats::median(rank_run, na.rm = TRUE),
                     share_runs_median = stats::median(c(share_run[!is.na(share_run)],
                                                         rep(0, runs[1] - sum(!is.na(share_run))))),
                     share_runs_median_when_selected = stats::median(share_run, na.rm = TRUE),
                     .groups = "drop")
}
tab5 <- imp27 %>%
  dplyr::filter(rank <= n_top) %>%
  dplyr::left_join(freq, by = c("target_var", "predictor")) %>%
  dplyr::left_join(spread_of(imp27 %>% dplyr::filter(rank <= n_top) %>% dplyr::select(target_var, predictor)),
                   by = c("target_var", "predictor")) %>%
  dplyr::mutate(runs_selected = dplyr::coalesce(runs_selected, 0L),
                name = predictor_label(predictor, catalog), scorpan = scorpan_of(predictor),
                response = abbrev_of(target_var)) %>%
  dplyr::select(response, target_var, rank, predictor, name, scorpan, importance, share, runs, runs_selected,
                rank_runs_median, share_runs_median, share_runs_median_when_selected) %>%
  dplyr::arrange(match(target_var, targets), rank)
perf27 <- dplyr::bind_rows(lapply(targets, function(t) {
  read_csv_pt(f_perf27(t)) %>%
    dplyr::transmute(target_var = t, locations_final = n, n_after_filters, n_final = n_selected, mtry_final = mtry)
}))
stable5 <- imp27 %>%
  dplyr::left_join(freq, by = c("target_var", "predictor")) %>%
  dplyr::mutate(runs_selected = dplyr::coalesce(runs_selected, 0L)) %>%
  dplyr::group_by(target_var) %>%
  dplyr::summarise(final_predictors_in_importance = dplyr::n(),
                   final_selected_ge_stable = sum(runs_selected >= runs_stable),
                   share_final_importance_ge_stable = sum(share[runs_selected >= runs_stable]), .groups = "drop")
size5 <- sel28 %>%
  dplyr::count(target_var, run, name = "n_selected") %>%
  dplyr::group_by(target_var) %>%
  dplyr::summarise(runs = dplyr::n(), selected_min = min(n_selected), selected_p05 = q(n_selected, 0.05),
                   selected_median = stats::median(n_selected), selected_p95 = q(n_selected, 0.95),
                   selected_max = max(n_selected), .groups = "drop") %>%
  dplyr::left_join(perf27, by = "target_var") %>%
  dplyr::left_join(stable5, by = "target_var") %>%
  dplyr::mutate(response = abbrev_of(target_var), runs_stable = runs_stable, .before = 1) %>%
  dplyr::arrange(match(target_var, targets))
publish_table(tab5, "selection_frequency.csv")
publish_table(size5, "selection_sizes.csv")

filters7 <- dplyr::bind_rows(lapply(targets, function(t) {
  tibble::tibble(target_var = t,
                 removed_nzv = wt_layer %in% as.character(read_csv_pt(f_filt27(t, "nzv"))[[1]]),
                 removed_cor = wt_layer %in% as.character(read_csv_pt(f_filt27(t, "cor"))[[1]]))
}))
tab7 <- tibble::tibble(target_var = targets, predictor = wt_layer) %>%
  dplyr::left_join(imp27 %>% dplyr::select(target_var, predictor, importance, share, rank),
                   by = c("target_var", "predictor")) %>%
  dplyr::left_join(imp27 %>% dplyr::count(target_var, name = "predictors_final"), by = "target_var") %>%
  dplyr::left_join(freq, by = c("target_var", "predictor")) %>%
  dplyr::left_join(spread_of(tibble::tibble(target_var = targets, predictor = wt_layer)),
                   by = c("target_var", "predictor")) %>%
  dplyr::left_join(size5 %>% dplyr::select(target_var, selected_median), by = "target_var") %>%
  dplyr::left_join(filters7, by = "target_var") %>%
  dplyr::mutate(in_final = !is.na(rank), runs_selected = dplyr::coalesce(runs_selected, 0L),
                response = abbrev_of(target_var), .before = 1) %>%
  dplyr::select(response, target_var, predictor, in_final, rank_final = rank, predictors_final,
                share_final = share, importance_final = importance, removed_nzv, removed_cor, runs, runs_selected,
                rank_runs_median, selected_median, share_runs_median, share_runs_median_when_selected)
publish_table(tab7, "water_table_importance.csv")

# part 5: map medians by biome ------------------------------------------------------

f7 <- read_csv_pt(f_fig7)
tab6 <- f7 %>%
  dplyr::transmute(response, target_var, biome_code = as.integer(biome_code),
                   biome = biome_info$biome[match(biome_code, biome_info$biome_code)],
                   biome_short = biome_label_short[biome_code],
                   unit = resp_info$unit[match(target_var, resp_info$target_var)],
                   cells, area_km2 = cells * cell_km2,
                   map_p05 = q05, map_p25 = q25, map_median = q50, map_p75 = q75, map_p95 = q95,
                   share_aoa_pct = 100 * share_aoa, field_median = obs_median, field_n = dplyr::coalesce(obs_n, 0),
                   ratio_map_field = ifelse(dplyr::coalesce(obs_n, 0) >= min_obs & is.finite(q50),
                                            q50 / obs_median, NA_real_)) %>%
  dplyr::arrange(match(target_var, targets), biome_code)
publish_table(tab6, "map_biome_medians.csv")

# results ----------------------------------------------------------------------

message("unseen studies: sites and studies of each property (one study per site):")
print(as.data.frame(inv1), row.names = FALSE)
message("unseen studies: test points per run (median and P5-P95) and unseen ones:")
print(as.data.frame(counts1 %>%
                      dplyr::group_by(response) %>%
                      dplyr::summarise(runs = dplyr::n(), test_median = stats::median(test_points),
                                       unseen_median = stats::median(unseen_points),
                                       unseen_p05 = q(unseen_points, 0.05), unseen_p95 = q(unseen_points, 0.95),
                                       unseen_studies_median = stats::median(unseen_studies), .groups = "drop") %>%
                      dplyr::arrange(match(response, resp_info$abbrev))), row.names = FALSE)
message("unseen studies: median and P5-P95 over the runs (weighted NSE, weighted MAE factor, weighted coverage of ",
        "the 90 % interval):")
print(as.data.frame(summ1 %>%
                      dplyr::transmute(response, set, estimate, runs, n = n_median,
                                       nse_w = sprintf("%.3f (%.3f to %.3f)", nse_w_median, nse_w_p05, nse_w_p95),
                                       mae_factor_w = sprintf("%.2f", mae_factor_w_median),
                                       cov90_w = sprintf("%.1f", cov90_w_median))),
      row.names = FALSE, right = FALSE)
message("unseen studies: paired per run (positive = this study better; last rows: unseen minus all):")
print(as.data.frame(paired1 %>%
                      dplyr::select(response, set, estimate, runs, d_nse_w_median, runs_ours_better_nse_w,
                                    runs_unseen_lower_nse_w) %>%
                      dplyr::mutate(dplyr::across(tidyselect::where(is.double), ~ round(.x, 3)))),
      row.names = FALSE)
message("2 x rule of the D95: kept and discarded profiles (medians; depth cm, D95 m, shares as fractions):")
print(as.data.frame(summ3 %>%
                      dplyr::select(set, group, status, profiles, sites, depth_cm_median, d95_int_m_median,
                                    d95_ext_m_median, below_share_median, frac_deepest_median,
                                    rel_density_deepest_median) %>%
                      dplyr::mutate(dplyr::across(tidyselect::where(is.double), ~ signif(.x, 3)))),
      row.names = FALSE)
message("2 x rule of the D95: FRED and Schenk and Jackson (published D95), extrapolated over interpolated:")
print(as.data.frame(pub3 %>% dplyr::mutate(dplyr::across(tidyselect::where(is.double), ~ round(.x, 3)))),
      row.names = FALSE)
message("classes of distance (per run: median and P5-P95; pooled over the 100 runs):")
print(as.data.frame(tab4 %>%
                      dplyr::transmute(response, group, runs_with_points,
                                       points_run = sprintf("%g (%g-%g)", points_run_median, points_run_p05,
                                                            points_run_p95),
                                       test_points_total, locations_total, blocks_total, speaks,
                                       share_map = round(share_map, 1))),
      row.names = FALSE, right = FALSE)
message("size of the selected sets over the runs, against the final models:")
print(as.data.frame(size5), row.names = FALSE)
message("the ", n_top, " main predictors of each final model and the runs that selected them:")
print(as.data.frame(tab5 %>%
                      dplyr::select(response, rank, predictor, share, runs_selected) %>%
                      dplyr::mutate(dplyr::across(tidyselect::where(is.double), ~ round(.x, 2)))),
      row.names = FALSE)
message("map median by biome (all its land) against the field median (m, m, ratio):")
print(as.data.frame(tab6 %>%
                      dplyr::transmute(response, biome = biome_short, area_mkm2 = round(area_km2 / 1e6, 2),
                                       map_median = signif(map_median, 3), field_median = signif(field_median, 3),
                                       field_n, ratio = round(ratio_map_field, 2))),
      row.names = FALSE)
message("water table depth (", wt_layer, "):")
print(as.data.frame(tab7 %>% dplyr::mutate(dplyr::across(tidyselect::where(is.double), ~ round(.x, 3)))),
      row.names = FALSE)
message("results: ", paths$tables)
message("elapsed: ", format(Sys.time() - t1))
