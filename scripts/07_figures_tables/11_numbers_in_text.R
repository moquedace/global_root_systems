rm(list = ls()); gc()

# Numbers of the text of the article that come from code: each read from
# the table written by its analysis step and printed with a label, beside
# the words of the text, so that the text can be checked against the data
# after any rerun. Nothing is refitted or recomputed beyond a quotient, a
# difference, a sum, a count of rows or the median of a column of those
# tables.
#
# One row per number (or per row of a table when the text summarises
# several, e.g. the nine representations): where (part of the article),
# label (table, row and column), value (as in the table, or the quotient or
# difference the label names) and text (as written in the article). The
# order follows the text: Abstract and Introduction; Results (global
# representations; what the measurements can predict; rooting depth and
# water storage; allocation and forest root carbon; where measurements are
# lacking); Discussion; Methods; Supplementary Notes.
# The forest root carbon of this study is the sum of the cell medians of the
# ratio map (52.0 Pg C, 40.7 to 65.1), with its differences from the other
# estimates by biome, country and region, from
# 06_applications/08_carbon_median_total.R; the lognormal mean (69.5 Pg C)
# is a sensitivity (Supplementary Note 9). The representations recalibrated,
# Fan et al. and Stocker et al. against the deepest root and Ma et al. at
# its 49 sites come from 05_representations/03_benchmark_extensions.R; the
# unseen studies, the 2x rule of the D95, the classes of distance, the
# selection over the runs and the water table depth from
# 03_modeling/08_model_diagnostics.R; the IPCC with the measured biomass
# class and the refit on the complete sites from checks (e) and (f) of
# 09_checks/01_reported_checks.R.
# Not here (no step of this repository writes them): the screening of root
# properties and of the two layers derived from root data (Methods "Field
# measurements", Supplementary Notes 3 and 7, Supplementary Table 6) and the
# land-use sensitivity (Methods "Field measurements", Supplementary Note 11),
# kept out of the public code; the rooting-depth sites that the coordinate
# rule of the ratio would remove (Methods); the coefficient of variation of
# the +-90 % default of Table 4.4 (Supplementary Note 8, a constant of the
# IPCC Monte Carlo); the software versions (Supplementary Note 12).
#
# usage: source() after every analysis step, check and figure script (it
#   reads their tables); runs in seconds
# inputs (paths$tables unless said): fig1_representations.csv,
#   compilation_summary.csv, compilation_fan_fred_overlap.csv,
#   stocker_depth_stage1.csv, stocker_biome_quantiles.csv,
#   stocker_depth_points.csv, n8_bgb_global.csv, n8_bgb_by_biome.csv,
#   n8_biome_table_bgb.csv, n8_tropics_by_continent.csv,
#   n8_ratio_locations_by_continent.csv, n8_residual_variogram_fit.csv,
#   n8_ipcc_table44.csv, n8_bgb_interval_median.csv,
#   carbon_median_regional_summary.csv, carbon_median_regional_by_region.csv,
#   carbon_median_named_regions.csv, carbon_median_totals.csv,
#   benchmark_points.csv, biome_baseline_summary.csv,
#   biome_baseline_levels.csv, spatial_null_summary.csv,
#   representations_recalibrated_summary.csv,
#   representations_table_wins.csv, representations_deepest_root_summary.csv,
#   ma2021_outside_training_intervals.csv, ma2021_outside_training_counts.csv,
#   ma2021_outside_training_sites.csv, ipcc_points_summary.csv,
#   ipcc_points_by_biome.csv, ipcc_points_tropical_above.csv,
#   ipcc_points_boreal_tail.csv, ratio_inventory_summary.csv,
#   ipcc_points_measured_class.csv, ipcc_measured_class_summary.csv,
#   unseen_studies_summary.csv, unseen_studies_paired.csv,
#   unseen_studies_locations.csv, d95_filter_summary.csv,
#   d95_filter_published.csv, distance_class_counts.csv,
#   selection_sizes.csv, selection_frequency.csv,
#   water_table_importance.csv, depth_complete_summary.csv,
#   depth_complete_paired.csv, depth_complete_counts.csv,
#   complete_refit_summary.csv, mae_natural_units.csv,
#   water_barrier_sensitivity.csv, error_by_distance.csv,
#   land_far_from_data.csv, ratio_residual_drivers.csv,
#   ratio_locations_by_biome.csv, agb_far_from_ratio_data.csv, fig6_gaps.csv,
#   distance_diagnostic.csv, interval_score_summary.csv,
#   table_s_covariates.csv, table_s_performance_long.csv;
#   paths$figures/fig07_biome_contrasts.csv;
#   paths$outputs/aoa_maps/aoa_summary.csv; paths$outputs/test4/
#   robust_external.csv and paths$outputs/d95_truncation/summary.csv
#   (09_checks/01_reported_checks.R); paths$outputs/spatial_models_final/
#   qrf/<target_var>/performance/csv/<target_var>_performance.csv;
#   paths$stack/catalog.csv and catalog_added.csv
# outputs: paths$tables/manuscript_numbers.csv (where, label, value, text)
# supports: the numbers of the Abstract, main text, Methods and
#   Supplementary Information

library(dplyr)
library(tidyr)
library(readr)
library(tibble)

source(file.path(getOption("root_systems.root", "."), "scripts/00_config.R"))
source(file.path(project_root, "scripts/functions/roots_figure.R"))

options(scipen = 999)

# helpers --------------------------------------------------------------------

targets <- resp_info$target_var
tb <- function(name) read_csv_pt(stop_if_missing(file.path(paths$tables, name)))
rd <- function(...) read_csv_pt(stop_if_missing(file.path(...)))

# the single value of .col in the row of .d where every condition (column =
# value) holds; stops when the conditions do not select exactly one row
pick <- function(.d, .col, ...) {
  cond <- list(...)
  keep <- rep(TRUE, nrow(.d))
  for (k in names(cond)) {
    if (!k %in% names(.d)) stop("no column ", k)
    keep <- keep & as.character(.d[[k]]) %in% as.character(cond[[k]])
  }
  if (sum(keep) != 1) {
    stop(sum(keep), " rows (1 expected) for ", paste(names(cond), unlist(cond), sep = " == ", collapse = ", "))
  }
  if (!.col %in% names(.d)) stop("no column ", .col)
  .d[[.col]][keep]
}
# as pick, with the rows first limited to those whose column col matches the
# regular expression re (region names that hold a code or a long label)
pick_re <- function(.d, .col, col, re, ...) {
  if (!col %in% names(.d)) stop("no column ", col)
  pick(.d[grepl(re, as.character(.d[[col]])), , drop = FALSE], .col, ...)
}

items <- list()
add <- function(where, label, value, text = "") {
  items[[length(items) + 1]] <<- tibble::tibble(where = where, label = label, value = as.numeric(value),
                                                 text = text)
  invisible(value)
}
# one item per row of d: the label from the columns in by, the value of col
add_rows <- function(where, d, by, col, text = "", f = identity) {
  if (nrow(d) == 0) stop(where, ": no rows for ", col)
  lab <- do.call(paste, c(lapply(by, function(b) as.character(d[[b]])), sep = " | "))
  for (i in seq_len(nrow(d))) add(where, paste0(lab[i], ": ", col), f(d[[col]][i]), text)
}
# the sites of each source in the column sources of compilation_summary.csv
# ("name n; name n"), as a named vector
src_counts <- function(s) {
  parts <- trimws(strsplit(s, ";", fixed = TRUE)[[1]])
  stats::setNames(as.numeric(sub("^.* ([0-9]+)$", "\\1", parts)), sub("^(.*) [0-9]+$", "\\1", parts))
}
pct_change <- function(x) 100 * (x - 1)

# tables ---------------------------------------------------------------------

fig1 <- tb("fig1_representations.csv")
fig1_rep <- fig1 %>% dplyr::filter(!estimate %in% c("ours", "biome_median", "biome_mean"))
comp <- tb("compilation_summary.csv")
fan_fred <- tb("compilation_fan_fred_overlap.csv")
aoa <- rd(paths$outputs, "aoa_maps", "aoa_summary.csv")
s1 <- tb("stocker_depth_stage1.csv")
s1max <- s1 %>% dplyr::filter(value == "max", set == "complete")
s1med <- s1 %>% dplyr::filter(value == "median", set == "complete")
sbq <- tb("stocker_biome_quantiles.csv")
q90 <- sbq %>% dplyr::filter(statistic == "ratio_p90")
sdp <- tb("stocker_depth_points.csv")
glob <- tb("n8_bgb_global.csv")
bio <- tb("n8_bgb_by_biome.csv")
btab <- tb("n8_biome_table_bgb.csv")
trop <- tb("n8_tropics_by_continent.csv")
rloc <- tb("n8_ratio_locations_by_continent.csv")
rl_all <- rloc %>% dplyr::filter(set == "all locations")
bp <- tb("benchmark_points.csv") %>% dplyr::filter(target_var == "rooting_depth")
bbs <- tb("biome_baseline_summary.csv")
nulls <- tb("spatial_null_summary.csv")
ebd <- tb("error_by_distance.csv")
far <- tb("land_far_from_data.csv")
ipcc_sum <- tb("ipcc_points_summary.csv")
ipcc_bio <- tb("ipcc_points_by_biome.csv")
ipcc_above <- tb("ipcc_points_tropical_above.csv")
boreal_tail <- tb("ipcc_points_boreal_tail.csv")
inv <- tb("ratio_inventory_summary.csv")
agb_far <- tb("agb_far_from_ratio_data.csv")
gaps <- tb("fig6_gaps.csv")
bc <- rd(paths$figures, "fig07_biome_contrasts.csv")
dcs <- tb("depth_complete_summary.csv")
dcp <- tb("depth_complete_paired.csv")
dcc <- tb("depth_complete_counts.csv") %>% dplyr::filter(grepl("^locations of the depth", what))
wbs <- tb("water_barrier_sensitivity.csv")
cov_tab <- tb("table_s_covariates.csv")
# round 1 of the co-authors (2026-12-01): the forest root carbon by the sum
# of the cell medians (the interval with the error growing with the distance
# to the data, as published)
iv_med <- tb("n8_bgb_interval_median.csv") %>% dplyr::filter(grepl("distance", error_model))
c_sum <- tb("carbon_median_regional_summary.csv")
c_reg <- tb("carbon_median_regional_by_region.csv")
c_named <- tb("carbon_median_named_regions.csv")
c_tot <- tb("carbon_median_totals.csv")
# the representations (Supplementary Table 9 and Note 13)
recal <- tb("representations_recalibrated_summary.csv")
wins <- tb("representations_table_wins.csv")
deep <- tb("representations_deepest_root_summary.csv")
ma_iv <- tb("ma2021_outside_training_intervals.csv")
ma_cnt <- tb("ma2021_outside_training_counts.csv")
ma_sites <- tb("ma2021_outside_training_sites.csv")
# the models (unseen studies, D95 filter, distance classes, selection)
us_sum <- tb("unseen_studies_summary.csv")
us_pair <- tb("unseen_studies_paired.csv")
us_loc <- tb("unseen_studies_locations.csv")
d95f <- tb("d95_filter_summary.csv")
d95p <- tb("d95_filter_published.csv")
dist_cls <- tb("distance_class_counts.csv")
sel_sizes <- tb("selection_sizes.csv")
sel_freq <- tb("selection_frequency.csv")
wt_imp <- tb("water_table_importance.csv")
# checks (e) and (f)
mc_pts <- tb("ipcc_points_measured_class.csv")
mc_sum <- tb("ipcc_measured_class_summary.csv")
refit <- tb("complete_refit_summary.csv")

# value of the interval table: estimator (median, mean), area (globe, inside
# the AOA, ...), covariance fit (main or declustered)
ivp <- function(col, est, area, ver = "main (equal weights)") {
  pick(iv_med, col, estimator = est, version = ver, area = area)
}
# regional summary (estimator x comparison x grouping) and global difference
# with both uncertainties
cs <- function(col, est, cmp, grp) pick(c_sum, col, estimator = est, comparison = cmp, grouping = grp)
gd <- function(col, est, cmp) pick(c_tot, col, section = "global difference", estimator = est, comparison = cmp)
# a WWF biome against the expanded IPCC (region "<code> <name>")
cb <- function(col, est, code) {
  pick_re(c_reg %>% dplyr::filter(estimator == est, comparison == "expanded", grouping == "biome"), col, "region",
          paste0("^", code, " "))
}
# a named region (countries, Fig. 5d) against the expanded IPCC
cn <- function(col, re, est = "median") pick_re(c_named, col, "region", re, estimator = est, comparison = "expanded")
# a representation in one block of test points and one version (raw, level,
# linear)
rc <- function(col, rep, block, est = "raw") pick(recal, col, representation = rep, block = block, estimate = est)
# this study and the alternatives on all or on the unseen test points
us <- function(col, t, s, e = "ours") pick(us_sum, col, target_var = t, set = s, estimate = e)

# abstract and introduction -----------------------------------------------------

w <- "Abstract; Introduction"
add(w, "fig1_representations: representations compared (distinct estimates)", dplyr::n_distinct(fig1_rep$estimate),
    "nine")
for (t in targets) {
  add(w, paste("compilation_summary:", t, "sites in the models"), pick(comp, "sites_models", target_var = t),
      "1,843; 202; 701")
}
add_rows(w, fig1_rep, c("block", "estimate"), "nse_w_median",
         "eight no better than the mean; the ninth lost its advantage away from its training sites")
add(w, "representations_table_wins: representations the biome table beat in most runs",
    sum(wins$runs_table_median_better > wins$runs / 2), "a table of field medians by biome outperformed them all")
add(w, "unseen_studies_paired: rooting depth, unseen studies, runs this study better than the biome table",
    pick(us_pair, "runs_ours_better_nse_w", target_var = "rooting_depth", set = "unseen", estimate = "biome_median"),
    "better than this table, even in unseen studies")
for (b in c("Tropical moist broadleaf", "Tropical grassland")) {
  add(w, paste("stocker_depth_stage1: water balance / deepest root,", b),
      pick(s1max, "estimate", statistic = paste0("zobs:", b)), "3.3 to 5.5 times")
}
add(w, "stocker_biome_quantiles: biomes where the water balance matches the deep tail (P90)",
    sum(q90$reading == "matches the deep tail", na.rm = TRUE), "close to the deepest-rooted plants of most biomes")
add(w, "stocker_biome_quantiles: biomes compared (P90)", nrow(q90), "")
add(w, "n8_bgb_interval_median: forest root carbon, this study, sum of the cell medians (Pg C)",
    ivp("total_pgc", "median", "globe"), "52 Pg C")
add(w, "carbon_median_regional_summary: median, expanded IPCC, global, difference (% of the IPCC)",
    cs("diff_pct_of_other", "median", "expanded", "global"), "a quarter less than the IPCC default values")
for (s in c("forest", "tropical_moist_forest")) {
  add(w, paste("ratio_inventory_summary: expanded,", s, "IPCC, stock bias (median)"),
      pick(inv, "stock_bias_median", set = "expanded", subset = s, estimate = "ipcc_expanded"),
      "overestimated measured root biomass, most of all in tropical moist forests")
}

# results: global representations ---------------------------------------------------

w <- "Results, global representations"
add(w, "fig1_representations: representations with weighted NSE below 0 at P95", sum(fig1_rep$nse_w_p95 < 0),
    "five, even at the 95th percentile")
add_rows(w, fig1_rep, c("block", "estimate"), "nse_w_p95", "")
add(w, "fig1_representations: fan, weighted NSE (median)", pick(fig1, "nse_w_median", estimate = "fan"),
    "the worst, Fan et al.")
for (s in c("fig4_stocker", "complete_fan")) {
  for (k in c("runs", "nse_w_median", "runs_nse_w_above_0")) {
    add(w, paste("representations_deepest_root_summary:", s, "against the deepest root,", k),
        pick(deep, k, set = s, target = "deepest"),
        "against the deepest root at complete sites both still erred more than the mean in every run")
  }
}
# Ma et al. 2021: sites at which the map could be evaluated, in and outside
# its training data
ma_n <- function(s) pick(ma_iv, "n_sites", set = s, estimate = "ma2021", statistic = "spearman")
add(w, "ma2021_outside_training_intervals: ratio sites with a value of the Ma et al. map",
    ma_n("all_with_ma_value"), "nine in ten (453 of 502)")
add(w, "ma2021_outside_training_intervals: of them, in the training data of Ma et al.",
    ma_n("inside_ma_training"), "nine in ten (453 of 502)")
add(w, "ma2021_outside_training_intervals: outside its training data", ma_n("outside_ma_training"),
    "the remaining 49 sites")
for (k in c("runs", "nse_w_median", "nse_w_median_biome_median", "nse_w_median_ours")) {
  add(w, paste("representations_recalibrated_summary: Ma et al., outside its training data, as published,", k),
      rc(k, "ma2021", "rs_ma2021_outside"), "lost its advantage over the biome table and our map")
}
for (b in c("rs_ma2021", "rs_ma2021_outside")) {
  add(w, paste("representations_recalibrated_summary:", b, "Spearman, as published (median)"),
      rc("spearman_median", "ma2021", b), "its rank correlation dropped from 0.70 to 0.24")
}
# runs in which the biome table (medians) beat each representation, at the
# same test points
add_rows(w, wins, c("block", "representation"), "runs_table_median_better",
         "the table beat each of the eight in most runs, five in all runs, and Ma et al. outside its training data")
add(w, "representations_table_wins: representations the biome table beat in every run",
    sum(wins$runs_table_median_better == wins$runs), "five of them in all runs")
add(w, "fig1_representations: lusk, bias factor (median)", pick(fig1, "bias_median", estimate = "lusk"),
    "less than half the measured depth")
add(w, "fig1_representations: han, bias (% above)", pct_change(pick(fig1, "bias_median", estimate = "han")),
    "about 70% deeper")
add(w, "fig1_representations: spawn, bias (% above)", pct_change(pick(fig1, "bias_median", estimate = "spawn")),
    "overestimated the measured ratio by two-thirds")
add_rows(w, fig1 %>% dplyr::filter(estimate == "ipcc"), "block", "bias_median", "matched the mean of the forests")
add_rows(w, fig1 %>% dplyr::filter(estimate == "ipcc"), "block", "nse_w_median", "but missed the ratio of each site")
# level and pattern (Supplementary Table 9)
for (k in c("nse_w_median", "nse_w_median_ours", "runs_above_ours")) {
  add(w, paste("representations_recalibrated_summary: Han et al., level corrected,", k),
      rc(k, "han", "rdmax_common", "level"), "with its level corrected, it matched our rooting-depth map")
}
for (p in c("stocker", "fan")) {
  for (k in c("nse_w_median", "nse_w_median_biome_median", "runs_above_table_median")) {
    add(w, paste("representations_recalibrated_summary:", p, "linear correction,", k),
        rc(k, p, if (p == "fan") "rdmax_fan" else "rdmax_common", "linear"),
        "the hydrological depths, even after a linear correction, stayed below the table")
  }
}
add(w, "representations_recalibrated_summary: huang, Spearman, as published (median)",
    rc("spearman_median", "huang", "rs_common"), "the ratio of Huang et al. does not rank sites at all")
for (k in c("nse_w_median", "nse_w_median_biome_median")) {
  add(w, paste("representations_recalibrated_summary: huang, linear correction,", k),
      rc(k, "huang", "rs_common", "linear"), "stayed below the table")
}
add_rows(w, fig1 %>% dplyr::filter(estimate %in% c("ours", "biome_median")), c("block", "estimate"), "nse_w_median",
         "only our models and the table above zero; the models beat the table for depth and D95")
add(w, "depth_complete_paired: complete sites, Fig. 1 set, runs ours better than the biome table",
    pick(dcp, "runs_ours_better_nse_w", version = "complete", set = "fig1_common", estimate = "biome_median"),
    "96 of 100 runs")

# results: what the measurements can predict -----------------------------------------

w <- "Results, what the measurements can predict"
q50 <- function(t, b) pick(bc, "q50", target_var = t, biome_code = b)
add(w, "fig07_biome_contrasts: depth, tropical grassland / boreal (map medians)",
    q50("rooting_depth", 7) / q50("rooting_depth", 6), "more than four times as deep as in boreal forests")
add(w, "fig07_biome_contrasts: depth, tropical dry broadleaf / boreal (map medians)",
    q50("rooting_depth", 2) / q50("rooting_depth", 6), "more than four times as deep as in boreal forests")
# D95 shallowest in boreal forests (6) and tundra (11), in the map and in
# the field medians
d95_b <- bc %>%
  dplyr::filter(target_var == "d95_extrapolated") %>%
  dplyr::mutate(rank_map = rank(q50))
for (b in c(6, 11)) {
  for (k in c("q50", "obs_median", "rank_map")) {
    add(w, paste("fig07_biome_contrasts: D95, biome", b, k, "(rank_map: 1 = shallowest map median)"),
        pick(d95_b, k, biome_code = b), "D95 shallowest in boreal forests and tundra")
  }
}
add(w, "fig07_biome_contrasts: ratio, tundra / tropical moist broadleaf (map medians)",
    q50("root_shoot_ratio", 11) / q50("root_shoot_ratio", 1), "more than four times")
# importance by SCORPAN group (Table S3, Extended Data Fig. 7)
share_cols <- grep("share of importance", names(cov_tab), value = TRUE, fixed = TRUE)
if (length(share_cols) != 3) stop("table_s_covariates.csv without the three share columns")
for (sc in share_cols) {
  add(w, paste0("table_s_covariates: climate group, ", sc),
      sum(cov_tab[[sc]][cov_tab[["SCORPAN group"]] == "Climate"], na.rm = TRUE),
      "climate half of the importance (rooting depth) and two-thirds (D95)")
  top <- which.max(cov_tab[[sc]])
  add(w, paste0("table_s_covariates: largest share, ", sc, ", ", cov_tab[["Layer"]][top]), cov_tab[[sc]][top],
      "temperature led the predictors of both depth models")
}
add(w, "biome_baseline_summary: RDmax, weighted NSE, ours (median)",
    pick(bbs, "ours_median", response = "RDmax", set = "all", baseline = "biome_median", metric = "nse_w"),
    "a median NSE of 0.20")
for (r in c("RDmax", "D95", "R:S")) {
  for (b in c("biome_median", "biome_mean")) {
    add(w, paste("biome_baseline_summary:", r, b, "runs ours better (weighted NSE)"),
        pick(bbs, "runs_ours_better", response = r, set = "all", baseline = b, metric = "nse_w"),
        c(RDmax = "all 100 runs", D95 = "four of every five runs", "R:S" = "tied")[[r]])
  }
  add(w, paste("biome_baseline_summary:", r, "weighted NSE, ours / biome table (medians)"),
      pick(bbs, "ours_median", response = r, set = "all", baseline = "biome_median", metric = "nse_w") /
        pick(bbs, "table_median", response = r, set = "all", baseline = "biome_median", metric = "nse_w"),
      if (r == "RDmax") "about three times that of either" else "")
  add(w, paste("spatial_null_summary:", r, "runs ours better than the coordinates model (weighted NSE)"),
      pick(nulls, "runs_ours_better", response = r, metric = "nse_w"),
      c(RDmax = "all 100 runs", D95 = "just over half", "R:S" = "tied")[[r]])
  add(w, paste("spatial_null_summary:", r, "weighted NSE, ours / coordinates model (medians)"),
      pick(nulls, "ours_median", response = r, metric = "nse_w") / pick(nulls, "null_median", response = r,
                                                                        metric = "nse_w"),
      if (r == "RDmax") "about three times that of either" else "")
}
# unseen studies (Supplementary Note 3)
add(w, "unseen_studies_summary: rooting depth, this study, weighted NSE, unseen / all (medians, %)",
    100 * us("nse_w_median", "rooting_depth", "unseen") / us("nse_w_median", "rooting_depth", "all"),
    "kept 71% of its NSE")
add(w, "unseen_studies_paired: rooting depth, unseen, runs ours better than the biome table",
    pick(us_pair, "runs_ours_better_nse_w", target_var = "rooting_depth", set = "unseen", estimate = "biome_median"),
    "still outperformed the biome table in 88 runs")
add(w, "unseen_studies_summary: rooting depth, unseen, coordinates-only model, weighted NSE (median)",
    us("nse_w_median", "rooting_depth", "unseen", "coordinates"), "the coordinates-only model fell below zero")
ebd_rd <- ebd %>% dplyr::filter(response == "RDmax")
add_rows(w, ebd_rd, "group", "mae_w", "error changed little up to 1,600 km")
add_rows(w, ebd_rd, "group", "cov90_w", "coverage changed little up to 1,600 km")
add(w, "error_by_distance: RDmax, weighted MAE map-weighted / test points",
    pick(ebd, "mae_w", response = "RDmax", group = "map-weighted") / pick(ebd, "mae_w", response = "RDmax",
                                                                          group = "All"),
    "expected error only 5% above")
ext <- rd(paths$outputs, "test4", "robust_external.csv")
for (k in c("n", "studies", "wnse")) {
  add(w, paste("robust_external: Mailloux, references not in FRED,", k),
      pick(ext, k, test = "Mailloux, references not in FRED"), "186 sites from 106 studies; weighted NSE 0.28")
}
add(w, "biome_baseline_summary: R:S, runs with a better interval score than the biome table (weighted)",
    pick(bbs, "runs_ours_better", response = "R:S", set = "all", baseline = "biome_median", metric = "is90_w"),
    "86 of the 100 runs")
drivers <- tb("ratio_residual_drivers.csv")
for (l in c("agb_meas", "agb_spawn", "canopy_height")) {
  for (k in c("rho", "p05", "p95", "signal")) {
    add(w, paste("ratio_residual_drivers: all,", l, k), pick(drivers, k, group = "all", layer = l),
        "errors do not follow mapped AGB or canopy height; Spearman -0.26 with measured AGB")
  }
}
add(w, "error_by_distance: R:S, weighted MAE >= 1600 / < 50 km",
    pick(ebd, "mae_w", response = "R:S", group = ">= 1600") / pick(ebd, "mae_w", response = "R:S", group = "< 50"),
    "more than four times the error near the measurements")
add(w, "error_by_distance: R:S, weighted coverage of the 90% interval beyond 1,600 km",
    pick(ebd, "cov90_w", response = "R:S", group = ">= 1600"), "covered three-fifths of the observations")
add(w, "land_far_from_data: R:S, land more than 400 km from a site (%)",
    pick(far, "land_gt400_pct", response = "R:S"), "almost three-quarters of the mapped area")
for (g in c("All", "map-weighted")) {
  add(w, paste("error_by_distance: R:S, error factor exp(weighted MAE),", g),
      exp(pick(ebd, "mae_w", response = "R:S", group = g)), "a factor of 1.4 at the test points to 2.2")
}
add_rows(w, aoa, "target_var", "share_aoa", "nine-tenths (rooting depth, D95); half (ratio)", f = function(x) 100 * x)

# results: rooting depth and water storage --------------------------------------------

w <- "Results, rooting depth and water storage"
add(w, "stocker_depth_stage1: water balance / deepest root, all complete sites, exp(-median ln ratio)",
    exp(-pick(s1max, "estimate", statistic = "median_ratio")), "typically twice the deepest measured root")
add_rows(w, s1max %>% dplyr::filter(grepl("^zobs:", statistic)), "statistic", "estimate",
         paste0("more than three (tropical moist) and five (savannas) times; above in temperate forests, close in ",
                "Mediterranean and temperate grasslands, below in boreal forests"))
add_rows(w, s1max %>% dplyr::filter(grepl("^zobs:", statistic)), "statistic", "p05", "")
add_rows(w, s1max %>% dplyr::filter(grepl("^zobs:", statistic)), "statistic", "p95", "")
for (k in c("kappa_2m", "agree_2m_pct", "agree_2m_chance_pct")) {
  add(w, paste("stocker_depth_stage1:", k), pick(s1max, "estimate", statistic = k), "little better than chance")
}
add(w, "stocker_biome_quantiles: biomes where the water balance matches the deep tail (P90)",
    sum(q90$reading == "matches the deep tail", na.rm = TRUE), "five of the eight biomes")
for (b in c("Tropical grassland", "Temperate broadleaf", "Temperate conifer")) {
  add(w, paste("stocker_biome_quantiles: ratio_p90,", b), pick(q90, "estimate", biome = b),
      "about fourfold (savannas); about twofold (temperate forests)")
}
add_rows(w, sbq %>% dplyr::filter(statistic == "slope_plants_within_biomes"), "statistic", "estimate",
         "no change with the number of plants")
add_rows(w, s1 %>% dplyr::filter(value == "max", grepl("^bio15: same sign", statistic)), "statistic", "estimate",
         "no link to seasonality within biome groups")
add_rows(w, s1max %>% dplyr::filter(grepl("^rho_bio12\\|group:", statistic)), "statistic", "estimate",
         "the correlation with annual precipitation changed sign between groups")

# results: allocation and forest root carbon ----------------------------------------

w <- "Results, allocation and forest root carbon"
add(w, "ipcc_points_by_biome: forest sites of biome 1 in tropical zones",
    pick(ipcc_bio, "locations", row = "Tropical moist broadleaf, tropical zones"), "the 25 forest sites")
add(w, "ipcc_points_tropical_above: tropical zones, all, expanded IPCC above the field (%, ratio of medians)",
    pick(ipcc_above, "ratio_of_medians_pct_above", set = "tropical zones, all"), "about 40% above the field median")
add(w, "ipcc_points_by_biome: forest sites of biome 1 in the subtropical humid zone",
    pick(ipcc_bio, "locations", row = "Tropical moist broadleaf, subtropical humid zone"), "the 39")
add(w, "ipcc_points_by_biome: subtropical humid zone, expanded IPCC median / field median",
    pick(ipcc_bio, "expanded_median", row = "Tropical moist broadleaf, subtropical humid zone") /
      pick(ipcc_bio, "field_median", row = "Tropical moist broadleaf, subtropical humid zone"),
    "matched the 39 in subtropical southern China")
add(w, "ipcc_points_summary: tropical moist broadleaf, expanded IPCC bias (% above)",
    pct_change(pick(ipcc_sum, "ipcc_median", version = "expanded", subset = "tropical moist broadleaf",
                    estimate = "ours", metric = "bias_factor")), "overestimated the ratio by 26%")
for (e in c("ours", "biome_median")) {
  add(w, paste("ipcc_points_summary: tropical moist broadleaf,", e, "bias (% above)"),
      pct_change(pick(ipcc_sum, "x_median", version = "expanded", subset = "tropical moist broadleaf", estimate = e,
                      metric = "bias_factor")), "three times the bias of the biome table and our map")
}
# root biomass at the forest test stands (Fig. 5e)
for (s in c("forest", "tropical_moist_forest")) {
  for (e in c("ipcc_expanded", "ours_median", "ours_mean")) {
    add(w, paste("ratio_inventory_summary: expanded,", s, e, "stock bias (median)"),
        pick(inv, "stock_bias_median", set = "expanded", subset = s, estimate = e),
        "IPCC 17% and 30% above; our median within 1% and 7%; the lognormal mean erred as much as the IPCC")
  }
  add(w, paste("ipcc_measured_class_summary: expanded, measured class,", s, "IPCC stock bias (median)"),
      pick(mc_sum, "stock_bias_median", version = "expanded", domain = "measured class", subset = s,
           estimate = "ipcc_expanded_measured"),
      "the excess remained with the biomass class of each stand")
}
# forest root carbon by the sum of the cell medians (Fig. 5a)
for (k in c("total_pgc", "p05_pgc", "p95_pgc")) {
  add(w, paste("n8_bgb_interval_median: median, globe, main,", k), ivp(k, "median", "globe"),
      "52 Pg C (41 to 65 Pg C)")
}
add(w, "carbon_median_totals: belowground fraction BGB / (AGB + BGB), median (%)",
    pick(c_tot, "value", section = "belowground fraction", estimator = "median"), "18% of total forest biomass")
add(w, "carbon_median_regional_summary: median, expanded, global, IPCC (Pg C)",
    cs("other_pgc", "median", "expanded", "global"), "the 71 Pg C of the expanded default values")
add(w, "carbon_median_regional_summary: median, expanded, global, difference (% of the IPCC)",
    cs("diff_pct_of_other", "median", "expanded", "global"), "a quarter less")
for (k in c("value", "p05", "p95")) {
  add(w, paste("carbon_median_totals: global difference, median - expanded IPCC, both uncertainties,", k),
      gd(k, "median", "expanded"), "a difference that holds once the uncertainties of both are combined")
}
for (k in c("diff_pct_of_other", "agb_dom_share_pct")) {
  add(w, paste("carbon_median_regional_summary: median, strict IPCC (its domain), global,", k),
      cs(k, "median", "strict", "global"), "a quarter lower on the 81% of biomass that the strict version covers")
}
add(w, "carbon_median_regional_summary: median, Spawn, global, difference (% of Spawn)",
    cs("diff_pct_of_other", "median", "spawn", "global"), "31% below that of Spawn et al.")
for (k in c("value", "p05", "p95")) {
  add(w, paste("carbon_median_totals: global difference, median - Huang (its cells), both uncertainties,", k),
      gd(k, "median", "huang"), "cannot be distinguished from that of Huang et al.")
}
add(w, "n8_bgb_interval_median: median, inside the AOA / globe (%)",
    100 * ivp("total_pgc", "median", "inside the AOA") / ivp("total_pgc", "median", "globe"),
    "79% of it lies within the area of applicability")
# by biome against the expanded IPCC (Fig. 5c)
d_glob <- cs("diff_pgc", "median", "expanded", "global")
add(w, "carbon_median_regional_summary: median - expanded IPCC, global (Pg C)", d_glob, "the 19 Pg C")
add(w, "carbon_median_regional_by_region: median - expanded IPCC, biome 1 (Pg C)", cb("diff_pgc", "median", 1),
    "12 of the 19 Pg C in tropical moist forests")
add(w, "carbon_median_regional_by_region: median - expanded IPCC, biome 7 (Pg C)", cb("diff_pgc", "median", 7),
    "tropical savannas, another 3 Pg C")
add(w, "carbon_median_regional_by_region: biomes 1 and 7 / global difference (%)",
    100 * (cb("diff_pgc", "median", 1) + cb("diff_pgc", "median", 7)) / d_glob, "four-fifths of the difference")
add(w, "carbon_median_regional_by_region: boreal (biome 6), median - expanded IPCC (% of the IPCC)",
    100 * cb("diff_pgc", "median", 6) / cb("other_pgc", "median", 6), "boreal forests differ by less than one-tenth")
for (k in c("regions_beyond_both", "agb_beyond_both_pct", "sum_abs_diff_pgc", "cancelled_pgc")) {
  add(w, paste("carbon_median_regional_summary: median, expanded, biome,", k), cs(k, "median", "expanded", "biome"),
      "seven biomes with almost two-thirds of the forest AGB; almost none cancels out between regions")
}
# the African tropical rainforest zone, biome 1 (Fig. 5d)
af <- "^Africa, Tropical Rainforest zone, biome 1"
for (k in c("ours_pgc", "other_pgc", "diff_pgc")) {
  add(w, paste("carbon_median_named_regions: African tropical rainforest zone, biome 1, median, expanded,", k),
      cn(k, af), "")
}
add(w, "carbon_median_named_regions: African tropical rainforest zone, expanded IPCC / ours (median)",
    cn("other_pgc", af) / cn("ours_pgc", af), "the default values give three times our root carbon")
add(w, "carbon_median_named_regions: African zone difference / difference of biome 1 (%)",
    100 * cn("diff_pgc", af) / cb("diff_pgc", "median", 1),
    "a difference of 7 Pg C, more than half of that of all tropical moist forests")
add(w, "n8_ratio_locations_by_continent: ratio sites in Africa", sum(rl_all$locations[rl_all$continent == "Africa"]),
    "Africa holds 3 of the 701 ratio sites")
add(w, "n8_ratio_locations_by_continent: ratio sites", sum(rl_all$locations), "701")
add(w, "agb_far_from_ratio_data: Africa, median distance of the AGB to a ratio site (km)",
    pick(agb_far, "median_dist_km_agb", group_type = "continent", group = "Africa"), "exceeds 2,000 km")
add(w, "n8_tropics_by_continent: Africa (biome 1), AGB inside the ratio AOA (%)",
    100 * pick(trop, "agb_pgc", grouping = "continent", group = "Africa", aoa = "inside") /
      pick(trop, "agb_pgc", grouping = "continent", group = "Africa", aoa = "all"), "nine-tenths within the AOA")

# results: where measurements are lacking ------------------------------------------

w <- "Results, where measurements are lacking"
add_rows(w, gaps %>% dplyr::filter(item == "share in the tropics"), "group", "value_pct",
         "over one-third of the area; one-fifth, one-quarter and under one-tenth of the sites")
for (r in c("R:S", "RDmax")) {
  add(w, paste("land_far_from_data:", r, "land more than 1,600 km from a site (%)"),
      pick(far, "land_gt1600_pct", response = r), "one-third (ratio); almost none (rooting depth)")
}
add(w, "agb_far_from_ratio_data: globe, forest AGB more than 400 km from a ratio site (%)",
    pick(agb_far, "agb_gt400_pct", group_type = "globe"), "almost three-quarters")
for (g in c("Africa", "Oceania", "Europe")) {
  add(w, paste("agb_far_from_ratio_data:", g, "AGB more than 400 km (%)"),
      pick(agb_far, "agb_gt400_pct", group_type = "continent", group = g),
      if (g == "Europe") "Europe and Siberia the best covered" else "practically all in Africa and Oceania")
}
add(w, "agb_far_from_ratio_data: Siberia, AGB more than 400 km (%)", pick(agb_far, "agb_gt400_pct", group_type = "region"),
    "Europe and Siberia the best covered")
add_rows(w, gaps %>% dplyr::filter(item == "depth sites with one plant record", grepl("^All with the pit flag", group)),
         "group", "value_pct", "two-thirds of sites have a single measured plant")

# discussion ---------------------------------------------------------------------

w <- "Discussion"
add(w, "representations_recalibrated_summary: Ma et al., 1 - Spearman outside / all its points (%)",
    100 * (1 - rc("spearman_median", "ma2021", "rs_ma2021_outside") / rc("spearman_median", "ma2021", "rs_ma2021")),
    "lost two-thirds of its ability to rank sites")
add(w, "stocker_depth_stage1: median of the plants, water balance / observed, boreal",
    pick(s1med, "estimate", statistic = "zobs:Boreal forest"), "even the typical plant roots deeper than inferred")
add(w, "stocker_depth_stage1: median of the plants, observed / water balance, tropical moist broadleaf",
    1 / pick(s1med, "estimate", statistic = "zobs:Tropical moist broadleaf"), "about a quarter of the depth")
for (e in c("median", "IPCC expanded")) {
  add(w, paste("carbon_median_totals: belowground fraction BGB / (AGB + BGB),", e, "(%)"),
      pick(c_tot, "value", section = "belowground fraction", estimator = e),
      "18% of forest biomass in roots; the 23% of the default values")
}
add(w, "n8_bgb_global: esa, this study, mean (lognormal) (Pg C)",
    pick(glob, "bgb_pgc", mask = "esa", estimate = "ours", version = "mean (lognormal)"),
    "with the lognormal mean our total would be 70 Pg C")

# methods -------------------------------------------------------------------------

w <- "Methods"
for (t in targets) {
  for (k in c("sites", "studies", "sites_models", "studies_models")) {
    add(w, paste("compilation_summary:", t, k), pick(comp, k, target_var = t),
        "1,852 sites, 664 studies; 202, 133; 705, 666; in the models 1,843/660, 202/133, 701/664")
  }
}
src_d <- src_counts(pick(comp, "sources", target_var = "rooting_depth"))
add(w, "compilation_summary: rooting depth, sites from FRED", src_d[["FRED"]], "1,619 from FRED")
add(w, "compilation_summary: rooting depth, sites from mailloux_2025", src_d[["mailloux_2025"]],
    "191 from Mailloux et al.")
add(w, "compilation_summary: rooting depth, sites from the other sources",
    sum(src_d[!names(src_d) %in% c("FRED", "mailloux_2025")]), "42 from other sources")
add(w, "compilation_summary: rooting depth, sites from rsip_2022", src_d[["rsip_2022"]], "32 of them from RSIP")
src_r <- src_counts(pick(comp, "sources", target_var = "root_shoot_ratio"))
add(w, "compilation_summary: ratio, sites from ForC, CForBioData and the Eurasian database",
    sum(src_r[c("forc", "luo_2014_cforbiodata", "schepaschenko_2017")]), "688 of the 705 sites")
add(w, "compilation_summary: ratio, sites from the Chinese and Eurasian databases (% of the sites)",
    100 * sum(src_r[c("luo_2014_cforbiodata", "schepaschenko_2017")]) /
      pick(comp, "sites", target_var = "root_shoot_ratio"), "nine in ten sites")
add(w, "compilation_fan_fred_overlap: Fan et al. observations (first rows of Mailloux et al.)",
    pick(fan_fred, "fan_observations", scale_deg = 0.01), "the first 2,021 observations")
for (k in c("fan_with_coordinates", "fan_in_fred_cell", "share_pct")) {
  add(w, paste("compilation_fan_fred_overlap: 0.01 degree,", k), pick(fan_fred, k, scale_deg = 0.01),
      "almost nine in ten of those with coordinates in the cell of a FRED site")
}
add_rows(w, gaps %>% dplyr::filter(item == "depth sites with one plant record", grepl("^All with the pit flag", group)),
         "group", "value_pct", "at two-thirds of the sites a single plant was measured")
# the 2x rule of the D95 in the published profiles
add_rows(w, d95p %>% dplyr::filter(grepl("^rows of the D95|^profiles of the D95", rows)), c("source", "rows"),
         "ratio_max", "in the FRED and Schenk and Jackson profiles we used, below twice the interpolated D95")
trunc <- rd(paths$outputs, "d95_truncation", "summary.csv") %>% dplyr::filter(definition == "extrapolated")
tr_main <- trunc %>% dplyr::filter(role == "main", ref_cm == 150)
for (k in c("profiles", "units", "median_error", "pass")) {
  add_rows(w, tr_main, c("role", "ref_cm", "group", "cut_cm"), k, "100 profiles, 34 pits; -7% (passed), -31%, -63%")
}
add(w, "depth_complete_counts: depth sites with a censored value (lower bound or partly complete)",
    sum(dcc$value[grepl("censored", dcc$class)]), "710 lower bounds")
add(w, "depth_complete_counts: complete depth sites", sum(dcc$value[grepl("^complete \\|", dcc$class)]),
    "the 1,008 complete sites")
add(w, "depth_complete_counts: complete Mailloux sites (barrier)", pick(dcc, "value", class = "complete | Mailloux"),
    "these 17 sites")
add(w, "stocker_depth_stage1: complete sites with a water-balance depth",
    pick(s1max, "n_locations", statistic = "median_ratio"), "987")
add(w, "stocker_depth_stage1: their blocks", pick(s1max, "n_blocks", statistic = "median_ratio"), "283 blocks")
add_rows(w, aoa, "target_var", "cells_domain", "about 2.08 billion cells", f = function(x) x / 1e9)
add(w, "table_s_covariates: layers", nrow(cov_tab), "147 layers")
add(w, "table_s_covariates: datasets", dplyr::n_distinct(cov_tab$dataset), "21 datasets")
# excluded_from names the maps by the labels of the text ("Root:shoot ratio")
add(w, "table_s_covariates: layers of the ratio model",
    sum(!grepl("Root:shoot ratio", cov_tab[["Excluded from"]], fixed = TRUE)), "145 layers")
for (t in targets) {
  perf_final <- rd(paths$outputs, "spatial_models_final", "qrf", t, "performance", "csv", paste0(t, "_performance.csv"))
  add(w, paste("final model:", t, "candidate predictors after the filters"), perf_final$n_after_filters[1],
      "131 candidates for rooting depth and D95 and 128 for the ratio")
  add(w, paste("final model:", t, "selected predictors"), perf_final$n_selected[1], "66, 18 and 48")
}
dd <- tb("distance_diagnostic.csv")
add_rows(w, dd, c("what", "response"), "median_km",
         "nearest site 3, 131, 41 km; test points 130, 241, 128 km; map cells 346, 721, 948 km")
perf_long <- tb("table_s_performance_long.csv")
for (t in targets) {
  for (k in c("n_test", "n_test_blocks")) {
    add(w, paste("table_s_performance_long:", t, k, "(median)"), pick(perf_long, "median", target_var = t, metric = k),
        "463 in 124; 46 in 36; 170 in 77")
  }
}
# predictor selection over the 100 runs
for (t in targets) {
  for (k in c("selected_p05", "selected_p95")) {
    add(w, paste("selection_sizes:", t, "predictors kept by the RFE over the runs,", k), pick(sel_sizes, k, target_var = t),
        "32 to 131, 7 to 92 and 27 to 128 (5th to 95th percentiles)")
  }
  top10 <- sel_freq %>% dplyr::filter(target_var == t, rank <= 10)
  if (nrow(top10) != 10) stop("selection_frequency.csv: not ten top predictors for ", t)
  add(w, paste("selection_frequency:", t, "ten most important predictors, fewest runs selected"),
      min(top10$runs_selected), "at least 82 runs (rooting depth) and 96 (ratio)")
  add(w, paste("selection_frequency:", t, "ten most important predictors, runs of the eighth most selected"),
      sort(top10$runs_selected, decreasing = TRUE)[8], "eight of the ten in at least 75 runs (D95)")
}
lev <- tb("biome_baseline_levels.csv") %>%
  dplyr::filter(level %in% c("group", "all")) %>%
  dplyr::group_by(response) %>%
  dplyr::summarise(share_pct = sum(share_pct), .groups = "drop")
add_rows(w, lev, "response", "share_pct", "substitutions 1 to 8% of predictions")
for (k in c("test_points_total", "locations_total", "blocks_total", "runs_with_points", "share_map")) {
  add(w, paste("distance_class_counts: ratio, >= 1600 km,", k),
      pick(dist_cls, k, target_var = "root_shoot_ratio", group = ">= 1600"),
      "beyond 1,600 km: 115 test points from 19 blocks")
}
cat_main <- readr::read_csv2(stop_if_missing(file.path(paths$stack, "catalog.csv")), show_col_types = FALSE)
add(w, "catalog.csv: layers of the stack before the added layers", nrow(cat_main), "the 146 layers")
for (k in c("rank_final", "predictors_final", "share_final", "runs_selected")) {
  add(w, paste("water_table_importance: rooting depth,", k), pick(wt_imp, k, target_var = "rooting_depth"),
      "31st of the 66 predictors of rooting depth with 1% of the importance")
}
common <- !is.na(bp$lusk) & !is.na(bp$stocker) & !is.na(bp$han)
add(w, "benchmark_points: depth sites with a Fan et al. value", sum(!is.na(bp$fan)), "1,598 sites")
add(w, "benchmark_points: common depth sites with a Fan et al. value (%)",
    100 * sum(!is.na(bp$fan[common])) / sum(common), "95.1% of the common sites")
add(w, "ipcc_points_by_biome: forest ratio sites", pick(ipcc_bio, "locations", row = "All forest locations"),
    "the 326 ratio sites in ESA CCI tree cells")
add(w, "n8_bgb_by_biome: forest area (million km2)", sum(bio$area_km2) / 1e6, "about 43.8 million km2")
add(w, "n8_bgb_by_biome: forest AGB (Pg C)", sum(bio$agb), "233 Pg C")
for (e in c("IPCC strict", "IPCC expanded")) {
  add(w, paste("n8_bgb_global: esa,", e, "JRC origin, AGB covered (%)"),
      pick(glob, "agb_cover_pct", mask = "esa", estimate = e, version = "JRC origin"),
      "the strict version covered 81% of AGB, the expanded almost all")
}
vfit <- tb("n8_residual_variogram_fit.csv")
for (k in c("a1_km", "a2_km", "long_share")) {
  add(w, paste("n8_residual_variogram_fit: main,", k), pick(vfit, k, version = "main (equal weights)"),
      "a short range of tens of km and a weak continental one")
}

# supplementary information --------------------------------------------------------

w <- "Supplementary Note 1"
add(w, "compilation_summary: rooting depth, number of the other sources",
    sum(!names(src_d) %in% c("FRED", "mailloux_2025")), "eight new sources")
add(w, "compilation_summary: rooting depth, largest of the other sources",
    max(src_d[!names(src_d) %in% c("FRED", "mailloux_2025")]), "the largest of them with 32 sites")
src_95 <- src_counts(pick(comp, "sources", target_var = "d95_extrapolated"))
main_95 <- c("FRED", "neon_dp1_10066", "schenk_jackson_root_data")
for (s in main_95) {
  add(w, paste("compilation_summary: D95, sites from", s), src_95[[s]],
      "FRED 137 of the 202, NEON 31, Schenk and Jackson 13")
}
add(w, "compilation_summary: D95, number of the other sources", sum(!names(src_95) %in% main_95),
    "eight new sources the rest")
add(w, "compilation_summary: D95, sites from the other sources", sum(src_95[!names(src_95) %in% main_95]), "the rest")
for (s in names(src_r)) {
  add(w, paste("compilation_summary: ratio, sites from", s), src_r[[s]],
      "Eurasian 367 of the 705, CForBioData 273, ForC 48, FRED 17")
}
rlb <- tb("ratio_locations_by_biome.csv") %>% dplyr::filter(biome_lab == "11 Tundra")
add_rows(w, rlb, "kind", "locations", "13 of the 19; 6")
add_rows(w, rlb, "kind", "median_ratio", "median 1.6; 0.76")

w <- "Supplementary Note 2"
for (k in c("excluded_ref", "excluded_cut", "extra_excluded")) {
  add_rows(w, tr_main %>% dplyr::filter(cut_cm == 100), c("role", "ref_cm", "group", "cut_cm"), k,
           "discards 55% at 150 cm; 64% with the cut at 100 cm", f = function(x) 100 * x)
}
for (k in c("units", "median_error", "extra_excluded", "pass")) {
  add_rows(w, trunc %>% dplyr::filter(role == "sensitivity"), c("role", "ref_cm", "group", "cut_cm"), k,
           "200 cm reference: 17 pits; 2.5% below; +13 points; failed; 150 cm passed")
}
for (k in c("profiles", "units", "median_error", "pass")) {
  add_rows(w, trunc %>% dplyr::filter(role == "tropical"), c("role", "ref_cm", "group", "cut_cm"), k,
           "64 profiles from 10 sites; 60 cm 19% below, passed; 30 cm failed")
}
# the 2x rule: the NEON profiles cut at 150 cm and the whole profiles of the
# new sources, discarded and kept
neon150 <- d95f %>% dplyr::filter(grepl("^NEON pits", set), status %in% c("discarded by the 2x rule", "kept"))
for (k in c("profiles", "sites", "depth_cm_median", "d95_int_m_median", "rel_density_deepest_median",
            "below_share_median", "d95_ext_m_median")) {
  add_rows(w, neon150, c("group", "status"), k,
           paste0("53 from 28 sites and 45 from 26; same depth; 1.01 against 0.78 m; 0.12 against 0.04; ",
                  "25% against 2.5%; 15.3 against 1.0 m"))
}
new_all <- d95f %>%
  dplyr::filter(grepl("^new sources", set), group == "all new sources",
                status %in% c("discarded by the 2x rule", "kept"))
for (k in c("profiles", "sites")) {
  add_rows(w, new_all, c("group", "status"), k, "discarded 126 profiles from 48 sites and kept 131 from 56 sites")
}
add(w, "d95_filter_published: Schenk and Jackson outside FRED, every profile, profiles",
    pick_re(d95p, "units", "source", "^Schenk", rows = "every profile"), "the 559 profiles of Schenk and Jackson")
add_rows(w, d95p, c("source", "rows"), "ratio_max", "never exceeds 2.0; in the profiles we used 1.92 and 1.78")
add_rows(w, d95p, c("source", "rows"), "above_2x", "never exceeds 2.0")

w <- "Supplementary Note 3"
for (t in targets) {
  for (s in c("unseen", "all")) {
    add(w, paste("unseen_studies_summary:", t, s, "test points per run (median)"), us("n_median", t, s),
        "218 of 463; 29.5 of 46; 128 of 170")
  }
  add(w, paste("unseen_studies_summary:", t, "unseen, this study, weighted NSE (median)"), us("nse_w_median", t, "unseen"),
      "0.145 (rooting depth), 0.159 (D95), 0.108 (ratio)")
  add(w, paste("unseen_studies_paired:", t, "unseen, runs this study better than the biome table"),
      pick(us_pair, "runs_ours_better_nse_w", target_var = t, set = "unseen", estimate = "biome_median"),
      "88 runs; 79 runs; 59 runs")
  add(w, paste("unseen_studies_summary:", t, "unseen, this study, weighted coverage of the 90% interval (median)"),
      us("cov90_w_median", t, "unseen"), "between 85% and 89%")
  add(w, paste("unseen_studies_locations:", t, "studies (one per site)"),
      dplyr::n_distinct(us_loc$study[us_loc$target_var == t]), "603, 126 and 517 studies")
}
for (k in c("nse_w_p05", "nse_w_p95")) {
  add(w, paste("unseen_studies_summary: rooting depth, unseen, this study,", k), us(k, "rooting_depth", "unseen"),
      "0.145 (0.078 to 0.232)")
}
add(w, "unseen_studies_summary: rooting depth, all, this study, weighted NSE (median)",
    us("nse_w_median", "rooting_depth", "all"), "against 0.205 at all points")
add(w, "unseen_studies_summary: rooting depth, unseen, coordinates-only model, weighted NSE (median)",
    us("nse_w_median", "rooting_depth", "unseen", "coordinates"), "whose NSE fell to -0.093")
add(w, "unseen_studies_paired: rooting depth, unseen, runs this study better than the coordinates-only model",
    pick(us_pair, "runs_ours_better_nse_w", target_var = "rooting_depth", set = "unseen", estimate = "coordinates"),
    "in all 100")

w <- "Supplementary Note 4"
cat_added <- readr::read_csv2(stop_if_missing(file.path(paths$stack, "catalog_added.csv")), show_col_types = FALSE)
add(w, "catalog_added: water table depth, cells filled by the class rule (% of the domain)",
    100 * pick(cat_added, "filled_class", layer = "water_table_depth") /
      pick(cat_added, "domain_cells", layer = "water_table_depth"), "about 0.3% of the domain")

w <- "Supplementary Note 8"
add(w, "carbon_median_regional_summary: expanded IPCC, AGB covered (%)",
    cs("agb_dom_share_pct", "median", "expanded", "global"), "the expanded version covered 99.8%")
t44 <- tb("n8_ipcc_table44.csv")
add(w, "n8_ipcc_table44: rows of Table 4.4", nrow(t44), "74 rows")
for (u in c("default90", "sd", "range")) {
  add(w, paste("n8_ipcc_table44: rows with uncertainty", u), sum(t44$unc_type == u, na.rm = TRUE),
      "49 with the default of +-90%, 23 a standard deviation and 2 a range")
}
add(w, "fig07_biome_contrasts: ratio sites in tropical moist broadleaf (biome 1)",
    pick(bc, "obs_n", target_var = "root_shoot_ratio", biome_code = 1), "the 153 ratio sites")
add(w, "ipcc_points_by_biome: forest sites of biome 1 (ESA CCI tree cells)",
    pick(ipcc_bio, "locations", row = "Tropical moist broadleaf"), "the 72 in tree cells")
add(w, "ipcc_points_by_biome: of them, subtropical humid zone",
    pick(ipcc_bio, "locations", row = "Tropical moist broadleaf, subtropical humid zone"),
    "39 in subtropical southern China")
add(w, "n8_ratio_locations_by_continent: ESA tree cells, Africa, tropical moist broadleaf",
    pick(rloc, "locations", set = "ESA tree cells", continent = "Africa", biome = "Tropical moist broadleaf"),
    "only two in Africa")
for (s in c("tropical zones, all", "tropical zones, field ratio >= 0.1")) {
  for (k in c("locations", "ratio_of_medians_pct_above")) {
    add(w, paste("ipcc_points_tropical_above:", s, k), pick(ipcc_above, k, set = s),
        "25 sites, about 40% above; still about 30% above without the five sites below 0.10")
  }
}
add(w, "ipcc_points_tropical_above: sites with a field ratio below 0.1",
    pick(ipcc_above, "locations", set = "tropical zones, all") -
      pick(ipcc_above, "locations", set = "tropical zones, field ratio >= 0.1"), "the five sites below 0.10")

w <- "Supplementary Note 9"
for (a in c("globe", "inside the AOA", "outside the AOA")) {
  for (k in c("total_pgc", "p05_pgc", "p95_pgc")) {
    add(w, paste("n8_bgb_interval_median: median, main,", a, k), ivp(k, "median", a),
        "52.0 Pg C (40.7 to 65.1), 41.0 inside the AOA and 11.0 outside")
  }
}
for (k in c("total_pgc", "p05_pgc", "p95_pgc")) {
  add(w, paste("n8_bgb_interval_median: mean (lognormal), main, globe,", k), ivp(k, "mean", "globe"),
      "the lognormal mean 69.5 Pg C (53.6 to 88.1)")
}
add(w, "n8_bgb_global: esa, this study, mean from the quantiles (Pg C)",
    pick(glob, "bgb_pgc", mask = "esa", estimate = "ours", version = "mean (quantiles)"),
    "integration over the five quantiles 66.8 Pg C")
for (k in c("table_median_all_locations_pgc", "table_arithmetic_all_locations_pgc")) {
  add(w, paste("n8_biome_table_bgb: all forests,", k), pick(btab, k, biome_code = 0, aoa = "all"),
      "the field biome table 55 Pg C by median and 66 by mean")
}
for (m in c("esa", "hansen10", "hansen30")) {
  for (v in c("median", "mean (lognormal)")) {
    add(w, paste("n8_bgb_global:", m, "this study,", v, "(Pg C)"),
        pick(glob, "bgb_pgc", mask = m, estimate = "ours", version = v),
        "Hansen 10% and 30%: 58.5 and 52.7 (mean 77.5 and 69.6); ESA CCI 52.0")
  }
  add_rows(w, glob %>% dplyr::filter(mask == m, estimate %in% c("IPCC strict", "IPCC expanded", "Spawn", "Huang")),
           c("mask", "estimate", "version"), "bgb_pgc",
           "IPCC, Spawn and Huang changed in the same direction; our total remained the lowest")
  add(w, paste("n8_bgb_global:", m, "this study (median) - IPCC expanded, JRC origin (Pg C)"),
      pick(glob, "bgb_pgc", mask = m, estimate = "ours", version = "median") -
        pick(glob, "bgb_pgc", mask = m, estimate = "IPCC expanded", version = "JRC origin"),
      "the difference from the expanded version between -19 and -23 Pg C")
  for (e in c("IPCC strict", "IPCC expanded")) {
    add(w, paste("n8_bgb_global:", m, e, "all natural - JRC origin (Pg C)"),
        pick(glob, "bgb_pgc", mask = m, estimate = e, version = "all natural") -
          pick(glob, "bgb_pgc", mask = m, estimate = e, version = "JRC origin"), "less than 1 Pg C")
  }
}
for (k in c("p05_pgc", "p95_pgc")) {
  add(w, paste("n8_bgb_interval_median: median, declustered, globe,", k), ivp(k, "median", "globe", "declustered"),
      "narrows to 48.8 to 55.4 Pg C")
}
for (cmp in c("expanded", "strict", "spawn", "huang")) {
  for (k in c("value", "p05", "p95")) {
    add(w, paste("carbon_median_totals: global difference, median -", cmp, k), gd(k, "median", cmp),
        paste0("expanded -19.0 (-37.0 to -2.2); strict -14.2 (-29.7 to -0.05); Spawn -23.0 (-35.5 to -10.7); ",
               "Huang -7.4 (-19.6 to 4.6)"))
  }
}
for (cmp in c("expanded", "strict")) {
  add(w, paste("carbon_median_regional_summary: median,", cmp, "global, difference (% of the IPCC)"),
      cs("diff_pct_of_other", "median", cmp, "global"), "almost the same relative difference, -27% and -25%")
}
for (g in c("biome", "continent_zone")) {
  add(w, paste("carbon_median_regional_summary: median, expanded,", g, "sum_abs_diff_pgc"),
      cs("sum_abs_diff_pgc", "median", "expanded", g), "21.6 Pg C by biome and 22.1 by continent and zone")
}
for (k in c("regions_beyond_both", "agb_beyond_both_pct")) {
  add(w, paste("carbon_median_regional_summary: median, expanded, biome,", k), cs(k, "median", "expanded", "biome"),
      "seven biomes with 64% of forest AGB")
}
for (k in c("ours_pgc", "other_pgc", "diff_pgc", "diff_comb_p05_pgc", "diff_comb_p95_pgc")) {
  add(w, paste("carbon_median_regional_by_region: median, expanded, biome 1,", k), cb(k, "median", 1),
      "22.3 and 34.3 Pg C, a difference of -12.0 (-24.1 to -1.4)")
}
for (k in c("ours_pgc", "other_pgc", "beyond_both")) {
  add(w, paste("carbon_median_regional_by_region: median, expanded, boreal (biome 6),", k), cb(k, "median", 6),
      "10.8 and 9.9 Pg C, not distinguished")
}
add(w, "carbon_median_regional_by_region: median, expanded, boreal, difference (% of the IPCC)",
    100 * cb("diff_pgc", "median", 6) / cb("other_pgc", "median", 6), "a difference of 9%")
add(w, "carbon_median_regional_by_region: mean (lognormal), boreal (biome 6), ours (Pg C)", cb("ours_pgc", "mean", 6),
    "with the lognormal mean the boreal estimate rose to 15.7 Pg C")
add(w, "carbon_median_regional_by_region: mean (lognormal), boreal, difference (% of the IPCC)",
    100 * cb("diff_pgc", "mean", 6) / cb("other_pgc", "mean", 6), "58% above the IPCC")
add(w, "ipcc_points_boreal_tail: boreal forest sites with a field ratio above 0.6",
    pick(boreal_tail, "locations_above", ratio_above = 0.6), "a tail of stands with very high allocation")
add(w, "ipcc_points_boreal_tail: of those, cell AGB below 20 Mg C/ha",
    pick(boreal_tail, "locations_above_and_sparse", ratio_above = 0.6), "almost all in cells below 20 Mg C per hectare")
ctry <- c(Russia = "^Russia$", Canada = "^Canada$", "Dem. Rep. Congo" = "^Dem\\. Rep\\. Congo$")
for (k in names(ctry)) {
  for (col in c("ours_pgc", "other_pgc")) {
    add(w, paste("carbon_median_named_regions:", k, "median, expanded,", col), cn(col, ctry[[k]]),
        "Russia 9.5 and 8.9, Canada 4.7 and 5.1, DR Congo 2.7 and 7.7 Pg C")
  }
}
for (k in c("value", "p05", "p95")) {
  add(w, paste("carbon_median_totals: global difference, mean (lognormal) - expanded,", k), gd(k, "mean", "expanded"),
      "-1.5 Pg C (-23.3 to 19.3)")
}
for (k in c("sum_abs_diff_pgc", "cancelled_pgc", "regions_beyond_both", "agb_beyond_both_pct")) {
  add(w, paste("carbon_median_regional_summary: mean (lognormal), expanded, biome,", k),
      cs(k, "mean", "expanded", "biome"), "14.8 of the 16.3 Pg C cancelled out; four small biomes with 3.2% of AGB")
}
# root biomass at the forest test stands (Fig. 5e)
inv_rows <- inv %>%
  dplyr::filter((set == "expanded" & subset == "forest" &
                   estimate %in% c("ipcc_expanded", "ours_median", "ours_mean", "biome_median", "biome_mean",
                                   "biome_mean_lognormal", "field")) |
                  (set == "expanded" & subset == "tropical_moist_forest" &
                     estimate %in% c("ipcc_expanded", "ours_median", "ours_mean")) |
                  (set == "strict" & subset == "forest" & estimate %in% c("ipcc_strict", "ours_median", "ours_mean")))
for (k in c("runs", "n_median", "stock_bias_median", "stock_bias_p05", "stock_bias_p95")) {
  add_rows(w, inv_rows, c("set", "subset", "estimate"), k,
           paste0("78 points: IPCC 1.17 (1.07 to 1.33), median 1.01 (0.94 to 1.12), mean 1.15 (1.05 to 1.36), ",
                  "table 1.03, 1.08, 1.20, field 1.03; tropical moist 16 points, 87 runs, 1.30 (0.97 to 2.08), ",
                  "1.07, 1.30; strict 47.5 points, 1.10 (0.97 to 1.40), 1.01, 1.21"))
}
# the IPCC with the class of the measured AGB (check (e))
fl <- mc_pts %>% dplyr::filter(forest %in% TRUE, is.finite(agb_meas))
add(w, "ipcc_points_measured_class: forest sites with measured AGB and root biomass", nrow(fl), "the 323 forest sites")
add(w, "ipcc_points_measured_class: of them, class of the map equal to the measured class",
    sum(fl$class_changed %in% FALSE), "matched at 134 of the 323")
add(w, "ipcc_points_measured_class: of them, expanded R changed by the measured class",
    sum(fl$expanded_r_map != fl$expanded_r_meas, na.rm = TRUE), "changed the IPCC ratio at 130 of the 323")
add(w, "ipcc_points_measured_class: of them, with the expanded R of both classes",
    sum(!is.na(fl$expanded_r_map) & !is.na(fl$expanded_r_meas)), "of the 323")
for (s in c("forest", "tropical_moist_forest")) {
  for (k in c("stock_bias_median", "stock_bias_p05", "stock_bias_p95")) {
    add(w, paste("ipcc_measured_class_summary: expanded, measured class,", s, k),
        pick(mc_sum, k, version = "expanded", domain = "measured class", subset = s,
             estimate = "ipcc_expanded_measured"),
        "1.14 (1.05 to 1.33) in all forests; 1.29 (1.00 to 2.09) in tropical moist")
  }
}
add(w, "ipcc_measured_class_summary: strict, measured class, forest, stock bias (median)",
    pick(mc_sum, "stock_bias_median", version = "strict", domain = "measured class", subset = "forest",
         estimate = "ipcc_strict_measured"), "the strict version 1.10")

w <- "Supplementary Note 10"
isc <- tb("interval_score_summary.csv") %>% dplyr::filter(interval == 90, weighting == "plain", metric == "skill")
add_rows(w, isc, "response", "median", "14.5%, 20.9%; D95 7.2%")
add_rows(w, isc, "response", "share_above_0", "better in all runs; D95 67%", f = function(x) 100 * x)

w <- "Supplementary Note 11"
for (v in c("complete", "all")) {
  for (k in c("n_median", "nse_w_median", "nse_w_p05", "nse_w_p95", "mae_factor_w_median", "bias_factor_median",
              "cov90_w_median")) {
    add_rows(w, dcs %>% dplyr::filter(set == "fig1_common", version == v, estimate %in% c("ours", "biome_median")),
             c("version", "set", "estimate"), k,
             paste0("157 against 284 points; 0.25 (0.11 to 0.38) against 0.24; table 0.09 against 0.10; MAE factor ",
                    "1.95 against 2.13; bias 1.01 against 0.95; coverage 94.5% against 91.1%"))
  }
  add(w, paste("depth_complete_paired: fig1_common,", v, "runs ours better than the biome table"),
      pick(dcp, "runs_ours_better_nse_w", version = v, set = "fig1_common", estimate = "biome_median"), "96 against 99")
  add_rows(w, dcs %>% dplyr::filter(set %in% c("fig1_common", "fig1_fan"), version == v,
                                    estimate %in% c("han", "lusk", "stocker", "fan")),
           c("version", "set", "estimate"), "nse_w_median",
           "Han -0.06 to -0.21, Lusk -0.35 to -0.43, Stocker -0.88 to -1.39, Fan -1.60 to -1.92")
  add_rows(w, dcs %>% dplyr::filter(set == "fig3_all", version == v), c("version", "set", "estimate"), "nse_w_median",
           "0.21 at the complete sites, the same as with all points; tables 0.04 and 0.05; coordinates 0.06")
  add(w, paste("depth_complete_paired: fig3_all, coordinates,", v, "runs ours better"),
      pick(dcp, "runs_ours_better_nse_w", version = v, set = "fig3_all", estimate = "coordinates"), "94 against 100 runs")
}
for (k in c("nse_w_p05", "nse_w_p95")) {
  add_rows(w, dcs %>% dplyr::filter(set == "fig3_all", version == "complete", estimate == "ours"),
           c("version", "set", "estimate"), k, "0.21 (0.11 to 0.30)")
}
add_rows(w, dcs %>% dplyr::filter(version == "complete_no_barrier", set == "fig1_common",
                                  estimate %in% c("ours", "biome_median")),
         c("version", "set", "estimate"), "nse_w_median", "without the 17 barrier sites: 0.25 and 0.08")
# refit of the final rooting-depth model on the complete sites (check (f))
for (v in c("complete", "all")) {
  for (k in c("locations", "seeds", "cells_n")) {
    add(w, paste("complete_refit_summary:", v, "All,", k), pick(refit, k, variant = v, biome_group = "All"),
        "the 1,008 complete sites; 10 seeds; 10,000 random land cells")
  }
  for (k in c("ratio_medians_min", "ratio_medians_max")) {
    add(w, paste("complete_refit_summary:", v, "All,", k, "(% change of the median)"),
        pct_change(pick(refit, k, variant = v, biome_group = "All")),
        "complete sites +3.8% to +6.8% over 10 seeds; all sites with other seeds -1.5% to +3.8%")
  }
}
add(w, "complete_refit_summary: complete, All, median ratio cell by cell (% change)",
    pct_change(pick(refit, "cell_ratio_median", variant = "complete", biome_group = "All")),
    "the median change per cell was zero")
add_rows(w, refit %>% dplyr::filter(variant == "complete", biome_group %in% biome_group_order),
         c("variant", "biome_group"), "ratio_medians_median",
         "by biome group from -5% in the tropics to +9% in boreal forests (% change)", f = pct_change)
add(w, "stocker_depth_stage1: sites above 2 m, water balance / deepest root",
    pick(s1max, "estimate", statistic = "share_z_above_2m") / pick(s1max, "estimate", statistic = "share_obs_above_2m"),
    "exceeded 2 m at twice as many sites as the measured depth")
add(w, "stocker_depth_stage1: deepest root, boreal, water balance / observed",
    pick(s1max, "estimate", statistic = "zobs:Boreal forest"), "shallower than the measured depth in boreal forests")
add(w, "stocker_depth_stage1: deepest root, desert, water balance / observed",
    pick(s1max, "estimate", statistic = "zobs:Desert and xeric shrubland"), "tended to be shallower in deserts")
wb4 <- wbs %>% dplyr::filter(grepl("^fig4a_c", part), value == "max")
for (v in c("all", "no_barrier")) {
  add(w, paste("water_barrier_sensitivity:", v, "kappa_2m"),
      pick(wb4, "estimate", version = v, statistic = "kappa_2m"), "kappa from 0.066 to 0.065")
  add(w, paste("water_barrier_sensitivity:", v, "-median ln ratio"),
      -pick(wb4, "estimate", version = v, statistic = "median_ratio"), "median logarithm from 0.78 to 0.79")
  add(w, paste("water_barrier_sensitivity:", v, "zobs Mediterranean"),
      pick(wb4, "estimate", version = v, statistic = "zobs", biome = "Mediterranean"), "Mediterranean 1.12 to 1.06")
  add(w, paste("water_barrier_sensitivity:", v, "ratio_p90 desert"),
      pick(wbs %>% dplyr::filter(grepl("^fig4b", part)), "estimate", value = "max", version = v,
           statistic = "ratio_p90", biome = "Desert and xeric shrubland"), "deserts at the 90th percentile 1.11 to 1.20")
}
kap <- wbs %>% dplyr::filter(grepl("^fig4a_c", part), version == "all", statistic %in% c("kappa_1m", "kappa_3m"))
add_rows(w, kap, c("value", "statistic"), "estimate",
         "kappas at 1 and 3 m: 0.07 and 0.09 (deepest root and median of the plants)")
for (k in c("p05", "p95")) {
  add_rows(w, kap %>% dplyr::filter(value == "max"), c("value", "statistic"), k, "(-0.01 to 0.15) and (0.02 to 0.17)")
}
mae_u <- tb("mae_natural_units.csv")
for (k in c("mae_median", "mae_p05", "mae_p95", "mae_w_median")) {
  add_rows(w, mae_u, c("target_var", "version"), k,
           paste0("MAE 1.84 m (1.38 to 2.72), weighted 1.99, complete 1.38 m; D95 0.53 m (0.43 to 0.70); ",
                  "ratio 0.158 (0.103 to 0.236)"))
}

w <- "Supplementary Note 13"
for (k in c("nse_w_median", "runs_above_table_median", "runs_above_ours", "spearman_median")) {
  add(w, paste("representations_recalibrated_summary: Han et al., level corrected,", k),
      rc(k, "han", "rdmax_common", "level"), "0.25, above the table in 90 runs and our map in 58; Spearman 0.43")
}
add(w, "depth_complete_summary: all, fig1_common, this study, Spearman (median)",
    pick(dcs, "spearman_median", version = "all", set = "fig1_common", estimate = "ours"), "that of our map, 0.50")
for (p in c("stocker", "fan")) {
  add(w, paste("representations_recalibrated_summary:", p, "linear correction, slope (median)"),
      rc("slope_median", p, if (p == "fan") "rdmax_fan" else "rdmax_common", "linear"), "slopes 0.19 and 0.15")
}
add(w, "representations_recalibrated_summary: huang, linear correction, runs with a slope <= 0",
    rc("runs_slope_not_positive", "huang", "rs_common", "linear"), "zero or negative in 94 of the 100 runs")
add(w, "representations_recalibrated_summary: islscp, linear correction, runs above the biome table",
    rc("runs_above_table_median", "islscp", "d95_common", "linear"), "ISLSCP II outperformed the table in 63 of 100 runs")
add(w, "representations_recalibrated_summary: lusk, level corrected, runs below the biome table",
    rc("runs", "lusk", "rdmax_common", "level") - rc("runs_above_table_median", "lusk", "rdmax_common", "level"),
    "Lusk et al. stayed below it in 76")
for (s in c("fig4_stocker", "complete_fan")) {
  for (k in c("nse_w_p05", "nse_w_p95")) {
    add(w, paste("representations_deepest_root_summary:", s, "against the deepest root,", k),
        pick(deep, k, set = s, target = "deepest"), "-1.42 (-2.38 to -0.87); -2.01 (-3.13 to -1.30)")
  }
}
add(w, "stocker_depth_points and benchmark_points: complete rooting-depth sites with a Fan et al. value",
    sum(sdp$pit == "complete" & as.character(sdp$sample_id) %in% as.character(bp$sample_id[!is.na(bp$fan_log)])),
    "at 904 sites (Stocker et al. at the 987 of the Methods)")
add(w, "ma2021_outside_training_intervals: the 49 sites, blocks",
    pick(ma_iv, "n_blocks", set = "outside_ma_training", estimate = "ma2021", statistic = "spearman"), "31 blocks")
add(w, "ma2021_outside_training_counts: the 49 sites, studies", sum(ma_cnt$what == "study"), "28 studies")
add(w, "ma2021_outside_training_counts: the 49 sites, from ForC", pick(ma_cnt, "sites", what = "sources", class = "forc"),
    "39 from ForC")
add(w, "ma2021_outside_training_counts: the 49 sites, in the Americas",
    pick(ma_cnt, "sites", what = "continent", class = "N&S America"), "28 in the Americas")
add(w, "ma2021_outside_training_counts: the 49 sites, in tropical moist broadleaf forests",
    pick_re(ma_cnt, "sites", "class", "^Tropical & Subtropical Moist", what = "biome"), "19 in tropical moist forests")
add(w, "ma2021_outside_training_sites: runs in which each of the 49 was a test point (median)",
    stats::median(ma_sites$runs_test), "a median of 24 runs")
for (e in c("ma2021", "ours", "biome_median")) {
  for (s in c("nse_w", "spearman")) {
    for (k in c("value", "p05", "p95")) {
      add(w, paste("ma2021_outside_training_intervals: the 49 sites, pooled,", e, s, k),
          pick(ma_iv, k, set = "outside_ma_training", estimate = e, statistic = s),
          paste0("Ma 0.20 (-0.03 to 0.35) and 0.28 (-0.05 to 0.58); ours 0.20 (-0.04 to 0.33) and 0.54; ",
                 "table 0.28 (0.02 to 0.47) and 0.54"))
    }
  }
}
add(w, "ma2021_outside_training_intervals: the 453 sites of its training data, Ma et al., Spearman",
    pick(ma_iv, "value", set = "inside_ma_training", estimate = "ma2021", statistic = "spearman"), "0.75")

# table ------------------------------------------------------------------------

tab <- dplyr::bind_rows(items)
write_csv_project(tab, file.path(paths$tables, "manuscript_numbers.csv"), na = "")

# check ----------------------------------------------------------------------
# expected (article of 2026-12-01): 1,843, 202 and 701 sites; 52.0 Pg C
# (40.7 to 65.1) as the sum of the cell medians, 26.8 % below the 70.9 Pg C
# of the expanded IPCC; the expanded IPCC 41.9 % and 29.7 % above the field
# (25 and 20 sites); the biome table better than lusk, stocker, fan, huang
# and spawn in all 100 runs; 96 of 100 runs at complete sites; unseen
# studies 0.145 against 0.205; 186 sites of 106 studies, NSE 0.277

message("numbers: ", nrow(tab), " (", paste(names(table(tab$where)), table(tab$where), sep = " ", collapse = "; "),
        ")")
print(as.data.frame(tab %>% dplyr::mutate(value = signif(value, 4))), right = FALSE)
