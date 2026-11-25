rm(list = ls()); gc()

# Numbers of the text of the article that come from code: each read from
# the table written by its analysis step and printed with a label, beside
# the words of the text, so that the text can be checked against the data
# after any rerun. Nothing is refitted or recomputed beyond a quotient, a
# sum or a count of rows of those tables.
#
# One row per number (or per row of a table when the text summarises
# several, e.g. the nine representations): where (part of the article),
# label (table, row and column), value (as in the table) and text (as
# written in the article). The order follows the text: Abstract and
# Introduction; Results (global representations; what the measurements can
# predict; rooting depth and water storage; allocation and forest root
# carbon; where measurements are lacking); Discussion; Methods;
# Supplementary Notes.
# Includes the two IPCC quotients of Supplementary Note 8 (expanded Tier 1
# about 40 % above the field median at the 25 tropical-zone forest sites,
# about 30 % above without the five sites with ratios below 0.10), from
# ipcc_points_tropical_above.csv (06_applications/05_carbon_at_sites.R).
# Not here (no step of this repository writes them): the screening of root
# properties (Supplementary Notes 3 and 7, Supplementary Table 6) and the
# land-use count of the Methods ("about one in eight" planted, cultivated or
# experimental depth sites), sensitivities kept out of the public code; the
# software versions (Supplementary Note 12). The share of the Fan et al.
# observations in a 0.01-degree cell with a FRED site, the boreal tail and
# the AGB share assigned to the nearest country come from
# compilation_fan_fred_overlap.csv, ipcc_points_boreal_tail.csv and
# carbon_regional_countries_summary.csv.
#
# usage: source() after every analysis step and figure script (it reads
#   their tables); runs in seconds
# inputs (paths$tables unless said): fig1_representations.csv,
#   compilation_summary.csv, stocker_depth_stage1.csv,
#   stocker_biome_quantiles.csv, n8_bgb_global.csv,
#   carbon_regional_countries.csv, carbon_regional_summary.csv,
#   carbon_strict_domain.csv, n8_tropics_by_continent.csv,
#   n8_ratio_locations_by_continent.csv, ma2021_points.csv,
#   ma2021_summary.csv, benchmark_by_run.csv, biome_baseline_by_run.csv,
#   biome_baseline_summary.csv, biome_baseline_levels.csv,
#   spatial_null_summary.csv, ipcc_points_summary.csv,
#   ipcc_points_by_biome.csv, ipcc_points_tropical_above.csv,
#   depth_complete_paired.csv, depth_complete_summary.csv,
#   depth_complete_counts.csv, mae_natural_units.csv,
#   water_barrier_sensitivity.csv, error_by_distance.csv,
#   land_far_from_data.csv, ratio_residual_drivers.csv,
#   ratio_inventory_summary.csv, ratio_locations_by_biome.csv,
#   agb_far_from_ratio_data.csv, n8_bgb_interval_distance.csv,
#   n8_biome_table_bgb.csv, n8_bgb_by_biome.csv, n8_residual_variogram_fit.csv,
#   n8_ipcc_table44.csv, fig6_gaps.csv, distance_diagnostic.csv,
#   benchmark_points.csv, interval_score_summary.csv, table_s_covariates.csv,
#   table_s_performance_long.csv; paths$figures/fig07_biome_contrasts.csv;
#   paths$outputs/aoa_maps/aoa_summary.csv; paths$outputs/test4/
#   robust_external.csv and paths$outputs/d95_truncation/summary.csv
#   (09_checks/01_reported_checks.R); paths$outputs/spatial_models_final/
#   qrf/<target_var>/performance/csv/<target_var>_performance.csv;
#   paths$derived/rmf_benchmark/benchmark_points.csv; paths$stack/
#   catalog_added.csv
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

# tables ---------------------------------------------------------------------

fig1 <- tb("fig1_representations.csv")
fig1_rep <- fig1 %>% dplyr::filter(!estimate %in% c("ours", "biome_median", "biome_mean"))
comp <- tb("compilation_summary.csv")
aoa <- rd(paths$outputs, "aoa_maps", "aoa_summary.csv")
s1 <- tb("stocker_depth_stage1.csv")
s1max <- s1 %>% dplyr::filter(value == "max", set == "complete")
s1med <- s1 %>% dplyr::filter(value == "median", set == "complete")
sbq <- tb("stocker_biome_quantiles.csv")
glob <- tb("n8_bgb_global.csv")
countries <- tb("carbon_regional_countries.csv")
reg <- tb("carbon_regional_summary.csv")
strict_dom <- tb("carbon_strict_domain.csv")
trop <- tb("n8_tropics_by_continent.csv")
rloc <- tb("n8_ratio_locations_by_continent.csv")
ma_sum <- tb("ma2021_summary.csv")
bbs <- tb("biome_baseline_summary.csv")
nulls <- tb("spatial_null_summary.csv")
ebd <- tb("error_by_distance.csv")
far <- tb("land_far_from_data.csv")
ipcc_sum <- tb("ipcc_points_summary.csv")
ipcc_bio <- tb("ipcc_points_by_biome.csv")
ipcc_above <- tb("ipcc_points_tropical_above.csv")
boreal_tail <- tb("ipcc_points_boreal_tail.csv")
ctry_sum <- tb("carbon_regional_countries_summary.csv")
fan_fred <- tb("compilation_fan_fred_overlap.csv")
inv <- tb("ratio_inventory_summary.csv")
agb_far <- tb("agb_far_from_ratio_data.csv")
interval <- tb("n8_bgb_interval_distance.csv")
btab <- tb("n8_biome_table_bgb.csv")
gaps <- tb("fig6_gaps.csv")
bc <- rd(paths$figures, "fig07_biome_contrasts.csv")
dcs <- tb("depth_complete_summary.csv")
dcp <- tb("depth_complete_paired.csv")
wbs <- tb("water_barrier_sensitivity.csv")

# abstract and introduction -----------------------------------------------------

w <- "Abstract; Introduction"
add(w, "fig1_representations: representations compared (distinct estimates)", dplyr::n_distinct(fig1_rep$estimate),
    "nine")
for (t in targets) {
  add(w, paste("compilation_summary:", t, "sites in the models"), pick(comp, "locations_models", target_var = t),
      "1,843; 202; 701")
}
add_rows(w, fig1_rep, c("block", "estimate"), "nse_w_median",
         "eight no better than the mean; the ninth (Ma et al.) the apparent exception")
add_rows(w, aoa, "target_var", "share_aoa", "nine-tenths (depth, D95); half (ratio)", f = function(x) 100 * x)
for (b in c("Tropical moist broadleaf", "Tropical grassland")) {
  add(w, paste("stocker_depth_stage1: water balance / deepest root,", b),
      pick(s1max, "estimate", statistic = paste0("zobs:", b)), "3.3 to 5.5 times")
}
q90 <- sbq %>% dplyr::filter(statistic == "ratio_p90")
add(w, "stocker_biome_quantiles: biomes where the water balance matches the deep tail (P90)",
    sum(q90$reading == "matches the deep tail", na.rm = TRUE), "five of the eight")
add(w, "stocker_biome_quantiles: biomes compared (P90)", nrow(q90), "eight")
add(w, "n8_bgb_global: forest root carbon, this study (Pg C)",
    pick(glob, "bgb_pgc", mask = "esa", estimate = "ours", version = "mean (lognormal)"), "69.5 Pg C")
add(w, "carbon_regional_countries: sum of |ours - expanded IPCC| over countries (Pg C)",
    sum(abs(countries$diff_expanded_pgc), na.rm = TRUE), "18 Pg C")
add(w, "carbon_regional_countries: countries", nrow(countries), "")
add(w, "n8_tropics_by_continent: Africa, tropical rainforest zone, ours - expanded IPCC (Pg C)",
    pick(trop, "diff_expanded_pgc", grouping = "Africa by IPCC zone", group = "Tropical Rainforest", aoa = "all"),
    "6 Pg C (in African forests)")
rl_all <- rloc %>% dplyr::filter(set == "all locations")
add(w, "n8_ratio_locations_by_continent: ratio sites in Africa", sum(rl_all$locations[rl_all$continent == "Africa"]),
    "three; 3 of the 701")
add(w, "n8_ratio_locations_by_continent: ratio sites", sum(rl_all$locations), "701")

# results: global representations ---------------------------------------------------

w <- "Results, global representations"
add(w, "fig1_representations: representations with weighted NSE below 0 at P95", sum(fig1_rep$nse_w_p95 < 0),
    "five, even at the 95th percentile")
add_rows(w, fig1_rep, c("block", "estimate"), "nse_w_p95", "")
add(w, "fig1_representations: fan, weighted NSE (median)", pick(fig1, "nse_w_median", estimate = "fan"),
    "the worst, Fan et al.")
# Ma et al. 2021: sites at which the map could be evaluated, and those in its
# training data (flag of the ratio benchmark)
rmf_pts <- rd(paths$derived, "rmf_benchmark", "benchmark_points.csv") %>%
  dplyr::transmute(sample_id = as.character(sample_id), in_ma2021 = as.logical(in_ma2021))
ma_pts <- tb("ma2021_points.csv") %>%
  dplyr::filter(!is.na(ratio)) %>%
  dplyr::mutate(sample_id = as.character(sample_id)) %>%
  dplyr::inner_join(rmf_pts, by = "sample_id")
add(w, "ma2021_points: ratio sites with a value of the Ma et al. map", nrow(ma_pts), "502")
add(w, "ma2021_points: of them, in the training data of Ma et al.", sum(ma_pts$in_ma2021 %in% TRUE),
    "nine in ten (453 of 502)")
add(w, "ma2021_points: outside its training data", sum(!(ma_pts$in_ma2021 %in% TRUE)), "49 sites")
for (k in c("median", "p05", "p95", "runs", "n_median")) {
  add(w, paste("ma2021_summary: outside training, Ma et al., weighted NSE,", k),
      pick(ma_sum, k, set = "pairwise_ma2021_outside_training", estimate = "ma2021", metric = "nse_w"),
      "fell to the level of the mean")
}
for (s in c("pairwise_ma2021", "pairwise_ma2021_outside_training")) {
  add(w, paste("ma2021_summary:", s, "Spearman (median)"),
      pick(ma_sum, "median", set = s, estimate = "ma2021", metric = "spearman"), "0.70 to 0.24")
}
add(w, "ma2021_summary: outside training, biome table, weighted NSE (median)",
    pick(ma_sum, "median", set = "pairwise_ma2021_outside_training", estimate = "biome_median", metric = "nse_w"),
    "the table also beat Ma et al. outside its training data")
# runs in which the biome table (medians) beat each representation, at the
# same test points
bb_run <- tb("biome_baseline_by_run.csv") %>%
  dplyr::filter(estimate == "biome_median") %>%
  dplyr::select(response, set, run, nse_w_table = nse_w)
beat <- tb("benchmark_by_run.csv") %>%
  dplyr::filter(!estimate %in% c("ours", "biome_median", "biome_mean")) %>%
  dplyr::inner_join(bb_run, by = c("response", "set", "run")) %>%
  dplyr::group_by(response, set, estimate) %>%
  dplyr::summarise(runs = dplyr::n(), table_better = sum(nse_w_table > nse_w, na.rm = TRUE), .groups = "drop")
add_rows(w, beat, c("response", "set", "estimate"), "table_better",
         "the table beat each of the eight in most runs, five in all runs")
for (v in c("strict", "expanded")) {
  add(w, paste("ipcc_points_summary: all forest,", v, "IPCC, runs with the biome table better (weighted NSE)"),
      pick(ipcc_sum, "runs_better_than_ipcc", version = v, subset = "all forest", estimate = "biome_median",
           metric = "nse_w"), "most runs")
}
add(w, "fig1_representations: lusk, bias factor (median)", pick(fig1, "bias_median", estimate = "lusk"),
    "less than half the measured depth")
add(w, "fig1_representations: han, bias (% above)", 100 * (pick(fig1, "bias_median", estimate = "han") - 1),
    "about 70% deeper")
add(w, "fig1_representations: spawn, bias (% above)", 100 * (pick(fig1, "bias_median", estimate = "spawn") - 1),
    "two-thirds too high")
add_rows(w, fig1 %>% dplyr::filter(estimate == "ipcc"), "block", "bias_median", "matches the mean of the forests")
add_rows(w, fig1 %>% dplyr::filter(estimate == "ipcc"), "block", "nse_w_median", "but not each site")
add_rows(w, fig1 %>% dplyr::filter(estimate %in% c("ours", "biome_median")), c("block", "estimate"), "nse_w_median",
         "only our models and the table above zero; the models beat the table for depth and D95")
add(w, "depth_complete_paired: complete sites, Fig. 1 set, runs ours better than the biome table",
    pick(dcp, "runs_ours_better_nse_w", version = "complete", set = "fig1_common", estimate = "biome_median"),
    "96 of 100 runs")

# results: what the measurements can predict -----------------------------------------

w <- "Results, what the measurements can predict"
q50 <- function(t, b) pick(bc, "q50", target_var = t, biome_code = b)
add(w, "fig07_biome_contrasts: depth, tropical grassland / boreal (map medians)",
    q50("rooting_depth", 7) / q50("rooting_depth", 6), "more than four times deeper")
add(w, "fig07_biome_contrasts: depth, tropical dry broadleaf / boreal (map medians)",
    q50("rooting_depth", 2) / q50("rooting_depth", 6), "more than four times deeper")
add(w, "fig07_biome_contrasts: D95, desert / tropical moist broadleaf (map medians)",
    q50("d95_extrapolated", 13) / q50("d95_extrapolated", 1), "about one-third deeper")
add(w, "fig07_biome_contrasts: ratio, tundra / tropical moist broadleaf (map medians)",
    q50("root_shoot_ratio", 11) / q50("root_shoot_ratio", 1), "more than four times")
for (r in c("RDmax", "D95", "R:S")) {
  for (b in c("biome_median", "biome_mean")) {
    add(w, paste("biome_baseline_summary:", r, b, "runs ours better (weighted NSE)"),
        pick(bbs, "runs_ours_better", response = r, set = "all", baseline = b, metric = "nse_w"),
        c(RDmax = "all 100 runs", D95 = "four of every five runs", "R:S" = "tied (about half)")[[r]])
  }
  add(w, paste("biome_baseline_summary:", r, "weighted NSE, ours / biome table (medians)"),
      pick(bbs, "ours_median", response = r, set = "all", baseline = "biome_median", metric = "nse_w") /
        pick(bbs, "table_median", response = r, set = "all", baseline = "biome_median", metric = "nse_w"),
      if (r == "RDmax") "about three times the NSE" else "")
  add(w, paste("spatial_null_summary:", r, "runs ours better than the coordinates model (weighted NSE)"),
      pick(nulls, "runs_ours_better", response = r, metric = "nse_w"),
      c(RDmax = "all 100 runs", D95 = "just over half", "R:S" = "tied (about half)")[[r]])
  add(w, paste("spatial_null_summary:", r, "weighted NSE, ours / coordinates model (medians)"),
      pick(nulls, "ours_median", response = r, metric = "nse_w") / pick(nulls, "null_median", response = r,
                                                                        metric = "nse_w"),
      if (r == "RDmax") "about three times the NSE" else "")
}
add(w, "biome_baseline_summary: R:S, runs with a better interval score than the biome table (weighted)",
    pick(bbs, "runs_ours_better", response = "R:S", set = "all", baseline = "biome_median", metric = "is90_w"),
    "86 of 100 runs")
ebd_rd <- ebd %>% dplyr::filter(response == "RDmax")
add_rows(w, ebd_rd, "group", "mae_w", "error changed little up to 1,600 km")
add_rows(w, ebd_rd, "group", "cov90_w", "coverage changed little up to 1,600 km")
add(w, "error_by_distance: RDmax, weighted MAE map-weighted / test points",
    pick(ebd, "mae_w", response = "RDmax", group = "map-weighted") / pick(ebd, "mae_w", response = "RDmax",
                                                                          group = "All"),
    "expected error 5% above")
ext <- rd(paths$outputs, "test4", "robust_external.csv")
for (k in c("n", "studies", "wnse", "spearman", "spearman_lo", "spearman_hi")) {
  add(w, paste("robust_external: Mailloux, references not in FRED,", k),
      pick(ext, k, test = "Mailloux, references not in FRED"), "186 sites of 106 studies; NSE 0.28")
}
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
    pick(ebd, "cov90_w", response = "R:S", group = ">= 1600"), "just over half")
add(w, "land_far_from_data: R:S, land more than 400 km from a site (%)",
    pick(far, "land_gt400_pct", response = "R:S"), "almost three-quarters")
for (g in c("All", "map-weighted")) {
  add(w, paste("error_by_distance: R:S, error factor exp(weighted MAE),", g),
      exp(pick(ebd, "mae_w", response = "R:S", group = g)), "1.4 at the test points to 2.2 over the map")
}

# results: rooting depth and water storage --------------------------------------------

w <- "Results, rooting depth and water storage"
add_rows(w, s1max %>% dplyr::filter(grepl("^zobs:", statistic)), "statistic", "estimate",
         "above in the tropics and temperate forests, close in Mediterranean and temperate grasslands, below in boreal forests")
add_rows(w, s1max %>% dplyr::filter(grepl("^zobs:", statistic)), "statistic", "p05", "")
add_rows(w, s1max %>% dplyr::filter(grepl("^zobs:", statistic)), "statistic", "p95", "")
add(w, "stocker_depth_stage1: water balance / deepest root, all complete sites, exp(-median ln ratio)",
    exp(-pick(s1max, "estimate", statistic = "median_ratio")), "typically twice")
for (k in c("kappa_2m", "agree_2m_pct", "agree_2m_chance_pct")) {
  add(w, paste("stocker_depth_stage1:", k), pick(s1max, "estimate", statistic = k), "little better than chance")
}
add(w, "stocker_depth_stage1: sites above 2 m, water balance / deepest root",
    pick(s1max, "estimate", statistic = "share_z_above_2m") / pick(s1max, "estimate", statistic = "share_obs_above_2m"),
    "twice as many sites above 2 m")
for (b in c("Tropical grassland", "Temperate broadleaf", "Temperate conifer")) {
  add(w, paste("stocker_biome_quantiles: ratio_p90,", b), pick(q90, "estimate", biome = b),
      "about fourfold (savannas); about twofold (temperate forests)")
}
add_rows(w, sbq %>% dplyr::filter(statistic == "slope_plants_within_biomes"), "statistic", "estimate",
         "no change with the number of plants")
add(w, "stocker_depth_stage1: rho_nrows", pick(s1max, "estimate", statistic = "rho_nrows"), "")
add_rows(w, s1 %>% dplyr::filter(value == "max", grepl("^bio15: same sign", statistic)), "statistic", "estimate",
         "no link to seasonality within the biome groups")
add_rows(w, s1max %>% dplyr::filter(grepl("^rho_bio12\\|group:", statistic)), "statistic", "estimate",
         "the rainfall correlation changes sign among groups")

# results: allocation and forest root carbon ----------------------------------------

w <- "Results, allocation and forest root carbon; Supplementary Note 8"
add(w, "ipcc_points_by_biome: forest sites of biome 1 in tropical zones",
    pick(ipcc_bio, "locations", row = "Tropical moist broadleaf, tropical zones"), "25 sites")
add(w, "ipcc_points_tropical_above: tropical zones, all, expanded IPCC above the field (%, ratio of medians)",
    pick(ipcc_above, "ratio_of_medians_pct_above", set = "tropical zones, all"), "about 40% above")
add(w, "ipcc_points_tropical_above: tropical zones, field ratio >= 0.1, sites",
    pick(ipcc_above, "locations", set = "tropical zones, field ratio >= 0.1"), "without the five sites below 0.10")
add(w, "ipcc_points_tropical_above: tropical zones, field ratio >= 0.1, expanded IPCC above the field (%, ratio of medians)",
    pick(ipcc_above, "ratio_of_medians_pct_above", set = "tropical zones, field ratio >= 0.1"), "still about 30% above")
add(w, "ipcc_points_boreal_tail: boreal forest sites with a field ratio above 0.6",
    pick(boreal_tail, "locations_above", ratio_above = 0.6), "the high tail of the boreal ratios")
add(w, "ipcc_points_boreal_tail: of those, cell AGB below 20 Mg C/ha",
    pick(boreal_tail, "locations_above_and_sparse", ratio_above = 0.6), "almost all of them sparse")
add(w, "ipcc_points_by_biome: forest sites of biome 1 in the subtropical humid zone",
    pick(ipcc_bio, "locations", row = "Tropical moist broadleaf, subtropical humid zone"), "39 sites")
add(w, "ipcc_points_by_biome: subtropical humid zone, expanded IPCC median / field median",
    pick(ipcc_bio, "expanded_median", row = "Tropical moist broadleaf, subtropical humid zone") /
      pick(ipcc_bio, "field_median", row = "Tropical moist broadleaf, subtropical humid zone"),
    "matched the field")
add(w, "ipcc_points_by_biome: forest sites of biome 1", pick(ipcc_bio, "locations", row = "Tropical moist broadleaf"),
    "72 sites")
add(w, "ipcc_points_summary: tropical moist broadleaf, expanded IPCC bias (% above)",
    100 * (pick(ipcc_sum, "ipcc_median", version = "expanded", subset = "tropical moist broadleaf", estimate = "ours",
                metric = "bias_factor") - 1), "26%")
for (e in c("ours", "biome_median")) {
  add(w, paste("ipcc_points_summary: tropical moist broadleaf,", e, "bias (% above)"),
      100 * (pick(ipcc_sum, "x_median", version = "expanded", subset = "tropical moist broadleaf", estimate = e,
                  metric = "bias_factor") - 1), "8 to 9%")
}
add(w, "ipcc_points_summary: tropical moist broadleaf, expanded IPCC weighted NSE (median)",
    pick(ipcc_sum, "ipcc_median", version = "expanded", subset = "tropical moist broadleaf", estimate = "ours",
         metric = "nse_w"), "worse than the mean")
for (s in c("forest", "tropical_moist_forest")) {
  for (e in c("ipcc_expanded", "ours_mean", "ours_median")) {
    add(w, paste("ratio_inventory_summary: expanded,", s, e, "stock bias (% above)"),
        100 * (pick(inv, "stock_bias_median", set = "expanded", subset = s, estimate = e) - 1),
        "17% and 30% (IPCC); 15% and 30% (our mean); median close")
  }
}
bgb_ours <- pick(glob, "bgb_pgc", mask = "esa", estimate = "ours", version = "mean (lognormal)")
add(w, "n8_bgb_global and agb_far_from_ratio_data: BGB / (AGB + BGB) of the forests (%)",
    100 * bgb_ours / (pick(agb_far, "agb_pgc", group_type = "globe") + bgb_ours), "23% of the total forest biomass")
for (k in c("total_pgc", "p05_pgc", "p95_pgc")) {
  add(w, paste("n8_bgb_interval_distance: main, globe,", k),
      pick(interval, k, version = "main (equal weights)", area = "globe"), "69.5; 53.6 to 88.1 Pg C")
}
other <- glob %>% dplyr::filter(mask == "esa", estimate %in% c("IPCC strict", "IPCC expanded", "Spawn", "Huang"))
add_rows(w, other, c("estimate", "version"), "bgb_pgc", "inside the interval")
add_rows(w, other, c("estimate", "version"), "agb_cover_pct", "near-global coverage; strict four-fifths")
add_rows(w, strict_dom, "estimate", "value", "four-fifths; 56.2 and 56.0 Pg C")
add(w, "n8_biome_table_bgb: forest AGB inside the ratio AOA (%)",
    100 * pick(btab, "agb_pgc", biome_code = 0, aoa = "inside") / pick(btab, "agb_pgc", biome_code = 0, aoa = "all"),
    "78%")
add(w, "n8_bgb_global: sum of cell medians (Pg C)",
    pick(glob, "bgb_pgc", mask = "esa", estimate = "ours", version = "median"), "52 Pg C")
for (k in c("sum_abs_diff_pgc", "sum_abs_share_of_ours_pct", "diff_pgc")) {
  add(w, paste("carbon_regional_summary: expanded, continent x zone,", k),
      pick(reg, k, comparison = "expanded", grouping = "continent_zone"), "23 Pg C; one-third; 1.5 Pg C")
}
for (cn in c("Russia", "Dem. Rep. Congo", "Canada")) {
  for (k in c("diff_expanded_pgc", "ours_on_expanded_pgc", "expanded_pgc")) {
    add(w, paste("carbon_regional_countries:", cn, k), pick(countries, k, country = cn),
        "Russia +4.6 (13.5 vs 8.9); DR Congo -4.2 (3.5 vs 7.7); Canada +1.6")
  }
}
for (k in c("regions_beyond_both", "agb_beyond_both_pct", "regions_beyond_ipcc", "agb_beyond_ipcc_pct")) {
  add(w, paste("carbon_regional_summary: expanded, biome,", k), pick(reg, k, comparison = "expanded",
                                                                     grouping = "biome"),
      "six small biomes, 3% (beyond both); 7 biomes, 17.7% (beyond the IPCC range)")
}
b6 <- function(k) pick(btab, k, biome_code = 6, aoa = "all")
add(w, "n8_biome_table_bgb: boreal, ours (mean) / expanded IPCC", b6("ours_mean_pgc") / b6("expanded_pgc"),
    "about 60% above")
add(w, "n8_biome_table_bgb: boreal, field table (mean) / expanded IPCC",
    b6("table_arithmetic_all_locations_pgc") / b6("expanded_pgc"), "mean field ratio about 40% above")
add(w, "n8_biome_table_bgb: boreal, field table (median) / expanded IPCC",
    b6("table_median_all_locations_pgc") / b6("expanded_pgc"), "medians stay close")
add(w, "n8_biome_table_bgb: boreal, ours (median) / expanded IPCC", b6("ours_median_pgc") / b6("expanded_pgc"),
    "medians stay close")
af <- function(k) pick(trop, k, grouping = "Africa by IPCC zone", group = "Tropical Rainforest", aoa = "all")
add(w, "n8_tropics_by_continent: African rainforest zone, expanded IPCC ratio / ours", af("ratio_expanded") /
      af("ratio_ours"), "more than twice our ratio")
add(w, "n8_tropics_by_continent: African rainforest zone, expanded IPCC carbon / ours", af("expanded_pgc") /
      af("ours_pgc"), "more than twice our root carbon")
add(w, "n8_tropics_by_continent: African rainforest zone, share of the African difference (%)",
    af("share_of_diff_expanded_pct"), "almost all of the tropical difference")
add(w, "n8_tropics_by_continent: Africa (biome 1), AGB inside the ratio AOA (%)",
    100 * pick(trop, "agb_pgc", grouping = "continent", group = "Africa", aoa = "inside") /
      pick(trop, "agb_pgc", grouping = "continent", group = "Africa", aoa = "all"), "nine-tenths within the AOA")
add(w, "agb_far_from_ratio_data: Africa, median distance of the AGB to a ratio site (km)",
    pick(agb_far, "median_dist_km_agb", group_type = "continent", group = "Africa"), "more than 2,000 km")

# results: where measurements are lacking ------------------------------------------

w <- "Results, where measurements are lacking"
add_rows(w, gaps %>% dplyr::filter(item == "share in the tropics"), "group", "value_pct",
         "over one-third of the area; one-fifth, one-quarter and under one-tenth of the sites")
for (r in c("R:S", "RDmax")) {
  add(w, paste("land_far_from_data:", r, "land more than 1,600 km from a site (%)"),
      pick(far, "land_gt1600_pct", response = r), "one-third (ratio); almost none (depth)")
}
add(w, "agb_far_from_ratio_data: globe, forest AGB more than 400 km from a ratio site (%)",
    pick(agb_far, "agb_gt400_pct", group_type = "globe"), "almost three-quarters")
for (g in c("Africa", "Oceania")) {
  add(w, paste("agb_far_from_ratio_data:", g, "AGB more than 400 km (%)"),
      pick(agb_far, "agb_gt400_pct", group_type = "continent", group = g), "practically all")
}
add(w, "agb_far_from_ratio_data: boreal forest, AGB more than 400 km (%)",
    pick(agb_far, "agb_gt400_pct", group_type = "biome", group = "Boreal forest"), "well covered")
add_rows(w, gaps %>% dplyr::filter(item == "depth sites with one plant record", grepl("^All with the pit flag", group)),
         "group", "value_pct", "two-thirds with a single plant")

# discussion ---------------------------------------------------------------------

w <- "Discussion"
add(w, "stocker_depth_stage1: median of the plants, water balance / observed, boreal",
    pick(s1med, "estimate", statistic = "zobs:Boreal forest"), "the typical boreal plant deeper than inferred")
add(w, "stocker_depth_stage1: median of the plants, observed / water balance, tropical moist broadleaf",
    1 / pick(s1med, "estimate", statistic = "zobs:Tropical moist broadleaf"), "about one-third of the depth")
add(w, "n8_bgb_global: 1 - sum of medians / mean (lognormal)",
    1 - pick(glob, "bgb_pgc", mask = "esa", estimate = "ours", version = "median") / bgb_ours, "one-quarter")

# methods -------------------------------------------------------------------------

w <- "Methods"
for (t in targets) {
  for (k in c("locations", "studies", "locations_models", "studies_models")) {
    add(w, paste("compilation_summary:", t, k), pick(comp, k, target_var = t),
        "1,852 sites, 664 studies; 202, 133; 705, 666; in the models 1,843/660, 202/133, 701/664")
  }
  add(w, paste("compilation_summary:", t, "sources (sites per source):", pick(comp, "sources", target_var = t)), NA,
      "FRED 1,619, Mailloux 191, others 42 (32 RSIP); FRED 137, NEON 31, Schenk and Jackson 13; 367, 273, 48, 17")
}
for (k in c("fan_with_coordinates", "fan_in_fred_cell", "share_pct")) {
  add(w, paste("compilation_fan_fred_overlap: 0.01 degree,", k), pick(fan_fred, k, scale_deg = 0.01),
      "almost nine in ten of the Fan et al. observations with coordinates in the cell of a FRED site")
}
trunc <- rd(paths$outputs, "d95_truncation", "summary.csv") %>% dplyr::filter(definition == "extrapolated")
tr_main <- trunc %>% dplyr::filter(role == "main", ref_cm == 150)
for (k in c("profiles", "units", "median_error", "pass")) {
  add_rows(w, tr_main, c("role", "ref_cm", "group", "cut_cm"), k, "100 profiles, 34 pits; -7% (passed), -31%, -63%")
}
dcc <- tb("depth_complete_counts.csv") %>% dplyr::filter(grepl("^locations of the depth", what))
add(w, "depth_complete_counts: depth sites with a censored value (lower bound or partly complete)",
    sum(dcc$value[grepl("censored", dcc$class)]), "710 lower bounds")
add(w, "depth_complete_counts: complete depth sites", sum(dcc$value[grepl("^complete \\|", dcc$class)]), "1,008")
add(w, "depth_complete_counts: complete Mailloux sites (barrier)", pick(dcc, "value", class = "complete | Mailloux"),
    "17 sites")
add(w, "stocker_depth_stage1: complete sites with a water-balance depth",
    pick(s1max, "n_locations", statistic = "median_ratio"), "987 sites")
add(w, "stocker_depth_stage1: their blocks", pick(s1max, "n_blocks", statistic = "median_ratio"), "283 blocks")
add_rows(w, aoa, "target_var", "cells_domain", "2.08 billion cells", f = function(x) x / 1e9)
cov_tab <- tb("table_s_covariates.csv")
add(w, "table_s_covariates: layers", nrow(cov_tab), "147 layers")
add(w, "table_s_covariates: datasets", dplyr::n_distinct(cov_tab$dataset), "21 datasets")
add(w, "table_s_covariates: layers of the ratio model", sum(!grepl("R:S", cov_tab$excluded_from)), "145")
for (t in targets) {
  perf_final <- rd(paths$outputs, "spatial_models_final", "qrf", t, "performance", "csv", paste0(t, "_performance.csv"))
  add(w, paste("final model:", t, "candidate predictors after the filters"), perf_final$n_after_filters[1],
      "131, 131 and 128")
  add(w, paste("final model:", t, "selected predictors"), perf_final$n_selected[1], "66, 18 and 48")
}
dd <- tb("distance_diagnostic.csv")
add_rows(w, dd, c("what", "response"), "median_km",
         "nearest site 3, 41, 131 km; test points 130, 241, 128 km; map 346, 721, 948 km")
perf_long <- tb("table_s_performance_long.csv")
for (t in targets) {
  for (k in c("n_test", "n_test_blocks")) {
    add(w, paste("table_s_performance_long:", t, k, "(median)"), pick(perf_long, "median", target_var = t, metric = k),
        "463 in 124; 46 in 36; 170 in 77")
  }
}
lev <- tb("biome_baseline_levels.csv") %>%
  dplyr::filter(level %in% c("group", "all")) %>%
  dplyr::group_by(response) %>%
  dplyr::summarise(share_pct = sum(share_pct), .groups = "drop")
add_rows(w, lev, "response", "share_pct", "substitutions 1 to 8% of the test predictions")
bp <- tb("benchmark_points.csv") %>% dplyr::filter(response == "RDmax")
common <- !is.na(bp$lusk) & !is.na(bp$stocker) & !is.na(bp$han)
add(w, "benchmark_points: depth sites with a Fan et al. value", sum(!is.na(bp$fan)), "1,598 sites")
add(w, "benchmark_points: common depth sites with a Fan et al. value (%)",
    100 * sum(!is.na(bp$fan[common])) / sum(common), "95.1% of the common sites")
add(w, "ipcc_points_by_biome: forest ratio sites", pick(ipcc_bio, "locations", row = "All forest locations"),
    "326 forest sites")
bio <- tb("n8_bgb_by_biome.csv")
add(w, "n8_bgb_by_biome: forest area (million km2)", sum(bio$area_km2) / 1e6, "43.8 million km2")
add(w, "n8_bgb_by_biome: forest AGB (Pg C)", sum(bio$agb), "233 Pg C")
vfit <- tb("n8_residual_variogram_fit.csv")
for (k in c("a1_km", "a2_km", "long_share")) {
  add(w, paste("n8_residual_variogram_fit: main,", k), pick(vfit, k, version = "main (equal weights)"),
      "short range of tens of km; weak continental range")
}

# supplementary information --------------------------------------------------------

w <- "Supplementary Note 1"
rlb <- tb("ratio_locations_by_biome.csv") %>% dplyr::filter(biome_lab == "11 Tundra")
add_rows(w, rlb, "kind", "locations", "13 of 19; 6")
add_rows(w, rlb, "kind", "median_ratio", "median 1.6; 0.76")

w <- "Supplementary Note 2"
for (k in c("excluded_ref", "excluded_cut", "extra_excluded")) {
  add_rows(w, tr_main %>% dplyr::filter(cut_cm == 100), c("role", "ref_cm", "group", "cut_cm"), k,
           "discards 55% at 150 cm; 64% at the 100 cm cut", f = function(x) 100 * x)
}
for (k in c("units", "median_error", "extra_excluded", "pass")) {
  add_rows(w, trunc %>% dplyr::filter(role == "sensitivity"), c("role", "ref_cm", "group", "cut_cm"), k,
           "200 cm reference: 17 pits; 2.5% below; +13 points; failed; 150 cm passed")
}
for (k in c("profiles", "units", "median_error", "pass")) {
  add_rows(w, trunc %>% dplyr::filter(role == "tropical"), c("role", "ref_cm", "group", "cut_cm"), k,
           "64 profiles, 10 sites; 60 cm 19% below, passed; 30 cm failed")
}

w <- "Supplementary Note 4"
cat_added <- readr::read_csv2(stop_if_missing(file.path(paths$stack, "catalog_added.csv")), show_col_types = FALSE)
add(w, "catalog_added: water table depth, cells filled by the class rule (% of the domain)",
    100 * pick(cat_added, "filled_class", layer = "water_table_depth") /
      pick(cat_added, "domain_cells", layer = "water_table_depth"), "about 0.3% of the domain")

w <- "Supplementary Note 8"
add(w, "n8_ipcc_table44: rows of Table 4.4", nrow(tb("n8_ipcc_table44.csv")), "74 rows")
add(w, "n8_ratio_locations_by_continent: ESA tree cells, Africa, tropical moist broadleaf",
    pick(rloc, "locations", set = "ESA tree cells", continent = "Africa", biome = "Tropical moist broadleaf"),
    "two in Africa")

w <- "Supplementary Note 9"
add(w, "carbon_regional_countries_summary: forest AGB in pixels placed by the nearest country (%)",
    pick(ctry_sum, "agb_by_nearest_pct", comparison = "expanded"), "0.9%")
add(w, "n8_bgb_global: mean from the quantiles (Pg C)",
    pick(glob, "bgb_pgc", mask = "esa", estimate = "ours", version = "mean (quantiles)"), "66.8")
for (m in c("hansen10", "hansen30")) {
  add(w, paste("n8_bgb_global:", m, "mask, this study (Pg C)"),
      pick(glob, "bgb_pgc", mask = m, estimate = "ours", version = "mean (lognormal)"), "77.5 and 69.6")
}
for (m in unique(glob$mask)) {
  for (e in c("IPCC strict", "IPCC expanded")) {
    add(w, paste("n8_bgb_global:", m, e, "all natural - JRC origin (Pg C)"),
        pick(glob, "bgb_pgc", mask = m, estimate = e, version = "all natural") -
          pick(glob, "bgb_pgc", mask = m, estimate = e, version = "JRC origin"), "less than 1 Pg C")
  }
}
for (k in c("p05_pgc", "p95_pgc")) {
  add(w, paste("n8_bgb_interval_distance: declustered, globe,", k),
      pick(interval, k, version = "declustered", area = "globe"), "64.9 to 74.3")
}
for (k in c("table_arithmetic_all_locations_pgc", "table_median_all_locations_pgc")) {
  add(w, paste("n8_biome_table_bgb: all forests,", k), pick(btab, k, biome_code = 0, aoa = "all"),
      "table by the mean inside; by the median below")
}
add(w, "n8_bgb_interval_distance: main, boreal forest, p05_pgc",
    pick(interval, "p05_pgc", version = "main (equal weights)", area = "Boreal forest"),
    "the boreal IPCC value below our lower bound")
add(w, "n8_biome_table_bgb: boreal, expanded IPCC (Pg C)", b6("expanded_pgc"), "below our lower bound")
add(w, "n8_biome_table_bgb: boreal, ours (median) / expanded IPCC - 1", b6("ours_median_pgc") / b6("expanded_pgc") - 1,
    "gap under one-tenth with medians")
for (cmp in c("expanded", "spawn", "huang")) {
  add(w, paste("carbon_regional_summary:", cmp, "global, diff_pgc"), pick(reg, "diff_pgc", comparison = cmp,
                                                                         grouping = "global"),
      "-1.5; Spawn -5.4; Huang +9.5")
  for (g in c("biome", "continent_zone", "stratum_biome")) {
    add(w, paste("carbon_regional_summary:", cmp, g, "sum_abs_diff_pgc"),
        pick(reg, "sum_abs_diff_pgc", comparison = cmp, grouping = g),
        "16.3, 23.3, 24.5; Spawn 7.8, 11.7, 14.2; Huang 10.1, 11.4, 12.0")
  }
}
add(w, "carbon_regional_summary: expanded, global, agb_dom_share_pct",
    pick(reg, "agb_dom_share_pct", comparison = "expanded", grouping = "global"), "99.8%")
for (s in c("forest", "tropical_moist_forest")) {
  sub_inv <- inv %>% dplyr::filter(set == "expanded", subset == s)
  for (k in c("n_median", "runs", "stock_bias_median", "stock_bias_p05", "stock_bias_p95")) {
    add_rows(w, sub_inv, c("set", "subset", "estimate"), k,
             "stock test: 1.17 IPCC, 1.01 median, 1.15 mean, field 1.03; tropical moist 16 points, 87 runs, 1.30 (0.97 to 2.08)")
  }
}
for (k in c("n_median", "stock_bias_median", "stock_bias_p05", "stock_bias_p95")) {
  add(w, paste("ratio_inventory_summary: strict, forest, ipcc_strict,", k),
      pick(inv, k, set = "strict", subset = "forest", estimate = "ipcc_strict"), "47.5 points; 1.10 (0.97 to 1.40)")
}

w <- "Supplementary Note 10"
isc <- tb("interval_score_summary.csv") %>% dplyr::filter(interval == 90, weighting == "plain", metric == "skill")
add_rows(w, isc, "response", "median", "14.5%, 20.9%; D95 7.2%")
add_rows(w, isc, "response", "share_above_0", "better in all runs; D95 67%", f = function(x) 100 * x)

w <- "Supplementary Note 11"
for (v in c("complete", "all")) {
  for (k in c("n_median", "nse_w_median", "nse_w_p05", "nse_w_p95", "mae_factor_w_median", "bias_factor_median",
              "cov90_w_median")) {
    add_rows(w, dcs %>% dplyr::filter(set == "fig1_common", version == v, estimate %in% c("ours", "biome_median")),
             c("version", "set", "estimate"), k, "complete sites of the Fig. 1 set")
  }
  add_rows(w, dcs %>% dplyr::filter(set %in% c("fig1_common", "fig1_fan"), version == v,
                                    estimate %in% c("han", "lusk", "stocker", "fan")),
           c("version", "set", "estimate"), "nse_w_median", "products worse at complete sites")
  add_rows(w, dcs %>% dplyr::filter(set == "fig3_all", version == v), c("version", "set", "estimate"), "nse_w_median",
           "0.21 (0.11 to 0.30); tables 0.04 and 0.05; coordinates 0.06")
  add(w, paste("depth_complete_paired: fig3_all, coordinates,", v, "runs ours better"),
      pick(dcp, "runs_ours_better_nse_w", version = v, set = "fig3_all", estimate = "coordinates"), "94 vs 100 runs")
}
add_rows(w, dcs %>% dplyr::filter(version == "complete_no_barrier", set == "fig1_common",
                                  estimate %in% c("ours", "biome_median")),
         c("version", "set", "estimate"), "nse_w_median", "without the barrier sites: 0.25 and 0.08")
add(w, "stocker_depth_stage1: deepest root, desert, water balance / observed",
    pick(s1max, "estimate", statistic = "zobs:Desert and xeric shrubland"), "deserts tend shallower")
wb4 <- wbs %>% dplyr::filter(grepl("^fig4a_c", part), value == "max")
for (v in c("all", "no_barrier")) {
  add(w, paste("water_barrier_sensitivity:", v, "kappa_2m"),
      pick(wb4, "estimate", version = v, statistic = "kappa_2m"), "kappa 0.066 to 0.065")
  add(w, paste("water_barrier_sensitivity:", v, "-median ln ratio"),
      -pick(wb4, "estimate", version = v, statistic = "median_ratio"), "log ratio 0.78 to 0.79")
  add(w, paste("water_barrier_sensitivity:", v, "zobs Mediterranean"),
      pick(wb4, "estimate", version = v, statistic = "zobs", biome = "Mediterranean"), "Mediterranean 1.12 to 1.06")
  add(w, paste("water_barrier_sensitivity:", v, "ratio_p90 desert"),
      pick(wbs %>% dplyr::filter(grepl("^fig4b", part)), "estimate", value = "max", version = v,
           statistic = "ratio_p90", biome = "Desert and xeric shrubland"), "deserts at P90 1.11 to 1.20")
}
add_rows(w, wbs %>% dplyr::filter(grepl("^fig4a_c", part), version == "all", statistic %in% c("kappa_1m", "kappa_3m")),
         c("value", "statistic"), "estimate", "kappas at 1 m and 3 m (deepest root 0.07 and 0.09; median of the plants 0.07 and 0.10)")
mae_u <- tb("mae_natural_units.csv")
for (k in c("mae_median", "mae_p05", "mae_p95", "mae_w_median")) {
  add_rows(w, mae_u, c("target_var", "version"), k,
           "MAE 1.84 m (1.38 to 2.72), weighted 1.99, complete 1.38 m; D95 0.53 m; ratio 0.158")
}

# table ------------------------------------------------------------------------

tab <- dplyr::bind_rows(items)
write_csv_project(tab, file.path(paths$tables, "manuscript_numbers.csv"), na = "")

# check ----------------------------------------------------------------------
# expected (article of 2026-11-24): 1,843, 202 and 701 sites; AOA 91.6, 89.6
# and 52.4 %; 69.5 Pg C (53.6 to 88.1); 52.0 Pg C as medians; the expanded
# IPCC 41.9 % and 29.7 % above the field (25 and 20 sites); the biome table
# better than lusk, stocker, fan, huang and spawn in all 100 runs; 96 of
# 100 runs at complete sites; 186 sites of 106 studies, NSE 0.277

message("numbers: ", nrow(tab), " (", paste(names(table(tab$where)), table(tab$where), sep = " ", collapse = "; "),
        ")")
print(as.data.frame(tab %>% dplyr::mutate(value = signif(value, 4))), right = FALSE)
