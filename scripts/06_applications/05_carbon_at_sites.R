rm(list = ls()); gc()

# the root:shoot ratio at the field sites: the IPCC Tier 1 values an
# inventory would apply to each forest site against the field value, our
# out-of-sample predictions and the biome table; the bias of each ratio
# carried to the root stock with the measured biomass; the drivers of the
# out-of-sample errors; the ratio sites by biome and source
#
# Part 1, IPCC at the sites (the N8 rules, so a site gets the value its 250 m
# cell gets in the carbon sums):
# - stratum of a site: the cell of the project grid holding it, read from
#   the layers of 02_carbon_layers.R (FAO zone, continent with its
#   overrides, JRC counts for the origin, ESA CCI 2010 for the leaf type)
#   and the Spawn AGB of the stack for the class of biomass; strict and
#   expanded R of 03_ipcc_lookup.R
# - forest site: ESA tree class in that cell; the other sites are kept in
#   ipcc_points.csv but leave the comparison (Table 4.4 is for forest land)
# - on the test points of the 100 spatial hold-out runs: metrics as for the
#   global representations (Spearman, MAE on the log scale, bias factor, NSE
#   plain and weighted by the declustering weights of the run, normalized
#   in the set) for this study, the biome table (median and mean) and the
#   IPCC; a run enters a set with at least 10 points; subsets: all forest
#   sites, WWF tropical and subtropical moist broadleaf forests (biome 1),
#   the tropical biome group, and biome 1 split by the IPCC zone of the
#   site (the subtropical humid zone, southern China; the tropical zones)
# - by biome (not per run): the field median, the median of our
#   out-of-sample predictions (each site: median over the runs where it was
#   a test point) and the IPCC medians at the same sites, with the bias
#   factors against the field
# - the forest sites of biome 1 with a field ratio below 0.10, with their
#   source and study
# - the expanded IPCC over the field at the forest sites of biome 1 in
#   tropical zones, with and without the field ratios below 0.10, by three
#   readings of "above": ratio of the medians (both on the log scale),
#   median of the site ratios, bias factor exp(mean(log(R) - log(field)))
#
# Part 2, the ratio as an inventory uses it (rules fixed before running):
# - measured AGB and BGB of a site: the four sources that give both (ForC
#   v4, CForBioData, Schepaschenko et al. 2017, Iversen et al. 2015), read
#   again with the code of the compilation for those masses, matched to the
#   rows that passed the rules (candidate_rows.csv, by source, unit and
#   ratio) and averaged as the ratio is averaged: species of a unit, units of
#   a site, the duplicate units out. In Mg dry matter per ha (ForC carbon
#   rows over 0.47; Iversen g/m2 / 100). FRED gives only the ratio: its sites
#   stay out of the stock test
# - stock bias at the forest test points of each run: sum(ratio x measured
#   AGB) / sum(measured BGB) (1 = the ratio gives back the measured root
#   stock), for the field ratio (check), this study (median exp(pred) and
#   lognormal mean exp(pred + s^2 / 2), s = (q95 - q05) / (2 x 1.645) of the
#   point), the biome table (median, mean of logs, lognormal mean of the
#   same training observations) and the IPCC expanded and strict; sets
#   "expanded" and "strict" (points with an R of that version), subsets
#   forest, its tropical moist part (biome 1) and every stand; a run enters
#   with >= 10 points; also with the declustering weights
# - drivers of the errors: the out-of-sample residual of a site,
#   ln(observed) - the median of its test predictions over the runs,
#   against the Spawn AGB and the canopy height of the stack (both left out
#   of the ratio model) and the measured AGB; Spearman, all sites and per
#   biome group with >= 20 sites, 90 % interval from 1,000 resamples of the
#   2-degree blocks, and the per-run Spearman on the test points; a signal
#   is |rho| >= 0.2 with the interval off 0
# - counts of the ratio sites by biome, source (FRED or forest databases)
#   and forest flag
#
# usage: source() it, after 03_ipcc_lookup.R and 02_carbon_layers.R, the
#   spatial hold-out of the ratio (scripts/03_modeling/03_spatial_holdout.R),
#   the site biomes and the biome table (scripts/03_modeling/04 and 05) and
#   the ratio compilation (scripts/02_responses/04_root_shoot_ratio.R)
# cost: a few minutes
#
# inputs:
#   paths$outputs/n8_layers/esa_lc_2010_250m.tif, jrc_counts_250m.tif,
#     gez_250m.tif, continent_250m.tif; paths$stack/biomass_agb_carbon_2010.tif
#   paths$tables/holdout_location_biomes.csv, n8_ipcc_lookup.csv,
#     biome_baseline_points.csv
#   paths$outputs/performance_models_final/qrf/root_shoot_ratio/performance/
#     pred_obs/pred_obs_full.csv
#   paths$derived/responses_candidates.csv, responses_candidates_sources.csv,
#     candidate_rows.csv, candidate_units.csv, covariates_candidates_250m.csv
#   paths$roots_raw/forc_v4/ForC_measurements.csv,
#     luo_2014_cforbiodata/CForBioData_v1.0.txt,
#     schepaschenko_2017_eurasia/Biomass_plot_DB.xlsx,
#     iversen_tundra_roots/Plant_roots_in_arctic_tundra_20140827.csv
# outputs (paths$tables; sep ";", decimal ",", UTF-8 BOM):
#   ipcc_points.csv               one row per site: codes, stratum, strict
#                                 and expanded R and their rows, forest flag
#   ipcc_points_by_run.csv        version, subset, run, estimate (ours,
#                                 biome_median, biome_mean, ipcc), metrics
#   ipcc_points_summary.csv       medians over the runs and the paired
#                                 difference to the IPCC (positive = better
#                                 than the IPCC), runs better than the IPCC
#   ipcc_points_by_biome.csv      field, ours and IPCC medians by biome, bias
#                                 factors (biome 1 also by IPCC zone)
#   ipcc_points_low_ratio.csv     forest sites of biome 1 with a field ratio
#                                 below 0.10, with source and study
#   ipcc_points_tropical_above.csv  expanded IPCC over the field in biome 1,
#                                 tropical zones, with and without those sites
#   ipcc_points_boreal_tail.csv   boreal sites with a ratio above 0.6 and a
#                                 cell AGB below 20 Mg C/ha
#   ratio_measured_locations.csv  site, sources, measured AGB and BGB (Mg/ha),
#                                 field ratio, biome, forest flag, layers
#   ratio_inventory_by_run.csv    set, subset, run, estimate, n, stock bias
#   ratio_inventory_summary.csv   median and 5-95 % over the runs
#   ratio_residual_drivers.csv    Spearman per layer and group, block
#                                 interval, per-run summary, signal
#   ratio_locations_by_biome.csv  sites by biome, source and forest flag
# supports: Fig. 5b; Fig. 1 (IPCC rows); Results (25 sites in tropical
#   zones about 40 % above the field median, 39 sites of southern China;
#   +26 % against 8 to 9 %; stock +17 % and +30 %, our mean +15 % and +30 %);
#   Methods "Global representations" (326 ratio sites in ESA CCI tree cells;
#   comparison by biome), "Covariates" (errors against AGB and canopy
#   height; Spearman -0.26) and "Forest root carbon" (stock test);
#   Supplementary Note 12 (72 sites in moist forests, 39 in southern China,
#   two in Africa; about 40 % and about 30 % without the five sites below
#   0.10); Supplementary Note 4 (stock test); Supplementary Note 5 (tundra
#   ratio sites)

library(dplyr)
library(tidyr)
library(readr)
library(readxl)
library(tibble)
library(terra)

source(file.path(getOption("root_systems.root", "."), "scripts/00_config.R"))
source(file.path(project_root, "scripts/functions/roots_figure.R"))
source(file.path(project_root, "scripts/functions/carbon.R"))

options(scipen = 999)

# settings ---------------------------------------------------------------------

target <- "root_shoot_ratio"
dir_n8 <- file.path(paths$outputs, "n8_layers")
f_layers <- stats::setNames(file.path(dir_n8, c("esa_lc_2010_250m.tif", "jrc_counts_250m.tif", "gez_250m.tif",
                                                "continent_250m.tif")),
                            c("esa", "jrc", "gez", "cont"))
f_agb <- file.path(paths$stack, "biomass_agb_carbon_2010.tif")
f_loc <- file.path(paths$tables, "holdout_location_biomes.csv")
f_lookup <- file.path(paths$tables, "n8_ipcc_lookup.csv")
f_base <- file.path(paths$tables, "biome_baseline_points.csv")
f_po <- file.path(paths$outputs, "performance_models_final", "qrf", target, "performance", "pred_obs",
                  "pred_obs_full.csv")
f_src <- file.path(paths$derived, "responses_candidates_sources.csv")
f_forc <- file.path(paths$roots_raw, "forc_v4", "ForC_measurements.csv")
f_cfor <- file.path(paths$roots_raw, "luo_2014_cforbiodata", "CForBioData_v1.0.txt")
f_schep <- file.path(paths$roots_raw, "schepaschenko_2017_eurasia", "Biomass_plot_DB.xlsx")
f_iversen <- file.path(paths$roots_raw, "iversen_tundra_roots", "Plant_roots_in_arctic_tundra_20140827.csv")
f_rows <- file.path(paths$derived, "candidate_rows.csv")
f_units <- file.path(paths$derived, "candidate_units.csv")
f_resp <- file.path(paths$derived, "responses_candidates.csv")
f_cov <- file.path(paths$derived, "covariates_candidates_250m.csv")
min_points <- 10
subsets <- c("all forest", "tropical moist broadleaf", "tropical group", "moist broadleaf, subtropical humid zone",
             "moist broadleaf, tropical zones")
zone_subtropical <- "Sub-tropical Humid"
low_ratio <- 0.10
# part 2
min_group <- 20
n_boot <- 1000
seed <- 20261123
block_deg <- 2
z90 <- stats::qnorm(0.95)
signal_rho <- 0.2
layers_b4 <- c(agb_spawn = "biomass_agb_carbon_2010", canopy_height = "canopy_height")

stop_if_missing(c(f_layers, f_agb, f_loc, f_lookup, f_base, f_po, f_src, f_forc, f_cfor, f_schep, f_iversen,
                  f_rows, f_units, f_resp, f_cov))
q <- function(x, p) stats::quantile(x, p, na.rm = TRUE, names = FALSE)

# point metrics, as for the global representations
metrics_of <- function(obs, pred, w) {
  w <- w / sum(w)
  m_w <- sum(w * obs)
  tibble::tibble(
    n = length(obs),
    spearman = suppressWarnings(stats::cor(obs, pred, method = "spearman")),
    mae_log = mean(abs(pred - obs)),
    bias_factor = exp(mean(pred - obs)),
    nse = 1 - sum((pred - obs)^2) / sum((obs - mean(obs))^2),
    nse_w = 1 - sum(w * (pred - obs)^2) / sum(w * (obs - m_w)^2)
  )
}
in_subset <- function(d, s) {
  switch(s,
         "all forest" = rep(TRUE, nrow(d)),
         "tropical moist broadleaf" = d$biome_code %in% 1,
         "tropical group" = d$biome_group %in% "Tropical",
         "moist broadleaf, subtropical humid zone" = d$biome_code %in% 1 & d$zone_ipcc %in% zone_subtropical,
         "moist broadleaf, tropical zones" = d$biome_code %in% 1 & grepl("^Tropical", d$zone_ipcc))
}

# part 1: stratum and tier 1 ratio of each site --------------------------------

loc <- read_csv_pt(f_loc) %>%
  dplyr::filter(target_var == target) %>%
  dplyr::transmute(sample_id = as.character(sample_id), latitude, longitude, biome_code, biome_group)
r_esa <- terra::rast(f_layers[["esa"]])
v <- terra::project(terra::vect(cbind(loc$longitude, loc$latitude), crs = "EPSG:4326"), terra::crs(r_esa))
at <- function(f, lyr = 1) terra::extract(terra::rast(f, lyrs = lyr), v, ID = FALSE)[[1]]
pts <- loc %>%
  dplyr::mutate(esa = at(f_layers[["esa"]]), forest_n = at(f_layers[["jrc"]], 1), planted_n = at(f_layers[["jrc"]], 2),
                gez = at(f_layers[["gez"]]), cont = at(f_layers[["cont"]]), agb = at(f_agb)) %>%
  dplyr::mutate(forest = esa %in% n8_esa_tree,
                origin_unknown = is.na(forest_n) | forest_n <= 0,
                origin = ifelse(!origin_unknown & planted_n / forest_n >= n8_planted_share_min, 2L, 1L),
                leaf = n8_leaf_of_esa(as.integer(esa)),
                agbc = n8_agb_class(agb / n8_carbon_fraction),
                combo_id = n8_combo_id(as.integer(dplyr::coalesce(gez, 0)), as.integer(dplyr::coalesce(cont, 0)),
                                       origin, leaf, agbc))
lk <- readr::read_csv2(f_lookup, col_types = readr::cols(.default = "c", combo_id = "i", origin = "i",
                                                         strict_r = "d", expanded_r = "d"),
                       show_col_types = FALSE)
if (nrow(lk) != n8_n_combos || any(lk$combo_id != seq_len(n8_n_combos))) stop("lookup table out of order")
pts <- pts %>%
  dplyr::mutate(zone_ipcc = lk$zone_ipcc[combo_id], continent = lk$continent[combo_id],
                origin_name = lk$origin_name[combo_id], leaf_name = lk$leaf_name[combo_id],
                agb_class = lk$agb_class[combo_id], strict_r = lk$strict_r[combo_id],
                strict_rows = lk$strict_rows[combo_id], expanded_r = lk$expanded_r[combo_id],
                expanded_rows = lk$expanded_rows[combo_id])
write_table(pts, "ipcc_points.csv", digits = 4)

# part 1: the three references on the test points of each run ------------------

po <- read_csv_pt(f_po) %>%
  dplyr::filter(data == "test") %>%
  dplyr::transmute(run, sample_id = as.character(sample_id), obs, pred, w = w_decluster)
base <- read_csv_pt(f_base) %>%
  dplyr::filter(target_var == target) %>%
  dplyr::transmute(run, sample_id = as.character(sample_id), base_med, base_avg)
d <- po %>%
  dplyr::left_join(base, by = c("run", "sample_id")) %>%
  dplyr::left_join(pts %>% dplyr::select(sample_id, biome_code, biome_group, zone_ipcc, forest, strict_r, expanded_r),
                   by = "sample_id")
if (anyNA(d$base_med)) stop("test points without the biome table")

by_run <- list()
for (ver in c("strict", "expanded")) {
  rv <- d[[paste0(ver, "_r")]]
  for (s in subsets) {
    ds <- d[which(d$forest & !is.na(rv) & in_subset(d, s)), ]
    ds$ipcc <- log(ds[[paste0(ver, "_r")]])
    for (r in sort(unique(ds$run))) {
      x <- ds[ds$run == r, ]
      if (nrow(x) < min_points) next
      by_run[[length(by_run) + 1]] <- dplyr::bind_rows(
        ours = metrics_of(x$obs, x$pred, x$w),
        biome_median = metrics_of(x$obs, x$base_med, x$w),
        biome_mean = metrics_of(x$obs, x$base_avg, x$w),
        ipcc = metrics_of(x$obs, x$ipcc, x$w),
        .id = "estimate") %>%
        dplyr::mutate(version = ver, subset = s, run = r, .before = 1)
    }
  }
}
by_run <- dplyr::bind_rows(by_run)
write_table(by_run, "ipcc_points_by_run.csv", digits = 4)

summ <- by_run %>%
  tidyr::pivot_longer(c(spearman, mae_log, bias_factor, nse, nse_w), names_to = "metric", values_to = "v") %>%
  tidyr::pivot_wider(id_cols = c(version, subset, run, n, metric), names_from = estimate, values_from = v) %>%
  tidyr::pivot_longer(c(ours, biome_median, biome_mean), names_to = "estimate", values_to = "x") %>%
  dplyr::mutate(diff = dplyr::case_when(metric == "mae_log" ~ ipcc - x,
                                        metric %in% c("spearman", "nse", "nse_w") ~ x - ipcc,
                                        TRUE ~ NA_real_)) %>%
  dplyr::group_by(version, subset, estimate, metric) %>%
  dplyr::summarise(runs = dplyr::n(), n_median = stats::median(n), x_median = stats::median(x, na.rm = TRUE),
                   ipcc_median = stats::median(ipcc, na.rm = TRUE), diff_median = stats::median(diff, na.rm = TRUE),
                   diff_p05 = q(diff, 0.05), diff_p95 = q(diff, 0.95),
                   runs_better_than_ipcc = sum(diff > 0, na.rm = TRUE), .groups = "drop") %>%
  dplyr::arrange(version, match(subset, subsets), match(estimate, c("ours", "biome_median", "biome_mean")),
                 match(metric, c("nse_w", "nse", "mae_log", "bias_factor", "spearman")))
write_table(summ, "ipcc_points_summary.csv", digits = 4)

# part 1: by biome, field, ours and IPCC at the same forest sites --------------

loc_pred <- po %>%
  dplyr::group_by(sample_id) %>%
  dplyr::summarise(obs = dplyr::first(obs), pred_oos = stats::median(pred), runs_tested = dplyr::n(),
                   .groups = "drop")
desc <- pts %>%
  dplyr::filter(forest) %>%
  dplyr::inner_join(loc_pred, by = "sample_id")
by_biome <- dplyr::bind_rows(
  desc %>% dplyr::mutate(row = "All forest locations", code = 0),
  desc %>% dplyr::filter(biome_group %in% "Tropical") %>% dplyr::mutate(row = "Tropical group", code = 0.5),
  desc %>% dplyr::filter(!is.na(biome_code), biome_code <= 14) %>%
    dplyr::mutate(row = biome_label_short[biome_code], code = biome_code),
  # biome 1 by IPCC zone
  desc %>% dplyr::filter(biome_code %in% 1, zone_ipcc %in% zone_subtropical) %>%
    dplyr::mutate(row = "Tropical moist broadleaf, subtropical humid zone", code = 1.1),
  desc %>% dplyr::filter(biome_code %in% 1, grepl("^Tropical", zone_ipcc)) %>%
    dplyr::mutate(row = "Tropical moist broadleaf, tropical zones", code = 1.2),
  desc %>% dplyr::filter(biome_code %in% 1, is.na(zone_ipcc)) %>%
    dplyr::mutate(row = "Tropical moist broadleaf, stratum without a zone name", code = 1.3)
) %>%
  dplyr::group_by(code, row) %>%
  dplyr::summarise(locations = dplyr::n(), field_median = exp(stats::median(obs)),
                   ours_median = exp(stats::median(pred_oos)), ours_bias = exp(mean(pred_oos - obs)),
                   strict_n = sum(!is.na(strict_r)),
                   strict_median = exp(stats::median(log(strict_r), na.rm = TRUE)),
                   strict_bias = exp(mean(log(strict_r) - obs, na.rm = TRUE)),
                   expanded_n = sum(!is.na(expanded_r)),
                   expanded_median = exp(stats::median(log(expanded_r), na.rm = TRUE)),
                   expanded_bias = exp(mean(log(expanded_r) - obs, na.rm = TRUE)), .groups = "drop") %>%
  dplyr::arrange(code) %>%
  dplyr::mutate(dplyr::across(c(strict_median, strict_bias), ~ ifelse(strict_n == 0, NA_real_, .x)),
                dplyr::across(c(expanded_median, expanded_bias), ~ ifelse(expanded_n == 0, NA_real_, .x)))
write_table(by_biome, "ipcc_points_by_biome.csv", digits = 4)

# part 1: low field ratios in biome 1, with source and study -------------------

src <- read_csv_pt(f_src) %>%
  dplyr::filter(response == target) %>%
  dplyr::transmute(sample_id = as.character(sample_id), sources, study)
low <- desc %>%
  dplyr::filter(biome_code %in% 1, exp(obs) < low_ratio) %>%
  dplyr::left_join(src, by = "sample_id") %>%
  dplyr::transmute(sample_id, latitude, longitude, zone_ipcc, continent, field_ratio = exp(obs), strict_r, expanded_r,
                   sources, study) %>%
  dplyr::arrange(field_ratio)
write_table(low, "ipcc_points_low_ratio.csv", digits = 4)

# part 1: tier 1 over the field in the tropical zones --------------------------
# the expanded R over the field ratio at the forest sites of biome 1 in
# tropical zones, with and without the sites below 0.10, by three readings:
# ratio of medians (both medians on the log scale, as by_biome), median of
# ratios, bias factor (as by_biome); percent above = 100 x (value - 1)

trop <- desc %>%
  dplyr::filter(biome_code %in% 1, grepl("^Tropical", zone_ipcc), !is.na(expanded_r))
above <- function(x, set) {
  tibble::tibble(
    set = set, locations = nrow(x), field_median = exp(stats::median(x$obs)),
    expanded_median = exp(stats::median(log(x$expanded_r))),
    ratio_of_medians = exp(stats::median(log(x$expanded_r))) / exp(stats::median(x$obs)),
    median_of_ratios = stats::median(x$expanded_r / exp(x$obs)),
    bias_factor = exp(mean(log(x$expanded_r) - x$obs))
  ) %>%
    dplyr::mutate(dplyr::across(c(ratio_of_medians, median_of_ratios, bias_factor),
                                ~ 100 * (.x - 1), .names = "{.col}_pct_above"))
}
trop_above <- dplyr::bind_rows(
  above(trop, "tropical zones, all"),
  above(trop %>% dplyr::filter(exp(obs) >= low_ratio), paste0("tropical zones, field ratio >= ", low_ratio))
)
write_table(trop_above, "ipcc_points_tropical_above.csv", digits = 4)

# boreal tail of high ratios: boreal forest sites (biome 6, ESA tree cell)
# with a field ratio above 0.6 and how many of them have a cell AGB below
# 20 Mg C/ha (Results: the high tail is in sparse stands)
boreal_ratio_min <- 0.6
boreal_agb_max <- 20
boreal <- desc %>% dplyr::filter(biome_code %in% 6)
boreal_hi <- boreal %>% dplyr::filter(exp(obs) > boreal_ratio_min)
boreal_tail <- tibble::tibble(
  boreal_forest_locations = nrow(boreal),
  ratio_above = boreal_ratio_min,
  locations_above = nrow(boreal_hi),
  agb_below_mgc_ha = boreal_agb_max,
  locations_above_and_sparse = sum(boreal_hi$agb < boreal_agb_max, na.rm = TRUE),
  locations_above_without_agb = sum(is.na(boreal_hi$agb))
)
write_table(boreal_tail, "ipcc_points_boreal_tail.csv", digits = 4)

# part 2: readers of the raw sources (as the compilation reads them) -----------

num <- function(x) suppressWarnings(as.numeric(x))
# the tables of the compilation read as text (the unit ids must stay text):
# decimal ","
num_pt <- function(x) readr::parse_double(x, locale = readr::locale(decimal_mark = ","), na = c("", "NA"))
enc_of <- function(f) {
  x <- readBin(f, "raw", min(file.size(f), 6e7))
  x <- x[x != as.raw(0)]
  if (validUTF8(rawToChar(x))) "UTF-8" else "latin1"
}
quiet_names <- function(x) make.unique(ifelse(is.na(x) | x == "", "unnamed", x), sep = "_")
rd_text <- function(f, delim = ",") {
  x <- readr::read_delim(f, delim = delim, col_types = readr::cols(.default = "c"),
                         locale = readr::locale(encoding = enc_of(f)), progress = FALSE,
                         show_col_types = FALSE, name_repair = quiet_names)
  names(x) <- trimws(names(x))
  x
}

# part 2: measured AGB and BGB of the rows -------------------------------------

# ForC v4: the pairs of the compilation (same filters, same keys), the
# masses kept
ag_vars <- c("biomass_ag_OM", "biomass_ag_C")
root_vars <- c("biomass_root_OM", "biomass_root_C")
part_vars <- c("biomass_root_coarse_OM", "biomass_root_fine_OM", "biomass_root_coarse_C", "biomass_root_fine_C")
fc_key <- c("sites.sitename", "plot.name", "date", "currency")
fc <- rd_text(f_forc) %>%
  dplyr::filter(variable.name %in% c(ag_vars, root_vars, part_vars),
                dplyr::coalesce(flag.suspicious, "0") != "1", dplyr::coalesce(D.precedence, "1") != "0") %>%
  dplyr::mutate(value = num(mean), currency = sub("^.*_", "", variable.name), date = dplyr::coalesce(date, "NA"),
                comp = dplyr::case_when(variable.name %in% ag_vars ~ "ag", variable.name %in% root_vars ~ "root",
                                        grepl("coarse", variable.name) ~ "coarse", TRUE ~ "fine")) %>%
  dplyr::filter(!is.na(value), value > 0)
fc_ag <- fc %>%
  dplyr::filter(comp == "ag") %>%
  dplyr::group_by(dplyr::across(dplyr::all_of(fc_key))) %>%
  dplyr::summarise(agb = mean(value), .groups = "drop")
fc_root <- fc %>%
  dplyr::filter(comp != "ag") %>%
  dplyr::group_by(dplyr::across(dplyr::all_of(fc_key))) %>%
  dplyr::summarise(
    bgb = if (any(comp == "root")) mean(value[comp == "root"]) else
      if (any(comp == "coarse") && any(comp == "fine")) mean(value[comp == "coarse"]) + mean(value[comp == "fine"]) else
        NA_real_,
    .groups = "drop") %>%
  dplyr::filter(!is.na(bgb))
m_forc <- fc_ag %>%
  dplyr::inner_join(fc_root, by = fc_key) %>%
  dplyr::group_by(sites.sitename, plot.name, date) %>%
  dplyr::filter(currency == "OM" | !any(currency == "OM")) %>%
  dplyr::ungroup() %>%
  dplyr::transmute(source = "forc", unit_id = paste(sites.sitename, plot.name, date, sep = "|"),
                   to_dm = ifelse(currency == "C", 1 / n8_carbon_fraction, 1), agb = agb * to_dm, bgb = bgb * to_dm,
                   currency)
rm(fc)
m_cfor <- rd_text(f_cfor, delim = "\t") %>%
  dplyr::transmute(source = "luo_2014_cforbiodata", unit_id = ID, agb = num(AGBt), bgb = num(BGBt), currency = "OM")
m_schep <- readxl::read_excel(f_schep, sheet = "Plot_DB", col_types = "text") %>%
  dplyr::transmute(source = "schepaschenko_2017", unit_id = ID,
                   agb = num(`Stem & bark`) + num(`Wood & bark of crown`) + num(`Leaves & needles`),
                   bgb = num(`Stump & Roots`), currency = "OM")
m_iv <- rd_text(f_iversen) %>%
  dplyr::transmute(source = "iversen_2015",
                   unit_id = paste(Study, Location_Place, Year_Initial, Species, PFT, sep = "|"),
                   agb = num(Aboveground_biomass_g_m2) / 100, bgb = num(Belowground_biomass_g_m2) / 100,
                   currency = "OM")
masses <- dplyr::bind_rows(m_forc, m_cfor, m_schep, m_iv) %>%
  dplyr::filter(is.finite(agb), is.finite(bgb), agb > 0, bgb > 0) %>%
  dplyr::mutate(key = signif(bgb / agb, 6)) %>%
  dplyr::distinct(source, unit_id, key, .keep_all = TRUE)

# rows that passed the rules of the compilation, with their masses
rows <- readr::read_delim(f_rows, delim = ";", locale = readr::locale(decimal_mark = ",", grouping_mark = "."),
                          col_types = readr::cols(.default = "c"), progress = FALSE) %>%
  dplyr::filter(response == "root_shoot_ratio", is.na(fails) | fails == "") %>%
  dplyr::mutate(value = num_pt(value), key = signif(value, 6))
rows <- rows %>%
  dplyr::left_join(masses %>% dplyr::select(source, unit_id, key, agb, bgb, currency),
                   by = c("source", "unit_id", "key"))
chk_rows <- rows %>%
  dplyr::group_by(source) %>%
  dplyr::summarise(rows = dplyr::n(), with_masses = sum(!is.na(agb)), .groups = "drop")

# sites as in the compilation: species of a unit, units of a site,
# duplicates out
dup_units <- readr::read_delim(f_units, delim = ";", locale = readr::locale(decimal_mark = ",", grouping_mark = "."),
                               col_types = readr::cols(.default = "c"), progress = FALSE) %>%
  dplyr::filter(response == "root_shoot_ratio", !is.na(duplicate), duplicate != "") %>%
  dplyr::distinct(source, study, loc)
units <- rows %>%
  dplyr::mutate(sp_key = dplyr::coalesce(species, unit_id)) %>%
  dplyr::group_by(source, study, loc, sp_key) %>%
  dplyr::summarise(value = mean(value), agb = mean(agb), bgb = mean(bgb), .groups = "drop") %>%
  dplyr::group_by(source, study, loc) %>%
  dplyr::summarise(value = mean(value), agb = mean(agb), bgb = mean(bgb), .groups = "drop") %>%
  dplyr::anti_join(dup_units, by = c("source", "study", "loc"))
loc_meas <- units %>%
  dplyr::group_by(loc) %>%
  dplyr::summarise(ratio_units = mean(value), agb = mean(agb), bgb = mean(bgb),
                   sources = paste(sort(unique(source)), collapse = "; "), n_units = dplyr::n(), .groups = "drop") %>%
  dplyr::rename(sample_id = loc)

resp <- read_csv_pt(f_resp) %>%
  dplyr::filter(!is.na(root_shoot_ratio)) %>%
  dplyr::transmute(sample_id = as.character(sample_id), ln_ratio = root_shoot_ratio)
chk_val <- resp %>% dplyr::inner_join(loc_meas, by = "sample_id")

# part 2: site attributes ------------------------------------------------------

src25 <- read_csv_pt(f_src) %>%
  dplyr::filter(response == "root_shoot_ratio") %>%
  dplyr::transmute(sample_id = as.character(sample_id), sources_25 = sources)
# the IPCC table of part 1, read back as written (values rounded to 4
# decimals), as the analysis did
ipcc <- read_csv_pt(file.path(paths$tables, "ipcc_points.csv")) %>%
  dplyr::transmute(sample_id = as.character(sample_id), forest, biome_code, strict_r, expanded_r)
lb <- read_csv_pt(f_loc) %>%
  dplyr::filter(target_var == "root_shoot_ratio") %>%
  dplyr::transmute(sample_id = as.character(sample_id), latitude, longitude, biome_wwf = biome_code, biome,
                   biome_group)
cov <- readr::read_delim(f_cov, delim = ";", locale = readr::locale(decimal_mark = ",", grouping_mark = "."),
                         col_select = c("sample_id", unname(layers_b4)), show_col_types = FALSE, progress = FALSE) %>%
  dplyr::distinct(sample_id, .keep_all = TRUE) %>%
  dplyr::transmute(sample_id = as.character(sample_id), agb_spawn = .data[[layers_b4[["agb_spawn"]]]],
                   canopy_height = .data[[layers_b4[["canopy_height"]]]])

locs <- resp %>%
  dplyr::left_join(src25, by = "sample_id") %>%
  dplyr::left_join(loc_meas %>% dplyr::select(sample_id, agb_meas = agb, bgb_meas = bgb), by = "sample_id") %>%
  dplyr::left_join(lb, by = "sample_id") %>%
  dplyr::left_join(ipcc, by = "sample_id") %>%
  dplyr::left_join(cov, by = "sample_id") %>%
  dplyr::mutate(modelled = !is.na(biome_group) | !is.na(forest),
                block = paste0(floor(latitude / block_deg), "_", floor(longitude / block_deg)))
write_table(locs %>% dplyr::select(-block), "ratio_measured_locations.csv", na = "", digits = 4)

# part 2: sites by biome, source and forest flag -------------------------------

# every site of the table; "in_model" = with covariates, in the hold-out
a6 <- locs %>%
  dplyr::mutate(in_model = sample_id %in% lb$sample_id,
                biome_lab = ifelse(is.na(biome_wwf), "none or not modelled", paste0(biome_wwf, " ", biome)),
                kind = ifelse(grepl("fred", sources_25), "FRED (stands of any vegetation)", "forest databases")) %>%
  dplyr::group_by(biome_lab, kind) %>%
  dplyr::summarise(locations = dplyr::n(), modelled = sum(in_model), esa_forest = sum(forest %in% TRUE),
                   with_measured_masses = sum(is.finite(agb_meas)), median_ratio = stats::median(exp(ln_ratio)),
                   .groups = "drop") %>%
  dplyr::arrange(biome_lab, kind)
write_table(a6, "ratio_locations_by_biome.csv", na = "", digits = 4)

# part 2: stock bias over the test points --------------------------------------

po <- read_csv_pt(f_po) %>%
  dplyr::filter(data == "test") %>%
  dplyr::transmute(run, sample_id = as.character(sample_id), obs, pred, q05, q95, w = w_decluster)
bt_tab <- read_csv_pt(f_base) %>%
  dplyr::filter(target_var == "root_shoot_ratio") %>%
  dplyr::transmute(run, sample_id = as.character(sample_id), base_med, base_avg, base_lo, base_up)
d3 <- po %>%
  dplyr::left_join(bt_tab, by = c("run", "sample_id")) %>%
  dplyr::left_join(locs %>% dplyr::select(sample_id, agb_meas, bgb_meas, forest, biome_code, strict_r, expanded_r),
                   by = "sample_id") %>%
  dplyr::filter(is.finite(agb_meas), is.finite(bgb_meas)) %>%
  dplyr::mutate(field = exp(obs),
                ours_median = exp(pred),
                ours_mean = exp(pred + ((q95 - q05) / (2 * z90))^2 / 2),
                biome_median = exp(base_med),
                biome_mean = exp(base_avg),
                biome_mean_lognormal = exp(base_avg + ((base_up - base_lo) / (2 * z90))^2 / 2),
                ipcc_expanded = expanded_r,
                ipcc_strict = strict_r)
if (anyNA(d3$base_med)) stop("test points without the biome table")
est_all <- c("field", "ours_median", "ours_mean", "biome_median", "biome_mean", "biome_mean_lognormal",
             "ipcc_expanded", "ipcc_strict")
sets3 <- list(expanded = list(rows = function(x) !is.na(x$expanded_r), est = setdiff(est_all, "ipcc_strict")),
              strict = list(rows = function(x) !is.na(x$strict_r), est = est_all))
subsets3 <- list(forest = function(x) x$forest %in% TRUE,
                 tropical_moist_forest = function(x) x$forest %in% TRUE & x$biome_code %in% 1,
                 all_stands = function(x) rep(TRUE, nrow(x)))
inv3 <- list()
for (s in names(sets3)) {
  for (u in names(subsets3)) {
    ds <- d3[sets3[[s]]$rows(d3) & subsets3[[u]](d3), ]
    for (r in sort(unique(ds$run))) {
      dr <- ds[ds$run == r, ]
      if (nrow(dr) < min_points) next
      for (e in sets3[[s]]$est) {
        inv3[[length(inv3) + 1]] <- tibble::tibble(
          set = s, subset = u, run = r, estimate = e, n = nrow(dr),
          stock_bias = sum(dr[[e]] * dr$agb_meas) / sum(dr$bgb_meas),
          stock_bias_w = sum(dr$w * dr[[e]] * dr$agb_meas) / sum(dr$w * dr$bgb_meas),
          ratio_bias = exp(mean(log(dr[[e]]) - dr$obs)))
      }
    }
  }
}
inv3 <- dplyr::bind_rows(inv3)
write_table(inv3, "ratio_inventory_by_run.csv", na = "", digits = 4)
inv3_s <- inv3 %>%
  dplyr::group_by(set, subset, estimate) %>%
  dplyr::summarise(runs = dplyr::n(), n_median = stats::median(n),
                   dplyr::across(c(stock_bias, stock_bias_w, ratio_bias),
                                 list(median = stats::median, p05 = ~ q(.x, 0.05), p95 = ~ q(.x, 0.95))),
                   .groups = "drop") %>%
  dplyr::arrange(set, match(subset, names(subsets3)), match(estimate, est_all))
write_table(inv3_s, "ratio_inventory_summary.csv", na = "", digits = 4)

# part 2: residuals against AGB and canopy height ------------------------------

res_loc <- po %>%
  dplyr::group_by(sample_id) %>%
  dplyr::summarise(obs = dplyr::first(obs), pred_med = stats::median(pred), runs_test = dplyr::n(),
                   .groups = "drop") %>%
  dplyr::mutate(resid = obs - pred_med) %>%
  dplyr::left_join(locs %>% dplyr::select(sample_id, latitude, longitude, block, biome_group, agb_meas,
                                          dplyr::all_of(names(layers_b4))), by = "sample_id")
drivers <- c(names(layers_b4), "agb_meas")
rho_of <- function(d, v) {
  ok <- is.finite(d$resid) & is.finite(d[[v]])
  if (sum(ok) < 10) return(NA_real_)
  suppressWarnings(stats::cor(d$resid[ok], d[[v]][ok], method = "spearman"))
}
groups4 <- c("all", res_loc %>% dplyr::count(biome_group) %>%
               dplyr::filter(!is.na(biome_group), n >= min_group) %>% dplyr::pull(biome_group))
stats4 <- function(d) {
  unlist(lapply(groups4, function(g) {
    dg <- if (g == "all") d else d[d$biome_group %in% g, ]
    stats::setNames(vapply(drivers, function(v) rho_of(dg, v), numeric(1)), paste0(drivers, "|", g))
  }))
}
# resamples of the 2-degree blocks
boot_blocks <- function(d, fun) {
  idx <- split(seq_len(nrow(d)), d$block)
  t(vapply(seq_len(n_boot), function(i) {
    rows <- unlist(idx[sample.int(length(idx), length(idx), replace = TRUE)], use.names = FALSE)
    fun(d[rows, ])
  }, numeric(length(fun(d)))))
}
est4 <- stats4(res_loc)
set.seed(seed)
bt4 <- boot_blocks(res_loc, stats4)
n4 <- unlist(lapply(groups4, function(g) {
  dg <- if (g == "all") res_loc else res_loc[res_loc$biome_group %in% g, ]
  stats::setNames(vapply(drivers, function(v) sum(is.finite(dg$resid) & is.finite(dg[[v]])), numeric(1)),
                  paste0(drivers, "|", g))
}))
# per run, on the test points of the run
per_run <- po %>%
  dplyr::left_join(locs %>% dplyr::select(sample_id, biome_group, agb_meas, dplyr::all_of(names(layers_b4))),
                   by = "sample_id") %>%
  dplyr::mutate(resid = obs - pred)
pr4 <- dplyr::bind_rows(lapply(sort(unique(per_run$run)), function(r) {
  s4 <- stats4(per_run[per_run$run == r, ])
  tibble::tibble(key = names(s4), rho = unname(s4), run = r)
})) %>%
  dplyr::group_by(key) %>%
  dplyr::summarise(runs = sum(is.finite(rho)), run_median = stats::median(rho, na.rm = TRUE),
                   run_p05 = q(rho, 0.05), run_p95 = q(rho, 0.95), .groups = "drop")
b4 <- tibble::tibble(key = names(est4), rho = unname(est4), p05 = apply(bt4, 2, q, 0.05),
                     p95 = apply(bt4, 2, q, 0.95), n_locations = unname(n4[names(est4)])) %>%
  dplyr::mutate(layer = sub("[|].*$", "", key), group = sub("^.*[|]", "", key),
                signal = is.finite(rho) & abs(rho) >= signal_rho & (p05 > 0 | p95 < 0)) %>%
  dplyr::left_join(pr4, by = "key") %>%
  dplyr::select(layer, group, n_locations, rho, p05, p95, signal, runs, run_median, run_p05, run_p95)
write_table(b4, "ratio_residual_drivers.csv", na = "", digits = 4)

# check ------------------------------------------------------------------------
# expected, part 1: 701 sites; most in ESA tree cells, 326 of them forest
# sites (the ratio data are stand values, mostly forests); every forest site
# with an expanded value and most with a strict one; biome 1: 39 forest
# sites in the subtropical humid zone (expanded bias near 0.96), about 25 in
# tropical zones (bias well above 1), 8 without a zone name; six low field
# ratios (< 0.10). Part 2: rows with masses for ForC, CForBioData,
# Schepaschenko and Iversen, none for FRED; 705 sites rebuilt with the ratio
# of the table, 688 with measured AGB and BGB (all but the 17 of FRED)

message("sites: ", nrow(pts), "; in ESA tree cells: ", sum(pts$forest), "; forest with strict R: ",
        sum(pts$forest & !is.na(pts$strict_r)), ", with expanded R: ", sum(pts$forest & !is.na(pts$expanded_r)),
        "; origin unknown (no JRC forest in the cell): ", sum(pts$forest & pts$origin_unknown),
        "; without AGB: ", sum(is.na(pts$agb)))
print(table(pts$esa[!pts$forest], useNA = "ifany"))
print(by_biome, n = Inf, width = Inf)
print(summ %>%
        dplyr::filter(metric %in% c("nse_w", "mae_log", "bias_factor")) %>%
        dplyr::select(version, subset, estimate, metric, runs, n_median, x_median, ipcc_median, diff_median,
                      runs_better_than_ipcc),
      n = Inf, width = Inf)
print(low, n = Inf, width = Inf)
print(trop_above, width = Inf)
print(as.data.frame(chk_rows), row.names = FALSE)
message("sites of the ratio table: ", nrow(resp), "; rebuilt here: ", nrow(chk_val),
        "; field ratio rebuilt equal to the table (1e-6): ",
        sum(abs(exp(chk_val$ln_ratio) / chk_val$ratio_units - 1) < 1e-6),
        "; with measured AGB and BGB: ", sum(is.finite(chk_val$agb) & is.finite(chk_val$bgb)))
print(as.data.frame(a6), row.names = FALSE)
show3 <- inv3_s %>%
  dplyr::transmute(set, subset, estimate, runs, n = n_median,
                   stock_bias = sprintf("%.2f (%.2f to %.2f)", stock_bias_median, stock_bias_p05, stock_bias_p95),
                   stock_bias_declustered = sprintf("%.2f (%.2f to %.2f)", stock_bias_w_median, stock_bias_w_p05,
                                                    stock_bias_w_p95),
                   ratio_bias = sprintf("%.2f (%.2f to %.2f)", ratio_bias_median, ratio_bias_p05, ratio_bias_p95))
print(as.data.frame(show3), row.names = FALSE, right = FALSE)
print(as.data.frame(b4), row.names = FALSE)
