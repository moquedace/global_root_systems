rm(list = ls()); gc()

# Source data of the figures: one Excel workbook per figure of the article
# (Figs. 1 to 6 and Extended Data Figs. 1 to 10), with a readme sheet and one
# sheet per table behind the figure.
#
# Nature Ecology & Evolution asks for source data per figure, as Excel
# files. The figure scripts write or read small tables; this script only
# gathers them per figure, so the workbooks hold the same numbers as the
# figures. No statistic is recomputed, except the difference of Fig. 5c,
# taken from the print grid with the formula of
# 07_figures_tables/05_figure5_ed10_carbon.R.
# Rules:
# - numbering of the article (order of the first call in the text):
#   Extended Data Fig. 1 = classic performance, 2 = area of applicability,
#   3 = sites, 4 = observed values by biome, 5 = uncertainty atlas, 6 =
#   biome contrast, 7 = importance and ALE, 8 = distances, 9 = water
#   balance, 10 = BGB:AGB by biome. Fig. 2 is the prediction atlas. If the
#   order changes, change spec_tbl
# - each table enters whole, as written by its script, except two filters
#   (the layer of the map scales; the complete set of the water balance)
# - maps are not tabulated (Figs. 2 and 6a-c, Extended Data Figs. 2 and 5):
#   the readme points to the map record on Zenodo; the classes of the
#   legends and the land share of each class enter
# - sheet names of at most 31 characters (limit of Excel)
# - coordinates and terms: latitude and longitude stay in every sheet; the
#   sheets of sites (one row per site: the sites of Fig. 4 and Extended Data
#   Fig. 9, and the sheet "sites" of Extended Data Figs. 1, 3 and 4 with the
#   observed value of every site of the three models) take the source of
#   the site, its terms and the DOI of the source data set
#   (functions/site_terms.R): the licence of the source; CForBioData (Luo et
#   al. 2014) under the terms of its authors; values transcribed from
#   articles under the CC BY 4.0 of the workbook, citing the article. The
#   value of the Anaktuvuk River fire site (Arctic LTER, knb-lter-arc.10202)
#   is left blank with a note (its data policy forbids redistribution); the
#   model keeps the site
# - Extended Data Fig. 1: sheet "sites" (observed value and median
#   out-of-sample prediction of every site; the prediction of Anaktuvuk
#   stays, it comes from runs where the site was a test point), "bins" (the
#   deciles of the prediction drawn in a-c: statistics of the sites, so the
#   run stops if a statistic of a bin equals a value that is not
#   redistributed), "summary" and "runs" (panels d-f)
#
# usage: source() after the figure scripts 01 to 09 of this folder and their
#   analysis steps; runs in seconds
# inputs: the tables of spec_tbl (relative to paths$outputs); paths$derived/
#   responses_chapter_sources.csv and responses_candidates_sources.csv (the
#   source of each site; functions/site_terms.R); paths$tables/
#   holdout_location_biomes.csv (03_modeling/05_holdout_metrics.R), the
#   coordinates of the site sheets; paths$figures/data/n8_print_sums.parquet
#   (06_applications/04_carbon_sums.R) for Fig. 5c; paths$tables/
#   distance_diagnostic_points.parquet (03_modeling/06_error_with_distance.R)
#   for Extended Data Fig. 8
# outputs: paths$outputs/source_data/source_data_<item>.xlsx (16 workbooks)
#   and source_data_log.csv (item, sheet, rows, columns, source)
# supports: source data of Figs. 1 to 6 and Extended Data Figs. 1 to 10

library(dplyr)
library(tibble)
library(readr)
library(arrow)
library(writexl)

source(file.path(getOption("root_systems.root", "."), "scripts/00_config.R"))
source(file.path(project_root, "scripts/functions/roots_figure.R"))
source(file.path(project_root, "scripts/functions/site_terms.R"))

options(scipen = 999)

# settings -------------------------------------------------------------------

dir_o <- paths$outputs
dir_out <- file.path(paths$outputs, "source_data")
f_print <- file.path(paths$figures, "data", "n8_print_sums.parquet")
f_dist <- file.path(paths$tables, "distance_diagnostic_points.parquet")
# sheets of sites: their rows take the source, terms and DOI of the site
site_tables <- c("tables/stocker_depth_points.csv", "figures/fig01_locations_biomes.csv",
                 "figures/figED_performance_classic_sites.csv")
# sheets of statistics of sites (the bins of Extended Data Fig. 1): checked
# against the values not redistributed
aggregate_tables <- c("figures/figED_performance_classic_bins.csv")
f_src <- f_site_src
f_loc <- file.path(paths$tables, "holdout_location_biomes.csv")
note_terms <- paste("terms: the terms of the source of each row (the workbook is CC BY 4.0 except where a row",
                    "says otherwise); source_doi: the data set of the source. The value of the Anaktuvuk River",
                    "fire site is blank (its data policy forbids redistribution).")
note_map <- paste("The 250 m maps are deposited on Zenodo (DOI in Data availability);",
                  "this sheet gives the classes of the legend and the share of the predicted land in each.")

# item, panels, sheet, table (relative to paths$outputs; "print" and
# "distances" are read by the special readers below), filter (column and
# value, NA for none), script that wrote the table
spec_tbl <- tibble::tribble(
  ~item, ~panels, ~sheet, ~table, ~filter_col, ~filter_val, ~script,
  "fig1", "a-b", "values", "tables/fig1_representations.csv", NA, NA, "07_figures_tables/01_figure1_representations.R",
  "fig2", "a-c", "map_classes", "figures/fig04_05_map_scales.csv", "layer", "median", "07_figures_tables/02_maps_fig2_ed2_ed5.R",
  "fig3", "a-c", "nse_summary", "tables/fig3_predictability.csv", NA, NA, "07_figures_tables/03_figure3_ed1_performance.R",
  "fig3", "a-c", "biome_table_runs", "tables/biome_baseline_by_run.csv", NA, NA, "03_modeling/04_simple_alternatives.R",
  "fig3", "a-c", "coordinates_runs", "tables/spatial_null_by_run.csv", NA, NA, "03_modeling/04_simple_alternatives.R",
  "fig3", "d-i", "error_by_distance", "tables/error_by_distance.csv", NA, NA, "03_modeling/06_error_with_distance.R",
  "fig4", "a, c", "statistics", "tables/stocker_depth_stage1.csv", "set", "complete", "06_applications/01_water_balance.R",
  "fig4", "b", "biome_percentiles", "tables/stocker_biome_quantiles.csv", NA, NA, "06_applications/01_water_balance.R",
  "fig4", "a-c", "sites", "tables/stocker_depth_points.csv", NA, NA, "06_applications/01_water_balance.R",
  "fig5", "a", "totals", "tables/n8_bgb_global.csv", NA, NA, "06_applications/04_carbon_sums.R",
  # Fig. 5 since round 1 of the co-authors (2026-12-01; this study as the sum
  # of the cell medians): the interval of a and the region of d from
  # 08_carbon_median_total.R; e is the stock test of 05_carbon_at_sites.R
  # (was the boreal field ratios of 07_carbon_regions.R)
  "fig5", "a", "interval", "tables/n8_bgb_interval_median.csv", NA, NA, "06_applications/08_carbon_median_total.R",
  "fig5", "b", "tier1_test_runs", "tables/ipcc_points_by_run.csv", NA, NA, "06_applications/05_carbon_at_sites.R",
  "fig5", "c", "difference_print_grid", "print", NA, NA, "06_applications/04_carbon_sums.R",
  "fig5", "d", "tropics_by_continent", "tables/n8_tropics_by_continent.csv", NA, NA, "06_applications/07_carbon_regions.R",
  "fig5", "d", "ratio_sites_continent", "tables/n8_ratio_locations_by_continent.csv", NA, NA, "06_applications/07_carbon_regions.R",
  "fig5", "d", "median_named_regions", "tables/carbon_median_named_regions.csv", NA, NA, "06_applications/08_carbon_median_total.R",
  "fig5", "e", "stock_test", "tables/ratio_inventory_summary.csv", NA, NA, "06_applications/05_carbon_at_sites.R",
  "fig5", "e", "stock_test_runs", "tables/ratio_inventory_by_run.csv", NA, NA, "06_applications/05_carbon_at_sites.R",
  "fig6", "a-c, e-f", "gaps", "tables/fig6_gaps.csv", NA, NA, "07_figures_tables/06_figure6_gaps.R",
  "fig6", "d", "agb_by_distance", "tables/agb_by_distance_class.csv", NA, NA, "06_applications/07_carbon_regions.R",
  "ed_fig1", "a-c", "sites", "figures/figED_performance_classic_sites.csv", NA, NA, "07_figures_tables/03_figure3_ed1_performance.R",
  "ed_fig1", "a-c", "bins", "figures/figED_performance_classic_bins.csv", NA, NA, "07_figures_tables/03_figure3_ed1_performance.R",
  "ed_fig1", "d-f", "summary", "figures/figED_performance_classic_summary.csv", NA, NA, "07_figures_tables/03_figure3_ed1_performance.R",
  "ed_fig1", "d-f", "runs", "figures/figED_performance_classic_runs.csv", NA, NA, "07_figures_tables/03_figure3_ed1_performance.R",
  "ed_fig2", "a-f", "map_classes", "figures/fig06_applicability_classes.csv", NA, NA, "07_figures_tables/02_maps_fig2_ed2_ed5.R",
  "ed_fig2", "a-f", "aoa_summary", "aoa_maps/aoa_summary.csv", NA, NA, "04_prediction/02_aoa.R",
  "ed_fig3", "d-f", "site_counts", "figures/fig01_site_counts.csv", NA, NA, "07_figures_tables/07_ed3_ed4_ed6_sites_biomes.R",
  "ed_fig3", "a-c", "sites", "figures/fig01_locations_biomes.csv", NA, NA, "07_figures_tables/07_ed3_ed4_ed6_sites_biomes.R",
  "ed_fig4", "a-c", "biome_quantiles", "figures/fig02_observed_biomes.csv", NA, NA, "07_figures_tables/07_ed3_ed4_ed6_sites_biomes.R",
  "ed_fig4", "a-c", "sites", "figures/fig01_locations_biomes.csv", NA, NA, "07_figures_tables/07_ed3_ed4_ed6_sites_biomes.R",
  "ed_fig5", "a-c", "map_classes", "figures/fig04_05_map_scales.csv", "layer", "relw90", "07_figures_tables/02_maps_fig2_ed2_ed5.R",
  "ed_fig6", "all", "biome_contrasts", "figures/fig07_biome_contrasts.csv", NA, NA, "07_figures_tables/07_ed3_ed4_ed6_sites_biomes.R",
  "ed_fig7", "a", "importance_groups", "tables/importance_groups.csv", NA, NA, "03_modeling/07_importance_ale.R",
  "ed_fig7", "b-d", "importance_predictors", "tables/importance_predictors.csv", NA, NA, "03_modeling/07_importance_ale.R",
  "ed_fig7", "b-d", "ale", "figures/fig08_ale_display.csv", NA, NA, "07_figures_tables/08_ed7_importance_ale.R",
  "ed_fig8", "a-c", "distance_summary", "tables/distance_diagnostic.csv", NA, NA, "03_modeling/06_error_with_distance.R",
  "ed_fig8", "a-c", "distances", "distances", NA, NA, "03_modeling/06_error_with_distance.R",
  "ed_fig9", "a-d", "statistics", "tables/stocker_depth_stage1.csv", "set", "complete", "06_applications/01_water_balance.R",
  "ed_fig9", "a", "sites", "tables/stocker_depth_points.csv", NA, NA, "06_applications/01_water_balance.R",
  "ed_fig10", "all", "biome_ratios", "tables/n8_bgb_by_biome.csv", NA, NA, "06_applications/04_carbon_sums.R"
)
# notes of the readme, by item and sheet
notes_tbl <- tibble::tribble(
  ~item, ~sheet, ~note,
  "fig2", "map_classes", note_map,
  "fig4", "sites", note_terms,
  "ed_fig3", "sites", paste("sites: one row per location of the three models; value in the unit of each",
                            "response (m for the depths, the ratio as is).", note_terms),
  "ed_fig4", "sites", paste("sites: one row per location of the three models; value in the unit of each",
                            "response (m for the depths, the ratio as is).", note_terms),
  "ed_fig9", "sites", note_terms,
  "ed_fig1", "sites", paste("sites: one row per location of the three models; observed and predicted in the unit",
                            "of each response (m for the depths, the ratio as is), obs_log and pred_log on the",
                            "modelling scale (natural log of cm for the maximum rooting depth, of m for D95, of the",
                            "ratio); predicted = median of the out-of-sample predictions over the runs where the",
                            "location was a test point (runs_tested).", note_terms),
  "ed_fig1", "bins", paste("bins: deciles of the median prediction of the locations of the sheet sites (bin 1",
                           "the lowest); n locations, pred_min and pred_max (limits of the bin), pred_median (x of",
                           "the line), obs_median (y of the line and circles), obs_p25 and obs_p75 (the band), in",
                           "the unit of each response. Statistics of the sites sheet, whose terms apply; none",
                           "equals the blank value of the Anaktuvuk River fire site."),
  "ed_fig1", "summary", paste("summary: median and 5th-95th percentiles over the 100 runs; panels d-f print nse_w",
                              "and mae_factor_w and draw them as the diamond (medians) and the cross (5th-95th",
                              "percentiles); locations = sites of a-c; n = test points per run."),
  "ed_fig1", "runs", paste("runs: metrics of each run on its test points, natural log scale, declustering",
                           "weights renormalized in the run: n, nse_w (weighted NSE, x of panels d-f), mae_w and",
                           "mae (weighted and plain MAE), mae_factor_w and mae_factor (their exponentials;",
                           "mae_factor_w is the y of panels d-f), r2 and r2_w (squared Pearson correlation, plain",
                           "and weighted; not plotted)."),
  "fig3", "nse_summary", paste("nse_summary holds the plotted median and 5th-95th percentiles;",
                               "the per-run tables hold the 100 runs."),
  # the table keeps ln(observed / water-balance), the figures show the
  # inverse
  "fig4", "statistics", paste("statistics: value = max (deepest record, plotted in colour) or median",
                              "(median of the plants, grey); set = complete sites. The table holds",
                              "ln(observed / water-balance depth); the figure shows water-balance / observed, the inverse."),
  "fig4", "biome_percentiles", paste("biome_percentiles: ratio_p90 and ratio_p10 = water-balance over deepest",
                                     "recorded depth at the same percentile of each biome (plotted in b); also",
                                     "the percentiles, the correlation across biomes and the slopes on the number",
                                     "of plants."),
  "fig5", "difference_print_grid",
  paste("Print grid of 2,595 x 1,147 cells over the Equal Earth world extent (about 13 km);",
        "diff_mgc_ha = this study (sum of the cell medians) minus the expanded IPCC Tier 1, Mg C per hectare",
        "of forest."),
  "fig5", "interval",
  paste("interval: panel a plots the row estimator median, area globe, error model growing with distance,",
        "version main (equal weights); the mean (lognormal) is the open circle, without interval."),
  "fig5", "median_named_regions",
  paste("median_named_regions: panel d plots the region 'Africa, Tropical Rainforest zone, biome 1 (figure 5d)',",
        "comparison expanded: ours_pgc of the median (filled point) and of the mean (open circle), other_pgc",
        "(expanded IPCC)."),
  "fig5", "stock_test",
  paste("stock_test: sum of the predicted over the sum of the measured belowground biomass at the forest test",
        "points of the runs (stock_bias; median and 5th-95th percentiles over the runs). Panel e plots the set",
        "expanded (estimates ours_median, ours_mean, biome_median, ipcc_expanded) and the IPCC strict on the set",
        "strict, subsets forest and tropical_moist_forest; stock_test_runs holds the runs."),
  "ed_fig10", "biome_ratios",
  paste("biome_ratios: sums by biome and AOA (Pg C). The matrix shows, over the ten biomes with most forest AGB,",
        "this study as ours_median / ours_agb (sum of the cell medians, since 2026-12-01), the IPCC as",
        "strict / strict_agb and expanded / expanded_agb, Spawn as spawn / spawn_agb and Huang as",
        "huang_mapped / huang_own_agb."),
  "fig6", "gaps", paste("Maps a-c show the distance of each cell of the 250 m domain to the nearest site;",
                        "gaps holds the land share by distance class (a-c), the tropical shares (e) and",
                        "the shares of depth sites with one plant (f)."),
  "ed_fig2", "map_classes", note_map,
  "ed_fig5", "map_classes", note_map,
  "ed_fig8", "distances", paste("distances: one row per distance (km) of each distribution; what = sample-to-sample,",
                                "prediction-to-sample or CV-distances (test point to training site, by run)."),
  "ed_fig9", "statistics", paste("statistics: rho_bio15 and rho_bio12 (overall and |group:) for b and c;",
                                 "bio15_quintile_ for d; value = max or median. The table holds ln(observed /",
                                 "water-balance depth); panels b-d show ln(water-balance / observed depth), the same",
                                 "values with the sign changed.")
)

stop_if_missing(file.path(dir_o, setdiff(unique(spec_tbl$table), c("print", "distances"))))
stop_if_missing(c(f_print, f_dist, f_src, f_loc))
if (any(nchar(spec_tbl$sheet) > 31)) stop("sheet names longer than 31 characters")
ensure_dir(dir_out)

# terms of the sites -----------------------------------------------------------

# the study column is not in the workbooks
site_terms <- read_site_terms(resp_info$target_var, f_src) %>% dplyr::select(-study)
loc_xy <- read_csv_pt(f_loc) %>%
  dplyr::transmute(target_var, sample_id = as.character(sample_id), latitude, longitude)
# a sheet of sites with its source, terms and DOI; the coordinates of
# holdout_location_biomes.csv when the table has none; values not
# redistributed blanked
add_terms <- function(d) {
  d$sample_id <- as.character(d$sample_id)
  if (!"target_var" %in% names(d)) d$target_var <- "rooting_depth"
  if (!"latitude" %in% names(d)) {
    d <- d %>% dplyr::left_join(loc_xy, by = c("target_var", "sample_id"))
  }
  d <- d %>% dplyr::left_join(site_terms, by = c("target_var", "sample_id"))
  if (anyNA(d$terms)) stop(sum(is.na(d$terms)), " sites without terms (no source in the source tables)")
  blank <- !d$redistribute
  # observed and obs_log: the observed value of the sites of Extended Data
  # Fig. 1
  value_cols <- intersect(c("value", "obs_med_m", "obs_max_m", "observed", "obs_log"), names(d))
  for (cc in value_cols) d[[cc]][blank] <- NA
  d$note <- ifelse(blank, "value not redistributed (Arctic LTER data policy); available from the source", NA)
  d %>% dplyr::select(-redistribute)
}
# a sheet of statistics of the sites of Extended Data Fig. 1 (the bins):
# stop if a statistic of the observed value equals the value of a site that
# is not redistributed (both tables rounded to 6 decimals by their script)
check_restricted <- function(d) {
  s <- read_csv_pt(file.path(dir_o, "figures", "figED_performance_classic_sites.csv")) %>%
    dplyr::mutate(sample_id = as.character(sample_id)) %>%
    dplyr::left_join(site_terms %>% dplyr::select(target_var, sample_id, redistribute),
                     by = c("target_var", "sample_id")) %>%
    dplyr::filter(!redistribute)
  for (k in seq_len(nrow(s))) {
    v <- unlist(d[d$target_var == s$target_var[k], c("obs_median", "obs_p25", "obs_p75")])
    if (any(abs(v - s$observed[k]) < 1e-6)) {
      stop("a statistic of the bins equals the value of ", s$sample_id[k], ", which is not redistributed")
    }
  }
  d
}

# readers ---------------------------------------------------------------------

read_one <- function(s) {
  if (s$table == "print") {
    # Fig. 5c as drawn (same filter and formula as the figure; the sum of the
    # cell medians bgb_ours since round 1 of the co-authors, 2026-12-01, was
    # bgb_ours_mean)
    d <- arrow::read_parquet(f_print) %>%
      dplyr::filter(n_forest > 0, agb_ours > 0, agb_exp > 0) %>%
      dplyr::transmute(row, col, n_forest,
                       diff_mgc_ha = round((bgb_ours / agb_ours - bgb_exp / agb_exp) * agb / (n_forest * 6.25), 3))
  } else if (s$table == "distances") {
    # km to the metre: full doubles made the workbooks large
    d <- arrow::read_parquet(f_dist) %>%
      dplyr::mutate(dist_km = round(dist_km, 3))
  } else {
    d <- read_csv_pt(file.path(dir_o, s$table))
  }
  if (!is.na(s$filter_col)) {
    if (!s$filter_col %in% names(d)) stop(s$table, ": no column ", s$filter_col)
    d <- d[as.character(d[[s$filter_col]]) %in% s$filter_val, , drop = FALSE]
  }
  if (s$table %in% site_tables) d <- add_terms(d)
  if (s$table %in% aggregate_tables) d <- check_restricted(d)
  if (nrow(d) == 0) stop(s$item, " / ", s$sheet, ": no rows")
  if (nrow(d) >= 1048576) stop(s$item, " / ", s$sheet, ": too many rows for Excel")
  tibble::as_tibble(d)
}

# workbooks -------------------------------------------------------------------

log_tbl <- dplyr::bind_rows(lapply(unique(spec_tbl$item), function(it) {
  sp <- spec_tbl %>% dplyr::filter(item == it)
  sheets <- lapply(seq_len(nrow(sp)), function(k) read_one(sp[k, ]))
  names(sheets) <- sp$sheet
  readme <- sp %>%
    dplyr::transmute(panels, sheet,
                     source = ifelse(table %in% c("print", "distances"),
                                     ifelse(table == "print", "figures/data/n8_print_sums.parquet",
                                            "tables/distance_diagnostic_points.parquet"), table),
                     script = paste0("scripts/", script)) %>%
    dplyr::left_join(notes_tbl %>% dplyr::filter(item == it) %>% dplyr::select(-item), by = "sheet")
  f_out <- file.path(dir_out, paste0("source_data_", it, ".xlsx"))
  writexl::write_xlsx(c(list(readme = readme), sheets), f_out)
  tibble::tibble(item = it, sheet = sp$sheet, rows = vapply(sheets, nrow, integer(1)),
                 columns = vapply(sheets, ncol, integer(1)), source = readme$source)
}))
write_csv_project(log_tbl, file.path(dir_out, "source_data_log.csv"))

# check ----------------------------------------------------------------------
# expected: 16 workbooks (fig1 to fig6, ed_fig1 to ed_fig10); ed_fig1: sites
# 2,746 rows with the observed value of Anaktuvuk blank, bins 30 rows,
# summary 24 rows, runs 300 rows; the site sheets of ed_fig3 and ed_fig4
# with 2,746 sites (1,843 + 202 + 701; 273 of CForBioData; one blank value,
# Anaktuvuk); fig4 and ed_fig9 statistics only with set "complete"; fig2 and
# ed_fig5 with 21 class rows each; the print grid of Fig. 5c with
# diff_mgc_ha of this study by the cell medians (mostly below 0); fig5 with
# the sheets of 08_carbon_median_total.R and the stock test; distances of
# ed_fig8 near 100,000 rows

print(log_tbl, n = Inf, width = Inf)
message("workbooks: ", length(unique(log_tbl$item)), " in ", dir_out)
