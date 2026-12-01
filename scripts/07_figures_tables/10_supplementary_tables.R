rm(list = ls()); gc()

# Supplementary Tables 1, 5, 7, 8 and 9: the global representations
# recalibrated (1), the covariates (5), the performance in the 100 spatial
# hold-out runs (7), the performance by biome (8) and the classes of
# distance to the training data (9).
#
# (a) Supplementary Table 5: the covariates of the root models with the
#     readable name of the figures, the BIO code, the SCORPAN group, the
#     dataset, the unit, the maps for which the layer was not a candidate
#     and, per map, the share of the final-model importance (%; permutation
#     importance as a share of the positive total, as in Extended Data Fig.
#     1; empty when the RFE did not select the layer for that map). Rows: the
#     layers the models could use, catalog.csv plus catalog_added.csv
#     without the two layers made from root data (147 rows; the ratio model
#     also left out aboveground biomass and canopy height, column
#     excluded_from). Same columns and rules as Table S1 of the soil fungi
#     article, so that both describe the shared stack the same way: dataset
#     and unit of the layers of catalog.csv are read from that table (one
#     copy of that work), those of the three layers added for the roots are
#     written below. Ranges and periods with the en dash in dataset and unit
#     ("m-2" stays, a unit exponent). The maps are named as in the text
#     (resp_info$label: "Maximum rooting depth", "D95", "Root:shoot ratio"),
#     not by the abbreviations RDmax and R:S, which the text does not use:
#     the share columns are written "<property>, share of importance (%)"
#     and excluded_from names the map the same way (several maps would be
#     joined by "; ", the names holding commas); the share_27_<abbrev> names
#     stay inside the script. The other headers stay those of the fungi
#     table
# (b) Supplementary Table 7: per map, the median and the P5-P95 of each
#     metric over the 100 runs (test data), as the thin lines of Fig. 3. The
#     three maps are modelled on the natural log of the value, so MAE, RMSE
#     and the widths of the intervals are on that scale (ln); MAE skill =
#     100 x (1 - MAE / MAE of the training mean of the run); NSE with the
#     declustering weights renormalized in each test set; weighted coverage
#     of each run from 03_modeling/05_holdout_metrics.R. A row per metric, a
#     column per map, "median (P5 to P95)" in English with decimal point, and
#     a long CSV with the numbers
# (c) Supplementary Table 8: error and coverage by biome group and biome, the
#     test predictions of the 100 runs pooled; bias as a multiplicative
#     factor (exp of the mean ln error), median relative width of the 90 %
#     interval in the original unit, (q95 - q05) / median. Rows: All, then
#     each biome group with its WWF biomes 1 to 14; a group of one biome is
#     the row of that biome; a biome without test sites is kept with 0 and
#     dashes (no ratio site in tropical grasslands, for example). Sites in
#     WWF "Lakes" polygons and coastal sites outside every polygon count in
#     All only. Counts and metrics written as numbers, rounded (counts
#     whole, coverage and MAE skill 1 decimal, the others 2), with the
#     decimal comma of every CSV of the project, not as English text: a
#     reader that turns the comma into the decimal mark read the text
#     "1,843" as 1.843. The en dash stays in the cells of a biome without
#     test locations (the na of the writer), so the columns stay numeric
# (d) Supplementary Table 1: the global representations of Fig. 1
#     recalibrated, from the tables of
#     05_representations/03_benchmark_extensions.R (nothing is recomputed:
#     medians and P5 to P95 over the runs). One row per representation of
#     Fig. 1 in its order (Han, Lusk, Stocker, Fan; ISLSCP II; Huang, Spawn,
#     Ma on all its points and outside its training data, IPCC strict and
#     expanded), and after the four of the depth two rows for Stocker et al.
#     against the deepest root at the complete sites of Fig. 4 and Fan et
#     al. against the deepest root at the complete sites with Fan. Columns:
#     Spearman correlation of the published version (a level shift does not
#     change it); weighted NSE as published, level corrected (ln obs = a +
#     ln rep) and with the linear correction (ln obs = a + b ln rep), both
#     fitted on the training locations of each run; the slope b; the runs
#     with the published NSE above 0, those in which the biome table
#     (median) beats the published version (paired weighted NSE) and those
#     in which the corrected versions are above the biome table. Cells as
#     Table S7; the en dash where a row has no value (the two rows against
#     the deepest root have no recalibration nor biome table)
# (e) Supplementary Table 9: test points, blocks and sites per class of
#     distance to the nearest training location and run, their shares and
#     the share of the mapped land in each class, for the three maps, from
#     distance_class_counts.csv of 03_modeling/08_model_diagnostics.R (the
#     classes and the rule of 03_modeling/06_error_with_distance.R). One row
#     per property and class (21 rows); counts per run as "median (P5 to
#     P95)", whole numbers; runs with test points as "k of n"; pooled counts
#     and shares as numbers (as Table S8), shares with one decimal; "Shown
#     in Fig. 3": yes where the class has test points from at least 10
#     blocks over the runs, the rule that Fig. 3 draws (the script stops if
#     the flag differs from enough_blocks of error_by_distance.csv)
# Numbers as written in the text cells (Tables S1, S7 and S9): negative
# numbers with the minus sign, ranges with "to", the en dash for empty
# cells.
#
# The other supplementary tables are written by their analysis steps, as
# copies with headers for the reader: Table 2, table_s_sources.csv, and
# Table 3, table_s_compilation_flow.csv (02_responses/05_compilation_flow.R);
# Table 6, table_s_interval_score.csv (03_modeling/05_holdout_metrics.R);
# Table 10, table_s_ipcc_table44.csv and table_s_ipcc_strata.csv
# (06_applications/03_ipcc_lookup.R). Table 4 (screening of root
# properties) comes from the screening, not part of this repository.
#
# usage: source() after 03_modeling/05_holdout_metrics.R,
#   03_modeling/06_error_with_distance.R, 03_modeling/07_importance_ale.R,
#   03_modeling/08_model_diagnostics.R and
#   05_representations/03_benchmark_extensions.R; runs in seconds
# inputs: the stack catalogs (read_stack_catalog); Table S1 of the soil
#   fungi article (scripts/05_figures_tables/09_tableS1_covariates.R of the
#   global_soil_fungi repository, table_s1_covariates.csv; layer, name,
#   dataset and unit are read), placed by hand in
#   paths$roots_raw/fungi_table_s1; paths$tables/importance_predictors.csv
#   (03_modeling/07_importance_ale.R); paths$outputs/
#   performance_models_final/qrf/<target_var>/performance/csv/
#   <target_var>_performance.csv (03_modeling/03_spatial_holdout.R);
#   paths$tables/holdout_coverage_weighted.csv and holdout_by_biome.csv
#   (03_modeling/05_holdout_metrics.R); paths$tables/
#   representations_recalibrated_summary.csv, representations_table_wins.csv
#   and representations_deepest_root_summary.csv
#   (05_representations/03_benchmark_extensions.R); paths$tables/
#   distance_class_counts.csv (03_modeling/08_model_diagnostics.R) and
#   error_by_distance.csv (03_modeling/06_error_with_distance.R)
# outputs (paths$tables):
#   table_s_covariates.csv          Supplementary Table 5
#   table_s_performance.csv         Supplementary Table 7: Metric, then a
#                                   column per map
#   table_s_performance_long.csv    target_var, abbrev, metric, label, kind,
#                                   n_runs, median, q05, q25, q75, q95
#   table_s_performance_biomes.csv  Supplementary Table 8: Property, Group,
#                                   Biome, then the metrics
#   table_s_representations_recalibrated.csv  Supplementary Table 1
#   table_s_distance_classes.csv    Supplementary Table 9
# supports: Supplementary Tables 1, 5, 7, 8 and 9; Methods "Validation"
#   (test sets of 463 sites in 124 blocks, 46 in 36 and 170 in 77)

library(dplyr)
library(tidyr)
library(readr)
library(tibble)

source(file.path(getOption("root_systems.root", "."), "scripts/00_config.R"))
source(file.path(project_root, "scripts/functions/roots_figure.R"))
source(file.path(project_root, "scripts/functions/roots_model.R"))

options(scipen = 999)

# settings -------------------------------------------------------------------

targets <- resp_info$target_var
# Table S1 of the soil fungi article (the name of the public fungi
# repository first, then that of the working tree of the fungi article)
file_fungi_s1 <- file.path(paths$roots_raw, "fungi_table_s1", c("table_s1_covariates.csv", "table_s_covariates.csv"))
file_imp <- file.path(paths$tables, "importance_predictors.csv")
f_perf <- function(t) {
  file.path(paths$outputs, "performance_models_final", "qrf", t, "performance", "csv", paste0(t, "_performance.csv"))
}
f_covw <- file.path(paths$tables, "holdout_coverage_weighted.csv")
f_biome <- file.path(paths$tables, "holdout_by_biome.csv")
f_recal <- file.path(paths$tables, "representations_recalibrated_summary.csv")
f_wins <- file.path(paths$tables, "representations_table_wins.csv")
f_deep <- file.path(paths$tables, "representations_deepest_root_summary.csv")
f_counts <- file.path(paths$tables, "distance_class_counts.csv")
f_err <- file.path(paths$tables, "error_by_distance.csv")
n_selected_expected <- c(rooting_depth = 66, d95_extrapolated = 18, root_shoot_ratio = 48)
n_runs_expected <- 100

# Table S1: the blocks of 05_representations/03_benchmark_extensions.R in the
# order of the rows, with the property of each
block_info <- tibble::tribble(
  ~block,              ~representation, ~property,
  "rdmax_common",      "han",           "Maximum rooting depth",
  "rdmax_common",      "lusk",          "Maximum rooting depth",
  "rdmax_common",      "stocker",       "Maximum rooting depth",
  "rdmax_fan",         "fan",           "Maximum rooting depth",
  "d95_common",        "islscp",        "D95",
  "rs_common",         "huang",         "Root:shoot ratio",
  "rs_common",         "spawn",         "Root:shoot ratio",
  "rs_ma2021",         "ma2021",        "Root:shoot ratio",
  "rs_ma2021_outside", "ma2021",        "Root:shoot ratio",
  "rs_ipcc_strict",    "ipcc_strict",   "Root:shoot ratio",
  "rs_ipcc_expanded",  "ipcc_expanded", "Root:shoot ratio"
)
# the two rows against the deepest root: set and product of the same
# script, label of the row
deep_info <- tibble::tribble(
  ~set,           ~product,  ~label,
  "fig4_stocker", "stocker", "Stocker et al. 2023, against the deepest root (complete sites of Fig. 4)",
  "complete_fan", "fan",     "Fan et al. 2017, against the deepest root (complete sites with Fan)"
)
# headers of Table S1, in the order of the columns
hdr_s9 <- c(property = "Property", representation = "Representation", runs = "Runs",
            n = "Test points per run (median)",
            spearman = "Spearman correlation, as published",
            nse_raw = "Weighted NSE, as published",
            nse_lvl = "Weighted NSE, level corrected",
            nse_lin = "Weighted NSE, linear correction",
            slope = "Slope b of the linear correction",
            runs_pos = "Runs with weighted NSE above 0, as published",
            runs_table = "Runs in which the biome table (median) beats the published version",
            runs_lvl = "Runs above the biome table (median), level corrected",
            runs_lin = "Runs above the biome table (median), linear correction")

# Table S9: the distance classes of 03_modeling/06_error_with_distance.R
# (its labels) as written in the table, with the en dash, the thousands
# comma and the signs
class_lab <- c("< 50" = "< 50", "50-100" = "50\u2013100", "100-200" = "100\u2013200", "200-400" = "200\u2013400",
               "400-800" = "400\u2013800", "800-1600" = "800\u20131,600", ">= 1600" = "\u2265 1,600")

# dataset of the source folders of the three layers added for the roots
# (references in catalog_added.csv: Gruber 2012, Shangguan et al. 2017, Fan
# et al. 2017), written as the datasets of the fungi table; a source folder
# of an added layer not here stops the script
dataset_added <- c(
  permafrost_zonation_gruber = "Global permafrost zonation index (Gruber)",
  depth_to_bedrock_shangguan = "Depth to bedrock (Shangguan et al.)",
  water_table_depth_fan = "Global water table depth (Fan et al.)"
)
# their units in the table (the catalog has a description of the unit; the
# meaning goes to the caption)
unit_added <- c(
  permafrost_zonation_index = "index (0-1)",
  bedrock_depth = "cm",
  water_table_depth = "m"
)

# rows of Table S7, in this order. kind, how a value is written: count, a
# whole number (one number when P5 = median = P95, as the blocks); skill, 2
# decimals; pct, 1 decimal; unit, 3 significant digits (ln scale); runs, a
# count over the runs written as "k of n"
metric_info <- tibble::tribble(
  ~metric,          ~label,                                                        ~kind,
  "n_train",        "Training locations",                                          "count",
  "n_test",         "Test locations",                                              "count",
  "n_train_blocks", "Training blocks (2\u00b0 \u00d7 2\u00b0)",                    "count",
  "n_test_blocks",  "Test blocks (2\u00b0 \u00d7 2\u00b0)",                        "count",
  "n_selected",     "Selected predictors",                                         "count",
  "ccc_test",       "CCC",                                                         "skill",
  "r2_test",        "R\u00b2",                                                     "skill",
  "nse_test",       "NSE",                                                         "skill",
  "nse_positive",   "Runs with NSE above 0",                                       "runs",
  "mae_test",       "MAE (ln)",                                                    "unit",
  "rmse_test",      "RMSE (ln)",                                                   "unit",
  "mae_skill",      "MAE skill (%)",                                               "pct",
  "cov50_test",     "Coverage of the 50% interval (%)",                            "pct",
  "cov90_test",     "Coverage of the 90% interval (%)",                            "pct",
  "width50_test",   "Width of the 50% interval (ln)",                              "unit",
  "width90_test",   "Width of the 90% interval (ln)",                              "unit",
  "ccc_test_w",     "CCC, declustering weights",                                   "skill",
  "nse_test_w",     "NSE, declustering weights",                                   "skill",
  "nse_w_positive", "Runs with NSE above 0, declustering weights",                 "runs",
  "mae_test_w",     "MAE (ln), declustering weights",                              "unit",
  "rmse_test_w",    "RMSE (ln), declustering weights",                             "unit",
  "cov50_w",        "Coverage of the 50% interval (%), declustering weights",      "pct",
  "cov90_w",        "Coverage of the 90% interval (%), declustering weights",      "pct"
)
# metrics with a value per run in the run tables (the weighted coverage
# comes summarised from 05_holdout_metrics.R; the "runs" rows are counts)
per_run <- setdiff(metric_info$metric[metric_info$kind != "runs"], c("cov50_w", "cov90_w"))

# numbers as written in the tables: English, decimal point, minus sign
dash <- "\u2013"
dec3 <- function(x) ifelse(is.finite(x) & x != 0, pmax(0, 2 - floor(log10(abs(x)))), 2)
fmt_en <- function(x, kind, d = 2) {
  s <- switch(kind,
              count = formatC(round(x), format = "f", digits = 0, big.mark = ","),
              skill = formatC(x, format = "f", digits = 2),
              pct = formatC(x, format = "f", digits = 1),
              unit = formatC(round(x, d), format = "f", digits = d, big.mark = ","))
  # a value that rounds to zero is written without sign; other negatives
  # take the minus sign
  s <- sub("^-(0(\\.0*)?)$", "\\1", s)
  sub("^-", "\u2212", s)
}
# Table S8 as numbers, rounded to the decimals of the text cells of Table
# S7; "+ 0" turns a rounded -0 into 0
round_num <- function(x, d) round(x, d) + 0
# a cell of Table S7; d: decimals of the unit rows, those of the median, so
# the three numbers of a cell line up
cell <- function(med, lo, hi, kind, n) {
  if (kind == "runs") return(paste0(med, " of ", n))
  if (kind == "count" && isTRUE(all.equal(c(lo, hi), c(med, med)))) return(fmt_en(med, kind))
  d <- dec3(med)
  paste0(fmt_en(med, kind, d), " (", fmt_en(lo, kind, d), " to ", fmt_en(hi, kind, d), ")")
}
# cells of Table S1: two decimals as the skill rows of Table S7 (minus sign,
# no sign on a value that rounds to zero), "median (P5 to P95)", runs as
# "k of n", the en dash where a row has no value; test points per run with
# one decimal only when the median is not whole
cell_s9 <- function(med, lo, hi) {
  ifelse(is.na(med), dash, paste0(fmt_en(med, "skill"), " (", fmt_en(lo, "skill"), " to ", fmt_en(hi, "skill"), ")"))
}
runs_of <- function(k, n) ifelse(is.na(k), dash, paste0(k, " of ", n))
n_txt <- function(x) ifelse(x %% 1 == 0, sprintf("%.0f", x), sprintf("%.1f", x))
# cells of Table S9: counts as Table S7, whole numbers with the thousands
# comma, "median (P5 to P95)"
cnt <- function(x) formatC(round(x), format = "d", big.mark = ",")
cell_s10 <- function(med, lo, hi) paste0(cnt(med), " (", cnt(lo), " to ", cnt(hi), ")")
write_out <- function(x, name, na = "NA") {
  write_csv_project(x, file.path(paths$tables, name), na = na)
  message(name, " (", nrow(x), " rows)")
}

file_fungi_s1 <- file_fungi_s1[file.exists(file_fungi_s1)][1]
if (is.na(file_fungi_s1)) {
  stop("Table S1 of the soil fungi article not found in ", file.path(paths$roots_raw, "fungi_table_s1"))
}
stop_if_missing(c(file_imp, vapply(targets, f_perf, character(1)), f_covw, f_biome, f_recal, f_wins, f_deep,
                  f_counts, f_err))

# (a) covariates ----------------------------------------------------------------

# candidate layers of each map, as the final model and the hold-out had them
cand <- lapply(stats::setNames(targets, targets), final_layers)
layers <- unique(unlist(cand, use.names = FALSE))
cat_all <- read_stack_catalog(250)
off <- setdiff(layers, cat_all$layer)
if (length(off) > 0) stop("candidate layers not in the stack catalog: ", paste(off, collapse = ", "))

# dataset and unit: the fungi table for the layers of catalog.csv, the
# settings above for the added ones
s1f <- read_csv_pt(file_fungi_s1) %>%
  dplyr::select(layer, name_fungi = name, dataset, unit)
added <- cat_all %>%
  dplyr::filter(as.character(added) == "TRUE") %>%
  dplyr::select(layer, source)
miss <- c(setdiff(added$source, names(dataset_added)), setdiff(added$layer, names(unit_added)))
if (length(miss) > 0) stop("added source or layer without a dataset or unit: ", paste(miss, collapse = ", "))
info <- dplyr::bind_rows(
  s1f %>% dplyr::filter(!layer %in% added$layer) %>% dplyr::select(layer, dataset, unit),
  added %>% dplyr::transmute(layer, dataset = unname(dataset_added[source]), unit = unname(unit_added[layer]))
)
miss <- setdiff(layers, info$layer)
if (length(miss) > 0) stop("candidate layers without dataset and unit: ", paste(miss, collapse = ", "))

# share of the final-model importance, a column per map
imp <- read_csv_pt(file_imp) %>%
  dplyr::select(target_var, predictor, share)
off <- setdiff(imp$predictor, layers)
if (length(off) > 0) stop("predictors of the final models that were not candidates: ", paste(off, collapse = ", "))
wide <- imp %>%
  dplyr::mutate(abbrev = factor(resp_info$abbrev[match(target_var, resp_info$target_var)], levels = resp_info$abbrev),
                share = round(share, 2)) %>%
  dplyr::select(predictor, abbrev, share) %>%
  tidyr::pivot_wider(names_from = abbrev, values_from = share, names_prefix = "share_27_", names_expand = TRUE)

# maps for which a layer was not a candidate, by the names of the text
# (header)
excluded <- vapply(layers, function(l) {
  paste(resp_info$label[match(targets, resp_info$target_var)][!vapply(cand, function(x) l %in% x, logical(1))],
        collapse = "; ")
}, character(1))

tab_cov <- tibble::tibble(layer = layers) %>%
  dplyr::left_join(info, by = "layer") %>%
  dplyr::mutate(scorpan = scorpan_of(layer),
                name = predictor_label(layer, cat_all),
                # BIO code without the zero (BIO8, the official form)
                code = "",
                code = replace(code, grepl("^chelsa_bio", layer),
                               paste0("BIO", as.integer(sub("^chelsa_bio", "", layer[grepl("^chelsa_bio", layer)])))),
                excluded_from = unname(excluded[layer])) %>%
  dplyr::left_join(wide, by = c("layer" = "predictor")) %>%
  dplyr::mutate(n_responses = rowSums(!is.na(dplyr::across(dplyr::starts_with("share_27_")))),
                scorpan = factor(scorpan, levels = scorpan_order)) %>%
  dplyr::arrange(scorpan, dataset, layer) %>%
  dplyr::select(scorpan, name, code, layer, dataset, unit, excluded_from, n_responses, dplyr::starts_with("share_27_"))
if (anyNA(tab_cov$scorpan)) {
  stop("layer without a SCORPAN group: ", paste(tab_cov$layer[is.na(tab_cov$scorpan)], collapse = ", "))
}
if (anyNA(tab_cov$dataset) || anyNA(tab_cov$unit)) stop("layer without dataset or unit")
# ranges and periods with the en dash
en_range <- function(x) gsub("([0-9])-([0-9])", "\\1\u2013\\2", x)
n_hyphen <- sum(grepl("[0-9]-[0-9]", c(tab_cov$dataset, tab_cov$unit)))
tab_cov <- tab_cov %>% dplyr::mutate(dataset = en_range(dataset), unit = en_range(unit))

# the share columns by the names of the text in the written table only
# (header): new name = "<property>, share of importance (%)"
share_names <- stats::setNames(paste0("share_27_", resp_info$abbrev),
                               paste0(resp_info$label, ", share of importance (%)"))
tab_cov_out <- tab_cov %>%
  dplyr::rename(dplyr::all_of(share_names)) %>%
  # every header for the reader (2026-12-01, writing chat); n_responses is
  # the number of the three final models that use the layer
  dplyr::rename(`SCORPAN group` = scorpan, `Name` = name, `Code` = code, `Layer` = layer, `Dataset` = dataset,
                `Unit` = unit, `Excluded from` = excluded_from, `Models using it (of 3)` = n_responses)
write_out(tab_cov_out, "table_s_covariates.csv", na = "")

# (b) performance in the 100 runs ----------------------------------------------

perf <- dplyr::bind_rows(lapply(targets, function(t) {
  read_csv_pt(f_perf(t)) %>% dplyr::mutate(target_var = t)
})) %>%
  dplyr::mutate(mae_skill = 100 * (1 - mae_test / mae_null_test),
                cov50_test = 100 * cov50_test, cov90_test = 100 * cov90_test)
miss <- setdiff(per_run, names(perf))
if (length(miss) > 0) stop("metrics not in the run tables: ", paste(miss, collapse = ", "))

long_runs <- perf %>%
  dplyr::select(target_var, dplyr::all_of(per_run)) %>%
  tidyr::pivot_longer(-target_var, names_to = "metric", values_to = "v") %>%
  dplyr::group_by(target_var, metric) %>%
  dplyr::summarise(n_runs = sum(is.finite(v)),
                   median = stats::median(v, na.rm = TRUE),
                   q05 = stats::quantile(v, 0.05, na.rm = TRUE, names = FALSE),
                   q25 = stats::quantile(v, 0.25, na.rm = TRUE, names = FALSE),
                   q75 = stats::quantile(v, 0.75, na.rm = TRUE, names = FALSE),
                   q95 = stats::quantile(v, 0.95, na.rm = TRUE, names = FALSE),
                   .groups = "drop")
# weighted coverage of each run, summarised by 05_holdout_metrics.R (the data
# of Fig. 3c)
covw <- read_csv_pt(f_covw)
long_covw <- covw %>%
  dplyr::filter(metric %in% c("cov50_w", "cov90_w")) %>%
  dplyr::transmute(target_var, metric, n_runs = runs, median, q05 = p05, q25 = p25, q75 = p75, q95 = p95)
# runs with a positive NSE, plain and weighted; "median" holds the count, so
# the long CSV keeps one shape
long_pos <- perf %>%
  dplyr::group_by(target_var) %>%
  dplyr::summarise(n_runs = dplyr::n(),
                   nse_positive = sum(nse_test > 0, na.rm = TRUE),
                   nse_w_positive = sum(nse_test_w > 0, na.rm = TRUE), .groups = "drop") %>%
  tidyr::pivot_longer(c(nse_positive, nse_w_positive), names_to = "metric", values_to = "median") %>%
  dplyr::mutate(q05 = NA_real_, q25 = NA_real_, q75 = NA_real_, q95 = NA_real_)
long <- dplyr::bind_rows(long_runs, long_covw, long_pos) %>%
  dplyr::left_join(metric_info, by = "metric") %>%
  dplyr::mutate(abbrev = resp_info$abbrev[match(target_var, resp_info$target_var)]) %>%
  dplyr::arrange(match(target_var, targets), match(metric, metric_info$metric))
if (nrow(long) != nrow(metric_info) * length(targets) || anyNA(long$kind)) {
  stop("rows of Table S7 not one per metric and map")
}
long$text <- vapply(seq_len(nrow(long)), function(i) {
  cell(long$median[i], long$q05[i], long$q95[i], long$kind[i], long$n_runs[i])
}, character(1))

# a row per metric, a column per map with the name of the figures
header <- stats::setNames(resp_info$label, resp_info$target_var)
tab_runs <- long %>%
  dplyr::mutate(property = factor(header[target_var], levels = header)) %>%
  dplyr::select(metric, label, property, text) %>%
  tidyr::pivot_wider(names_from = property, values_from = text, names_sort = TRUE) %>%
  dplyr::arrange(match(metric, metric_info$metric)) %>%
  dplyr::select(-metric) %>%
  dplyr::rename(Metric = label)

write_out(tab_runs, "table_s_performance.csv", na = "")
write_out(long %>% dplyr::select(target_var, abbrev, metric, label, kind, n_runs, median, q05, q25, q75, q95),
          "table_s_performance_long.csv")

# (c) by biome group and biome ----------------------------------------------------

hb <- read_csv_pt(f_biome)
off <- setdiff(hb$name[hb$level == "biome group"], biome_group_order)
if (length(off) > 0) stop("biome groups not in biome_group_order: ", paste(off, collapse = ", "))
# rows: All, then each group with its biomes 1 to 14; a group of one biome
# is the row of that biome
grp_rows <- dplyr::bind_rows(lapply(biome_group_order, function(g) {
  b <- biome_info %>% dplyr::filter(biome_group == g, biome_code <= 14)
  rows_b <- tibble::tibble(group = g, biome_code = b$biome_code, level = "biome", name = b$biome)
  if (nrow(b) == 1) return(rows_b)
  dplyr::bind_rows(tibble::tibble(group = g, biome_code = NA_real_, level = "biome group", name = g), rows_b)
}))
rows_b <- dplyr::bind_rows(tibble::tibble(group = "All", biome_code = NA_real_, level = "all", name = "All"), grp_rows)
tab_b <- tidyr::expand_grid(target_var = targets, rows_b) %>%
  dplyr::left_join(hb %>% dplyr::select(target_var, level, name, n_locations, n_pred, cov50, cov90, mae_log,
                                        mae_ratio, bias_factor, relw90_median),
                   by = c("target_var", "level", "name")) %>%
  dplyr::mutate(n_locations = dplyr::coalesce(n_locations, 0), n_pred = dplyr::coalesce(n_pred, 0),
                mae_skill = 100 * (1 - mae_ratio))
# numbers, not text (header): NA, a biome without test locations, is
# written as the en dash
tab_biomes <- tab_b %>%
  dplyr::transmute(
    Property = unname(header[target_var]),
    # the group of the WWF tropical and subtropical biomes says so (2026-12-01,
    # external review: not the tropics by latitude of Table S2)
    Group = ifelse(group == "Tropical", "Tropical and subtropical (WWF biomes)", group),
    Biome = ifelse(level == "biome", biome_label_short[biome_code], ""),
    # "Sites", the word of the text (2026-12-01; was "Locations")
    Sites = as.integer(round(n_locations)),
    `Test predictions` = as.integer(round(n_pred)),
    `Coverage of the 50% interval (%)` = round_num(cov50, 1),
    `Coverage of the 90% interval (%)` = round_num(cov90, 1),
    `MAE (ln)` = round_num(mae_log, 2),
    `MAE skill (%)` = round_num(mae_skill, 1),
    `Bias (multiplicative factor)` = round_num(bias_factor, 2),
    `Relative width of the 90% interval (median)` = round_num(relw90_median, 2)
  )
write_out(tab_biomes, "table_s_performance_biomes.csv", na = dash)

# (d) global representations recalibrated ---------------------------------------

recal <- read_csv_pt(f_recal)
wins <- read_csv_pt(f_wins)
deep <- read_csv_pt(f_deep)

# one row per representation: the published version, level corrected and
# linear correction, and the runs in which the biome table wins
part <- function(e) recal %>% dplyr::filter(estimate == e)
raw <- part("raw") %>%
  dplyr::select(block, representation, label, runs, n_median, spearman_median, spearman_p05, spearman_p95,
                nse_raw_median = nse_w_median, nse_raw_p05 = nse_w_p05, nse_raw_p95 = nse_w_p95,
                runs_above_mean)
lvl <- part("level") %>%
  dplyr::select(block, representation, nse_lvl_median = nse_w_median, nse_lvl_p05 = nse_w_p05,
                nse_lvl_p95 = nse_w_p95, runs_lvl = runs_above_table_median)
lin <- part("linear") %>%
  dplyr::select(block, representation, nse_lin_median = nse_w_median, nse_lin_p05 = nse_w_p05,
                nse_lin_p95 = nse_w_p95, slope_median, slope_p05, slope_p95, runs_lin = runs_above_table_median)
r1 <- block_info %>%
  dplyr::left_join(raw, by = c("block", "representation")) %>%
  dplyr::left_join(lvl, by = c("block", "representation")) %>%
  dplyr::left_join(lin, by = c("block", "representation")) %>%
  dplyr::left_join(wins %>% dplyr::select(block, representation, runs_wins = runs, runs_table_median_better),
                   by = c("block", "representation"))
if (nrow(r1) != nrow(block_info) || anyNA(r1$nse_raw_median) || anyNA(r1$nse_lvl_median) ||
    anyNA(r1$nse_lin_median) || anyNA(r1$runs_table_median_better)) {
  stop("the tables of 03_benchmark_extensions.R without one of the 11 representations or one of its versions")
}
if (any(r1$runs != r1$runs_wins)) stop("runs of the recalibration and of the wins of the biome table differ")
tab_r1 <- r1 %>%
  dplyr::transmute(property, representation = label, runs = as.character(runs), n = n_txt(n_median),
                   spearman = cell_s9(spearman_median, spearman_p05, spearman_p95),
                   nse_raw = cell_s9(nse_raw_median, nse_raw_p05, nse_raw_p95),
                   nse_lvl = cell_s9(nse_lvl_median, nse_lvl_p05, nse_lvl_p95),
                   nse_lin = cell_s9(nse_lin_median, nse_lin_p05, nse_lin_p95),
                   slope = cell_s9(slope_median, slope_p05, slope_p95),
                   runs_pos = runs_of(runs_above_mean, runs_wins),
                   runs_table = runs_of(runs_table_median_better, runs_wins),
                   runs_lvl = runs_of(runs_lvl, runs_wins),
                   runs_lin = runs_of(runs_lin, runs_wins))

# Fan et al. and Stocker et al. against the deepest root
r2 <- deep_info %>%
  dplyr::left_join(deep %>% dplyr::filter(target == "deepest"), by = c("set", "product"))
if (nrow(r2) != 2 || anyNA(r2$nse_w_median)) stop("representations_deepest_root_summary.csv without its two rows")
# runs_pos before runs is overwritten as text (a new column masks the input
# column for the arguments after it)
tab_r2 <- r2 %>%
  dplyr::mutate(runs_pos = runs_of(runs_nse_w_above_0, runs)) %>%
  dplyr::transmute(property = "Maximum rooting depth", representation = label, runs = as.character(runs),
                   n = n_txt(n_median), spearman = cell_s9(spearman_median, spearman_p05, spearman_p95),
                   nse_raw = cell_s9(nse_w_median, nse_w_p05, nse_w_p95), nse_lvl = dash, nse_lin = dash,
                   slope = dash, runs_pos, runs_table = dash, runs_lvl = dash, runs_lin = dash)

# the rows of the depth, then the two against the deepest root, then the rest
n_depth <- sum(block_info$property == "Maximum rooting depth")
tab_s9 <- dplyr::bind_rows(tab_r1[seq_len(n_depth), ], tab_r2, tab_r1[-seq_len(n_depth), ])
if (!identical(names(tab_s9), names(hdr_s9))) stop("columns of Table S1 out of the order of the headers")
names(tab_s9) <- unname(hdr_s9)
write_out(tab_s9, "table_s_representations_recalibrated.csv", na = "")

# (e) classes of distance to the training data ----------------------------------

dc <- read_csv_pt(f_counts)
if (nrow(dc) != length(header) * length(class_lab) || !all(dc$target_var %in% names(header)) ||
    !all(dc$group %in% names(class_lab))) {
  stop("distance_class_counts.csv without the 21 rows of three properties and seven classes")
}
# the classes shown in Fig. 3: the flag of 08_model_diagnostics.R must equal
# enough_blocks of 06_error_with_distance.R (test points from >= 10 blocks)
eb <- read_csv_pt(f_err) %>%
  dplyr::filter(group %in% names(class_lab)) %>%
  dplyr::transmute(target_var, group, enough_blocks = as.logical(enough_blocks))
chk_dc <- dc %>% dplyr::left_join(eb, by = c("target_var", "group"))
if (anyNA(chk_dc$enough_blocks) || any(as.logical(chk_dc$speaks) != chk_dc$enough_blocks)) {
  stop("the classes flagged by 08_model_diagnostics.R differ from enough_blocks of 06_error_with_distance.R")
}
sums <- dc %>%
  dplyr::group_by(target_var) %>%
  dplyr::summarise(test = sum(share_test), map = sum(share_map), .groups = "drop")
if (any(abs(sums$test - 100) > 0.1) || any(abs(sums$map - 100) > 0.1)) {
  stop("shares of a property not adding to 100: ", paste(round(c(sums$test, sums$map), 2), collapse = " "))
}
tab_s10 <- dc %>%
  dplyr::mutate(p = match(target_var, names(header)), k = match(group, names(class_lab))) %>%
  dplyr::arrange(p, k) %>%
  dplyr::transmute(`Property` = unname(header[target_var]),
                   `Distance class (km)` = unname(class_lab[group]),
                   `Runs with test points` = paste0(runs_with_points, " of ", runs),
                   `Test points per run (median, P5 to P95)` = cell_s10(points_run_median, points_run_p05,
                                                                         points_run_p95),
                   `Blocks per run (median, P5 to P95)` = cell_s10(blocks_run_median, blocks_run_p05, blocks_run_p95),
                   `Test points, pooled over the runs` = test_points_total,
                   `Sites, pooled over the runs` = locations_total,
                   `Blocks, pooled over the runs` = blocks_total,
                   `Share of test points (%)` = round(share_test, 1),
                   `Share of mapped land (%)` = round(share_map, 1),
                   `Shown in Fig. 3` = ifelse(as.logical(speaks), "yes", "no"))
write_out(tab_s10, "table_s_distance_classes.csv")

# check ----------------------------------------------------------------------
# expected, (a): 147 layers (the 149 of the stack minus the two made from
# root data); candidates 147, 147 and 145; selected 66, 18 and 48 with
# shares summing to 100; biomass_agb_carbon_2010 and canopy_height with
# "Root:shoot ratio" in excluded_from; the three added layers with their
# dataset, unit and group (water table Relief, bedrock Parent material,
# permafrost Climate); the names of the layers shared with the fungi table
# equal to it; 54 cells turned to the en dash, none left; no "RDmax" or
# "R:S" in the written table. (b): 100 runs in every row; weighted NSE
# 0.21, 0.18 and 0.14; MAE skill 12.3, 9.6 and 6.4 %; runs with weighted NSE
# above 0: 100, 89 and 83; test sites 463, 46 and 170 in 124, 36 and 77
# blocks; weighted coverage of the 90 % interval 90.6, 87.6 and 88.8 %.
# (c): 18 rows per map, 8 numeric columns; All with 1,843, 202 and 701
# sites; the biomes plus the lakes and the coastal sites add up to All; 6
# rows with the metrics empty (the en dash). (d): 13 rows. (e): 21 rows

message("(a) layers: ", nrow(tab_cov), "; candidates per map: ",
        paste(names(cand), lengths(cand), sep = " ", collapse = ", "))
print(dplyr::count(tab_cov, scorpan))
print(tab_cov %>%
        tidyr::pivot_longer(dplyr::starts_with("share_27_"), names_to = "response", values_to = "share") %>%
        dplyr::group_by(response) %>%
        dplyr::summarise(selected = sum(!is.na(share)), total = round(sum(share, na.rm = TRUE), 1), .groups = "drop"))
message("selected expected: ", paste(names(n_selected_expected), n_selected_expected, sep = " ", collapse = ", "))
nm <- tab_cov %>% dplyr::inner_join(s1f %>% dplyr::select(layer, name_fungi), by = "layer")
message("names different from the fungi table: ", sum(nm$name != nm$name_fungi), " of ", nrow(nm))
message("ranges turned to the en dash: ", n_hyphen, " cells; left with the hyphen: ",
        sum(grepl("[0-9]-[0-9]", c(tab_cov$dataset, tab_cov$unit))))
# the names of the text in the written table (header)
message("written headers: ", paste(names(tab_cov_out), collapse = " | "))
n_abbrev <- sum(grepl("RDmax|R:S", c(names(tab_cov_out), as.matrix(tab_cov_out))))
if (n_abbrev > 0) stop("cells or headers with RDmax or R:S in the written Table S5: ", n_abbrev)
message("(b) runs per row: ", paste(unique(long$n_runs[long$kind != "runs"]), collapse = ", "),
        " (expected ", n_runs_expected, ")")
print(tab_runs, n = Inf, width = Inf)
message("(c) rows per map: ", paste(table(tab_b$target_var)[targets], collapse = ", "))
# Table S8 as numbers (header): the 8 metric columns numeric
n_num <- sum(vapply(tab_biomes, is.numeric, logical(1)))
if (n_num != 8) stop("Table S8 with ", n_num, " numeric columns, not 8")
message("(c) rows with a metric left empty (en dash in the CSV): ", sum(is.na(tab_biomes$`MAE (ln)`)))
print(tab_biomes, n = Inf, width = Inf)
message("(d) rows: ", nrow(tab_s9))
print(as.data.frame(tab_s9), row.names = FALSE, right = FALSE)
message("(e) rows: ", nrow(tab_s10), "; classes not shown in Fig. 3: ",
        paste(tab_s10$Property[tab_s10$`Shown in Fig. 3` == "no"],
              tab_s10$`Distance class (km)`[tab_s10$`Shown in Fig. 3` == "no"], collapse = "; "))
print(as.data.frame(tab_s10), row.names = FALSE, right = FALSE)
