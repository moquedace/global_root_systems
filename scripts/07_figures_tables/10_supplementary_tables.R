rm(list = ls()); gc()

# Supplementary Tables 3 to 5: the covariates, the performance in the 100
# spatial hold-out runs and the performance by biome.
#
# (a) Supplementary Table 3: the covariates of the root models with the
#     readable name of the figures, the BIO code, the SCORPAN group, the
#     dataset, the unit, the maps for which the layer was not a candidate
#     and, per map, the share of the final-model importance (%; permutation
#     importance as a share of the positive total, as in Extended Data Fig.
#     7; empty when the RFE did not select the layer for that map). Rows: the
#     layers the models could use, catalog.csv plus catalog_added.csv
#     without the two layers made from root data (147 rows; the ratio model
#     also left out aboveground biomass and canopy height, column
#     excluded_from). Same columns and rules as Table S1 of the soil fungi
#     article, so that both describe the shared stack the same way: dataset
#     and unit of the layers of catalog.csv are read from that table (one
#     copy of that work), those of the three layers added for the roots are
#     written below. Ranges and periods with the en dash in dataset and unit
#     ("m-2" stays, a unit exponent)
# (b) Supplementary Table 4: per map, the median and the P5-P95 of each
#     metric over the 100 runs (test data), as the thin lines of Fig. 3. The
#     three maps are modelled on the natural log of the value, so MAE, RMSE
#     and the widths of the intervals are on that scale (ln); MAE skill =
#     100 x (1 - MAE / MAE of the training mean of the run); NSE with the
#     declustering weights renormalized in each test set; weighted coverage
#     of each run from 03_modeling/05_holdout_metrics.R. A row per metric, a
#     column per map, "median (P5 to P95)" in English with decimal point, and
#     a long CSV with the numbers
# (c) Supplementary Table 5: error and coverage by biome group and biome, the
#     test predictions of the 100 runs pooled; bias as a multiplicative
#     factor (exp of the mean ln error), median relative width of the 90 %
#     interval in the original unit, (q95 - q05) / median. Rows: All, then
#     each biome group with its WWF biomes 1 to 14; a group of one biome is
#     the row of that biome; a biome without test sites is kept with 0 and
#     dashes (no ratio site in tropical grasslands, for example). Sites in
#     WWF "Lakes" polygons and coastal sites outside every polygon count in
#     All only
# Numbers as written in the tables: negative numbers with the minus sign,
# ranges with "to", the en dash for empty cells.
#
# The other supplementary tables are the CSVs of their analysis steps,
# written as they are: Table 1, compilation_summary.csv, and Table 2,
# compilation_flow.csv (02_responses/05_compilation_flow.R); Table 7,
# interval_score_summary.csv (03_modeling/05_holdout_metrics.R); Table 8,
# n8_ipcc_table44.csv and n8_ipcc_lookup.csv
# (06_applications/03_ipcc_lookup.R). Table 6 (screening of root
# properties) comes from the screening, not part of this repository.
#
# usage: source() after 03_modeling/07_importance_ale.R and
#   03_modeling/05_holdout_metrics.R; runs in seconds
# inputs: the stack catalogs (read_stack_catalog); Table S1 of the soil
#   fungi article (scripts/05_figures_tables/09_tableS1_covariates.R of the
#   global_soil_fungi repository, table_s1_covariates.csv; layer, name,
#   dataset and unit are read), placed by hand in
#   paths$roots_raw/fungi_table_s1; paths$tables/importance_predictors.csv
#   (03_modeling/07_importance_ale.R); paths$outputs/
#   performance_models_final/qrf/<target_var>/performance/csv/
#   <target_var>_performance.csv (03_modeling/03_spatial_holdout.R);
#   paths$tables/holdout_coverage_weighted.csv and holdout_by_biome.csv
#   (03_modeling/05_holdout_metrics.R)
# outputs (paths$tables):
#   table_s_covariates.csv          Supplementary Table 3
#   table_s_performance.csv         Supplementary Table 4: Metric, then a
#                                   column per map
#   table_s_performance_long.csv    target_var, abbrev, metric, label, kind,
#                                   n_runs, median, q05, q25, q75, q95
#   table_s_performance_biomes.csv  Supplementary Table 5: Property, Group,
#                                   Biome, then the metrics
# supports: Supplementary Tables 3, 4 and 5; Methods "Validation" (test
#   sets of 463 sites in 124 blocks, 46 in 36 and 170 in 77)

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
n_selected_expected <- c(rooting_depth = 66, d95_extrapolated = 18, root_shoot_ratio = 48)
n_runs_expected <- 100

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

# rows of Table S4, in this order. kind, how a value is written: count, a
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
fmt_or_dash <- function(x, kind, d = 2) ifelse(is.na(x), dash, fmt_en(x, kind, d))
# a cell of Table S4; d: decimals of the unit rows, those of the median, so
# the three numbers of a cell line up
cell <- function(med, lo, hi, kind, n) {
  if (kind == "runs") return(paste0(med, " of ", n))
  if (kind == "count" && isTRUE(all.equal(c(lo, hi), c(med, med)))) return(fmt_en(med, kind))
  d <- dec3(med)
  paste0(fmt_en(med, kind, d), " (", fmt_en(lo, kind, d), " to ", fmt_en(hi, kind, d), ")")
}
write_out <- function(x, name, na = "NA") {
  write_csv_project(x, file.path(paths$tables, name), na = na)
  message(name, " (", nrow(x), " rows)")
}

file_fungi_s1 <- file_fungi_s1[file.exists(file_fungi_s1)][1]
if (is.na(file_fungi_s1)) {
  stop("Table S1 of the soil fungi article not found in ", file.path(paths$roots_raw, "fungi_table_s1"))
}
stop_if_missing(c(file_imp, vapply(targets, f_perf, character(1)), f_covw, f_biome))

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

# maps for which a layer was not a candidate
excluded <- vapply(layers, function(l) {
  paste(resp_info$abbrev[match(targets, resp_info$target_var)][!vapply(cand, function(x) l %in% x, logical(1))],
        collapse = ", ")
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

write_out(tab_cov, "table_s_covariates.csv", na = "")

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
  stop("rows of Table S4 not one per metric and map")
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
tab_biomes <- tab_b %>%
  dplyr::transmute(
    Property = unname(header[target_var]),
    Group = group,
    Biome = ifelse(level == "biome", biome_label_short[biome_code], ""),
    Locations = fmt_en(n_locations, "count"),
    `Test predictions` = fmt_en(n_pred, "count"),
    `Coverage of the 50% interval (%)` = fmt_or_dash(cov50, "pct"),
    `Coverage of the 90% interval (%)` = fmt_or_dash(cov90, "pct"),
    `MAE (ln)` = fmt_or_dash(mae_log, "unit", 2),
    `MAE skill (%)` = fmt_or_dash(mae_skill, "pct"),
    `Bias (multiplicative factor)` = fmt_or_dash(bias_factor, "unit", 2),
    `Relative width of the 90% interval (median)` = fmt_or_dash(relw90_median, "unit", 2)
  )
write_out(tab_biomes, "table_s_performance_biomes.csv", na = "")

# check ----------------------------------------------------------------------
# expected, (a): 147 layers (the 149 of the stack minus the two made from
# root data); candidates 147, 147 and 145; selected 66, 18 and 48 with
# shares summing to 100; biomass_agb_carbon_2010 and canopy_height with
# "R:S" in excluded_from; the three added layers with their dataset, unit
# and group (water table Relief, bedrock Parent material, permafrost
# Climate); the names of the layers shared with the fungi table equal to it;
# 54 cells turned to the en dash, none left. (b): 100 runs in every row;
# weighted NSE 0.21, 0.18 and 0.14; MAE skill 12.3, 9.6 and 6.4 %; runs with
# weighted NSE above 0: 100, 89 and 83; test sites 463, 46 and 170 in 124,
# 36 and 77 blocks; weighted coverage of the 90 % interval 90.6, 87.6 and
# 88.8 %. (c): 18 rows per map; All with 1,843, 202 and 701 sites; the biomes
# plus the lakes and the coastal sites add up to All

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
message("(b) runs per row: ", paste(unique(long$n_runs[long$kind != "runs"]), collapse = ", "),
        " (expected ", n_runs_expected, ")")
print(tab_runs, n = Inf, width = Inf)
message("(c) rows per map: ", paste(table(tab_b$target_var)[targets], collapse = ", "))
print(tab_biomes, n = Inf, width = Inf)
