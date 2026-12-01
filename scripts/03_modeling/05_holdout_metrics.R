rm(list = ls()); gc()

# coverage, error by biome and interval score of the spatial hold-out of the
# three maps, from the test predictions of the 100 runs
#
# - coverage of the 50 % and 90 % intervals in each run, plain and weighted
#   by the declustering weights of the property; median and percentiles over
#   the runs
# - biome of each site: the WWF polygon holding it (biome_of of
#   functions/biome.R); sites outside every polygon (coast) stay in "all"
# - by biome and biome group, the test predictions of the 100 runs pooled (a
#   biome has few test sites in a run): coverage, MAE on the log scale, its
#   ratio to the null model of each run (training mean), bias factor
#   exp(mean(pred - obs)) and median relative width of the 90 % interval in
#   the original unit, (q95 - q05) / median; plain (the weights correct the
#   clustering across the globe, not inside one biome)
# - interval score (Gneiting and Raftery 2007, eq. 43) of the 90 % (q05-q95,
#   alpha 0.1) and 50 % (q25-q75, alpha 0.5) intervals, on the log scale:
#   IS = (u - l) + (2 / alpha) (l - y) 1{y < l} + (2 / alpha) (y - u) 1{y > u},
#   per run plain and weighted, split into the width and the penalties of
#   the misses below and above; reference: the interval of the climatology,
#   the 5 and 95 % (25 and 75 %) quantiles of the training observations of
#   the run; skill = 100 x (1 - IS / IS_reference)
#
# usage: source() it after 03_spatial_holdout.R
# cost: a few minutes
#
# inputs: paths$outputs/performance_models_final/qrf/<property>/performance/
#   pred_obs/pred_obs_full.csv and csv/<property>_performance.csv
#   (03_spatial_holdout.R); paths$derived/responses_chapter.csv and
#   responses_candidates.csv (coordinates); paths$raw/
#   wwf_terrestrial_ecoregions/wwf_terr_ecos.shp
# outputs (paths$tables):
#   holdout_coverage_weighted.csv  property, metric (cov50, cov90 and the
#                                  weighted versions), runs, median, P25,
#                                  P75, P05, P95 (%)
#   holdout_location_biomes.csv    property, sample_id, latitude, longitude,
#                                  biome_code, biome, biome_group (read by
#                                  04_simple_alternatives.R, 06 and later
#                                  scripts)
#   holdout_by_biome.csv           property, level (all, biome group, biome),
#                                  name, sites, predictions, cov50, cov90
#                                  (%), mae_log, mae_null_log, mae_ratio,
#                                  bias_factor, relw90_median
#   interval_score_runs.csv        property (by the name of the text), run,
#                                  interval (50, 90), weighting (plain,
#                                  weighted), n_test, coverage, width,
#                                  penalty_below, penalty_above, is_model,
#                                  is_null, width_null, skill
#   interval_score_summary.csv     property (by the name of the text),
#                                  interval, weighting, metric, runs,
#                                  median, P25, P75, P05, P95, share of the
#                                  runs above 0 (Supplementary Table 7)
# supports: Methods "Validation" (coverage, interval score),
#   Supplementary Tables 4 (coverage) and 5 (by biome) and 7 (interval
#   score), Supplementary Note 10 (gain of 14.5 %, 20.9 % and 7.2 %; maps
#   better in all runs, 67 % for D95)

library(dplyr)
library(tidyr)
library(readr)
library(tibble)
library(sf)

source(file.path(getOption("root_systems.root", "."), "scripts/00_config.R"))
source(file.path(project_root, "scripts/functions/roots_figure.R"))
# biome_of() reads the WWF polygons named by file_wwf when sourced (the WWF
# terrestrial ecoregions, Olson et al. 2001, downloaded by hand)
file_wwf <- file.path(paths$raw, "wwf_terrestrial_ecoregions", "wwf_terr_ecos.shp")
source(file.path(project_root, "scripts/functions/biome.R"))

# settings -------------------------------------------------------------------

targets <- resp_info$target_var
dir_holdout <- file.path(paths$outputs, "performance_models_final", "qrf")
f_po <- function(t) file.path(dir_holdout, t, "performance", "pred_obs", "pred_obs_full.csv")
f_perf <- function(t) file.path(dir_holdout, t, "performance", "csv", paste0(t, "_performance.csv"))
# table of each property (as functions/roots_model.R)
file_resp <- c(rooting_depth = "responses_chapter.csv", d95_extrapolated = "responses_chapter.csv",
               root_shoot_ratio = "responses_candidates.csv")
# the two central intervals: bounds of the model and probabilities of the
# bounds of the reference interval
intervals <- tibble::tribble(
  ~interval, ~alpha, ~lo_col, ~up_col, ~p_lo, ~p_up,
  90,        0.1,    "q05",   "q95",   0.05,  0.95,
  50,        0.5,    "q25",   "q75",   0.25,  0.75
)

abbrev_of <- function(t) resp_info$abbrev[match(t, resp_info$target_var)]
# the interval score tables (Supplementary Table 7) name the property as the
# text does ("Maximum rooting depth", "D95", "Root:shoot ratio", as Tables
# S4 and S5), not by the abbreviations RDmax and R:S, which the text does
# not use; the other tables keep the abbreviation
label_of <- function(t) resp_info$label[match(t, resp_info$target_var)]
wmean <- function(x, w) sum(w * x) / sum(w)

stop_if_missing(c(vapply(targets, f_po, character(1)), vapply(targets, f_perf, character(1)),
                  file.path(paths$derived, unique(file_resp)), file_wwf))
t1 <- Sys.time()

# test predictions and null model of each run --------------------------------

po_all <- dplyr::bind_rows(lapply(targets, function(t) {
  read_csv_pt(f_po(t)) %>%
    dplyr::mutate(target_var = t, sample_id = as.character(sample_id))
}))
# null model of the hold-out: the mean of the training observations of the run
null_runs <- po_all %>%
  dplyr::filter(data == "train") %>%
  dplyr::group_by(target_var, run) %>%
  dplyr::summarise(null = mean(obs), .groups = "drop")
po <- po_all %>%
  dplyr::filter(data == "test") %>%
  dplyr::left_join(null_runs, by = c("target_var", "run")) %>%
  dplyr::mutate(
    hit50 = obs >= q25 & obs <= q75,
    hit90 = obs >= q05 & obs <= q95,
    err = pred - obs,
    abs_err = abs(err),
    abs_err_null = abs(null - obs),
    relw90 = relative_width90(pred, q05, q95)
  )
rm(po_all)
gc()

# coverage of each run -------------------------------------------------------

cov_runs <- po %>%
  dplyr::group_by(target_var, run) %>%
  dplyr::summarise(n_test = dplyr::n(), cov50 = mean(hit50), cov90 = mean(hit90),
                   cov50_w = wmean(hit50, w_decluster), cov90_w = wmean(hit90, w_decluster),
                   mae = mean(abs_err), mae_null = mean(abs_err_null), .groups = "drop")
tab_cov_w <- cov_runs %>%
  dplyr::select(-mae, -mae_null) %>%
  tidyr::pivot_longer(c(cov50, cov90, cov50_w, cov90_w), names_to = "metric", values_to = "v") %>%
  dplyr::group_by(target_var, metric) %>%
  dplyr::summarise(runs = dplyr::n(), median = 100 * stats::median(v),
                   p25 = 100 * stats::quantile(v, 0.25, names = FALSE),
                   p75 = 100 * stats::quantile(v, 0.75, names = FALSE),
                   p05 = 100 * stats::quantile(v, 0.05, names = FALSE),
                   p95 = 100 * stats::quantile(v, 0.95, names = FALSE), .groups = "drop") %>%
  dplyr::mutate(response = abbrev_of(target_var), .before = 1) %>%
  dplyr::arrange(match(target_var, targets), metric)
write_table(tab_cov_w, "holdout_coverage_weighted.csv", digits = 4)

# biome of each site ---------------------------------------------------------

coords <- dplyr::bind_rows(lapply(targets, function(t) {
  read_csv_pt(file.path(paths$derived, file_resp[[t]])) %>%
    dplyr::transmute(target_var = t, sample_id = as.character(sample_id), latitude, longitude)
})) %>%
  dplyr::semi_join(po %>% dplyr::distinct(target_var, sample_id), by = c("target_var", "sample_id")) %>%
  dplyr::distinct(target_var, sample_id, .keep_all = TRUE)
bio <- biome_of(coords %>%
                  dplyr::distinct(sample_id, latitude, longitude) %>%
                  dplyr::transmute(loc = sample_id, lon = longitude, lat = latitude)) %>%
  dplyr::select(sample_id = loc, biome_code)
loc_biomes <- coords %>%
  dplyr::left_join(bio, by = "sample_id") %>%
  dplyr::left_join(biome_info %>% dplyr::select(biome_code, biome, biome_group), by = "biome_code") %>%
  dplyr::mutate(response = abbrev_of(target_var), .before = 1)
write_table(loc_biomes, "holdout_location_biomes.csv", digits = 4)

# error and coverage pooled by biome -----------------------------------------

pb <- po %>%
  dplyr::left_join(loc_biomes %>% dplyr::select(target_var, sample_id, biome, biome_group),
                   by = c("target_var", "sample_id")) %>%
  dplyr::mutate(all = "All")
by_level <- function(d, level, name_col) {
  d %>%
    dplyr::group_by(target_var, name = .data[[name_col]]) %>%
    dplyr::summarise(
      level = level, n_locations = dplyr::n_distinct(sample_id), n_pred = dplyr::n(),
      cov50 = 100 * mean(hit50), cov90 = 100 * mean(hit90),
      mae_log = mean(abs_err), mae_null_log = mean(abs_err_null), mae_ratio = mae_log / mae_null_log,
      bias_factor = exp(mean(err)), relw90_median = stats::median(relw90), .groups = "drop"
    )
}
tab_bio <- dplyr::bind_rows(
  by_level(pb, "all", "all"),
  by_level(pb %>% dplyr::filter(!is.na(biome_group)), "biome group", "biome_group"),
  by_level(pb %>% dplyr::filter(!is.na(biome)), "biome", "biome")
) %>%
  dplyr::mutate(response = abbrev_of(target_var), .before = 1) %>%
  dplyr::relocate(level, .after = target_var) %>%
  dplyr::arrange(match(target_var, targets), match(level, c("all", "biome group", "biome")),
                 match(name, c("All", biome_group_order)), name)
write_table(tab_bio, "holdout_by_biome.csv", digits = 4)
rm(pb)

# interval score -------------------------------------------------------------

# the three parts of the score of each point: width and the two penalties
is_parts <- function(y, l, u, alpha) {
  list(width = u - l, below = (2 / alpha) * pmax(l - y, 0), above = (2 / alpha) * pmax(y - u, 0))
}

res <- list()
for (t in targets) {
  pt <- read_csv_pt(f_po(t))
  need <- c("run", "data", "obs", "q05", "q25", "q75", "q95", "w_decluster")
  miss <- setdiff(need, names(pt))
  if (length(miss) > 0) stop(basename(f_po(t)), " without ", paste(miss, collapse = ", "))
  # the reference interval of each run: quantiles of its training observations
  null_q <- pt %>%
    dplyr::filter(data == "train") %>%
    dplyr::group_by(run) %>%
    dplyr::summarise(n_train = dplyr::n(),
                     n05 = stats::quantile(obs, 0.05, names = FALSE), n95 = stats::quantile(obs, 0.95, names = FALSE),
                     n25 = stats::quantile(obs, 0.25, names = FALSE), n75 = stats::quantile(obs, 0.75, names = FALSE),
                     .groups = "drop")
  te <- pt %>%
    dplyr::filter(data == "test") %>%
    dplyr::left_join(null_q, by = "run")
  if (anyNA(te$n05) || any(!is.finite(c(te$obs, te$q05, te$q25, te$q75, te$q95)))) {
    stop(t, ": test rows without a reference interval or with bounds not finite")
  }
  if (anyNA(te$w_decluster) || any(te$w_decluster < 0)) stop(t, ": declustering weights missing or negative")
  if (any(te$q05 > te$q25 | te$q25 > te$q75 | te$q75 > te$q95)) stop(t, ": quantiles out of order")
  for (k in seq_len(nrow(intervals))) {
    iv <- intervals[k, ]
    l <- te[[iv$lo_col]]
    u <- te[[iv$up_col]]
    nl <- if (iv$interval == 90) te$n05 else te$n25
    nu <- if (iv$interval == 90) te$n95 else te$n75
    pm <- is_parts(te$obs, l, u, iv$alpha)
    pn <- is_parts(te$obs, nl, nu, iv$alpha)
    d <- tibble::tibble(run = te$run, w = te$w_decluster, hit = as.numeric(te$obs >= l & te$obs <= u),
                        width = pm$width, below = pm$below, above = pm$above,
                        is_m = pm$width + pm$below + pm$above,
                        width_n = pn$width, is_n = pn$width + pn$below + pn$above)
    agg <- d %>%
      dplyr::group_by(run) %>%
      dplyr::summarise(n_test = dplyr::n(),
                       dplyr::across(c(hit, width, below, above, is_m, width_n, is_n),
                                     list(plain = mean, weighted = ~ wmean(.x, w))),
                       .groups = "drop") %>%
      tidyr::pivot_longer(-c(run, n_test), names_to = c(".value", "weighting"),
                          names_pattern = "^(.*)_(plain|weighted)$")
    res[[paste(t, iv$interval)]] <- agg %>%
      dplyr::transmute(target_var = t, run, interval = iv$interval, weighting, n_test,
                       coverage = 100 * hit, width, penalty_below = below, penalty_above = above,
                       is_model = is_m, is_null = is_n, width_null = width_n, skill = 100 * (1 - is_m / is_n))
  }
  rm(pt, te)
  gc()
}
runs_tab <- dplyr::bind_rows(res) %>%
  dplyr::mutate(response = label_of(target_var), .before = 1) %>%
  dplyr::arrange(match(target_var, targets), dplyr::desc(interval), weighting, run)
summ_is <- runs_tab %>%
  tidyr::pivot_longer(c(coverage, width, penalty_below, penalty_above, is_model, is_null, width_null, skill),
                      names_to = "metric", values_to = "v") %>%
  dplyr::group_by(response, target_var, interval, weighting, metric) %>%
  dplyr::summarise(runs = dplyr::n(), median = stats::median(v),
                   p25 = stats::quantile(v, 0.25, names = FALSE), p75 = stats::quantile(v, 0.75, names = FALSE),
                   p05 = stats::quantile(v, 0.05, names = FALSE), p95 = stats::quantile(v, 0.95, names = FALSE),
                   share_above_0 = mean(v > 0), .groups = "drop") %>%
  dplyr::arrange(match(target_var, targets), dplyr::desc(interval), weighting, metric)
write_table(runs_tab, "interval_score_runs.csv", digits = 4)
write_table(summ_is, "interval_score_summary.csv", digits = 4)
# Table S7 as published, with headers for the reader (2026-12-01, writing
# chat): a copy of the summary, which keeps its column names for its
# readers (11_numbers_in_text.R); target_var out (it repeats the property)
# the codes of the metric and the weighting in the words of the reader
# (2026-12-01, writing chat; Supplementary Note on the interval score):
# scores and widths on the log scale of the models
metric_text <- c(coverage = "Coverage (%)", width = "Width, map (log scale)",
                 penalty_below = "Penalty for misses below, map (log scale)",
                 penalty_above = "Penalty for misses above, map (log scale)",
                 is_model = "Interval score, map (log scale)",
                 is_null = "Interval score, reference interval (log scale)",
                 width_null = "Width, reference interval (log scale)",
                 skill = "Interval score skill (%)")
weighting_text <- c(plain = "unweighted", weighted = "declustering weights")
if (!all(summ_is$metric %in% names(metric_text)) || !all(summ_is$weighting %in% names(weighting_text))) {
  stop("metric or weighting of the interval score without a text for Table S7")
}
s7 <- summ_is %>%
  dplyr::transmute(`Property` = response, `Interval (%)` = interval,
                   `Weighting` = unname(weighting_text[weighting]), `Metric` = unname(metric_text[metric]),
                   `Runs` = runs, `Median` = median, `P25` = p25, `P75` = p75, `P5` = p05, `P95` = p95,
                   `Share of runs above 0` = share_above_0)
write_table(s7, "table_s_interval_score.csv", digits = 4)

# check ----------------------------------------------------------------------
# expected: the plain coverage, the MAE and the MAE of the null model of each
# run, and the test size, equal to those of the hold-out (largest
# differences ~0); few sites without a biome (coast); the "all" rows near
# the medians of the hold-out (cov90 0.915, 0.870 and 0.895); weighted
# coverage of the 90 % interval near 90.6, 87.6 and 88.8 %; the reference
# intervals wider than those of the model (width_null > width); in the
# interval score summary, 32 rows per property (2 intervals x 2 weightings x
# 8 metrics), named "Maximum rooting depth", "D95" and "Root:shoot ratio"

perf_h <- dplyr::bind_rows(lapply(targets, function(t) {
  read_csv_pt(f_perf(t)) %>%
    dplyr::filter(!is.na(model)) %>%
    dplyr::transmute(target_var = t, run, n_test_h = n_test, cov50_test, cov90_test, mae_test, mae_null_test)
}))
chk_cov <- cov_runs %>% dplyr::inner_join(perf_h, by = c("target_var", "run"))
message("runs compared with the hold-out: ", nrow(chk_cov), " of ", nrow(cov_runs),
        "; largest difference of the plain coverage: ",
        signif(max(abs(c(chk_cov$cov50 - chk_cov$cov50_test, chk_cov$cov90 - chk_cov$cov90_test))), 3),
        "; of the MAE: ", signif(max(abs(chk_cov$mae - chk_cov$mae_test)), 3),
        "; of the MAE of the null model: ", signif(max(abs(chk_cov$mae_null - chk_cov$mae_null_test)), 3),
        "; runs with another test size: ", sum(chk_cov$n_test != chk_cov$n_test_h))
chk_is <- runs_tab %>%
  dplyr::filter(weighting == "plain") %>%
  dplyr::select(target_var, run, interval, n_test, coverage) %>%
  tidyr::pivot_wider(names_from = interval, values_from = coverage, names_prefix = "cov") %>%
  dplyr::inner_join(perf_h, by = c("target_var", "run"))
message("interval score against the hold-out: largest difference of the coverage (points): ",
        signif(max(abs(c(chk_is$cov50 - 100 * chk_is$cov50_test, chk_is$cov90 - 100 * chk_is$cov90_test))), 3),
        "; runs with another test size: ", sum(chk_is$n_test != chk_is$n_test_h))
print(loc_biomes %>%
        dplyr::group_by(response) %>%
        dplyr::summarise(locations = dplyr::n(), without_biome = sum(is.na(biome_code)), .groups = "drop"),
      width = Inf)
message("weighted coverage over the runs (%):")
print(tab_cov_w, n = Inf, width = Inf)
message("by biome group (pooled test predictions of the 100 runs):")
print(tab_bio %>% dplyr::filter(level != "biome") %>% dplyr::select(-target_var), n = Inf, width = Inf)
message("interval score, medians over the runs (log scale; skill and coverage in %):")
print(summ_is %>%
        dplyr::filter(metric %in% c("coverage", "width", "width_null", "is_model", "is_null", "skill")) %>%
        dplyr::select(response, interval, weighting, metric, median, p05, p95, share_above_0) %>%
        tidyr::pivot_wider(names_from = metric, values_from = c(median, p05, p95, share_above_0)) %>%
        dplyr::select(response, interval, weighting, median_coverage, median_width, median_width_null,
                      median_is_model, median_is_null, median_skill, p05_skill, p95_skill,
                      share_above_0_skill),
      n = Inf, width = Inf)
message("tables: ", paths$tables)
message("elapsed: ", format(Sys.time() - t1))
