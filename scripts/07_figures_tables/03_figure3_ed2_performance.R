rm(list = ls()); gc()

# Figure 3 and Extended Data Fig. 2: the predictive performance of the three
# maps in the 100 spatial hold-out runs (2-degree blocks).
#
# Figure 3, one column per property:
# - a-c: weighted NSE on all the test points of each run, median and P5-P95
#   of the 100 runs: this study, the biome table (median and mean of the
#   training observations of the run) and the quantile forest on the
#   position only (coordinates-only null). The NSE, not the MAE skill: the
#   skill depends on the null of each run
# - d-f and g-i: weighted MAE (natural log scale) and weighted coverage of
#   the 90 % interval by class of distance from the test point to the
#   nearest training location of its run; the point is the value of all the
#   test points of the class, the band P5-P95 of 500 resamples of the
#   2-degree blocks; classes with test points from < 10 blocks are left out
#   and the line and the band break there
# Extended Data Fig. 2, the classic view:
# - a-c: each location with the median of its predictions over the runs
#   where it was a test point (11 to 40 runs), predicted on x and observed on
#   y (the regression of observed on predicted, Pineiro et al. 2008), in
#   grey; over them the calibration of the map: deciles of the predicted
#   value (equal numbers of locations; tied predictions stay in one bin), in
#   each the median prediction, the median observed (line and circles) and
#   its P25-P75 (band; a spread, not a confidence interval). Bins by the
#   prediction, not by the observed value: medians of the prediction in bins
#   of the observed value lie on a line flatter than 1:1 for any model short
#   of perfect (regression toward the mean), which reads as a bias. Log axes
#   in the unit shown, the same range on both, the 1:1 line dashed
# - d-f: the weighted NSE and the weighted MAE factor (exp of the weighted
#   MAE on the natural log scale: the factor by which a typical prediction
#   errs, up or down) of each run, one point per run; the cross spans the
#   marginal P5-P95 of each metric and the diamond sits at the two marginal
#   medians; NSE below 0 shaded; the same axes in the three panels
# The metrics of each run are recomputed from its test points (weights
# renormalized in the run, as metrics_weighted of model_common.R) and
# checked against the table of the hold-out. The r2 (squared Pearson
# correlation, plain and with the weights) goes to the tables only: it is
# blind to bias, so the NSE is the R2 of the article.
#
# usage: source() it after 03_modeling/03_spatial_holdout.R,
#   03_modeling/04_simple_alternatives.R and
#   03_modeling/06_error_with_distance.R
# cost: seconds
#
# inputs: paths$tables/biome_baseline_by_run.csv and spatial_null_by_run.csv
#   (03_modeling/04_simple_alternatives.R), paths$tables/
#   error_by_distance.csv (03_modeling/06_error_with_distance.R);
#   paths$outputs/performance_models_final/qrf/<response>/performance/
#   pred_obs/pred_obs_full.csv and csv/<response>_performance.csv
#   (03_modeling/03_spatial_holdout.R)
# outputs: paths$figures/fig3_predictability.png and .pdf;
#   paths$tables/fig3_predictability.csv (panels a-c);
#   paths$figures/figED_performance_classic.png and .pdf;
#   paths$figures/figED_performance_classic_sites.csv (one row per location:
#   observed, median predicted, runs as a test point), _bins.csv (the deciles
#   of a-c), _runs.csv (metrics of each run) and _summary.csv (median and
#   P5-P95 per property and metric)
# supports: Fig. 3; Extended Data Fig. 2; Methods "Validation" and "Biome
#   table and coordinates-only model" (the numbers of the text come from the
#   hold-out tables read here)

library(dplyr)
library(tidyr)
library(readr)
library(tibble)
library(ggplot2)
library(patchwork)
library(ragg)

source(file.path(getOption("root_systems.root", "."), "scripts/00_config.R"))
source(file.path(project_root, "scripts/functions/figure_common.R"))
source(file.path(project_root, "scripts/functions/roots_figure.R"))

options(scipen = 999)

# settings -------------------------------------------------------------------

targets <- resp_info$target_var
q <- function(x, p) stats::quantile(x, p, na.rm = TRUE, names = FALSE)

# figure 3
fig3_height_mm <- 150
f_biome <- file.path(paths$tables, "biome_baseline_by_run.csv")
f_null <- file.path(paths$tables, "spatial_null_by_run.csv")
f_err <- file.path(paths$tables, "error_by_distance.csv")
dist_labels <- c("< 50", "50-100", "100-200", "200-400", "400-800", "800-1600", ">= 1600")
# "Position only", without "(null)": neither the legend nor the text calls
# it so
est_label <- c(coordinates = "Position only", biome_median = "Field table by biome (median)",
               biome_mean = "Field table by biome (mean)", ours = "This study (map)")
est_short <- c(coordinates = "Position only", biome_median = "Biome table / median",
               biome_mean = "Biome table / mean", ours = "This study / map")
# the null in a bluish grey, the biome table in the blue-grey of the
# comparisons, this study in the colour of its property
col_product <- "#929EA2"
col_table <- col_secondary_r

# extended data figure 1
fig_ed1_height_mm <- 126
dir_perf <- file.path(paths$outputs, "performance_models_final", "qrf")
f_po <- function(t) file.path(dir_perf, t, "performance", "pred_obs", "pred_obs_full.csv")
f_perf <- function(t) file.path(dir_perf, t, "performance", "csv", paste0(t, "_performance.csv"))
n_runs_expected <- 100
# largest accepted difference between the metrics recomputed here and those
# of the hold-out (the same test points)
tol_holdout <- 1e-9
# bins of a-c: deciles of the median prediction of the locations
n_bins <- 10
# ticks of the log axes of a-c, in the unit shown (those outside the range
# are dropped)
log_breaks <- list(rooting_depth = c(0.01, 0.1, 1, 10, 100), d95_extrapolated = c(0.1, 0.3, 1, 3, 10),
                   root_shoot_ratio = c(0.03, 0.1, 0.3, 1, 3, 10))
# the locations of a-c in grey under the calibration line; more locations,
# lighter points
col_site_pt <- "#667174"
pt_alpha <- c(rooting_depth = 0.26, d95_extrapolated = 0.36, root_shoot_ratio = 0.36)
mae_name <- "Weighted MAE factor"
# ranges written with "to" (a range with negative numbers reads badly with
# a dash)
rng_sep <- " to "

stop_if_missing(c(f_biome, f_null, f_err, vapply(targets, f_po, character(1)), vapply(targets, f_perf, character(1))))

# figure 3: a-c, this study, the tables and the null -------------------------

tabs <- read_csv_pt(f_biome) %>%
  dplyr::filter(set == "all") %>%
  dplyr::transmute(target_var, run, estimate, nse_w)
nul <- read_csv_pt(f_null) %>%
  dplyr::transmute(target_var, run, estimate = model, nse_w)
chk3 <- tabs %>%
  dplyr::filter(estimate == "ours") %>%
  dplyr::inner_join(nul %>% dplyr::filter(estimate == "ours"), by = c("target_var", "run"))
message("this study, biome table against coordinates-only tables: max |diff| of the weighted NSE ",
        signif(max(abs(chk3$nse_w.x - chk3$nse_w.y)), 3))
fa <- dplyr::bind_rows(tabs, nul %>% dplyr::filter(estimate == "coordinates")) %>%
  dplyr::group_by(target_var, estimate) %>%
  dplyr::summarise(runs = dplyr::n(), nse_w_median = stats::median(nse_w), nse_w_p05 = q(nse_w, 0.05),
                   nse_w_p95 = q(nse_w, 0.95), .groups = "drop") %>%
  dplyr::mutate(property = trait_of(target_var), label = est_label[estimate],
                kind = ifelse(estimate == "ours", "ours", ifelse(estimate == "coordinates", "null", "table")),
                colour = ifelse(kind == "ours", unname(resp_colors[target_var]),
                                ifelse(kind == "table", col_table, col_product)),
                row_id = factor(paste(target_var, estimate),
                                levels = rev(paste(rep(resp_info$target_var, each = 4), names(est_label)))))
write_table(fa %>% dplyr::select(target_var, estimate, label, runs, nse_w_median, nse_w_p05, nse_w_p95) %>%
              dplyr::mutate(dplyr::across(tidyselect::where(is.double), ~ round(.x, 4))),
            "fig3_predictability.csv")

fa <- fa %>% dplyr::mutate(y = 5 - match(estimate, names(est_short)))
x_nse <- range(c(fa$nse_w_p05, fa$nse_w_p95)) + c(-0.015, 0.015)
p_nse <- function(i) {
  tv <- resp_info$target_var[i]
  ggplot2::ggplot(dplyr::filter(fa, target_var == tv), ggplot2::aes(nse_w_median, y)) +
    row_bands(1:4) +
    ggplot2::geom_vline(xintercept = 0, colour = col_ref_line, linewidth = lw_ref_r, linetype = "22") +
    ggplot2::geom_linerange(ggplot2::aes(xmin = nse_w_p05, xmax = nse_w_p95, colour = colour),
                            linewidth = lw_interval_r) +
    ggplot2::geom_point(ggplot2::aes(colour = colour, shape = kind), fill = "white", size = pt_size_r,
                        stroke = pt_stroke_r) +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_shape_manual(values = c(ours = 16, table = 21, null = 16), guide = "none") +
    ggplot2::scale_y_continuous(breaks = 4:1, labels = if (i == 1) unname(est_short) else rep("", 4),
                                limits = c(0.5, 4.5), expand = c(0, 0)) +
    ggplot2::scale_x_continuous(limits = x_nse, n.breaks = 4, labels = lab_num) +
    ggplot2::labs(x = "Weighted NSE", y = NULL, tag = letters[i], title = resp_info$label[i]) +
    theme_roots() +
    ggplot2::theme(plot.title = ggplot2::element_text(size = 6.5, face = "bold", colour = col_ink_r),
                   axis.line.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank())
}

# figure 3: d-i, error and coverage by distance ------------------------------

fe <- read_csv_pt(f_err) %>%
  dplyr::filter(group %in% dist_labels, enough_blocks %in% TRUE) %>%
  dplyr::mutate(bin = match(group, dist_labels)) %>%
  dplyr::arrange(target_var, bin) %>%
  dplyr::group_by(target_var) %>%
  dplyr::mutate(segment = cumsum(c(1, diff(bin) != 1))) %>%
  dplyr::ungroup()
y_mae <- c(0, max(fe$mae_w_p95) * 1.05)
y_cov <- c(min(fe$cov90_w_p05, 85) - 2, 100)
p_band <- function(i, coverage) {
  tv <- resp_info$target_var[i]
  v <- if (coverage) "cov90_w" else "mae_w"
  z <- dplyr::filter(fe, target_var == tv)
  p <- ggplot2::ggplot(z, ggplot2::aes(bin, .data[[v]], group = segment))
  if (coverage) {
    p <- p + ggplot2::geom_hline(yintercept = 90, colour = col_ref_line, linewidth = lw_ref_r, linetype = "22")
  }
  p <- p +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data[[paste0(v, "_p05")]], ymax = .data[[paste0(v, "_p95")]]),
                         fill = resp_colors[[tv]], alpha = 0.18) +
    ggplot2::geom_line(colour = resp_colors[[tv]], linewidth = lw_interval_r) +
    ggplot2::geom_point(colour = resp_colors[[tv]], shape = 21, fill = "white", size = 1.6, stroke = 0.55) +
    # the classes as shown ("<50", "50-100" with the en dash, ">=1,600"); the
    # labels of the table stay in dist_labels, the groups of the table
    ggplot2::scale_x_continuous(breaks = seq_along(dist_labels), labels = dist_show(dist_labels),
                                limits = c(0.7, length(dist_labels) + 0.3)) +
    ggplot2::coord_cartesian(ylim = if (coverage) y_cov else y_mae) +
    ggplot2::labs(x = if (coverage && i == 2) "Distance to the nearest training site (km)" else NULL,
                  y = if (i == 1) (if (coverage) "Coverage of the\n90% interval (%)" else
                                     "Weighted MAE\n(natural log scale)") else NULL,
                  tag = letters[i + if (coverage) 6 else 3]) +
    theme_roots()
  if (coverage) {
    # 5.8 pt: the seven classes at 45 degrees crowd at the 6.3 pt of the axes
    p <- p + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, size = 5.8))
  } else {
    p <- p + ggplot2::theme(axis.text.x = ggplot2::element_blank())
  }
  if (i > 1) p <- p + ggplot2::theme(axis.text.y = ggplot2::element_blank())
  p
}
fig3 <- patchwork::wrap_plots(c(lapply(1:3, p_nse), lapply(1:3, p_band, coverage = FALSE),
                                lapply(1:3, p_band, coverage = TRUE)), ncol = 3, heights = c(0.85, 1, 1)) +
  patchwork::plot_annotation(
    caption = paste0("a\u2013c: median and P5\u2013P95 of the 100 runs. d\u2013i: value of all test ",
                     "points of the class; band, P5\u2013P95 of 500 resamples of the 2-degree blocks; ",
                     "classes with test points from < 10 blocks omitted."),
    theme = ggplot2::theme(plot.caption = ggplot2::element_text(size = 5.5, hjust = 0, colour = col_muted_r)))
save_figure_pair(fig3, "fig3_predictability", fig3_height_mm)

# extended data figure 1: test points of the 100 runs ------------------------

# numbers as written in the figure: decimal point, minus sign
fmt <- function(x, d = 2) sub("^-", "\u2212", formatC(x, format = "f", digits = d))
fmt_int <- function(x) formatC(round(x), format = "f", digits = 0, big.mark = ",")
# from the log of the table unit to the unit shown, for a vector of targets
to_unit_v <- function(x, t) exp(x) * resp_info$to_unit[match(t, resp_info$target_var)]
# the columns used of pred_obs_full.csv (the quantile columns are empty in
# the training rows, which would make a guess read them as logical)
read_po <- function(t) {
  readr::read_delim(f_po(t), delim = ";", locale = readr::locale(decimal_mark = ",", grouping_mark = "."),
                    col_select = c("run", "sample_id", "data", "obs", "pred", "w_decluster"),
                    col_types = readr::cols(sample_id = "c", spatial_block = "c", data = "c", .default = "d"),
                    show_col_types = FALSE, progress = FALSE) %>%
    dplyr::mutate(target_var = t)
}
# metrics of a run on its test points: weighted NSE and MAE as
# metrics_weighted of model_common.R (weights renormalized in the run), the
# plain MAE and the squared Pearson correlation, plain and with the weights
run_metrics <- function(obs, pred, w) {
  w <- w / sum(w)
  m_o <- sum(w * obs)
  m_p <- sum(w * pred)
  v_o <- sum(w * (obs - m_o)^2)
  v_p <- sum(w * (pred - m_p)^2)
  c_op <- sum(w * (obs - m_o) * (pred - m_p))
  tibble::tibble(n = length(obs),
                 nse_w = 1 - sum(w * (pred - obs)^2) / v_o,
                 mae_w = sum(w * abs(pred - obs)),
                 mae = mean(abs(pred - obs)),
                 r2 = stats::cor(obs, pred)^2,
                 r2_w = c_op^2 / (v_o * v_p))
}

po_all <- dplyr::bind_rows(lapply(targets, read_po))
n_ids <- po_all %>%
  dplyr::group_by(target_var) %>%
  dplyr::summarise(locations_table = dplyr::n_distinct(sample_id), .groups = "drop")
po <- po_all %>%
  dplyr::filter(data == "test") %>%
  dplyr::transmute(target_var, run, sample_id, obs, pred, w = w_decluster)
rm(po_all)
if (anyNA(po[c("obs", "pred", "w")])) stop("test points with missing values")
perf <- dplyr::bind_rows(lapply(targets, function(t) {
  read_csv_pt(f_perf(t)) %>%
    dplyr::filter(!is.na(model)) %>%
    dplyr::transmute(target_var = t, run, n_test, nse_test_w, mae_test_w, mae_test, r2_test)
}))

# metrics of each run, checked against the hold-out table
runs <- po %>%
  dplyr::group_by(target_var, run) %>%
  dplyr::summarise(run_metrics(obs, pred, w), .groups = "drop") %>%
  dplyr::mutate(mae_factor_w = exp(mae_w), mae_factor = exp(mae), mae_factor_shown = mae_factor_w)
chk_ed1 <- runs %>% dplyr::inner_join(perf, by = c("target_var", "run"))
if (nrow(runs) != n_runs_expected * length(targets) || any(table(runs$target_var) != n_runs_expected) ||
    nrow(chk_ed1) != nrow(runs)) {
  stop("expected ", n_runs_expected, " runs per property, in the test points and in the hold-out table")
}
d_max <- with(chk_ed1, max(abs(c(n - n_test, nse_w - nse_test_w, mae_w - mae_test_w, mae - mae_test, r2 - r2_test))))
if (d_max > tol_holdout) stop("metrics recomputed from the test points differ from the hold-out: ", signif(d_max, 3))
summ <- runs %>%
  tidyr::pivot_longer(c(n, nse_w, mae_w, mae, mae_factor_w, mae_factor, r2, r2_w), names_to = "metric",
                      values_to = "v") %>%
  dplyr::group_by(target_var, metric) %>%
  dplyr::summarise(runs = dplyr::n(), median = stats::median(v), p05 = q(v, 0.05), p95 = q(v, 0.95),
                   .groups = "drop")

# each location: observed and median of its out-of-sample predictions
sites <- po %>%
  dplyr::group_by(target_var, sample_id) %>%
  dplyr::summarise(obs_log = dplyr::first(obs), obs_spread = max(obs) - min(obs), pred_log = stats::median(pred),
                   runs_tested = dplyr::n(), .groups = "drop") %>%
  dplyr::mutate(unit = resp_info$unit[match(target_var, resp_info$target_var)],
                observed = to_unit_v(obs_log, target_var), predicted = to_unit_v(pred_log, target_var))
if (any(sites$obs_spread > 1e-9)) stop("a location with different observed values in different runs")
n_sites <- sites %>%
  dplyr::count(target_var, name = "locations") %>%
  dplyr::left_join(n_ids, by = "target_var")
if (any(n_sites$locations != n_sites$locations_table)) {
  stop("locations never drawn as a test point: they would be missing from a-c")
}
summ <- summ %>% dplyr::left_join(n_sites %>% dplyr::select(target_var, locations), by = "target_var")

# calibration of a-c: deciles of the prediction (header)
bins <- sites %>%
  dplyr::group_by(target_var) %>%
  dplyr::mutate(bin = cut(pred_log, unique(q(pred_log, seq(0, 1, length.out = n_bins + 1))),
                          include.lowest = TRUE, labels = FALSE)) %>%
  dplyr::group_by(target_var, bin) %>%
  dplyr::summarise(n = dplyr::n(), pred_min = min(predicted), pred_max = max(predicted),
                   pred_median = stats::median(predicted), obs_median = stats::median(observed),
                   obs_p25 = q(observed, 0.25), obs_p75 = q(observed, 0.75), .groups = "drop")
n_binned <- bins %>% dplyr::group_by(target_var) %>% dplyr::summarise(n = sum(n), .groups = "drop")
if (anyNA(bins$bin) || any(n_binned$n != n_sites$locations[match(n_binned$target_var, n_sites$target_var)])) {
  stop("locations outside the bins of a-c")
}

# extended data figure 1: panels ---------------------------------------------

# the text of d-f: weighted NSE and MAE factor, median (P5 to P95) of the
# runs, one name and one value per line
lab_of <- function(t) {
  s <- summ[summ$target_var == t, ]
  g <- function(m) {
    x <- s[s$metric == m, ]
    paste0(fmt(x$median), " (", fmt(x$p05), rng_sep, fmt(x$p95), ")")
  }
  paste0("Weighted NSE\n", g("nse_w"), "\n", mae_name, "\n", g("mae_factor_w"))
}
p_obs <- function(i) {
  t <- targets[i]
  z <- dplyr::filter(sites, target_var == t)
  b <- dplyr::filter(bins, target_var == t)
  cc <- resp_colors[[t]]
  # the same range on both axes, 15 % beyond the data on the log scale
  lim <- range(c(z$observed, z$predicted)) * c(0.85, 1.15)
  span <- lim[2] / lim[1]
  br <- log_breaks[[t]]
  br <- br[br >= lim[1] & br <= lim[2]]
  ax <- function(s) if (resp_info$unit[i] == "ratio") s else paste0(s, " (", resp_info$unit[i], ")")
  ggplot2::ggplot(z, ggplot2::aes(predicted, observed)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, colour = col_ref_line, linetype = "22", linewidth = lw_ref_r) +
    ggplot2::geom_point(colour = col_site_pt, alpha = pt_alpha[[t]], size = 0.5, shape = 16, stroke = 0) +
    ggplot2::geom_ribbon(data = b, ggplot2::aes(x = pred_median, ymin = obs_p25, ymax = obs_p75), inherit.aes = FALSE,
                         fill = cc, alpha = 0.17) +
    ggplot2::geom_line(data = b, ggplot2::aes(pred_median, obs_median), inherit.aes = FALSE, colour = cc,
                       linewidth = 0.7) +
    ggplot2::geom_point(data = b, ggplot2::aes(pred_median, obs_median), inherit.aes = FALSE, shape = 21,
                        fill = "white", colour = cc, size = 1.5, stroke = 0.55) +
    # the top left corner holds no location in the three panels
    ggplot2::annotate("text", x = lim[1] * span^0.03, y = lim[2] / span^0.03,
                      label = paste0("n = ", fmt_int(nrow(z)), " sites"), hjust = 0, vjust = 1,
                      size = 5.5 / ggplot2::.pt, colour = col_ink_r) +
    ggplot2::scale_x_log10(limits = lim, breaks = br, labels = lab_num, expand = c(0, 0)) +
    ggplot2::scale_y_log10(limits = lim, breaks = br, labels = lab_num, expand = c(0, 0)) +
    ggplot2::coord_fixed(ratio = 1) +
    ggplot2::labs(x = ax("Predicted"), y = ax("Observed"), title = resp_info$label[i], tag = letters[i]) +
    theme_roots()
}
# the same axes in d-f, 5 % beyond the runs of the three properties
lim_nse <- range(runs$nse_w) + c(-1, 1) * 0.05 * diff(range(runs$nse_w))
lim_mae <- range(runs$mae_factor_shown) + c(-1, 1) * 0.05 * diff(range(runs$mae_factor_shown))
p_joint <- function(i) {
  t <- targets[i]
  z <- dplyr::filter(runs, target_var == t)
  m <- tibble::tibble(x = stats::median(z$nse_w), y = stats::median(z$mae_factor_shown),
                      x05 = q(z$nse_w, 0.05), x95 = q(z$nse_w, 0.95),
                      y05 = q(z$mae_factor_shown, 0.05), y95 = q(z$mae_factor_shown, 0.95))
  ggplot2::ggplot(z, ggplot2::aes(nse_w, mae_factor_shown)) +
    ggplot2::annotate("rect", xmin = -Inf, xmax = 0, ymin = -Inf, ymax = Inf, fill = col_band_r) +
    ggplot2::geom_vline(xintercept = 0, colour = col_ref_line, linetype = "22", linewidth = lw_ref_r) +
    ggplot2::geom_point(colour = resp_colors[[t]], size = 0.9, alpha = 0.6, shape = 16, stroke = 0) +
    ggplot2::geom_segment(data = m, ggplot2::aes(x = x05, xend = x95, y = y, yend = y), inherit.aes = FALSE,
                          colour = col_ink_r, linewidth = 0.5) +
    ggplot2::geom_segment(data = m, ggplot2::aes(x = x, xend = x, y = y05, yend = y95), inherit.aes = FALSE,
                          colour = col_ink_r, linewidth = 0.5) +
    ggplot2::geom_point(data = m, ggplot2::aes(x, y), inherit.aes = FALSE, shape = 23, fill = "white",
                        colour = col_ink_r, size = 2.1, stroke = 0.5) +
    # top left: no run there in the three panels
    ggplot2::annotate("text", x = lim_nse[1] + 0.03 * diff(lim_nse), y = lim_mae[2] - 0.03 * diff(lim_mae),
                      label = lab_of(t), hjust = 0, vjust = 1, size = 5.5 / ggplot2::.pt, lineheight = 0.95,
                      colour = col_ink_r) +
    ggplot2::scale_x_continuous(limits = lim_nse, labels = lab_num, expand = c(0, 0)) +
    ggplot2::scale_y_continuous(limits = lim_mae, labels = lab_num, expand = c(0, 0)) +
    ggplot2::labs(x = "Weighted NSE", y = mae_name, tag = letters[i + 3]) +
    theme_roots()
}
# each row its own patchwork, so the three square panels of a-c get equal
# widths
row_a <- patchwork::wrap_plots(lapply(seq_along(targets), p_obs), nrow = 1)
row_d <- patchwork::wrap_plots(lapply(seq_along(targets), p_joint), nrow = 1)
fig_ed1 <- patchwork::wrap_plots(row_a, row_d, ncol = 1, heights = c(1.14, 1))
save_figure_pair(fig_ed1, "figED_performance_classic", fig_ed1_height_mm)

# extended data figure 1: tables ---------------------------------------------

write_ed1 <- function(x, name) {
  x <- x %>% dplyr::mutate(dplyr::across(tidyselect::where(is.double), ~ round(.x, 6)))
  write_csv_project(x, file.path(paths$figures, name))
}
write_ed1(sites %>%
            dplyr::transmute(target_var, property = as.character(trait_of(target_var)), sample_id, unit, observed,
                             predicted, obs_log, pred_log, runs_tested),
          "figED_performance_classic_sites.csv")
write_ed1(bins %>%
            dplyr::transmute(target_var, property = as.character(trait_of(target_var)), bin, n, pred_min, pred_max,
                             pred_median, obs_median, obs_p25, obs_p75),
          "figED_performance_classic_bins.csv")
write_ed1(runs %>% dplyr::select(-mae_factor_shown), "figED_performance_classic_runs.csv")
write_ed1(summ, "figED_performance_classic_summary.csv")

# check ----------------------------------------------------------------------
# expected: figure 3, this study equal in the two tables of a-c; weighted
# NSE of this study 0.20 (depth), 0.18 (D95), 0.14 (ratio), the tables 0.07,
# 0.07 and 0.15 to 0.17, the null 0.07, 0.12 and 0.13; MAE of the ratio
# rising from 0.26 to 1.16 and its coverage falling to 59 % beyond 1,600 km.
# Extended Data Fig. 2: metrics recomputed equal to those of the hold-out
# (differences ~1e-15); 1,843, 202 and 701 locations, each a test point in
# 11 to 40 runs; weighted NSE 0.205 (0.151 to 0.269), 0.180 (-0.098 to
# 0.371), 0.144 (-0.203 to 0.267); weighted MAE factor 2.12 (2.00 to 2.24),
# 1.54 (1.43 to 1.70), 1.43 (1.37 to 1.52); observed / predicted of the bin
# medians 0.79 to 1.21

print(fa %>% dplyr::select(target_var, label, nse_w_median, nse_w_p05, nse_w_p95), n = Inf, width = Inf)
message("metrics of the test points against the hold-out, largest difference: ", signif(d_max, 3))
print(summ %>%
        dplyr::filter(metric %in% c("n", "nse_w", "r2", "r2_w", "mae_factor_w", "mae_factor")) %>%
        dplyr::select(target_var, metric, runs, median, p05, p95, locations),
      n = Inf, width = Inf)
