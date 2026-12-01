rm(list = ls()); gc()

# Extended Data Fig. 1: where the permutation importance of the map models
# is concentrated (SCORPAN groups), the ranking of the leading predictors and
# the accumulated local effects (ALE) of the four first of each property.
#
# - a: share of the positive importance of the final map model by SCORPAN
#   group, a matrix of properties x groups on a neutral grey ramp with its
#   colour bar (no numbers in the cells; grey, not a fourth property colour)
# - b-d, one row per property: the 8 most important predictors of the final
#   model (point and stem in the colour of the property, the SCORPAN group
#   by the shape of the point) with the interquartile range of their share
#   over the 100 hold-out runs (grey bar), then the ALE of the first four,
#   left to right by importance, as a multiplicative factor on the predicted
#   median (1 = geometric mean of the predictions: the ALE is centred so its
#   mean over the locations is 0 on the log scale of the model); line = the
#   final map model, band = P5-P95 over the hold-out runs that selected the
#   predictor; ticks on the x axis at the ends of the occupied intervals of
#   the ALE grid (the 5 % quantiles of the locations, so the ticks crowd
#   where the data are dense); one y axis per panel, so each trend fills its
#   panel and sizes are read on each axis
# - x axes in the unit of the layer (units of the stack catalog, shortened),
#   labels without trailing zeros; a key of the marks and of the SCORPAN
#   shapes under the rows
#
# usage: source() it after 03_modeling/07_importance_ale.R
# cost: seconds
#
# inputs (paths$tables, 03_modeling/07_importance_ale.R):
#   importance_groups.csv (share by SCORPAN group, final model),
#   importance_predictors.csv (share and rank by predictor, final model,
#   with the P25-P75 over the runs), ale_summary.csv (ALE of the top
#   predictors, final model and runs); the stack catalog (units,
#   read_stack_catalog)
# outputs (paths$figures): fig08_effects_and_importance.png and .pdf;
#   fig08_ale_display.csv (the ALE rows drawn, with their units)
# supports: Extended Data Fig. 1; Methods "Models and maps" (importance by
#   predictor and SCORPAN group; ALE)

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
invisible(ggplot2::theme_set(theme_roots()))

# settings -------------------------------------------------------------------

# 170 mm, the largest height of the figure guide of the journal
fig_ed7_height_mm <- 170
n_ale <- 4
n_rank <- 8
scorpan_shape <- c(Climate = 16, Organisms = 17, Relief = 15, Soil = 18, "Parent material" = 4)
# a: neutral ramp of the shares
grp_low <- "#F3F1EC"
grp_high <- "#343A37"
f_grp <- file.path(paths$tables, "importance_groups.csv")
f_imp <- file.path(paths$tables, "importance_predictors.csv")
f_ale <- file.path(paths$tables, "ale_summary.csv")
targets <- resp_info$target_var

stop_if_missing(c(f_grp, f_imp, f_ale))

# data -----------------------------------------------------------------------

g <- read_csv_pt(f_grp) %>%
  dplyr::mutate(trait = trait_of(target_var), scorpan = factor(scorpan, levels = scorpan_order))
if (anyNA(g$scorpan) || nrow(g) != 15) stop("importance_groups.csv: expected 5 SCORPAN groups x 3 properties")
imp <- read_csv_pt(f_imp)
cat_units <- read_stack_catalog(250) %>% dplyr::select(layer, unit)
a <- read_csv_pt(f_ale) %>%
  dplyr::filter(rank <= n_ale) %>%
  dplyr::mutate(trait = trait_of(target_var))
if (!all(a$predictor %in% cat_units$layer) || any(a$final_factor <= 0)) stop("ALE rows without unit or factor <= 0")
a$unit <- cat_units$unit[match(a$predictor, cat_units$layer)]
a$unit <- ifelse(a$unit %in% names(unit_short), unname(unit_short[a$unit]), a$unit)
# the panels are the first four of the ranking, with its share (checked
# against the importance table so the two never disagree)
chk <- a %>%
  dplyr::distinct(target_var, predictor, rank, share) %>%
  dplyr::left_join(imp %>% dplyr::select(target_var, predictor, rank_imp = rank, share_imp = share),
                   by = c("target_var", "predictor"))
bad <- is.na(chk$rank_imp) | chk$rank != chk$rank_imp | abs(chk$share - chk$share_imp) > 1e-3
if (nrow(chk) != n_ale * length(targets) || any(bad)) {
  stop("ale_summary.csv and importance_predictors.csv disagree on the top predictors")
}

# a: importance by covariate group -------------------------------------------

p_grp <- ggplot2::ggplot(g, ggplot2::aes(scorpan, trait)) +
  ggplot2::geom_tile(ggplot2::aes(fill = share_final), width = 0.96, height = 0.86) +
  ggplot2::scale_fill_gradient(low = grp_low, high = grp_high, limits = c(0, max(g$share_final)),
                               breaks = seq(0, 60, 20), name = "Share of the\nimportance (%)", guide = "colourbar") +
  ggplot2::scale_x_discrete(position = "top") +
  ggplot2::scale_y_discrete(limits = rev(resp_info$label)) +
  ggplot2::labs(x = NULL, y = NULL) +
  ggplot2::theme(axis.line = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
                 axis.text.y = ggplot2::element_blank(),
                 axis.text.x.top = ggplot2::element_text(size = 6.3, colour = col_muted_r,
                                                         margin = ggplot2::margin(b = 2)),
                 legend.position = "right",
                 legend.title = ggplot2::element_text(size = 6, colour = col_ink_r, margin = ggplot2::margin(b = 3)),
                 legend.text = ggplot2::element_text(size = 5.6, colour = col_muted_r),
                 legend.key.width = grid::unit(2.4, "mm"), legend.key.height = grid::unit(3.2, "mm"),
                 legend.margin = ggplot2::margin(0, 0, 0, 6),
                 plot.margin = ggplot2::margin(0, 3, 2, 0))
# the property names as a column of their own, in ink
p_lab <- ggplot2::ggplot(tibble::tibble(trait = factor(resp_info$label, levels = resp_info$label))) +
  ggplot2::geom_text(ggplot2::aes(x = 1, y = trait, label = trait), colour = col_ink_r, hjust = 1, size = 2.35,
                     fontface = "bold") +
  ggplot2::scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
  ggplot2::scale_y_discrete(limits = rev(resp_info$label)) +
  ggplot2::theme_void(base_size = 7, base_family = "sans") +
  ggplot2::theme(plot.margin = ggplot2::margin(0, 5, 2, 0))
# the letter only, 8 pt bold; the colour bar says what the cells are
a_block <- patchwork::wrap_plots(p_lab, p_grp, nrow = 1, widths = c(0.22, 1)) +
  patchwork::plot_annotation(
    title = "a",
    theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 8, colour = col_ink_r,
                                                              margin = ggplot2::margin(b = 2)),
                           plot.margin = ggplot2::margin(3, 3, 2, 3))
  )

# b-d: ranking and accumulated local effects ---------------------------------

# limits of a log axis holding the line, the ribbon and 1, 4 % of air
y_range <- function(d) {
  yl <- range(c(1, d$final_factor, d$runs_p05_factor, d$runs_p95_factor), na.rm = TRUE)
  exp(log(yl) + c(-0.04, 0.04) * diff(log(yl)))
}
ale_panel <- function(z, first) {
  z <- dplyr::arrange(z, k)
  ylim <- y_range(z)
  cc <- resp_colors[[z$target_var[1]]]
  ggplot2::ggplot(z, ggplot2::aes(x)) +
    ggplot2::geom_hline(yintercept = 1, colour = col_ref_line, linewidth = 0.25, linetype = "22") +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = runs_p05_factor, ymax = runs_p95_factor), fill = cc, alpha = 0.2) +
    ggplot2::geom_line(ggplot2::aes(y = final_factor), colour = cc, linewidth = lw_interval_r) +
    ggplot2::geom_rug(data = dplyr::filter(z, n_interval > 0), sides = "b", colour = cc, alpha = 0.5,
                      linewidth = 0.23) +
    # breaks from the limits, in the unit of the factor
    ggplot2::scale_y_log10(breaks = pretty(ylim, n = 4), labels = lab_num, limits = ylim, expand = c(0, 0)) +
    ggplot2::scale_x_continuous(breaks = function(l) pretty(l, n = 3), labels = lab_num) +
    ggplot2::labs(title = z$name[1], x = z$unit[1],
                  y = if (first) "Factor on the median" else NULL) +
    ggplot2::theme(plot.title = ggplot2::element_text(size = 6.6, face = "plain", colour = col_ink_r,
                                                      margin = ggplot2::margin(b = 3)),
                   axis.text = ggplot2::element_text(size = 5.6, colour = col_muted_r),
                   axis.title.x = ggplot2::element_text(size = 6, colour = col_muted_r,
                                                        margin = ggplot2::margin(t = 1)),
                   axis.title.y = ggplot2::element_text(size = 6, colour = col_muted_r),
                   plot.margin = ggplot2::margin(2, 4, 2, 3))
}
# the ranking, first panel of each row: the letter as a tag, the property as
# its title
rank_panel <- function(t, letter) {
  z <- imp %>%
    dplyr::filter(target_var == t, rank <= n_rank) %>%
    dplyr::arrange(dplyr::desc(rank)) %>%
    dplyr::mutate(y = dplyr::row_number(), scorpan = factor(scorpan, levels = names(scorpan_shape)))
  if (nrow(z) != n_rank || anyNA(z$scorpan)) stop("ranking of ", t, ": rows or SCORPAN groups missing")
  cc <- resp_colors[[t]]
  ggplot2::ggplot(z) +
    row_bands(seq_len(n_rank)) +
    ggplot2::geom_segment(ggplot2::aes(x = share_runs_p25, xend = share_runs_p75, y = y - 0.17, yend = y - 0.17),
                          colour = col_muted_r, linewidth = 0.7, alpha = 0.6) +
    ggplot2::geom_segment(ggplot2::aes(x = 0, xend = share, y = y + 0.1, yend = y + 0.1), colour = cc,
                          linewidth = 0.4) +
    ggplot2::geom_point(ggplot2::aes(share, y + 0.1, shape = scorpan), colour = cc, size = 1.8) +
    ggplot2::scale_shape_manual(values = scorpan_shape, guide = "none", drop = FALSE) +
    ggplot2::scale_y_continuous(breaks = z$y, labels = z$name, limits = c(0.4, n_rank + 0.6), expand = c(0, 0)) +
    ggplot2::scale_x_continuous(n.breaks = 3, expand = ggplot2::expansion(mult = c(0.01, 0.08))) +
    ggplot2::labs(x = "Importance (%)", y = NULL, tag = letter, title = resp_info$label[match(t, targets)]) +
    ggplot2::theme(plot.title = ggplot2::element_text(size = 7, face = "bold", colour = col_ink_r, hjust = 0,
                                                      margin = ggplot2::margin(b = 2)),
                   plot.title.position = "plot",
                   axis.ticks.y = ggplot2::element_blank(),
                   axis.text.y = ggplot2::element_text(size = 5.7, colour = col_ink_r),
                   axis.text.x = ggplot2::element_text(size = 5.6, colour = col_muted_r),
                   axis.title.x = ggplot2::element_text(size = 6, colour = col_muted_r),
                   plot.margin = ggplot2::margin(2, 6, 2, 3))
}
ale_rows <- lapply(seq_along(targets), function(i) {
  z <- dplyr::filter(a, target_var == targets[i])
  ps <- lapply(seq_len(n_ale), function(j) ale_panel(dplyr::filter(z, rank == j), j == 1))
  rk <- rank_panel(targets[i], letters[i + 1])
  row <- patchwork::wrap_plots(c(list(patchwork::wrap_elements(full = ggplot2::ggplotGrob(rk))), ps), nrow = 1,
                               widths = c(1.9, 1, 1, 1, 1)) +
    patchwork::plot_annotation(theme = ggplot2::theme(plot.margin = ggplot2::margin(4, 3, 1, 3)))
  patchwork::wrap_elements(full = patchwork::patchworkGrob(row))
})

# key of b-d -----------------------------------------------------------------

# the marks of the rows in neutral ink, two rows of up to three items and a
# row of the SCORPAN shapes; x in mm of the printed width
key_x <- c(0, 58, 116)
key_y <- c(2.5, 1.5, 0.5)
key <- tibble::tribble(
  ~col, ~row, ~mark,    ~label,
  1,    1,    "line",   "ALE of the final map model",
  2,    1,    "band",   "P5\u2013P95 over the hold-out repetitions",
  3,    1,    "ticks",  "Ends of the occupied ALE intervals",
  1,    2,    "dashed", "1 = geometric mean of the predictions",
  2,    2,    "iqr",    "Ranking: interquartile range over the runs"
) %>%
  dplyr::mutate(x0 = key_x[col], y = key_y[row])
km <- function(m) dplyr::filter(key, mark == m)
tick_dx <- c(0.4, 1.3, 1.9, 2.8, 4.2, 5.8)
shape_key <- tibble::tibble(x = seq(0, by = 30, length.out = length(scorpan_shape)), y = key_y[3],
                            g = names(scorpan_shape))
p_key <- ggplot2::ggplot() +
  ggplot2::geom_segment(data = km("line"), ggplot2::aes(x = x0, xend = x0 + 6, y = y, yend = y),
                        colour = col_ink_r, linewidth = lw_interval_r) +
  ggplot2::geom_rect(data = km("band"), ggplot2::aes(xmin = x0, xmax = x0 + 6, ymin = y - 0.25, ymax = y + 0.25),
                     fill = col_ink_r, alpha = 0.2) +
  ggplot2::geom_segment(data = tibble::tibble(x = km("ticks")$x0 + tick_dx, y = km("ticks")$y),
                        ggplot2::aes(x = x, xend = x, y = y - 0.28, yend = y + 0.12),
                        colour = col_ink_r, alpha = 0.5, linewidth = 0.23) +
  ggplot2::geom_segment(data = km("dashed"), ggplot2::aes(x = x0, xend = x0 + 6, y = y, yend = y),
                        colour = col_ref_line, linewidth = 0.25, linetype = "22") +
  ggplot2::geom_segment(data = km("iqr"), ggplot2::aes(x = x0, xend = x0 + 6, y = y, yend = y),
                        colour = col_muted_r, linewidth = 0.7, alpha = 0.6) +
  ggplot2::geom_text(data = key, ggplot2::aes(x = x0 + 7.5, y = y, label = label), hjust = 0, size = 2.1,
                     colour = col_ink_r) +
  ggplot2::geom_point(data = shape_key, ggplot2::aes(x = x + 3, y = y, shape = g), colour = col_ink_r, size = 1.8) +
  ggplot2::geom_text(data = shape_key, ggplot2::aes(x = x + 6, y = y, label = g), hjust = 0, size = 2.1,
                     colour = col_ink_r) +
  ggplot2::scale_shape_manual(values = scorpan_shape, guide = "none") +
  ggplot2::coord_cartesian(xlim = c(0, 176), ylim = c(0, 3), expand = FALSE, clip = "off") +
  ggplot2::theme_void(base_size = 7, base_family = "sans") +
  ggplot2::theme(plot.margin = ggplot2::margin(2, 4, 2, 6))

# extended data figure 7 -----------------------------------------------------

# heights in mm of the 170: a and the key hold fixed rows of text, the
# three rows of b-d share the rest
fig_ed7 <- patchwork::wrap_plots(c(list(patchwork::wrap_elements(full = patchwork::patchworkGrob(a_block))), ale_rows,
                                   list(p_key)),
                                 ncol = 1, heights = c(30, 42.5, 42.5, 42.5, 12.5))
save_figure_pair(fig_ed7, "fig08_effects_and_importance", fig_ed7_height_mm)
write_csv_project(a %>% dplyr::mutate(trait = as.character(trait)), file.path(paths$figures, "fig08_ale_display.csv"))

# check ----------------------------------------------------------------------
# expected: climate share 49.6, 66.0, 43.6 %; shares of the four predictors
# shown: rooting depth 9.3, 5.5, 4.6, 4.6 %; D95 12.6, 12.2, 9.9, 8.2 %;
# ratio 9.1, 7.6, 5.6, 5.0 %; ALE ranges (max / min of the final factor)
# rooting depth 1.04 to 1.18, D95 1.25 to 1.39, ratio 1.04 to 1.21

print(g %>%
        dplyr::select(trait, scorpan, share_final) %>%
        tidyr::pivot_wider(names_from = scorpan, values_from = share_final))
print(a %>%
        dplyr::group_by(trait, rank, name, share, runs_selected, unit) %>%
        dplyr::summarise(range_final = max(final_factor) / min(final_factor), .groups = "drop"), n = Inf)
