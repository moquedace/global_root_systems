rm(list = ls()); gc()

# Figure 4 and Extended Data Fig. 9: the rooting depth implied by the water
# storage of the rooting zone (Stocker et al. 2023, z_CWDX80, called the
# water-balance depth: a different quantity from the measured maximum
# rooting depth) against the measured rooting depth.
#
# Figure 4, at the sites whose excavation reached the end of the roots:
# - a: median of z / observed per biome (biomes with >= 20 complete sites),
#   with the deepest record of the site (filled, the main version: the
#   water access of a community is set by its deepest roots) and the median
#   of its plants (open)
# - b: the comparison of Stocker et al., the 10th and 90th percentiles of
#   the water-balance depth and of the deepest records of the complete sites
#   of each biome, as a ratio at the same percentile, on the rows of a. Not
#   the ratio by number of plants at the site: its fall is mostly biome
#   composition, with no fall within the biomes
# - c: agreement on "deeper than 2 m", Cohen's kappa, with the agreement and
#   the chance agreement of each version written beside
# a and b share one log range, so their ratios compare by eye.
# Extended Data Fig. 9:
# - a: deepest record against the water-balance depth, complete sites
#   filled and lower bounds (censored) open; dashed 1:1 and the line of the
#   fit of ln(deepest) on ln(z) at the complete sites
# - b, c: Spearman correlation of ln(water-balance / observed depth) with
#   precipitation seasonality (CHELSA bio15) and annual precipitation
#   (bio12), over all complete sites and within each biome group with >= 20
#   of them, deepest record (filled) and median of the plants (open)
# - d: the same log ratio in the quintiles of bio15
# The statistics table keeps ln(observed / z), the sense in which the gate
# of the analysis was fixed; b to d show its negative, the sense of figure 4
# (correlations and medians change sign, the ends of the intervals swap).
# Intervals: P5-P95 of 1,000 resamples of the 2-degree blocks (from the
# statistics table). The fit line of a and the quintile positions of d are
# recomputed from the site table, as the analysis computed them.
#
# usage: source() it after 06_applications/01_water_balance.R
# cost: seconds
#
# inputs (paths$tables, 06_applications/01_water_balance.R):
#   stocker_depth_stage1.csv (statistics with intervals, by version: median
#   of the plants or deepest record), stocker_depth_points.csv (one row per
#   site), stocker_biome_quantiles.csv (percentiles by biome)
# outputs (paths$figures): fig4_water.png and .pdf (Figure 4);
#   figED_stocker_stage1.png and .pdf (Extended Data Fig. 9)
# supports: Fig. 4; Extended Data Fig. 9; Results "Rooting depth and water
#   storage"; Methods "Measured rooting depth and water balance"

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

fig4_height_mm <- 140
fig_ed9_height_mm <- 160
f_st <- file.path(paths$tables, "stocker_depth_stage1.csv")
f_pts <- file.path(paths$tables, "stocker_depth_points.csv")
f_q <- file.path(paths$tables, "stocker_biome_quantiles.csv")
col_depth <- unname(resp_colors["rooting_depth"])
ratio_lab <- "Water-balance depth / measured depth (log scale)"
log_breaks <- c(0.1, 0.3, 1, 3, 10)
# biome groups of b and c of Extended Data Fig. 9: those with >= 20 complete
# sites (the rule of the analysis)
min_group <- 20
# the pit classes of the censored set (complete or lower bound)
pit_flagged <- c("complete", "partly complete (censored)", "lower bound (censored)")

stop_if_missing(c(f_st, f_pts, f_q))

st <- read_csv_pt(f_st) %>% dplyr::filter(set == "complete")
pts_all <- read_csv_pt(f_pts)
if (!all(c("max", "median") %in% st$value)) stop("stocker_depth_stage1.csv without the two versions")

# figure 4 -------------------------------------------------------------------

# the main version (deepest record) in the colour of the depth, the median
# of the plants in the blue-grey of the comparisons
val_lab4 <- c(max = "Deepest record", median = "Median of the plants")
pct_lab <- c(ratio_p90 = "90th percentile", ratio_p10 = "10th percentile")
col_version4 <- c(max = col_depth, median = col_secondary_r)
col_pct <- c(ratio_p90 = col_depth, ratio_p10 = col_secondary_r)
version_f <- function(v) factor(val_lab4[v], levels = val_lab4)
pts4 <- pts_all %>% dplyr::filter(pit == "complete", !is.na(z_m))

# a: per biome
n_biome <- table(pts4$biome_short)
fa <- st %>%
  dplyr::filter(startsWith(statistic, "zobs:")) %>%
  dplyr::mutate(biome = sub("^zobs:", "", statistic), version = version_f(value))
lv <- fa %>%
  dplyr::filter(value == "max") %>%
  dplyr::arrange(estimate) %>%
  dplyr::pull(biome)
fa <- fa %>% dplyr::mutate(y = match(biome, lv) + ifelse(value == "max", 0.15, -0.15))

# b: per biome, the same percentile of the two depths
fb <- read_csv_pt(f_q) %>%
  dplyr::filter(statistic %in% names(pct_lab), biome %in% lv) %>%
  dplyr::mutate(pct = factor(pct_lab[statistic], levels = pct_lab),
                y = match(biome, lv) + ifelse(statistic == "ratio_p90", 0.15, -0.15))
if (nrow(fb) != 2 * length(lv)) stop("biomes of stocker_biome_quantiles.csv differ from panel a")

# a and b on the same rows and the same log range
lim_ab <- range(c(fa$p05, fa$p95, fb$p05, fb$p95)) * c(0.85, 1.15)
# a panel of ratios by biome: band behind every second biome, the interval
# and the point of each series, the key inside at the bottom right
ratio_panel <- function(d, grp, cols, xlab, tag, ylab) {
  ggplot2::ggplot(d, ggplot2::aes(estimate, y, shape = .data[[grp]], colour = .data[[grp]])) +
    row_bands(seq_along(lv)) +
    ggplot2::geom_vline(xintercept = 1, colour = col_ref_line, linewidth = lw_ref_r, linetype = "22") +
    ggplot2::geom_linerange(ggplot2::aes(xmin = p05, xmax = p95), linewidth = lw_interval_r) +
    ggplot2::geom_point(fill = "white", size = pt_size_r, stroke = pt_stroke_r) +
    ggplot2::scale_x_log10(limits = lim_ab, breaks = log_breaks, labels = lab_num, expand = c(0, 0)) +
    ggplot2::scale_y_continuous(limits = c(0.5, length(lv) + 0.5), breaks = seq_along(lv), labels = ylab,
                                expand = c(0, 0)) +
    ggplot2::scale_shape_manual(values = c(16, 21), name = NULL) +
    ggplot2::scale_colour_manual(values = cols, name = NULL) +
    ggplot2::labs(x = xlab, y = NULL, tag = tag) +
    theme_roots() +
    ggplot2::theme(axis.line.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank(),
                   legend.position = c(0.98, 0.02), legend.justification = c(1, 0),
                   legend.background = ggplot2::element_blank(), legend.key = ggplot2::element_blank())
}
pa <- ratio_panel(fa, "version", unname(col_version4[names(val_lab4)]), ratio_lab, "a",
                  paste0(lv, " (n = ", as.integer(n_biome[lv]), ")"))
# the rows of a, without repeating its labels
pb <- ratio_panel(fb, "pct", unname(col_pct[names(pct_lab)]),
                  "Water-balance / deepest recorded depth,\nsame percentile of the biome (log scale)", "b", NULL)

# c: agreement above 2 m, the agreement written in a column of its own, in
# the colour of the version
fc <- st %>%
  dplyr::filter(statistic %in% c("kappa_2m", "agree_2m_pct", "agree_2m_chance_pct")) %>%
  dplyr::select(value, statistic, estimate, p05, p95) %>%
  tidyr::pivot_wider(names_from = statistic, values_from = c(estimate, p05, p95)) %>%
  dplyr::mutate(version = version_f(value),
                txt = paste0(sprintf("%.1f", estimate_agree_2m_pct), "% agreement  |  ",
                             sprintf("%.1f", estimate_agree_2m_chance_pct), "% by chance"))
# the kappa axis from the data, a little beyond the intervals and the zero
lim_k <- range(c(0, fc$p05_kappa_2m, fc$p95_kappa_2m))
lim_k <- lim_k + c(-1, 1) * 0.08 * diff(lim_k)
pc <- ggplot2::ggplot(fc, ggplot2::aes(estimate_kappa_2m, version, shape = version, colour = version)) +
  ggplot2::geom_vline(xintercept = 0, colour = col_ref_line, linewidth = lw_ref_r, linetype = "22") +
  ggplot2::geom_linerange(ggplot2::aes(xmin = p05_kappa_2m, xmax = p95_kappa_2m), linewidth = lw_interval_r) +
  ggplot2::geom_point(fill = "white", size = pt_size_r, stroke = pt_stroke_r) +
  ggplot2::scale_colour_manual(values = unname(col_version4[names(val_lab4)]), guide = "none") +
  ggplot2::scale_x_continuous(limits = lim_k, labels = lab_num) +
  ggplot2::scale_y_discrete(limits = unname(rev(val_lab4))) +
  ggplot2::scale_shape_manual(values = c(16, 21), guide = "none") +
  ggplot2::labs(x = "Cohen's kappa, deeper than 2 m (0 = chance)", y = NULL, tag = "c") +
  theme_roots() +
  ggplot2::theme(axis.line.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank())
pt <- ggplot2::ggplot(fc, ggplot2::aes(0, version, colour = version)) +
  ggplot2::geom_text(ggplot2::aes(label = txt), hjust = 0, size = 6 / ggplot2::.pt) +
  ggplot2::scale_colour_manual(values = unname(col_version4[names(val_lab4)]), guide = "none") +
  ggplot2::scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
  ggplot2::scale_y_discrete(limits = unname(rev(val_lab4))) +
  ggplot2::theme_void(base_size = 7, base_family = "sans")
# a and b side by side on the same rows, c and its column in a row of their
# own, wrapped as one element so c does not take the margin of the biome
# names of a
row_c <- patchwork::wrap_elements(full = patchwork::patchworkGrob(
  patchwork::wrap_plots(pc, pt, nrow = 1, widths = c(1.25, 1))))
fig4 <- ((pa | pb) + patchwork::plot_layout(widths = c(1.35, 1))) / row_c +
  patchwork::plot_layout(heights = c(3, 1)) +
  patchwork::plot_annotation(
    # "a different quantity from" (was "another quantity than")
    caption = paste0("Stocker et al. 2023 convert the water storage of the rooting zone into a depth, a different ",
                     "quantity from the measured maximum rooting depth.\nSites whose excavation reached the end ",
                     "of the roots; in b, the same percentile of the two depths in each biome, the comparison of ",
                     "Stocker et al.; P5\u2013P95 of 1,000 resamples of 2-degree blocks."),
    theme = ggplot2::theme(plot.caption = ggplot2::element_text(size = 5.6, colour = col_muted_r, hjust = 0))
  )
save_figure_pair(fig4, "fig4_water", fig4_height_mm)

# extended data figure 9 -----------------------------------------------------

# the median of the plants in the blue-grey of the comparisons, the deepest
# record in the colour of the depth
val_lab9 <- c(median = "Median of the plants", max = "Deepest record")
col_version9 <- c(median = col_secondary_r, max = col_depth)
# the sites with a water-balance depth, on the log scale of the analysis
# (ln of cm); flagged = complete or lower bound (the censored set)
use <- pts_all %>%
  dplyr::filter(is.finite(z_m), is.finite(obs_med_m)) %>%
  dplyr::mutate(ln_z = log(z_m * 100), ln_obs = log(obs_max_m * 100), obs_m = obs_max_m,
                complete = pit == "complete", flagged = pit %in% pit_flagged)
cmp <- use %>% dplyr::filter(complete)
fa9 <- use %>%
  dplyr::filter(flagged) %>%
  dplyr::mutate(kind = ifelse(complete, "Complete (reached the end of the roots)", "Lower bound (censored)"))
if (any(!is.finite(fa9$ln_obs))) stop("flagged sites without the deepest record")

# a: deepest record against the water-balance depth, with the fit at the
# complete sites
fit <- stats::lm(ln_obs ~ ln_z, data = cmp)
zz <- seq(min(cmp$ln_z), max(cmp$ln_z), length.out = 50)
line_fit <- tibble::tibble(z_m = exp(zz) / 100, obs_m = exp(stats::predict(fit, data.frame(ln_z = zz))) / 100)
pa9 <- ggplot2::ggplot(fa9, ggplot2::aes(z_m, obs_m)) +
  ggplot2::geom_abline(slope = 1, intercept = 0, colour = col_ref_line, linewidth = lw_ref_r, linetype = "22") +
  ggplot2::geom_point(ggplot2::aes(shape = kind), colour = col_depth, size = 0.85, stroke = 0.3, alpha = 0.7) +
  ggplot2::geom_line(data = line_fit, colour = col_ink_r, linewidth = lw_interval_r) +
  ggplot2::scale_x_log10(labels = lab_num) +
  ggplot2::scale_y_log10(labels = lab_num) +
  ggplot2::scale_shape_manual(values = c(16, 1), name = NULL) +
  ggplot2::labs(x = "Water-balance depth, Stocker et al. 2023 (m, log scale)",
                y = "Deepest recorded rooting depth (m, log scale)", tag = "a") +
  theme_roots() +
  # legend above the panel, where it covers no point
  ggplot2::theme(legend.position = "top", legend.margin = ggplot2::margin(0, 0, 0, 0))

# b, c: rows = all complete sites on top, then the biome groups with >= 20
# complete sites in the order of the biome panels, each with its n
groups_ok <- cmp %>%
  dplyr::count(biome_group) %>%
  dplyr::filter(!is.na(biome_group), n >= min_group) %>%
  dplyr::pull(biome_group)
n_grp <- table(cmp$biome_group)
grp_rows <- c("all", intersect(biome_group_order, groups_ok))
grp_lab <- c(all = paste0("All complete sites (", nrow(cmp), ")"),
             stats::setNames(paste0(groups_ok, " (", as.integer(n_grp[groups_ok]), ")"), groups_ok))[grp_rows]
fr <- st %>%
  dplyr::filter(grepl("^rho_bio1[25](\\|group:|$)", statistic)) %>%
  dplyr::mutate(var = sub("^rho_(bio1[25]).*$", "\\1", statistic),
                grp = ifelse(grepl("[|]group:", statistic), sub("^.*[|]group:", "", statistic), "all"),
                y = length(grp_rows) + 1 - match(grp, grp_rows) + ifelse(value == "max", 0.15, -0.15),
                version = factor(val_lab9[value], levels = val_lab9)) %>%
  # in the sense of figure 4, water balance over observed
  dplyr::mutate(estimate = -estimate, p05_new = -p95, p95 = -p05, p05 = p05_new) %>%
  dplyr::select(-p05_new)
if (anyNA(fr$y) || nrow(fr) != 2 * 2 * length(grp_rows)) stop("rows of the correlations not as expected")
x_rho <- ceiling(10 * max(abs(c(fr$p05, fr$p95)), na.rm = TRUE)) / 10
rho_panel <- function(v, xlab, tag) {
  ggplot2::ggplot(fr %>% dplyr::filter(var == v), ggplot2::aes(estimate, y, shape = version, colour = version)) +
    row_bands(seq_along(grp_rows)) +
    ggplot2::geom_vline(xintercept = 0, colour = col_ref_line, linewidth = lw_ref_r, linetype = "22") +
    ggplot2::geom_linerange(ggplot2::aes(xmin = p05, xmax = p95), linewidth = lw_interval_r) +
    ggplot2::geom_point(fill = "white", size = pt_size_r, stroke = pt_stroke_r) +
    ggplot2::scale_y_continuous(breaks = rev(seq_along(grp_rows)), labels = unname(grp_lab),
                                limits = c(0.5, length(grp_rows) + 0.5), expand = c(0, 0)) +
    ggplot2::scale_x_continuous(limits = c(-x_rho, x_rho), labels = lab_num) +
    ggplot2::scale_shape_manual(values = c(21, 16), name = NULL) +
    ggplot2::scale_colour_manual(values = unname(col_version9[names(val_lab9)]), name = NULL) +
    ggplot2::labs(x = xlab, y = NULL, tag = tag) +
    theme_roots() +
    ggplot2::theme(legend.position = "bottom", axis.line.y = ggplot2::element_blank(),
                   axis.ticks.y = ggplot2::element_blank())
}
# "precipitation" in the axes of b to d, not "rainfall": CHELSA bio12 and
# bio15 are precipitation, rain and snow (as the text and the legend of
# Extended Data Fig. 9)
pb9 <- rho_panel("bio15", "Spearman correlation with precipitation seasonality\nof ln(water-balance / observed depth)",
                 "b")
pc9 <- rho_panel("bio12", "Spearman correlation with annual precipitation\nof ln(water-balance / observed depth)",
                 "c")

# d: the log ratio in the quintiles of bio15 of the complete sites, the two
# versions side by side at the middle of each quintile
br15 <- stats::quantile(cmp$bio15, seq(0, 1, 0.2), na.rm = TRUE, names = FALSE)
bu15 <- unique(br15)
fq <- st %>%
  dplyr::filter(startsWith(statistic, "bio15_quintile_")) %>%
  dplyr::mutate(k = as.integer(sub(".*_", "", statistic)), mid = (bu15[k] + bu15[k + 1]) / 2,
                x = mid + ifelse(value == "max", 1.5, -1.5), version = factor(val_lab9[value], levels = val_lab9)) %>%
  # in the sense of figure 4
  dplyr::mutate(estimate = -estimate, p05_new = -p95, p95 = -p05, p05 = p05_new) %>%
  dplyr::select(-p05_new)
pd9 <- ggplot2::ggplot(fq, ggplot2::aes(x, estimate, shape = version, colour = version)) +
  ggplot2::geom_hline(yintercept = 0, colour = col_ref_line, linewidth = lw_ref_r, linetype = "22") +
  ggplot2::geom_linerange(ggplot2::aes(ymin = p05, ymax = p95), linewidth = lw_interval_r) +
  ggplot2::geom_point(fill = "white", size = pt_size_r, stroke = pt_stroke_r) +
  ggplot2::scale_y_continuous(labels = lab_num) +
  ggplot2::scale_shape_manual(values = c(21, 16), name = NULL) +
  ggplot2::scale_colour_manual(values = unname(col_version9[names(val_lab9)]), name = NULL) +
  ggplot2::labs(x = "Precipitation seasonality (CHELSA bio15, quintiles)", y = "ln(water-balance / observed depth)",
                tag = "d") +
  theme_roots() +
  ggplot2::theme(legend.position = "bottom")
# each panel its own element (aligned with the long labels of b, the y
# title of d stood far from its axis)
el <- function(p) patchwork::wrap_elements(full = ggplot2::ggplotGrob(p))
fig_ed9 <- patchwork::wrap_plots(el(pa9), el(pb9), el(pc9), el(pd9), ncol = 2, heights = c(1.2, 1))
save_figure_pair(fig_ed9, "figED_stocker_stage1", fig_ed9_height_mm)

# check ----------------------------------------------------------------------
# expected: figure 4a, z / observed of the deepest record 5.5 in tropical
# grassland, 3.3 in tropical moist forest (3.7 with the median of the
# plants), 0.46 in boreal forest and 0.56 in deserts; kappa 0.07 (deepest)
# and 0.10 (median); in b, the 90th percentiles at 4.15 in tropical
# grassland, 2.27 in temperate broadleaf, 2.17 in temperate conifer, 1.58 in
# tropical moist forest, the other four near 1. Extended Data Fig. 9, the
# correlations of the median version with bio15 and bio12 0.25 in the sense
# shown (-0.25 in the table); the slope of the fit line of a equal to the
# slope of the deepest version in the table (the site table is rounded to 4
# decimals, so equal to about the third decimal)

print(fa %>% dplyr::select(value, biome, estimate, p05, p95), n = Inf, width = Inf)
print(fb %>% dplyr::select(statistic, biome, estimate, p05, p95), n = Inf, width = Inf)
print(fc %>% dplyr::select(value, estimate_kappa_2m, p05_kappa_2m, p95_kappa_2m, txt), width = Inf)
message("Extended Data Fig. 9: ", nrow(fa9), " flagged sites, ", nrow(cmp), " complete; slope of the fit line ",
        round(unname(stats::coef(fit)[2]), 4), " (table: ",
        paste(st$estimate[st$statistic == "slope" & st$value == "max"], collapse = ", "), ")")
