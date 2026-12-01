rm(list = ls()); gc()

# Figure 5 and Extended Data Fig. 10: forest root carbon from the
# root:shoot map against the IPCC Tier 1 (Table 4.4 of the 2019 Refinement,
# strict and expanded), Spawn et al. 2020 and Huang et al. 2021, all on the
# same aboveground biomass (Spawn AGB, forest of the ESA CCI land cover
# 2010).
#
# Since round 1 of the co-authors (2026-12-01) this study is the sum of the
# cell medians of the ratio map: at the forest test points the median
# reproduces the measured root biomass (1.01 in all forest) and the
# lognormal mean overestimates it about as much as the Tier 1 (1.15 against
# 1.17; 06_applications/05_carbon_at_sites.R). The lognormal mean stays as
# an open circle in a and d.
#
# Figure 5:
# - a: forest BGB of the five estimates as bars from zero, with the value
#   and the share of the AGB each covers in two columns; this study as the
#   sum of the cell medians, the lognormal mean as an open circle; whiskers
#   5-95 %: for the IPCC its 10,000 Monte Carlo draws, for this study the
#   interval of the sum of the medians with spatially correlated errors of
#   the ratio map growing with the distance to the data
#   (08_carbon_median_total.R, main fit); Huang on its own ratio over the
#   Spawn AGB
# - b: the expanded Tier 1 against the biome table (median) and this study
#   at the forest test points of the 100 runs, all forest and the tropical
#   moist forests: bias factor of the ratio (median and P5-P95 of the runs),
#   the weighted NSE written beside
# - c: map of this study (sum of the cell medians) minus the expanded IPCC,
#   Mg C per ha of forest, on the equal-area print grid of the carbon sums
#   (2,595 x 1,147, about 13 km); a symmetric diverging scale of nine
#   classes, terracotta (this study below) to purple (above), the pair that
#   stays farthest apart under simulated colour-vision deficiency
# - d: BGB of the African tropical rainforest zone (FAO tropical rainforest
#   zone in Africa inside WWF biome 1), this study (sum of the cell medians
#   of the region, the lognormal mean as an open circle) against the
#   expanded IPCC, with the difference and the number of ratio sites in
#   Africa
# - e: the stock test, sum of the predicted over the sum of the measured BGB
#   (R of each estimate x measured AGB, against the measured BGB) at the
#   forest test points with both masses, median and 5-95 % of the runs; all
#   forest and the tropical moist forests, for this study (median, and the
#   mean as an open circle), the biome table (median), the expanded IPCC and
#   the strict IPCC on its own set (the test points with a strict R). It
#   replaces the boreal BGB:AGB of before round 1: by the median this study
#   is 9 % above the expanded IPCC there, not told apart
# Extended Data Fig. 10: BGB:AGB of the ten biomes with most forest AGB, by
# estimate, as a labelled matrix on a grey log scale (this study as the sum
# of the cell medians over the sum of the AGB; Huang as mapped, its BGB over
# its own AGB).
#
# usage: source() it after 06_applications/04_carbon_sums.R,
#   05_carbon_at_sites.R, 07_carbon_regions.R and 08_carbon_median_total.R
# cost: seconds
#
# inputs (paths$tables): n8_bgb_global.csv and n8_bgb_by_biome.csv (Pg C;
#   06_applications/04_carbon_sums.R), n8_bgb_interval_median.csv and
#   carbon_median_named_regions.csv (06_applications/08_carbon_median_total.R),
#   ipcc_points_by_run.csv and ratio_inventory_summary.csv
#   (06_applications/05_carbon_at_sites.R), n8_tropics_by_continent.csv and
#   n8_ratio_locations_by_continent.csv (06_applications/07_carbon_regions.R);
#   paths$figures/data/n8_print_sums.parquet (sums on the print grid,
#   06_applications/04_carbon_sums.R); the land (figure_common.R)
# outputs (paths$figures): fig_n8_carbon.png and .pdf (Figure 5);
#   fig_n8_ratio_matrix.png and .pdf (Extended Data Fig. 10)
# supports: Fig. 5; Extended Data Fig. 10; Results "Allocation and forest
#   root carbon"; Methods "Forest root carbon" (the map of the difference on
#   a display grid of about 13 km)

library(sf)
library(dplyr)
library(readr)
library(tibble)
library(tidyr)
library(arrow)
library(ggplot2)
library(patchwork)
library(ragg)

source(file.path(getOption("root_systems.root", "."), "scripts/00_config.R"))
source(file.path(project_root, "scripts/functions/figure_common.R"))
source(file.path(project_root, "scripts/functions/roots_figure.R"))

# planar geometry for the land of the map (with s2 the crop of the countries
# fails and the land is not drawn)
sf::sf_use_s2(FALSE)

# settings -------------------------------------------------------------------

fig5_height_mm <- 170
fig_ed10_height_mm <- 75
print_grid <- c(2595, 1147)
f_global <- file.path(paths$tables, "n8_bgb_global.csv")
f_by_biome <- file.path(paths$tables, "n8_bgb_by_biome.csv")
f_interval <- file.path(paths$tables, "n8_bgb_interval_median.csv")
f_ipcc_runs <- file.path(paths$tables, "ipcc_points_by_run.csv")
f_tropics <- file.path(paths$tables, "n8_tropics_by_continent.csv")
f_rloc <- file.path(paths$tables, "n8_ratio_locations_by_continent.csv")
f_named <- file.path(paths$tables, "carbon_median_named_regions.csv")
f_inv <- file.path(paths$tables, "ratio_inventory_summary.csv")
f_print <- file.path(paths$figures, "data", "n8_print_sums.parquet")
est_lev <- c("This study", "IPCC strict", "IPCC expanded", "Spawn", "Huang")
est_col <- c("This study" = unname(resp_colors["root_shoot_ratio"]), "IPCC strict" = "#8A6944",
             "IPCC expanded" = "#BA9259", "Spawn" = "#4B6370", "Huang" = "#8B9FA8")
# the difference map: nine classes, symmetric around 0
brk <- c(-Inf, -20, -10, -5, -2, 2, 5, 10, 20, Inf)
map_col <- c("#8A3F24", "#B86C40", "#D79B67", "#EBC8A5", "#F2F1EA", "#D7CBE4", "#B39BCB", "#8667A7", "#59437B")

stop_if_missing(c(f_global, f_by_biome, f_interval, f_ipcc_runs, f_tropics, f_rloc, f_named, f_inv, f_print))

# inputs ---------------------------------------------------------------------

# global totals by mask, estimate and version (Pg C, share of the AGB
# covered, Monte Carlo of the IPCC); by biome and AOA (every column in Pg C,
# the ratios are quotients of sums)
ge <- read_csv_pt(f_global) %>% dplyr::filter(mask == "esa")
by_b <- read_csv_pt(f_by_biome)
pick <- function(est, ver, col) {
  v <- ge[[col]][ge$estimate == est & ge$version == ver]
  if (length(v) != 1) stop("no single value of ", col, " for ", est, " / ", ver)
  v
}
# interval of the total of this study: the sum of the cell medians, the main
# covariance (equal weights) with the error growing with the distance to the
# data
iv_main <- read_csv_pt(f_interval) %>%
  dplyr::filter(estimator == "median", area == "globe", error_model == "growing with distance (factors of the 68)",
                version == "main (equal weights)")
if (nrow(iv_main) != 1 || abs(iv_main$total_pgc - pick("ours", "median", "bgb_pgc")) > 0.01) {
  stop("n8_bgb_interval_median.csv: no single globe row of the median (distance, main), or its total differs from",
       " the global table")
}
totals <- tibble::tibble(
  estimate = est_lev, y = 5:1,
  stock = c(pick("ours", "median", "bgb_pgc"), pick("IPCC strict", "JRC origin", "bgb_pgc"),
            pick("IPCC expanded", "JRC origin", "bgb_pgc"), pick("Spawn", "-", "bgb_pgc"),
            pick("Huang", "own ratio on the Spawn AGB", "bgb_pgc")),
  coverage = c(pick("ours", "median", "agb_cover_pct"), pick("IPCC strict", "JRC origin", "agb_cover_pct"),
               pick("IPCC expanded", "JRC origin", "agb_cover_pct"), pick("Spawn", "-", "agb_cover_pct"),
               pick("Huang", "own ratio on the Spawn AGB", "agb_cover_pct")),
  lo = c(iv_main$p05_pgc, pick("IPCC strict", "JRC origin", "mc_p05_pgc"),
         pick("IPCC expanded", "JRC origin", "mc_p05_pgc"), NA, NA),
  hi = c(iv_main$p95_pgc, pick("IPCC strict", "JRC origin", "mc_p95_pgc"),
         pick("IPCC expanded", "JRC origin", "mc_p95_pgc"), NA, NA)
)
# the open circle: the lognormal mean
mean_total <- pick("ours", "mean (lognormal)", "bgb_pgc")
# the stocks of the biome table add up to the global totals
gap <- abs(c(sum(by_b$ours_median) - totals$stock[1], sum(by_b$expanded) - totals$stock[3],
             sum(by_b$spawn) - totals$stock[4], sum(by_b$huang) - totals$stock[5]))
if (max(gap) > 1e-8) {
  stop("the biome table does not add up to the global totals: ", paste(signif(gap, 3), collapse = " "))
}

# a: stocks ------------------------------------------------------------------

p_a <- ggplot2::ggplot(totals) +
  row_bands(1:5) +
  ggplot2::geom_segment(ggplot2::aes(x = 0, xend = stock, y = y, yend = y, colour = estimate), linewidth = 2.5,
                        alpha = 0.2) +
  ggplot2::geom_errorbar(ggplot2::aes(xmin = lo, xmax = hi, y = y), orientation = "y", width = 0.18,
                         linewidth = lw_interval_r, colour = col_ink_r, na.rm = TRUE) +
  ggplot2::geom_point(ggplot2::aes(stock, y, colour = estimate), size = pt_size_r) +
  ggplot2::annotate("point", x = mean_total, y = 5, shape = 21, size = 1.75, fill = "white",
                    colour = est_col[["This study"]], stroke = 0.5) +
  # value and coverage columns right of the longest whisker
  ggplot2::geom_text(ggplot2::aes(x = 100, y = y, label = sprintf("%.1f", stock)), hjust = 1, size = 2.25,
                     colour = col_ink_r) +
  ggplot2::geom_text(ggplot2::aes(x = 123, y = y, label = sprintf("%.1f%%", coverage)), hjust = 1, size = 2.25,
                     colour = col_muted_r) +
  ggplot2::annotate("text", x = 100, y = 5.72, label = "Pg C", hjust = 1, size = 2.1, fontface = "bold",
                    colour = col_ink_r) +
  ggplot2::annotate("text", x = 123, y = 5.72, label = "AGB\ncovered", hjust = 1, size = 2.1, fontface = "bold",
                    colour = col_ink_r) +
  ggplot2::annotate("segment", x = 0, xend = 85, y = 0.5, yend = 0.5, linewidth = 0.22, colour = "#A4ADAA") +
  ggplot2::scale_colour_manual(values = est_col) +
  ggplot2::scale_x_continuous(breaks = c(0, 20, 40, 60, 80), expand = c(0, 0)) +
  ggplot2::scale_y_continuous(breaks = totals$y, labels = totals$estimate, limits = c(0.5, 6), expand = c(0, 0)) +
  ggplot2::coord_cartesian(xlim = c(0, 125), clip = "off") +
  ggplot2::labs(x = "Belowground biomass carbon (Pg C)", y = NULL, tag = "a") +
  theme_roots() +
  ggplot2::theme(axis.line.x = ggplot2::element_blank(), axis.text = ggplot2::element_text(size = 6.2))

# b: the tier 1 at the forest test points (expanded version) -----------------

qq <- function(x, p) stats::quantile(x, p, na.rm = TRUE, names = FALSE)
d_lev <- c("IPCC expanded", "Biome table / median", "This study")
d_col <- c("IPCC expanded" = est_col[["IPCC expanded"]], "Biome table / median" = col_ink_r,
           "This study" = est_col[["This study"]])
fdd <- read_csv_pt(f_ipcc_runs) %>%
  dplyr::filter(version == "expanded", subset %in% c("all forest", "tropical moist broadleaf"),
                estimate %in% c("ipcc", "biome_median", "ours")) %>%
  dplyr::group_by(subset, estimate) %>%
  dplyr::summarise(n = stats::median(n), runs = dplyr::n(), bias = stats::median(bias_factor),
                   lo = qq(bias_factor, 0.05), hi = qq(bias_factor, 0.95), nse = stats::median(nse_w),
                   .groups = "drop") %>%
  dplyr::group_by(subset) %>%
  dplyr::mutate(sub = paste0(ifelse(subset == "all forest", "All forest", "Tropical moist forest"),
                             " (", round(stats::median(n)), " test points, ", max(runs), " runs)")) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(est = factor(c(ipcc = "IPCC expanded", biome_median = "Biome table / median",
                               ours = "This study")[estimate], levels = rev(d_lev)))
x_txt <- max(fdd$hi, na.rm = TRUE) * 1.12
# geom_blank first, so the y scale is discrete before the bands (numbers)
p_b <- ggplot2::ggplot(fdd, ggplot2::aes(bias, est, colour = est)) +
  ggplot2::geom_blank() +
  row_bands(seq_along(d_lev)) +
  ggplot2::geom_vline(xintercept = 1, colour = col_ref_line, linewidth = lw_ref_r, linetype = "22") +
  ggplot2::geom_linerange(ggplot2::aes(xmin = lo, xmax = hi), linewidth = lw_interval_r) +
  ggplot2::geom_point(size = pt_size_r) +
  ggplot2::geom_text(ggplot2::aes(x = x_txt, label = paste("NSE", sub("^-", "\u2212", sprintf("%.2f", nse)))),
                     hjust = 0, size = 2, colour = col_muted_r) +
  ggplot2::facet_wrap(~ sub, ncol = 1) +
  ggplot2::scale_x_log10(labels = lab_num) +
  ggplot2::scale_colour_manual(values = d_col, guide = "none") +
  ggplot2::coord_cartesian(clip = "off") +
  ggplot2::labs(x = "Bias factor of the root:shoot ratio\n(prediction / observation, log scale)", y = NULL,
                tag = "b") +
  theme_roots() +
  ggplot2::theme(strip.text = ggplot2::element_text(size = 6, face = "bold", hjust = 0),
                 plot.margin = ggplot2::margin(5, 34, 4, 5))

# c: map of this study minus the expanded tier 1 -----------------------------

# this study as the sum of the cell medians: bgb_ours of the print grid (the
# lognormal mean is bgb_ours_mean); 6.25 ha per 250 m cell
pr <- arrow::read_parquet(f_print) %>%
  dplyr::filter(n_forest > 0, agb_ours > 0, agb_exp > 0) %>%
  dplyr::mutate(diff = (bgb_ours / agb_ours - bgb_exp / agb_exp) * agb / (n_forest * 6.25))
if (any(!is.finite(pr$diff)) || anyDuplicated(pr[c("row", "col")]) > 0 ||
    any(pr$row < 1 | pr$row > print_grid[2] | pr$col < 1 | pr$col > print_grid[1])) {
  stop("pixels of the print grid not finite, repeated or out of the grid")
}
cls <- cut(pr$diff, brk, labels = FALSE)
img <- matrix("#00000000", nrow = print_grid[2], ncol = print_grid[1])
img[cbind(pr$row, pr$col)] <- map_col[cls]
base <- map_layers()
p_c <- map_light(img, land_fill = "#E5E5DF", globe = base$globe, land = base$land) +
  ggplot2::labs(tag = "c") +
  ggplot2::theme(plot.tag = ggplot2::element_text(size = 8, face = "bold", colour = col_ink_r),
                 plot.margin = ggplot2::margin(2, 2, 0, 2))
key <- data.frame(x = 1:9, label = c("<\u221220", "\u221220 to \u221210", "\u221210 to \u22125", "\u22125 to \u22122",
                                     "\u22122 to 2", "2 to 5", "5 to 10", "10 to 20", ">20"), colour = map_col)
p_key <- ggplot2::ggplot(key) +
  ggplot2::geom_tile(ggplot2::aes(x, 0.55, fill = colour), height = 0.28, width = 1) +
  ggplot2::geom_text(ggplot2::aes(x, 0.17, label = label), size = 1.92, colour = col_muted_r) +
  ggplot2::annotate("text", x = 5, y = 0.92, size = 2.1, colour = col_ink_r,
                    label = "This study minus IPCC expanded, belowground biomass carbon (Mg C/ha of forest)") +
  ggplot2::scale_fill_identity() +
  ggplot2::coord_cartesian(ylim = c(0, 1.05), expand = FALSE, clip = "off") +
  ggplot2::theme_void() +
  ggplot2::theme(plot.margin = ggplot2::margin(0, 8, 0, 8))

# d: the african tropical rainforest zone ------------------------------------

tr_af <- read_csv_pt(f_tropics) %>%
  dplyr::filter(grouping == "Africa by IPCC zone", group == "Tropical Rainforest", aoa == "all")
n_af <- read_csv_pt(f_rloc) %>%
  dplyr::filter(set == "all locations", continent == "Africa") %>%
  dplyr::pull(locations) %>%
  sum()
# this study as the sum of the cell medians of the region
# (08_carbon_median_total.R), the lognormal mean as the open circle, as in a
af <- read_csv_pt(f_named) %>%
  dplyr::filter(region == "Africa, Tropical Rainforest zone, biome 1 (figure 5d)", comparison == "expanded")
af_med <- af$ours_pgc[af$estimator == "median"]
af_mean <- af$ours_pgc[af$estimator == "mean"]
if (nrow(tr_af) != 1 || length(af_med) != 1 || length(af_mean) != 1) {
  stop("tables of the carbon regions or of the median total without the African rainforest row")
}
# the region of 08_carbon_median_total.R is the one of 07_carbon_regions.R:
# same mean, same IPCC
if (abs(af_mean - tr_af$ours_pgc) > 0.01 || any(abs(af$other_pgc - tr_af$expanded_pgc) > 0.01)) {
  stop("African rainforest of the median total against the carbon regions: mean ", round(af_mean, 3), " vs ",
       round(tr_af$ours_pgc, 3), "; expanded IPCC ", paste(round(af$other_pgc, 3), collapse = " "), " vs ",
       round(tr_af$expanded_pgc, 3))
}
fe1 <- tibble::tibble(est = factor(c("This study", "IPCC expanded"), levels = rev(c("This study", "IPCC expanded"))),
                      value = c(af_med, tr_af$expanded_pgc))
p_d <- ggplot2::ggplot(fe1, ggplot2::aes(value, est, colour = est)) +
  ggplot2::geom_blank() +
  row_bands(seq_len(nlevels(fe1$est))) +
  ggplot2::geom_segment(ggplot2::aes(x = 0, xend = value, yend = est), linewidth = 2.5, alpha = 0.2) +
  ggplot2::geom_point(size = pt_size_r) +
  # the lognormal mean of this study as the open circle, as in a (row 2)
  ggplot2::annotate("point", x = af_mean, y = 2, shape = 21, size = 1.75, fill = "white",
                    colour = est_col[["This study"]], stroke = 0.5) +
  # values above the points: beside the point the value of the median would
  # touch the open circle of the mean
  ggplot2::geom_text(ggplot2::aes(label = sprintf("%.1f", value)), position = ggplot2::position_nudge(y = 0.27),
                     size = 2.1, colour = col_ink_r) +
  # the note starts 2 % of the x span right of the axis (the span is the
  # data maximum times the 1.2 of the expansion)
  ggplot2::annotate("text", x = 0.02 * 1.2 * max(fe1$value), y = 2.62, hjust = 0, size = 2, colour = col_muted_r,
                    label = paste0("African tropical rainforest zone; ", n_af, " ratio sites in Africa")) +
  # a bracket with the difference between the two estimates, without the
  # sign (the bars say which is larger)
  ggplot2::annotate("segment", x = min(fe1$value), xend = max(fe1$value), y = 1.5, yend = 1.5,
                    colour = col_muted_r, linewidth = 0.3) +
  ggplot2::annotate("segment", x = range(fe1$value), xend = range(fe1$value), y = 1.44, yend = 1.56,
                    colour = col_muted_r, linewidth = 0.3) +
  ggplot2::annotate("text", x = mean(range(fe1$value)), y = 1.68, size = 2.1, colour = col_ink_r,
                    label = sprintf("Difference: %.1f Pg C", diff(range(fe1$value)))) +
  ggplot2::scale_colour_manual(values = c("This study" = est_col[["This study"]],
                                          "IPCC expanded" = est_col[["IPCC expanded"]]), guide = "none") +
  ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.2))) +
  ggplot2::coord_cartesian(clip = "off") +
  ggplot2::labs(x = "Belowground biomass carbon (Pg C)", y = NULL, tag = "d") +
  theme_roots()

# e: the stock test at the forest test points ---------------------------------

# the expanded set for this study (median and mean), the biome table
# (median, training sites of the run) and the expanded IPCC; the strict IPCC
# on its own set
e_lab <- c(ours_median = "This study (median)", ours_mean = "This study (mean)",
           biome_median = "Biome table / median", ipcc_expanded = "IPCC expanded", ipcc_strict = "IPCC strict")
e_col <- c("This study (median)" = est_col[["This study"]], "This study (mean)" = est_col[["This study"]],
           "Biome table / median" = col_ink_r, "IPCC expanded" = est_col[["IPCC expanded"]],
           "IPCC strict" = est_col[["IPCC strict"]])
sub_lev <- c("forest", "tropical_moist_forest")
inv <- read_csv_pt(f_inv)
fs <- dplyr::bind_rows(
  inv %>% dplyr::filter(set == "expanded", estimate %in% c("ours_median", "ours_mean", "biome_median", "ipcc_expanded")),
  inv %>% dplyr::filter(set == "strict", estimate == "ipcc_strict")) %>%
  dplyr::filter(subset %in% sub_lev)
if (nrow(fs) != 10 || anyNA(fs$stock_bias_median)) stop("ratio_inventory_summary.csv without the 10 rows of panel e")
n_sub <- fs %>% dplyr::filter(set == "expanded", estimate == "ours_median")
n_str <- fs %>% dplyr::filter(estimate == "ipcc_strict")
sub_lab <- paste0(c("All forest", "Tropical moist forest"), "\n", round(n_sub$n_median[match(sub_lev, n_sub$subset)]),
                  " test points, ", n_sub$runs[match(sub_lev, n_sub$subset)], " runs")
fs <- fs %>%
  dplyr::mutate(est = factor(unname(e_lab[estimate]), levels = rev(unname(e_lab))),
                sub = factor(subset, levels = sub_lev, labels = sub_lab),
                open = estimate == "ours_mean")
p_e <- ggplot2::ggplot(fs, ggplot2::aes(stock_bias_median, est, colour = est)) +
  ggplot2::geom_blank() +
  row_bands(seq_along(e_lab)) +
  ggplot2::geom_vline(xintercept = 1, colour = col_ref_line, linewidth = lw_ref_r, linetype = "22") +
  ggplot2::geom_linerange(ggplot2::aes(xmin = stock_bias_p05, xmax = stock_bias_p95), linewidth = lw_interval_r) +
  ggplot2::geom_point(data = dplyr::filter(fs, !open), size = pt_size_r) +
  # the lognormal mean of this study as the open circle of a and d
  ggplot2::geom_point(data = dplyr::filter(fs, open), shape = 21, size = 1.75, fill = "white", stroke = 0.5) +
  ggplot2::facet_wrap(~ sub, nrow = 1) +
  # fixed breaks: the data span less than a decade (0.87 to 2.2)
  ggplot2::scale_x_log10(breaks = c(0.8, 1, 1.25, 1.6, 2), labels = lab_num) +
  ggplot2::scale_colour_manual(values = e_col, guide = "none") +
  ggplot2::coord_cartesian(clip = "off") +
  ggplot2::labs(x = "Predicted / measured belowground biomass\n(sums over the test points, log scale)", y = NULL,
                tag = "e") +
  theme_roots() +
  ggplot2::theme(strip.text = ggplot2::element_text(size = 6, face = "bold", hjust = 0),
                 panel.spacing.x = grid::unit(3, "mm"))

# figure 5 -------------------------------------------------------------------

# a and b side by side, c with its key, d and e side by side; e (five rows
# in two panels) makes the bottom row taller (0.75), the map a little
# shorter (1.2) and d narrower, within the 170 mm of the page
el <- function(p) patchwork::wrap_elements(full = ggplot2::ggplotGrob(p))
row_ab <- patchwork::wrap_plots(el(p_a), el(p_b), ncol = 2, widths = c(1.05, 1))
row_de <- patchwork::wrap_plots(el(p_d), el(p_e), ncol = 2, widths = c(0.85, 1.15))
fig5 <- patchwork::wrap_plots(row_ab, p_c, p_key, row_de, ncol = 1, heights = c(1, 1.2, 0.13, 0.75)) +
  # British spelling ("Grey"), as the manuscript and its legends
  patchwork::plot_annotation(
    caption = paste0("Filled point of this study in a and d: sum of the cell medians; open circle: mean (lognormal). ",
                     "Whiskers in a: 5\u201395%; IPCC, 10,000 Monte Carlo draws;\nthis study, spatially correlated ",
                     "errors of the ratio map, growing with the distance to the data. b: forest test points of the 100 ",
                     "runs, median and 5\u201395% of the bias;\nweighted NSE at right; strict IPCC in Fig. 1b. ",
                     "e: forest test points with measured AGB and BGB, median and 5\u201395% of the runs;\nstrict IPCC ",
                     "on its own set (", paste(round(n_str$n_median[match(sub_lev, n_str$subset)]), collapse = " and "),
                     " test points). Grey land in c: no ESA forest."),
    theme = ggplot2::theme(plot.caption = ggplot2::element_text(size = 5.6, hjust = 0, colour = col_muted_r),
                           plot.margin = ggplot2::margin(3, 3, 3, 3)))
save_figure_pair(fig5, "fig_n8_carbon", fig5_height_mm)

# extended data figure 10 ----------------------------------------------------

# BGB:AGB of the ten biomes with most forest AGB (Huang on its own AGB); this
# study as the sum of the cell medians over the sum of the AGB
top <- by_b %>%
  dplyr::group_by(biome_code) %>%
  dplyr::summarise(agb = sum(agb), .groups = "drop") %>%
  dplyr::filter(!is.na(biome_code), biome_code <= 14) %>%
  dplyr::slice_max(agb, n = 10, with_ties = FALSE)
ratios <- by_b %>%
  dplyr::filter(biome_code %in% top$biome_code) %>%
  dplyr::group_by(biome_code) %>%
  dplyr::summarise(`This study` = sum(ours_median) / sum(ours_agb), `IPCC strict` = sum(strict) / sum(strict_agb),
                   `IPCC expanded` = sum(expanded) / sum(expanded_agb), Spawn = sum(spawn) / sum(spawn_agb),
                   Huang = sum(huang_mapped) / sum(huang_own_agb), .groups = "drop") %>%
  tidyr::pivot_longer(-biome_code, names_to = "estimate", values_to = "ratio") %>%
  dplyr::mutate(estimate = factor(estimate, levels = est_lev),
                biome = factor(biome_label_short[biome_code], levels = rev(biome_label_short[top$biome_code])))
if (nrow(ratios) != 50 || any(!is.finite(ratios$ratio)) || any(ratios$ratio <= 0)) {
  stop("ratios of the matrix not 50 positive")
}
# white labels on the darkest quarter of the log scale of the tiles (a fixed
# threshold of 0.6 left the label of a dark tile dark, as the tundra of this
# study by the median, 0.55)
dark_from <- exp(log(min(ratios$ratio)) + 0.75 * diff(log(range(ratios$ratio))))
p_matrix <- ggplot2::ggplot(ratios, ggplot2::aes(estimate, biome)) +
  ggplot2::geom_tile(ggplot2::aes(fill = ratio), width = 0.94, height = 0.91) +
  ggplot2::geom_tile(data = dplyr::filter(ratios, estimate == "This study"), fill = NA,
                     colour = est_col[["This study"]], linewidth = 0.3, width = 0.94, height = 0.91) +
  ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", ratio), colour = ratio > dark_from), size = 2.12) +
  ggplot2::scale_colour_manual(values = c("TRUE" = "white", "FALSE" = col_ink_r), guide = "none") +
  ggplot2::scale_fill_gradient(low = "#F6F3EE", high = "#514B46", trans = "log", limits = range(ratios$ratio),
                               breaks = c(0.25, 0.5, 1), labels = lab_num, name = "BGB:AGB",
                               guide = "colourbar") +
  ggplot2::scale_x_discrete(position = "top",
                            labels = c("This\nstudy", "IPCC\nstrict", "IPCC\nexpanded", "Spawn", "Huang")) +
  ggplot2::labs(x = NULL, y = NULL) +
  theme_roots() +
  ggplot2::theme(axis.line = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
                 axis.text.x = ggplot2::element_text(size = 5.8, colour = col_ink_r),
                 axis.text.y = ggplot2::element_text(size = 6.1), plot.margin = ggplot2::margin(3, 2, 3, 3),
                 legend.position = "right",
                 legend.title = ggplot2::element_text(size = 6.4, face = "bold", margin = ggplot2::margin(b = 3)),
                 legend.text = ggplot2::element_text(size = 5.6),
                 legend.key.width = grid::unit(2.4, "mm"), legend.key.height = grid::unit(4, "mm"))
save_figure_pair(p_matrix, "fig_n8_ratio_matrix", fig_ed10_height_mm)

# check ----------------------------------------------------------------------
# expected: a, this study 52.0 Pg C (5-95 % 40.7 to 65.1), open circle 69.5;
# b, the expanded Tier 1 biased upwards in the tropical moist forests; d,
# this study 3.4 against 10.4 Pg C of the expanded IPCC, open circle 4.3; e,
# all forest: median 1.01, mean 1.15, biome table 1.03, expanded IPCC 1.17,
# strict 1.10

message("a: ", paste(totals$estimate, sprintf("%.1f", totals$stock), collapse = ", "),
        "; mean of this study (open circle) ", round(mean_total, 1))
print(fdd %>% dplyr::select(sub, est, bias, lo, hi, nse), width = Inf)
message("d: African rainforest, this study ", round(af_med, 2), " (sum of the medians; mean ", round(af_mean, 2),
        ") vs ", round(tr_af$expanded_pgc, 2), " Pg C (", n_af, " sites)")
message("e (stock test): ")
print(fs %>% dplyr::select(set, subset, est, runs, n_median, stock_bias_median, stock_bias_p05, stock_bias_p95),
      width = Inf)
message("c: ", nrow(pr), " pixels; difference median ", round(stats::median(pr$diff), 2), " Mg C/ha; pixels per ",
        "class ", paste(tabulate(cls, 9), collapse = " "))
