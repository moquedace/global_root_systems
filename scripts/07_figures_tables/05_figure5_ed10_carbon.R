rm(list = ls()); gc()

# Figure 5 and Extended Data Fig. 10: forest root carbon from the
# root:shoot map against the IPCC Tier 1 (Table 4.4 of the 2019 Refinement,
# strict and expanded), Spawn et al. 2020 and Huang et al. 2021, all on the
# same above-ground biomass (Spawn AGB, forest of the ESA CCI land cover
# 2010).
#
# Figure 5:
# - a: forest BGB of the five estimates as bars from zero, with the value
#   and the share of the AGB each covers in two columns; this study as the
#   expected (lognormal) mean, the sum of the cell medians as an open
#   circle; whiskers 5-95 %: for the IPCC its 10,000 Monte Carlo draws, for
#   this study the interval with spatially correlated errors of the ratio
#   map growing with the distance to the data; Huang on its own ratio over
#   the Spawn AGB
# - b: the expanded Tier 1 against the biome table (median) and this study
#   at the forest test points of the 100 runs, all forest and the tropical
#   moist forests: bias factor of the ratio (median and P5-P95 of the runs),
#   the weighted NSE written beside
# - c: map of this study minus the expanded IPCC, Mg C per ha of forest, on
#   the equal-area print grid of the carbon sums (2,595 x 1,147, about 13
#   km); a symmetric diverging scale of nine classes, terracotta (this study
#   below) to purple (above), the pair that stays farthest apart under
#   simulated colour-vision deficiency
# - d: BGB of the IPCC Tropical Rainforest zone of Africa, this study
#   against the expanded IPCC, with the difference and the number of ratio
#   sites in Africa
# - e: BGB:AGB of the boreal forest biome from this study, the expanded
#   IPCC and the field ratio sites of the biome (arithmetic mean and median)
# Extended Data Fig. 10: BGB:AGB of the ten biomes with most forest AGB, by
# estimate, as a labelled matrix on a grey log scale (Huang as mapped, its
# BGB over its own AGB).
#
# usage: source() it after 06_applications/04_carbon_sums.R,
#   05_carbon_at_sites.R, 06_carbon_interval.R and 07_carbon_regions.R
# cost: seconds
#
# inputs (paths$tables): n8_bgb_global.csv and n8_bgb_by_biome.csv (Pg C;
#   06_applications/04_carbon_sums.R), n8_bgb_interval_distance.csv
#   (06_applications/06_carbon_interval.R), ipcc_points_by_run.csv
#   (06_applications/05_carbon_at_sites.R), n8_tropics_by_continent.csv,
#   n8_biome_table_ratios.csv and n8_ratio_locations_by_continent.csv
#   (06_applications/07_carbon_regions.R); paths$figures/data/
#   n8_print_sums.parquet (sums on the print grid,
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
f_interval <- file.path(paths$tables, "n8_bgb_interval_distance.csv")
f_ipcc_runs <- file.path(paths$tables, "ipcc_points_by_run.csv")
f_tropics <- file.path(paths$tables, "n8_tropics_by_continent.csv")
f_bratio <- file.path(paths$tables, "n8_biome_table_ratios.csv")
f_rloc <- file.path(paths$tables, "n8_ratio_locations_by_continent.csv")
f_print <- file.path(paths$figures, "data", "n8_print_sums.parquet")
est_lev <- c("This study", "IPCC strict", "IPCC expanded", "Spawn", "Huang")
est_col <- c("This study" = unname(resp_colors["root_shoot_ratio"]), "IPCC strict" = "#8A6944",
             "IPCC expanded" = "#BA9259", "Spawn" = "#4B6370", "Huang" = "#8B9FA8")
# the difference map: nine classes, symmetric around 0
brk <- c(-Inf, -20, -10, -5, -2, 2, 5, 10, 20, Inf)
map_col <- c("#8A3F24", "#B86C40", "#D79B67", "#EBC8A5", "#F2F1EA", "#D7CBE4", "#B39BCB", "#8667A7", "#59437B")

stop_if_missing(c(f_global, f_by_biome, f_interval, f_ipcc_runs, f_tropics, f_bratio, f_rloc, f_print))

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
# interval of the total of this study: the main covariance (equal weights)
# with the error growing with the distance to the data
iv_main <- read_csv_pt(f_interval) %>% dplyr::filter(area == "globe", version == "main (equal weights)")
if (nrow(iv_main) != 1 || abs(iv_main$total_pgc - pick("ours", "mean (lognormal)", "bgb_pgc")) > 0.01) {
  stop("n8_bgb_interval_distance.csv: no single globe row of the main version, or its total differs from the",
       " global table")
}
totals <- tibble::tibble(
  estimate = est_lev, y = 5:1,
  stock = c(pick("ours", "mean (lognormal)", "bgb_pgc"), pick("IPCC strict", "JRC origin", "bgb_pgc"),
            pick("IPCC expanded", "JRC origin", "bgb_pgc"), pick("Spawn", "-", "bgb_pgc"),
            pick("Huang", "own ratio on the Spawn AGB", "bgb_pgc")),
  coverage = c(pick("ours", "mean (lognormal)", "agb_cover_pct"), pick("IPCC strict", "JRC origin", "agb_cover_pct"),
               pick("IPCC expanded", "JRC origin", "agb_cover_pct"), pick("Spawn", "-", "agb_cover_pct"),
               pick("Huang", "own ratio on the Spawn AGB", "agb_cover_pct")),
  lo = c(iv_main$p05_pgc, pick("IPCC strict", "JRC origin", "mc_p05_pgc"),
         pick("IPCC expanded", "JRC origin", "mc_p05_pgc"), NA, NA),
  hi = c(iv_main$p95_pgc, pick("IPCC strict", "JRC origin", "mc_p95_pgc"),
         pick("IPCC expanded", "JRC origin", "mc_p95_pgc"), NA, NA)
)
median_total <- pick("ours", "median", "bgb_pgc")
# the stocks of the biome table add up to the global totals
gap <- abs(c(sum(by_b$ours_mean) - totals$stock[1], sum(by_b$expanded) - totals$stock[3],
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
  ggplot2::annotate("point", x = median_total, y = 5, shape = 21, size = 1.75, fill = "white",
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
  ggplot2::labs(x = "Below-ground biomass carbon (Pg C)", y = NULL, tag = "a") +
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

# 6.25 ha per 250 m cell
pr <- arrow::read_parquet(f_print) %>%
  dplyr::filter(n_forest > 0, agb_ours > 0, agb_exp > 0) %>%
  dplyr::mutate(diff = (bgb_ours_mean / agb_ours - bgb_exp / agb_exp) * agb / (n_forest * 6.25))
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
                    label = "This study minus IPCC expanded, below-ground biomass carbon (Mg C/ha of forest)") +
  ggplot2::scale_fill_identity() +
  ggplot2::coord_cartesian(ylim = c(0, 1.05), expand = FALSE, clip = "off") +
  ggplot2::theme_void() +
  ggplot2::theme(plot.margin = ggplot2::margin(0, 8, 0, 8))

# d, e: where the estimates part ---------------------------------------------

tr_af <- read_csv_pt(f_tropics) %>%
  dplyr::filter(grouping == "Africa by IPCC zone", group == "Tropical Rainforest", aoa == "all")
n_af <- read_csv_pt(f_rloc) %>%
  dplyr::filter(set == "all locations", continent == "Africa") %>%
  dplyr::pull(locations) %>%
  sum()
br <- read_csv_pt(f_bratio) %>% dplyr::filter(set == "all locations", biome == "Boreal forest")
if (nrow(tr_af) != 1 || nrow(br) != 1) {
  stop("tables of the carbon regions without the African rainforest or the boreal row")
}
b6 <- by_b %>% dplyr::filter(biome_code == 6)
fe1 <- tibble::tibble(est = factor(c("This study", "IPCC expanded"), levels = rev(c("This study", "IPCC expanded"))),
                      value = c(tr_af$ours_pgc, tr_af$expanded_pgc))
fe2 <- tibble::tibble(
  est = factor(c("This study", "IPCC expanded", "Field mean", "Field median"),
               levels = rev(c("This study", "IPCC expanded", "Field mean", "Field median"))),
  value = c(sum(b6$ours_mean) / sum(b6$ours_agb), sum(b6$expanded) / sum(b6$expanded_agb), br$arithmetic, br$median),
  colour = c(est_col[["This study"]], est_col[["IPCC expanded"]], col_ink_r, col_ink_r)
)
p_d <- ggplot2::ggplot(fe1, ggplot2::aes(value, est, colour = est)) +
  ggplot2::geom_blank() +
  row_bands(seq_len(nlevels(fe1$est))) +
  ggplot2::geom_segment(ggplot2::aes(x = 0, xend = value, yend = est), linewidth = 2.5, alpha = 0.2) +
  ggplot2::geom_point(size = pt_size_r) +
  ggplot2::geom_text(ggplot2::aes(label = sprintf("%.1f", value)), hjust = -0.7, size = 2.1, colour = col_ink_r) +
  # the note starts 2 % of the x span right of the axis (the span is the
  # data maximum times the 1.2 of the expansion)
  ggplot2::annotate("text", x = 0.02 * 1.2 * max(fe1$value), y = 2.62, hjust = 0, size = 2, colour = col_muted_r,
                    label = paste0("Tropical Rainforest zone of Africa; ", n_af, " ratio sites in Africa")) +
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
  ggplot2::labs(x = "Below-ground biomass carbon (Pg C)", y = NULL, tag = "d") +
  theme_roots()
# "Field mean" and "Field median": the arithmetic mean and the median of all
# the boreal ratio sites, not the training-only biome table of b
p_e <- ggplot2::ggplot(fe2, ggplot2::aes(value, est)) +
  ggplot2::geom_blank() +
  row_bands(seq_len(nlevels(fe2$est))) +
  ggplot2::geom_segment(ggplot2::aes(x = 0, xend = value, yend = est, colour = colour), linewidth = lw_interval_r) +
  ggplot2::geom_point(ggplot2::aes(colour = colour), size = pt_size_r) +
  ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", value)), hjust = -0.35, size = 2.1, colour = col_ink_r) +
  ggplot2::annotate("text", x = 0.02 * 1.2 * max(fe2$value), y = 4.62, hjust = 0, size = 2, colour = col_muted_r,
                    label = paste0("Boreal forest; biome table of ", br$n_biome, " ratio sites")) +
  ggplot2::scale_colour_identity() +
  ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.2))) +
  ggplot2::coord_cartesian(clip = "off") +
  ggplot2::labs(x = "BGB:AGB", y = NULL, tag = "e") +
  theme_roots()

# figure 5 -------------------------------------------------------------------

# a and b side by side, c with its key, d and e side by side
el <- function(p) patchwork::wrap_elements(full = ggplot2::ggplotGrob(p))
row_ab <- patchwork::wrap_plots(el(p_a), el(p_b), ncol = 2, widths = c(1.05, 1))
row_de <- patchwork::wrap_plots(el(p_d), el(p_e), ncol = 2)
fig5 <- patchwork::wrap_plots(row_ab, p_c, p_key, row_de, ncol = 1, heights = c(1, 1.25, 0.13, 0.62)) +
  # British spelling ("Grey"), as the manuscript and its legends
  patchwork::plot_annotation(
    caption = paste0("Open circle in a: sum of the cell medians of this study. Whiskers in a: 5\u201395%; ",
                     "IPCC, 10,000 Monte Carlo draws;\nthis study, spatially correlated errors of the ratio map, ",
                     "growing with the distance to the data. b: forest test points of the 100 runs, median and ",
                     "5\u201395% of the bias;\nweighted NSE at right; strict IPCC in the Extended Data. ",
                     "Grey land in c: no ESA forest."),
    theme = ggplot2::theme(plot.caption = ggplot2::element_text(size = 5.6, hjust = 0, colour = col_muted_r),
                           plot.margin = ggplot2::margin(3, 3, 3, 3)))
save_figure_pair(fig5, "fig_n8_carbon", fig5_height_mm)

# extended data figure 10 ----------------------------------------------------

# BGB:AGB of the ten biomes with most forest AGB (Huang on its own AGB)
top <- by_b %>%
  dplyr::group_by(biome_code) %>%
  dplyr::summarise(agb = sum(agb), .groups = "drop") %>%
  dplyr::filter(!is.na(biome_code), biome_code <= 14) %>%
  dplyr::slice_max(agb, n = 10, with_ties = FALSE)
ratios <- by_b %>%
  dplyr::filter(biome_code %in% top$biome_code) %>%
  dplyr::group_by(biome_code) %>%
  dplyr::summarise(`This study` = sum(ours_mean) / sum(ours_agb), `IPCC strict` = sum(strict) / sum(strict_agb),
                   `IPCC expanded` = sum(expanded) / sum(expanded_agb), Spawn = sum(spawn) / sum(spawn_agb),
                   Huang = sum(huang_mapped) / sum(huang_own_agb), .groups = "drop") %>%
  tidyr::pivot_longer(-biome_code, names_to = "estimate", values_to = "ratio") %>%
  dplyr::mutate(estimate = factor(estimate, levels = est_lev),
                biome = factor(biome_label_short[biome_code], levels = rev(biome_label_short[top$biome_code])))
if (nrow(ratios) != 50 || any(!is.finite(ratios$ratio)) || any(ratios$ratio <= 0)) {
  stop("ratios of the matrix not 50 positive")
}
p_matrix <- ggplot2::ggplot(ratios, ggplot2::aes(estimate, biome)) +
  ggplot2::geom_tile(ggplot2::aes(fill = ratio), width = 0.94, height = 0.91) +
  ggplot2::geom_tile(data = dplyr::filter(ratios, estimate == "This study"), fill = NA,
                     colour = est_col[["This study"]], linewidth = 0.3, width = 0.94, height = 0.91) +
  ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", ratio), colour = ratio > 0.6), size = 2.12) +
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
# expected: a, this study 69.5 Pg C (5-95 % 53.6 to 88.1), the sum of the
# cell medians 52.0; b, the expanded Tier 1 biased upwards in the tropical
# moist forests; d, this study about 6 Pg C below the expanded IPCC in the
# Tropical Rainforest zone of Africa; e, the boreal ratio of the expanded
# IPCC above the field mean and median

message("a: ", paste(totals$estimate, sprintf("%.1f", totals$stock), collapse = ", "),
        "; median of this study ", round(median_total, 1))
print(fdd %>% dplyr::select(sub, est, bias, lo, hi, nse), width = Inf)
message("d, e: Africa rainforest ", round(tr_af$ours_pgc, 2), " vs ", round(tr_af$expanded_pgc, 2), " Pg C (",
        n_af, " sites); boreal ratio ", paste(fe2$est, round(fe2$value, 3), collapse = ", "))
message("c: ", nrow(pr), " pixels; pixels per class ", paste(tabulate(cls, 9), collapse = " "))
