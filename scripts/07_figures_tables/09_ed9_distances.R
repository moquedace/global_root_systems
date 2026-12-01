rm(list = ls()); gc()

# Extended Data Fig. 9: the geographic distances of the validation against
# those of the maps. One panel per property, the empirical cumulative
# distributions (log distance) of three nearest-neighbour distances:
# - site to nearest site (light grey)
# - map cell to nearest site (10,000 cells drawn from the systematic sample
#   of the land; in the colour of the property)
# - test point to nearest training site of the same run, the 100 runs of
#   the 2-degree blocks pooled (dashed blue-grey)
# A validation by blocks is honest for a map when its test points are as far
# from the training data as the cells of the map are from the data (Meyer
# and Pebesma 2022; Mila et al. 2022). A distance of zero is drawn at 0.01
# km (none was below it in the article run). The letter as a tag, the
# property as the title, the legend collected under the three panels.
#
# usage: source() it after 03_modeling/06_error_with_distance.R
# cost: seconds
#
# inputs: paths$tables/distance_diagnostic_points.parquet (one row per
#   distance: target_var, what, run, sample_id, dist_km;
#   03_modeling/06_error_with_distance.R)
# outputs: paths$figures/figED_distances.png and .pdf
# supports: Extended Data Fig. 9; Methods "Error with distance, area of
#   applicability and gaps" (test points closer to the training data than
#   the map cells to the measurements; the distances themselves are in
#   distance_diagnostic.csv of the analysis script)

library(dplyr)
library(tibble)
library(arrow)
library(ggplot2)
library(patchwork)
library(ragg)

source(file.path(getOption("root_systems.root", "."), "scripts/00_config.R"))
source(file.path(project_root, "scripts/functions/figure_common.R"))
source(file.path(project_root, "scripts/functions/roots_figure.R"))

options(scipen = 999)

# settings -------------------------------------------------------------------

fig_ed8_height_mm <- 75
f_points <- file.path(paths$tables, "distance_diagnostic_points.parquet")
dist_levels <- c("sample-to-sample", "prediction-to-sample", "CV-distances")
# labels say "site", the word of the text; the codes of the table
# (dist_levels) stay
dist_labels <- c("sample-to-sample" = "Site to nearest site",
                 "prediction-to-sample" = "Map cell to nearest site",
                 "CV-distances" = "Test point to nearest training site (2-degree blocks)")
d_floor <- 0.01
x_breaks <- c(0.1, 1, 10, 100, 1000)
# the sites to each other in a light bluish grey, the test points in the
# dashed blue-grey of the comparisons, the map cells in the colour of the
# property
col_s2s <- "#A9B3B5"

stop_if_missing(f_points)

# distances ------------------------------------------------------------------

fd <- arrow::read_parquet(f_points) %>%
  dplyr::filter(is.finite(dist_km)) %>%
  dplyr::mutate(dist_plot = pmax(dist_km, d_floor), property = trait_of(target_var),
                what = factor(dist_labels[what], levels = dist_labels[dist_levels]),
                series = paste(target_var, what))
ser_col <- c(stats::setNames(rep(col_s2s, 3), paste(resp_info$target_var, dist_labels[["sample-to-sample"]])),
             stats::setNames(unname(resp_colors[resp_info$target_var]),
                             paste(resp_info$target_var, dist_labels[["prediction-to-sample"]])),
             stats::setNames(rep(col_secondary_r, 3), paste(resp_info$target_var, dist_labels[["CV-distances"]])))
message("distances below ", d_floor, " km drawn at ", d_floor, ": ", sum(fd$dist_km < d_floor))

# extended data figure 8 -----------------------------------------------------

fd_x <- range(fd$dist_plot)
p_dist <- function(i) {
  t <- resp_info$target_var[i]
  ggplot2::ggplot(fd %>% dplyr::filter(target_var == t),
                  ggplot2::aes(dist_plot, colour = series, linetype = what, group = series)) +
    ggplot2::stat_ecdf(linewidth = lw_interval_r, geom = "step") +
    ggplot2::scale_x_log10(breaks = x_breaks, labels = lab_num, limits = fd_x) +
    ggplot2::scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.25, 0.5, 0.75, 1)) +
    ggplot2::scale_colour_manual(values = ser_col, guide = "none") +
    ggplot2::scale_linetype_manual(values = c("solid", "solid", "22"), name = NULL, drop = FALSE,
                                   labels = c(dist_labels[[1]],
                                              paste0(dist_labels[[2]], " (colour of the property)"),
                                              dist_labels[[3]]),
                                   guide = ggplot2::guide_legend(override.aes = list(
                                     colour = c(col_s2s, col_muted_r, col_secondary_r)))) +
    ggplot2::labs(x = if (i == 2) "Distance to the nearest site (km, log scale)" else NULL,
                  y = if (i == 1) "Cumulative share" else NULL, tag = letters[i], title = resp_info$label[i]) +
    theme_roots() +
    ggplot2::theme(plot.title = ggplot2::element_text(size = 6.5, face = "bold", colour = col_ink_r))
}
# legend rows packed (with the default spacing the three rows took about a
# third of the height)
fig_ed8 <- patchwork::wrap_plots(lapply(seq_along(resp_info$target_var), p_dist), nrow = 1) +
  patchwork::plot_layout(guides = "collect") &
  ggplot2::theme(legend.position = "bottom", legend.direction = "vertical",
                 legend.key.height = grid::unit(3.5, "mm"), legend.key.spacing.y = grid::unit(0.5, "mm"),
                 legend.margin = ggplot2::margin(0, 0, 0, 0), legend.box.spacing = grid::unit(1, "mm"))
save_figure_pair(fig_ed8, "figED_distances", fig_ed8_height_mm)

# check ----------------------------------------------------------------------
# expected: test points of the blocks farther from the training data than
# the sites from each other, and nearer than the map cells (median in km of
# the test points 130, 241 and 128, of the map cells 346, 721 and 948, for
# depth, D95 and ratio)

print(fd %>%
        dplyr::group_by(target_var, what) %>%
        dplyr::summarise(n = dplyr::n(), median_km = stats::median(dist_km), .groups = "drop"),
      n = Inf, width = Inf)
