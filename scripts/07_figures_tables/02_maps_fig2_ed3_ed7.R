rm(list = ls()); gc()

# Figure 2 (predicted median), Extended Data Fig. 7 (relative width of the
# 90 % interval) and Extended Data Fig. 3 (area of applicability and local
# point density) of the three maps, on the Equal Earth grid of the product.
#
# Maps: the print maps of 04_prediction/03_map_sample.R, each pixel the mean
# of all the 250 m cells under it (the log bands are averaged, so the median
# shown is the geometric mean of the cells and the width comes from the
# averaged quantiles), drawn as a nativeRaster (no interpolation) on a light
# base map (globe, land without prediction in grey). The letter of a map as
# a tag, the property as its title; the file names keep the numbering of
# the working pipeline (fig04, fig05, fig06).
# Figure 2: the median in the unit shown (m, m, ratio), 7 classes at the
# quantiles of the predicted land, breaks rounded to the coarsest step that
# keeps them distinct; a ramp per property ending in its colour (built in
# OKLab: the colour of the property at 0.7 of the ramp, the light end at L
# 0.93 so the lowest class does not read as ocean or as land without
# prediction). The classes and the shares of the land come from the
# systematic sample of 5.2 million 250 m cells (1 in 400 of the land), not
# from the binned counts of all the cells: the QRF predicts repeated values
# on the bounds of the classes (rooting depth exactly 1.2, 1.4, 1.8 m) and a
# bin spreads such a point mass over its width. Fixed classes of 0.05 for the
# ratio were tried and dropped (one class held 34 % of the land and the map
# lost its contrast); the three maps keep one rule.
# Extended Data Fig. 7: the relative width (P95 - P5) / median in the
# original unit, one warm ramp (cream to dark red, a wider interval reads as
# more error) and the same cuts (1, 2, 3, 4, 6, 9) for the three properties,
# so a colour means the same width in every map; display classes, not
# thresholds of reliability.
# Extended Data Fig. 3: a-c the share of the 250 m cells of each pixel
# inside the AOA (0, > 0 to < 50 %, 50 to < 100 %, 100 %; orange, caution,
# to blue, support: a pair that stays apart with the common colour-vision
# deficiencies), with the share of the predicted land inside the AOA (all
# the 250 m cells) under each map; d-f the local point density (LPD,
# training locations within the AOA threshold of the cell; mean of the cells
# of the pixel) in classes common to the three properties (0, > 0 to < 5, 5
# to < 15, 15 to < 40, 40 to < 100, 100+), so a colour means the same
# support in every map. The LPD rather than the DI: it says how many
# training locations back a prediction and is 0 exactly outside the AOA.
#
# usage: source() it after 04_prediction/02_aoa.R and
#   04_prediction/03_map_sample.R
# cost: a few minutes
#
# inputs: paths$figures/data/maps_print/<response>_qrf_8857_fig45.tif (bands
#   median, q05, q95, log scale) and <response>_aoa_8857_fig6.tif (bands AOA
#   as the share of the cells inside, LPD), paths$figures/data/
#   map_sample_5km.parquet (04_prediction/03_map_sample.R);
#   paths$outputs/aoa_maps/aoa_summary.csv (04_prediction/02_aoa.R); the
#   land (figure_common.R)
# outputs (paths$figures): fig04_prediction_atlas.png and .pdf (Figure 2),
#   fig05_uncertainty_atlas.png and .pdf (Extended Data Fig. 7),
#   fig04_05_map_scales.csv (bounds and colour of each class, share of the
#   predicted land from the sample and of the display grid);
#   fig06_applicability.png and .pdf (Extended Data Fig. 3),
#   fig06_applicability_classes.csv (share of the pixels in each class)
# supports: Fig. 2; Extended Data Figs. 3 and 7; Results "What the
#   measurements can predict" (the maps; the share of the land inside the
#   AOA, about nine-tenths for the depth and the D95 and half for the ratio)

library(terra)
library(sf)
library(dplyr)
library(readr)
library(tibble)
library(arrow)
library(ggplot2)
library(patchwork)
library(ragg)

source(file.path(getOption("root_systems.root", "."), "scripts/00_config.R"))
source(file.path(project_root, "scripts/functions/figure_common.R"))
source(file.path(project_root, "scripts/functions/roots_figure.R"))

options(scipen = 999)
sf::sf_use_s2(FALSE)
invisible(ggplot2::theme_set(theme_roots()))

# settings -------------------------------------------------------------------

targets <- resp_info$target_var
dir_print <- file.path(paths$figures, "data", "maps_print")
f_atlas <- function(t) file.path(dir_print, paste0(t, "_qrf_8857_fig45.tif"))
f_aoa_print <- function(t) file.path(dir_print, paste0(t, "_aoa_8857_fig6.tif"))
f_vals <- file.path(paths$figures, "data", "map_sample_5km.parquet")
f_sum <- file.path(paths$outputs, "aoa_maps", "aoa_summary.csv")

# figure 2 and extended data figure 5
n_class <- 7
fig_width_atlas_mm <- 156
fig_height_atlas_mm <- 168
# light to dark through the colour of the property (OKLab, header)
ramps <- list(
  rooting_depth = c("#F9E3D4", "#E8C5AA", "#D7A781", "#C68957", "#B46B28", "#8C4B00", "#622C00"),
  d95_extrapolated = c("#DCE9FB", "#ADC3E0", "#7F9DC5", "#5379AA", "#27558E", "#0E3A6E", "#00234E"),
  root_shoot_ratio = c("#D9EEE0", "#B3D6BF", "#8CBE9F", "#65A67F", "#398F61", "#166C43", "#004827")
)
# relative width: one warm ramp and fixed cuts for the three properties
uramp <- c("#FFF5D9", "#FDDCA0", "#FBB46A", "#F2843F", "#D9542F", "#AE2E2C", "#6E1527")
ucuts <- c(1, 2, 3, 4, 6, 9)
key_titles <- c(rooting_depth = "Predicted depth (m)", d95_extrapolated = "Predicted D95 (m)",
                root_shoot_ratio = "Predicted ratio")

# extended data figure 2
fig_aoa_height_mm <- 100
aramp <- c("#C9661E", "#F3C99B", "#A9C9E2", "#2B679C")
alabels <- c("0%", ">0 to <50%", "50 to <100%", "100%")
# class "0" of the LPD in pale sand, apart from the ocean of the globe and
# from the grey land without prediction
lramp <- c("#EFE3CC", "#CDD8DD", "#9FB7C1", "#718FA0", "#45697F", "#244757")
lcuts <- c(5, 15, 40, 100)
llabels <- c("0", ">0 to <5", "5 to <15", "15 to <40", "40 to <100", "100+")
pixel_label <- "map pixel"

stop_if_missing(c(vapply(targets, f_atlas, character(1)), vapply(targets, f_aoa_print, character(1)), f_vals, f_sum))
base <- map_layers()

# classes --------------------------------------------------------------------

# breaks rounded to the coarsest step that keeps them distinct
nice_breaks <- function(inner, vals) {
  spread <- diff(stats::quantile(vals, c(0.01, 0.99), names = FALSE))
  if (!is.finite(spread) || spread <= 0) return(inner)
  step0 <- 10^(floor(log10(spread)) - 1)
  for (u in step0 * c(10, 5, 2, 1, 0.5, 0.2, 0.1)) {
    b <- round(inner / u) * u
    if (!anyDuplicated(b)) return(b)
  }
  inner
}
make_breaks <- function(v, n) {
  inner <- stats::quantile(v, seq(0, 1, length.out = n + 1)[-c(1, n + 1)], names = FALSE)
  sort(unique(nice_breaks(inner, v)))
}
# legend at the side of a map: a block per class and its interval
key_side <- function(cuts, colors, title) {
  n <- length(colors)
  bounds <- format(cuts, trim = TRUE, scientific = FALSE)
  labs <- c(paste("<", bounds[1]), paste(head(bounds, -1), tail(bounds, -1), sep = " to "),
            paste0(bounds[length(bounds)], "+"))
  d <- data.frame(y = n:1, lab = labs, color = colors)
  ggplot2::ggplot(d) +
    ggplot2::geom_tile(ggplot2::aes(0.34, y, fill = color), width = 0.48, height = 0.68) +
    ggplot2::geom_text(ggplot2::aes(0.65, y, label = lab), size = 2.35, hjust = 0, colour = col_ink_r) +
    ggplot2::scale_fill_identity() +
    ggplot2::coord_cartesian(xlim = c(0, 2.7), ylim = c(0.2, n + 0.8), clip = "off", expand = FALSE) +
    ggplot2::labs(title = title) +
    ggplot2::theme_void(base_size = 7) +
    ggplot2::theme(plot.title = ggplot2::element_text(size = 7, face = "bold", colour = col_ink_r,
                                                      margin = ggplot2::margin(b = 3)),
                   plot.margin = ggplot2::margin(5, 0, 0, 0))
}

# figure 2 and extended data figure 5 ----------------------------------------

# the values behind the classes (breaks and shares): the systematic sample,
# exact values of single 250 m cells (header)
smp <- arrow::read_parquet(f_vals, col_select = dplyr::all_of(c(paste0(targets, "_median_u"),
                                                                paste0(targets, "_relw90"))))
vals_of <- function(t, k) smp[[paste0(t, if (k == "median") "_median_u" else "_relw90")]]
plots <- list(median = list(), relw90 = list())
scales_tab <- list()
for (t in targets) {
  i <- match(t, targets)
  r <- terra::rast(f_atlas(t))
  if (!all(c("median", "q05", "q95") %in% names(r))) stop("bands median, q05, q95 missing in ", f_atlas(t))
  m <- terra::values(r[["median"]], mat = FALSE)
  layers <- list(
    median = list(map = to_unit(m, t), sample = vals_of(t, "median"), ramp = ramps[[t]], cuts = NULL,
                  key = key_titles[[t]]),
    relw90 = list(map = relative_width90(m, terra::values(r[["q05"]], mat = FALSE),
                                         terra::values(r[["q95"]], mat = FALSE)),
                  sample = vals_of(t, "relw90"), ramp = uramp, cuts = ucuts, key = "Relative width")
  )
  for (k in names(layers)) {
    L <- layers[[k]]
    v <- L$sample[is.finite(L$sample)]
    cuts <- if (is.null(L$cuts)) make_breaks(v, n_class) else L$cuts
    if (length(cuts) != n_class - 1 || any(diff(cuts) <= 0)) stop("cuts of ", t, " ", k, ": ", toString(cuts))
    cls <- findInterval(L$map, cuts) + 1L
    cls[!is.finite(L$map)] <- NA_integer_
    img <- native_map(cls, L$ramp, terra::nrow(r), terra::ncol(r))
    p <- map_light(img, globe = base$globe, land = base$land) +
      ggplot2::labs(tag = letters[i], title = resp_info$label[i]) +
      theme_letter_void() +
      ggplot2::theme(plot.margin = ggplot2::margin(1, 1, 1, 2))
    plots[[k]][[t]] <- patchwork::wrap_plots(p, key_side(cuts, L$ramp, L$key), nrow = 1, widths = c(4, 1))
    scales_tab[[paste(t, k)]] <- tibble::tibble(
      response = resp_info$abbrev[i], target_var = t, layer = k, class = seq_len(n_class),
      lower = c(-Inf, cuts), upper = c(cuts, Inf), color = L$ramp,
      share_land_pct = round(100 * tabulate(findInterval(v, cuts) + 1L, n_class) / length(v), 1),
      share_display_grid_pct = round(100 * tabulate(cls, n_class) / sum(!is.na(cls)), 1)
    )
  }
  rm(r, m, layers)
  gc()
}
# notes only for what a reader needs to decode the map and the figure does
# not show: how the classes of figure 2 were cut (uneven bounds), what the
# relative width is, the grey land. British spelling ("Grey"), as the
# manuscript and its legends
captions <- c(
  median = "Classes at quantiles of the land, bounds rounded. Grey land: no prediction.",
  relw90 = "Relative width = (P95 \u2212 P5) / median in the original units. Grey land: no prediction."
)
files <- c(median = "fig04_prediction_atlas", relw90 = "fig05_uncertainty_atlas")
for (k in names(files)) {
  f <- patchwork::wrap_plots(plots[[k]], ncol = 1) +
    patchwork::plot_annotation(
      caption = captions[[k]],
      theme = ggplot2::theme(plot.caption = ggplot2::element_text(size = 6, colour = col_muted_r, hjust = 0),
                             plot.margin = ggplot2::margin(3, 4, 3, 4)))
  save_figure_pair(f, files[[k]], fig_height_atlas_mm, width_mm = fig_width_atlas_mm)
}
scales_tab <- dplyr::bind_rows(scales_tab)
write_csv_project(scales_tab, file.path(paths$figures, "fig04_05_map_scales.csv"))
rm(smp, plots)
gc()

# extended data figure 2 -----------------------------------------------------

summ <- read_csv_pt(f_sum)
if (!all(targets %in% summ$target_var)) stop("aoa_summary.csv without every property")
# a map with its letter and property; note = the share of the land inside
# the AOA, at the foot of the map
map_panel <- function(img, letter, title, note = NULL) {
  map_light(img, globe = base$globe, land = base$land) +
    ggplot2::labs(tag = letter, title = title, caption = note) +
    theme_letter_void(title_margin_b = 3) +
    ggplot2::theme(plot.caption = ggplot2::element_text(size = 6.1, colour = col_muted_r, hjust = 0.5,
                                                        margin = ggplot2::margin(t = 2)),
                   plot.margin = ggplot2::margin(3, 2, 2, 2))
}
legend_row <- function(colors, labels, title) {
  d <- data.frame(x = seq_along(colors), color = colors, label = labels)
  ggplot2::ggplot(d) +
    ggplot2::geom_tile(ggplot2::aes(x, 0.64, fill = color), width = 0.97, height = 0.30) +
    ggplot2::geom_text(ggplot2::aes(x, 0.20, label = label), size = 2.23, colour = col_ink_r) +
    ggplot2::scale_fill_identity() +
    ggplot2::coord_cartesian(ylim = c(0, 1), expand = FALSE) +
    ggplot2::theme_void() +
    ggplot2::labs(title = title) +
    ggplot2::theme(plot.title = ggplot2::element_text(size = 7, face = "bold", colour = col_ink_r,
                                                      margin = ggplot2::margin(b = 1)),
                   plot.margin = ggplot2::margin(1, 21, 0, 21))
}
ap <- list()
lp <- list()
class_tab <- list()
for (t in targets) {
  i <- match(t, targets)
  r <- terra::rast(f_aoa_print(t))
  a <- terra::values(r[["AOA"]], mat = FALSE)
  l <- terra::values(r[["LPD"]], mat = FALSE)
  cls_a <- ifelse(is.finite(a), ifelse(a <= 0, 1L, ifelse(a < 0.5, 2L, ifelse(a < 1, 3L, 4L))), NA_integer_)
  cls_l <- ifelse(is.finite(l), ifelse(l <= 0, 1L, findInterval(l, lcuts) + 2L), NA_integer_)
  pct <- 100 * summ$share_aoa[match(t, summ$target_var)]
  ap[[t]] <- map_panel(native_map(cls_a, aramp, terra::nrow(r), terra::ncol(r)), letters[i], resp_info$label[i],
                       sprintf("%.1f%% of the predicted land inside the AOA", pct))
  lp[[t]] <- map_panel(native_map(cls_l, lramp, terra::nrow(r), terra::ncol(r)), letters[i + 3],
                       resp_info$label[i])
  class_tab[[t]] <- dplyr::bind_rows(
    tibble::tibble(response = resp_info$abbrev[i], layer = paste0("AOA share (", pixel_label, ")"),
                   class = seq_along(alabels),
                   label = alabels, color = aramp,
                   share_display_grid_pct = round(100 * tabulate(cls_a, 4) / sum(!is.na(cls_a)), 1)),
    tibble::tibble(response = resp_info$abbrev[i], layer = "LPD (mean of the 250 m cells)", class = seq_along(llabels),
                   label = llabels, color = lramp,
                   share_display_grid_pct = round(100 * tabulate(cls_l, 6) / sum(!is.na(cls_l)), 1))
  ) %>%
    dplyr::mutate(share_aoa_all_cells_pct = round(pct, 1))
  rm(r, a, l, cls_a, cls_l)
  gc()
}
fig_aoa <- patchwork::wrap_plots(
  patchwork::wrap_plots(ap, nrow = 1),
  legend_row(aramp, alabels, paste("Share of each", pixel_label, "inside the area of applicability")),
  patchwork::wrap_plots(lp, nrow = 1),
  legend_row(lramp, llabels, "Local point density (training sites)"),
  ncol = 1, heights = c(1, 0.34, 0.86, 0.34)
) +
  patchwork::plot_annotation(
    caption = "Grey land: no prediction.",
    theme = ggplot2::theme(plot.caption = ggplot2::element_text(size = 6, hjust = 0, colour = col_muted_r),
                           plot.margin = ggplot2::margin(3, 3, 3, 3))
  )
save_figure_pair(fig_aoa, "fig06_applicability", fig_aoa_height_mm)
class_tab <- dplyr::bind_rows(class_tab)
write_csv_project(class_tab, file.path(paths$figures, "fig06_applicability_classes.csv"))

# check ----------------------------------------------------------------------
# expected: median cuts rooting depth 0.6, 1.0, 1.2, 1.4, 1.8, 2.2 m; D95
# 0.4, 1.0, 1.2, 1.3, 1.4, 1.5 m; ratio 0.22, 0.23, 0.25, 0.28, 0.32, 0.48;
# 8 to 20 % of the land in each class of the median; the width classes
# unequal (common cuts; most rooting depth cells above 4); share of the land
# inside the AOA 91.6, 89.6 and 52.4 %; LPD 0 on the same pixels as "0%"

print(scales_tab %>% dplyr::select(response, layer, class, lower, upper, share_land_pct, share_display_grid_pct),
      n = Inf)
print(summ %>% dplyr::select(target_var, share_aoa, mean_lpd, share_lpd_zero))
