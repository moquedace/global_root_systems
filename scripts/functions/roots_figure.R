# what the figures and summaries of the root maps add to figure_common.R ------
#
# Sourced by the summary, figure and table scripts, after 00_config.R:
#   source(file.path(project_root, "scripts/functions/roots_figure.R"))
# It sources figure_common.R (biomes, map base, biome panels, predictor
# labels, SCORPAN groups, read_csv_pt) and adds what belongs to the roots:
# the files of the prediction and AOA COGs, the three responses, their
# units and colours, the three layers added to the stack, and the style of
# the root figures (theme, marks, colours, number labels).
#
# This file never clears the workspace (it is sourced by other scripts).

if (!exists("paths") || !exists("protocol")) {
  source(file.path(getOption("root_systems.root", "."), "scripts/00_config.R"))
}
source(file.path(project_root, "scripts/functions/figure_common.R"))

# files ------------------------------------------------------------------------

# COG of the predictions of one response (bands median, sd, q05, q25, q75,
# q95 on the modelling scale; scripts/04_prediction/01_predict_tiles.R)
file_cog <- function(target) file.path(paths$outputs, "predictions", paste0(target, "_qrf_8857_250m.tif"))
# COG of the area of applicability of one response (bands DI, AOA, LPD;
# scripts/04_prediction/02_aoa.R)
file_aoa <- function(target) file.path(paths$outputs, "aoa_maps", paste0(target, "_aoa_8857_250m.tif"))
aoa_names <- c("DI", "AOA", "LPD")

# responses --------------------------------------------------------------------

# in the order of the panels; all three modelled on the natural log of the
# value in its table unit (response_scales_chapter.csv and
# response_scales_candidates.csv): rooting depth in cm, D95 in m, root:shoot
# ratio as BGB / AGB. Shown in m, m and ratio (to_unit applied after exp)
resp_info <- tibble::tribble(
  ~target_var,         ~abbrev,  ~unit,   ~kind,        ~to_unit,
  "rooting_depth",     "RDmax",  "m",     "sequential", 0.01,
  "d95_extrapolated",  "D95",    "m",     "sequential", 1,
  "root_shoot_ratio",  "R:S",    "ratio", "sequential", 1
)
resp_info$label <- c("Maximum rooting depth", "D95", "Root:shoot ratio")
# one colour per property in every figure: soil brown for the rooting
# depth, navy for the D95 (the profile) and green for the ratio (the plant),
# chosen on the maps with simulated colour-vision deficiency and grey print
resp_colors <- c(rooting_depth = "#B0651B", d95_extrapolated = "#1D4E89", root_shoot_ratio = "#2F8A5B")

# from the modelling scale (log of the table unit) to the unit shown;
# quantiles pass exactly through exp (monotone), so exp(q05) and exp(q95)
# are the quantiles in the original unit
to_unit <- function(x, target) exp(x) * resp_info$to_unit[resp_info$target_var == target]

# relative width of the 90 % interval in the original unit, (q95 - q05) /
# median: the measure of uncertainty of the root maps. The unit factor
# cancels
relative_width90 <- function(median, q05, q95) (exp(q95) - exp(q05)) / exp(median)

# the unit of resp_info as it is (no fraction shown in percent here)
scale_of <- function(target) 1
unit_of <- function(target) resp_info$unit[resp_info$target_var == target]

# the three layers added to the stack (catalog_added.csv) -------------------------

# SCORPAN group, put before the general rules, because "water_" would send
# the water table to Soil (that rule is for the water retention of the soil)
# and the other two have no rule. Water table depth: Relief (landscape
# hydrology, as the wetland layers); depth to bedrock: Parent material (the
# substrate); permafrost zonation index: Climate (computed from air
# temperature)
scorpan_rules <- dplyr::bind_rows(
  tibble::tribble(
    ~prefix,              ~scorpan,
    "water_table_",       "Relief",
    "bedrock_",           "Parent material",
    "permafrost_",        "Climate"
  ),
  scorpan_rules
)
# names of the figures (catalog_added.csv has no label for them)
name_override <- c(
  name_override,
  water_table_depth = "Water table depth",
  bedrock_depth = "Depth to bedrock",
  permafrost_zonation_index = "Permafrost zonation index"
)

# style of the root figures ---------------------------------------------------------

# ink, muted text, dashed reference lines, the second series of a
# comparison (median of the plants, 10th percentile, biome table) and the
# light band behind every second row of a row comparison
col_ink_r <- "#202B30"
col_muted_r <- "#526168"
col_ref_line <- "#65747A"
col_secondary_r <- "#526A73"
col_band_r <- "#F3F5F4"
# marks: points of the estimates, outline of the open points, intervals and
# lines of the estimates, dashed reference lines
pt_size_r <- 2
pt_stroke_r <- 0.6
lw_interval_r <- 0.65
lw_ref_r <- 0.35
col_globe_fill <- "#F8FAFA"
col_globe_line <- "#D9DEDB"
col_land_sites <- "#E8E6E0"
col_land_nopred <- "#D8D5D2"
# the property as an ordered factor of its long name, and its colours
trait_of <- function(x) factor(resp_info$label[match(x, resp_info$target_var)], levels = resp_info$label)
trait_pal <- stats::setNames(unname(resp_colors[resp_info$target_var]), resp_info$label)
# theme_classic at 7 pt: panel letters as tags of 8 pt bold, every other text
# of 5 to 7 pt in ink, no legend by default
theme_roots <- function() {
  ggplot2::theme_classic(base_size = 7, base_family = "sans") +
    ggplot2::theme(
      text = ggplot2::element_text(colour = col_ink_r),
      axis.text = ggplot2::element_text(colour = col_ink_r, size = 6.3),
      axis.title = ggplot2::element_text(size = 7),
      axis.line = ggplot2::element_line(linewidth = 0.25, colour = col_ink_r),
      axis.ticks = ggplot2::element_line(linewidth = 0.25, colour = col_ink_r),
      axis.ticks.length = grid::unit(0.8, "mm"),
      plot.title = ggplot2::element_text(face = "bold", size = 7),
      plot.subtitle = ggplot2::element_text(size = 6.2, colour = col_muted_r, margin = ggplot2::margin(b = 6)),
      plot.margin = ggplot2::margin(5, 7, 4, 5),
      plot.tag = ggplot2::element_text(size = 8, face = "bold"),
      legend.position = "none",
      legend.text = ggplot2::element_text(size = 6),
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "bold", size = 6.3)
    )
}
# a light band behind every second row of a row comparison: rows at numeric
# positions, the band on the 2nd, 4th, ... position given; the first layer of
# the plot. xmin and xmax as fixed parameters, so the band spans the panel
# on linear and log axes alike and does not enter the range of the x scale
row_bands <- function(positions) {
  b <- data.frame(y = positions[seq_along(positions) %% 2 == 0])
  ggplot2::geom_rect(data = b, ggplot2::aes(ymin = y - 0.5, ymax = y + 0.5), xmin = -Inf, xmax = Inf,
                     fill = col_band_r, colour = NA, inherit.aes = FALSE)
}
# the letter and the title of a panel drawn with theme_void (the maps): the
# letter as a tag of 8 pt bold, the title of 7 pt bold, both in ink
theme_letter_void <- function(title_margin_b = 2) {
  ggplot2::theme(plot.tag = ggplot2::element_text(size = 8, face = "bold", colour = col_ink_r, hjust = 0, vjust = 1),
                 plot.title = ggplot2::element_text(size = 7, face = "bold", colour = col_ink_r, hjust = 0,
                                                    margin = ggplot2::margin(b = title_margin_b)))
}
# numbers of an axis without trailing zeros (scales::label_number wrote 0.10
# and 100.00 on log axes and rounded small ticks to "0"), negative numbers
# with the minus sign, not the hyphen
lab_num <- function(x) {
  out <- rep(NA_character_, length(x))
  ok <- is.finite(x)
  out[ok] <- format(x[ok], drop0trailing = TRUE, trim = TRUE, scientific = FALSE)
  sub("^-", "\u2212", out)
}
# the distance classes as shown in the figures: "<50", "800-1,600" (with an
# en dash), ">=1,600" (with the sign); the labels of the tables ("< 50",
# ">= 1600") are kept, because the scripts match on them
dist_show <- function(x) {
  x <- sub("^< ", "<", x)
  x <- sub("^>= ", "\u2265", x)
  x <- gsub("(\\d)(\\d{3})(?!\\d)", "\\1,\\2", x, perl = TRUE)
  gsub("([0-9])-([0-9])", "\\1\u2013\\2", x)
}
# short names of the WWF biomes 1 to 14 (rows of the biome figures)
biome_label_short <- c(
  "Tropical moist broadleaf", "Tropical dry broadleaf", "Tropical conifer", "Temperate broadleaf",
  "Temperate conifer", "Boreal forest", "Tropical grassland", "Temperate grassland", "Flooded grassland",
  "Montane grassland", "Tundra", "Mediterranean", "Desert and xeric shrubland", "Mangrove"
)
# units of the stack catalog shortened for an axis title (ALE panels)
unit_short <- c("degree C" = "\u00b0C", "kg m-2" = "mm", "ratio bio2/bio7" = "ratio", "% volume" = "% vol.",
                "fraction of the cell burned per year" = "fraction yr\u207b\u00b9", "% (probability)" = "%",
                "kg C m-2 yr-1" = "kg C m\u207b\u00b2 yr\u207b\u00b9", "cmol(c) kg-1" = "cmol(c) kg\u207b\u00b9")
# a map of the project grid with a light base: globe, land without
# prediction and, when given, an image of classes (nativeRaster or matrix of
# colours over the grid extent)
map_light <- function(img = NULL, land_fill = col_land_nopred, globe = make_globe(), land = read_land()) {
  p <- ggplot2::ggplot() +
    ggplot2::geom_sf(data = globe, fill = col_globe_fill, colour = col_globe_line, linewidth = 0.19) +
    ggplot2::geom_sf(data = land, fill = land_fill, colour = NA)
  if (!is.null(img)) {
    p <- p + ggplot2::annotation_raster(img, grid$xmin, grid$xmax, grid$ymin, grid$ymax, interpolate = FALSE)
  }
  p +
    ggplot2::coord_sf(crs = grid$crs, datum = NA, expand = FALSE, xlim = c(grid$xmin, grid$xmax),
                      ylim = c(grid$ymin, grid$ymax)) +
    ggplot2::theme_void(base_size = 7, base_family = "sans")
}
