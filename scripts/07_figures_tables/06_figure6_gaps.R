rm(list = ls()); gc()

# Figure 6: where the measurements are missing.
#
# - a-c: each mapped pixel of the print grid (Equal Earth, equal area, 2,595
#   x 1,147) coloured by the great-circle distance from its centre to the
#   nearest location of the models of each property, in the distance
#   classes of the error analysis (the error starts to rise beyond ~400 km,
#   and the ratio map gets worse than the mean beyond 1,600 km); one
#   sequential ramp, not a property colour. A pixel is mapped when at least
#   half of its area holds 5 km cells of the map (the map domain, not the
#   land of the country polygons: Greenland ice, islands and coastal edges
#   without prediction would inflate the far classes). Distances on the
#   sphere, not on the Equal Earth plane (it stretches east-west at high
#   latitudes)
# - d: forest aboveground biomass (Spawn, ESA forest cells) by distance
#   class to the nearest ratio site, for the globe, the continents and
#   Siberia, with the AGB of each group and its share at >= 400 km (the
#   threshold of the text)
# - e: share of the sites of each property in the tropics (|latitude| <=
#   23.44) against the share of the mapped land there (pixels of the
#   equal-area grid)
# - f: share of the rooting-depth sites with a single plant record, among
#   those with the pit flag and those whose pit reached the end of the roots
#
# usage: source() it after 03_modeling/05_holdout_metrics.R,
#   04_prediction/03_map_sample.R, 06_applications/01_water_balance.R and
#   06_applications/07_carbon_regions.R
# cost: about a minute with 23 processes (n_cores of 00_config.R; the
#   distances do not depend on the number of processes)
#
# inputs: paths$tables/holdout_location_biomes.csv (locations of the models,
#   03_modeling/05_holdout_metrics.R), agb_by_distance_class.csv
#   (06_applications/07_carbon_regions.R), stocker_depth_points.csv
#   (06_applications/01_water_balance.R); paths$figures/data/maps_5km/
#   rooting_depth_qrf_8857_5km.tif (the map domain,
#   04_prediction/03_map_sample.R); the land (figure_common.R)
# outputs: paths$figures/fig6_gaps.png and .pdf; paths$tables/fig6_gaps.csv
#   (share of the mapped land by distance class and property, shares in the
#   tropics, single-plant shares)
# supports: Fig. 6; Results "Where measurements are lacking" (share of the
#   land far from the data of each property, the tropics, a single plant
#   per site); Methods "Error with distance, area of applicability and gaps"

library(dplyr)
library(tidyr)
library(readr)
library(tibble)
library(sf)
library(terra)
library(ggplot2)
library(patchwork)
library(ragg)

source(file.path(getOption("root_systems.root", "."), "scripts/00_config.R"))
source(file.path(project_root, "scripts/functions/figure_common.R"))
source(file.path(project_root, "scripts/functions/roots_figure.R"))

# planar geometry for the land of the map (with s2 the crop of the countries
# fails)
sf::sf_use_s2(FALSE)
options(scipen = 999)

# settings -------------------------------------------------------------------

fig6_height_mm <- 135
f_loc <- file.path(paths$tables, "holdout_location_biomes.csv")
f_agb <- file.path(paths$tables, "agb_by_distance_class.csv")
f_pts <- file.path(paths$tables, "stocker_depth_points.csv")
f_dom <- file.path(paths$figures, "data", "maps_5km", "rooting_depth_qrf_8857_5km.tif")
print_grid <- c(2595, 1147)
dist_breaks <- c(0, 50, 100, 200, 400, 800, 1600, Inf)
dist_labels <- c("< 50", "50-100", "100-200", "200-400", "400-800", "800-1600", ">= 1600")
dist_col <- c("#F4F1E8", "#E6DDCB", "#D3C2A6", "#B9A07F", "#977A5E", "#6E5544", "#43322C")
tropic_lat <- 23.44
earth_km <- 6371.0088
chunk <- 5000
n_workers <- n_cores
# the classes of the share of the forest AGB far from the ratio data in d
# (>= 400 km, the threshold of the text)
far_classes <- c("400-800", "800-1600", ">= 1600")

stop_if_missing(c(f_loc, f_agb, f_pts, f_dom))
if (!all(far_classes %in% dist_labels)) stop("distance classes of the far share not in dist_labels")
hav_mat <- function(lat1, lon1, lat2, lon2) {
  r <- pi / 180
  dlat <- outer(lat1 * r, lat2 * r, "-")
  dlon <- outer(lon1 * r, lon2 * r, "-")
  a <- sin(dlat / 2)^2 + outer(cos(lat1 * r), cos(lat2 * r)) * sin(dlon / 2)^2
  2 * earth_km * asin(pmin(sqrt(a), 1))
}

# mapped pixels of the print grid --------------------------------------------

r0 <- terra::rast(nrows = print_grid[2], ncols = print_grid[1], xmin = grid$xmin, xmax = grid$xmax,
                  ymin = grid$ymin, ymax = grid$ymax, crs = grid$crs)
base <- map_layers()
dom <- terra::rast(f_dom)[[1]]
# majority rule: a print pixel is mapped when at least half of its area is
rl <- terra::resample(terra::ifel(is.na(dom), 0, 1), r0, method = "average")
cells <- which(terra::values(rl, mat = FALSE) >= 0.5)
rc <- terra::rowColFromCell(r0, cells)
ll <- terra::crds(terra::project(terra::vect(terra::xyFromCell(r0, cells), crs = grid$crs), "EPSG:4326"))
lon_all <- ll[, 1]
lat_all <- ll[, 2]
message(length(cells), " mapped pixels; tropical share of the mapped land ",
        round(100 * mean(abs(lat_all) <= tropic_lat), 1), " %")

# distance to the nearest location of each property --------------------------

loc <- read_csv_pt(f_loc) %>% dplyr::transmute(target_var, latitude, longitude)
targets <- resp_info$target_var
cl <- parallel::makeCluster(n_workers, type = "PSOCK")
dist <- tryCatch({
  parallel::clusterExport(cl, c("hav_mat", "earth_km", "lat_all", "lon_all"))
  idx <- split(seq_along(lat_all), ceiling(seq_along(lat_all) / chunk))
  stats::setNames(lapply(targets, function(t) {
    lt <- loc %>% dplyr::filter(target_var == t)
    unlist(parallel::parLapply(cl, idx, function(i, plat, plon) {
      apply(hav_mat(lat_all[i], lon_all[i], plat, plon), 1, min)
    }, plat = lt$latitude, plon = lt$longitude), use.names = FALSE)
  }), targets)
}, finally = parallel::stopCluster(cl))
cls <- lapply(dist, function(d) cut(d, dist_breaks, labels = FALSE, right = FALSE))
land_share <- dplyr::bind_rows(lapply(targets, function(t) {
  tibble::tibble(item = "land share by distance class", target_var = t, group = dist_labels,
                 value_pct = 100 * tabulate(cls[[t]], length(dist_labels)) / length(cls[[t]]))
}))

# a-c: maps ------------------------------------------------------------------

# the property and its count as a bold subtitle over the map; no dots (at
# the size of the map they vanish, and the light classes show where the
# locations are)
map_of <- function(t, tag) {
  img <- matrix("#00000000", nrow = print_grid[2], ncol = print_grid[1])
  img[cbind(rc[, 1], rc[, 2])] <- dist_col[cls[[t]]]
  n_t <- sum(loc$target_var == t)
  map_light(img, land_fill = col_land_nopred, globe = base$globe, land = base$land) +
    ggplot2::labs(tag = tag, subtitle = paste0(resp_info$label[resp_info$target_var == t], " / ",
                                               format(n_t, big.mark = ","), " sites")) +
    ggplot2::theme(plot.tag = ggplot2::element_text(size = 8, face = "bold", colour = col_ink_r),
                   plot.subtitle = ggplot2::element_text(size = 6.1, face = "bold", colour = col_ink_r,
                                                         margin = ggplot2::margin(b = 1)),
                   plot.margin = ggplot2::margin(2, 2, 0, 2))
}
ma <- map_of("rooting_depth", "a")
mb <- map_of("d95_extrapolated", "b")
mc <- map_of("root_shoot_ratio", "c")
# the classes as shown ("<50", ">=1,600" with the sign); dist_labels stays
# for the tables
key <- data.frame(x = seq_along(dist_labels), label = dist_show(dist_labels), colour = dist_col)
pk <- ggplot2::ggplot(key) +
  ggplot2::geom_tile(ggplot2::aes(x, 0.55, fill = colour), height = 0.28, width = 1) +
  ggplot2::geom_text(ggplot2::aes(x, 0.17, label = label), size = 1.92, colour = col_muted_r) +
  ggplot2::annotate("text", x = mean(key$x), y = 0.92, size = 2.1, colour = col_ink_r,
                    label = "Distance to the nearest measured site (km)") +
  ggplot2::scale_fill_identity() +
  ggplot2::coord_cartesian(ylim = c(0, 1.05), expand = FALSE, clip = "off") +
  ggplot2::theme_void() +
  ggplot2::theme(plot.margin = ggplot2::margin(0, 8, 0, 8))

# d: forest biomass by distance to the ratio data ----------------------------

grp_order <- c("globe", "Africa", "N&S America", "Asia", "Siberia (Asia >= 50 N, >= 60 E, approx.)", "Europe",
               "Oceania")
grp_lab <- c("globe" = "Globe", "Africa" = "Africa", "N&S America" = "Americas", "Asia" = "Asia",
             "Siberia (Asia >= 50 N, >= 60 E, approx.)" = "Siberia (approx.)", "Europe" = "Europe",
             "Oceania" = "Oceania")
agb <- read_csv_pt(f_agb) %>%
  dplyr::filter(group %in% grp_order) %>%
  dplyr::mutate(distance_class = factor(distance_class, levels = rev(dist_labels)),
                group = factor(grp_lab[group], levels = rev(grp_lab[grp_order])))
agb_tot <- agb %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(agb = sum(agb_pgc), far_pct = 100 * sum(agb_pgc[distance_class %in% far_classes]) / sum(agb_pgc),
                   .groups = "drop")
# the AGB of each group and its share far from the data as right-aligned
# columns; the x axis line stops at 100
pd <- ggplot2::ggplot(agb, ggplot2::aes(agb_pct, group, fill = distance_class)) +
  ggplot2::geom_col(width = 0.7) +
  ggplot2::geom_text(data = agb_tot, ggplot2::aes(x = 116, y = group, label = sprintf("%.0f", agb)),
                     inherit.aes = FALSE, hjust = 1, size = 2.1, colour = col_ink_r) +
  ggplot2::annotate("text", x = 116, y = nlevels(agb$group) + 0.85, label = "Pg C", hjust = 1, size = 2.1,
                    fontface = "bold", colour = col_ink_r) +
  ggplot2::geom_text(data = agb_tot, ggplot2::aes(x = 140, y = group, label = sprintf("%.0f%%", far_pct)),
                     inherit.aes = FALSE, hjust = 1, size = 2.1, colour = col_ink_r) +
  ggplot2::annotate("text", x = 140, y = nlevels(agb$group) + 0.85, label = "Share at\n\u2265400 km", hjust = 1,
                    size = 2.1, lineheight = 0.9, fontface = "bold", colour = col_ink_r) +
  ggplot2::scale_fill_manual(values = stats::setNames(dist_col, dist_labels), guide = "none") +
  ggplot2::scale_x_continuous(breaks = c(0, 25, 50, 75, 100), expand = c(0, 0)) +
  ggplot2::guides(x = ggplot2::guide_axis(cap = "both")) +
  ggplot2::coord_cartesian(xlim = c(0, 142), ylim = c(0.5, nlevels(agb$group) + 1), clip = "off") +
  # "aboveground", as the text (was "above-ground")
  ggplot2::labs(x = "Forest aboveground biomass by distance\nto the nearest root:shoot site (%)", y = NULL,
                tag = "d") +
  theme_roots() +
  ggplot2::theme(axis.ticks.y = ggplot2::element_blank())

# e, f: the sampling gaps ----------------------------------------------------

trop <- dplyr::bind_rows(
  tibble::tibble(item = "share in the tropics", target_var = "land", group = "Mapped land (area)",
                 value_pct = 100 * mean(abs(lat_all) <= tropic_lat)),
  loc %>%
    dplyr::group_by(target_var) %>%
    dplyr::summarise(value_pct = 100 * mean(abs(latitude) <= tropic_lat), n = dplyr::n(), .groups = "drop") %>%
    # counts with the thousands separator (formatC: format() pads a vector
    # to a common width)
    dplyr::mutate(item = "share in the tropics",
                  group = paste0(resp_info$label[match(target_var, resp_info$target_var)], " (",
                                 formatC(n, format = "d", big.mark = ","), ")")) %>%
    dplyr::select(-n)
)
pts <- read_csv_pt(f_pts) %>% dplyr::filter(!is.na(n_rows))
one <- tibble::tibble(
  item = "depth sites with one plant record", target_var = "rooting_depth",
  group = c(paste0("All with the pit flag (", formatC(nrow(pts), format = "d", big.mark = ","), ")"),
            paste0("Pit reached the end of the roots (",
                   formatC(sum(pts$pit == "complete"), format = "d", big.mark = ","), ")")),
  value_pct = c(100 * mean(pts$n_rows == 1), 100 * mean(pts$n_rows[pts$pit == "complete"] == 1))
)
fe <- dplyr::bind_rows(trop, one) %>%
  dplyr::mutate(item = factor(item, levels = c("share in the tropics", "depth sites with one plant record")),
                colour = ifelse(target_var %in% names(resp_colors), unname(resp_colors[target_var]), col_ref_line),
                group = factor(group, levels = rev(unique(group))))
# two panels of lollipops; geom_blank first, so the y scale is discrete
# before the bands
p_lolli <- function(z, xlab, tag) {
  ggplot2::ggplot(z, ggplot2::aes(value_pct, group)) +
    ggplot2::geom_blank() +
    row_bands(seq_len(nlevels(z$group))) +
    ggplot2::geom_segment(ggplot2::aes(x = 0, xend = value_pct, yend = group, colour = colour),
                          linewidth = lw_interval_r) +
    ggplot2::geom_point(ggplot2::aes(colour = colour), size = pt_size_r) +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.1f%%", value_pct)), hjust = -0.45, size = 2.1,
                       colour = col_ink_r) +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_x_continuous(limits = c(0, max(z$value_pct) * 1.25), expand = c(0, 0)) +
    ggplot2::labs(x = xlab, y = NULL, tag = tag) +
    theme_roots() +
    ggplot2::theme(axis.ticks.y = ggplot2::element_blank(), axis.line.y = ggplot2::element_blank(),
                   plot.margin = ggplot2::margin(5, 10, 4, 5))
}
pe <- p_lolli(dplyr::filter(fe, item == "share in the tropics") %>% droplevels(), "Share in the tropics (%)", "e")
pf <- p_lolli(dplyr::filter(fe, item != "share in the tropics") %>% droplevels(),
              "Depth sites with one plant record (%)", "f")

tab <- dplyr::bind_rows(land_share, trop, one) %>%
  dplyr::mutate(value_pct = round(value_pct, 2))
write_table(tab, "fig6_gaps.csv")

# figure 6 -------------------------------------------------------------------

# the maps and the panels as separate elements (in one aligned layout the
# maps, of fixed aspect, shrank next to the long axis labels of d and e)
el <- function(p) patchwork::wrap_elements(full = ggplot2::ggplotGrob(p))
maps <- patchwork::wrap_plots(el(ma), el(mb), el(mc), ncol = 3)
panels <- patchwork::wrap_plots(el(pd), patchwork::wrap_plots(el(pe), el(pf), ncol = 1, heights = c(1, 0.72)),
                                ncol = 2, widths = c(1.05, 1))
fig6 <- patchwork::wrap_plots(maps, pk, panels, ncol = 1, heights = c(0.42, 0.12, 1))
save_figure_pair(fig6, "fig6_gaps", fig6_height_mm)

# check ----------------------------------------------------------------------
# expected: the mapped land beyond 400 km near 44 % (depth), 74 % (D95) and
# 73 % (ratio), and beyond 1,600 km near 0.6, 11.7 and 32 %; the tropics
# with ~38-40 % of the land against 7.6 % of the ratio sites; ~83 % of the
# complete depth sites with one record; the share of the forest AGB at >=
# 400 km of a ratio site: globe 72, Africa 98, Americas 86, Asia 46,
# Siberia 28, Europe 1, Oceania 100 %

print(tab, n = Inf, width = Inf)
print(agb_tot %>% dplyr::mutate(dplyr::across(tidyselect::where(is.double), ~ round(.x, 1))))
