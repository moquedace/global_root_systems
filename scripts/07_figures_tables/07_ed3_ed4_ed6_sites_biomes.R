rm(list = ls()); gc()

# Extended Data Figs. 3 (where the properties were measured), 4 (measured
# values by biome) and 6 (mapped against field medians by biome). Also
# writes the biome of each site, read by the source data script.
#
# Sites: those of the final models (sample_id of the hold-out tables),
# drawn at the cell where the covariates were read (x_8857, y_8857); values
# in the unit shown (m, m, ratio). Biome of a site: the WWF ecoregion that
# holds its cell, the nearest one when none does (coast).
# Extended Data Fig. 3: the three sets of sites as small multiples in one
# row (one colour per property; separate maps keep co-located records of
# two properties visible), and under them the sites by biome group, bars on
# one free x axis per property.
# Extended Data Fig. 4: every site as a dot in the row of its biome (jitter
# across the row only, never along the value), the median of the sites of
# the biome as a dash, log axis in the unit of each property. Dots, not
# intervals: some rows have 1 to 4 sites.
# Extended Data Fig. 6: one cell per biome (WWF 1 to 14) and property, the
# median of the map over the land of the biome over the median of its field
# sites, written as "1.09x" and coloured on a log2 scale centred on 1; a
# dash where the biome has fewer than 5 field sites. A contrast of two
# biome summaries, not a validation on matched sites. The mapped medians
# come from the counts of all the 250 m cells by biome (binned distribution
# of 04_prediction/03_map_sample.R, read through dist_values()), the share
# of the biome inside the AOA from the same counts.
#
# usage: source() it after 03_modeling/03_spatial_holdout.R and
#   04_prediction/03_map_sample.R
# cost: about a minute
#
# inputs: paths$derived/responses_chapter.csv, responses_candidates.csv,
#   covariates_chapter_250m.csv, covariates_candidates_250m.csv
#   (scripts/02_responses, 03_modeling/01_extract_covariates.R);
#   paths$outputs/performance_models_final/qrf/<response>/performance/
#   pred_obs/pred_obs_full.csv (03_modeling/03_spatial_holdout.R, the
#   sites); paths$figures/data/map_distribution_250m.parquet
#   (04_prediction/03_map_sample.R); the WWF ecoregions and the land
#   (figure_common.R)
# outputs (paths$figures): fig01_field_coverage.png and .pdf (Extended Data
#   Fig. 3), fig01_site_counts.csv (sites by biome group);
#   fig02_field_distributions.png and .pdf (Extended Data Fig. 4);
#   fig01_locations_biomes.csv (one row per property and site: value, cell,
#   ecoregion, biome, biome group, inside or nearest),
#   fig02_observed_biomes.csv (quantiles by property and biome, unit shown);
#   fig07_biome_contrast.png and .pdf (Extended Data Fig. 6),
#   fig07_biome_contrasts.csv (mapped quantiles, cells, field median and n,
#   ratio, share inside the AOA)
# supports: Extended Data Figs. 3, 4 and 6; Methods "Field measurements"
#   (1,843, 202 and 701 sites of the models)

library(sf)
library(dplyr)
library(tidyr)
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

fig_ed3_height_mm <- 84
fig_ed4_height_mm <- 100
fig_ed6_width_mm <- 167
fig_ed6_height_mm <- 97
seed_jitter <- 901
# fewer field sites than this in a biome: a dash in Extended Data Fig. 6
min_obs <- 5
targets <- resp_info$target_var
tables <- tibble::tribble(
  ~target_var,         ~responses,                 ~covariates,
  "rooting_depth",     "responses_chapter.csv",    "covariates_chapter_250m.csv",
  "d95_extrapolated",  "responses_chapter.csv",    "covariates_chapter_250m.csv",
  "root_shoot_ratio",  "responses_candidates.csv", "covariates_candidates_250m.csv"
)
n_expected <- c(rooting_depth = 1843, d95_extrapolated = 202, root_shoot_ratio = 701)
f_po <- function(t) file.path(paths$outputs, "performance_models_final", "qrf", t, "performance", "pred_obs",
                              "pred_obs_full.csv")
f_dist <- file.path(paths$figures, "data", "map_distribution_250m.parquet")
rd_cols <- function(f, cols) {
  readr::read_delim(f, delim = ";", locale = readr::locale(decimal_mark = ",", grouping_mark = "."),
                    col_select = dplyr::all_of(cols), show_col_types = FALSE, progress = FALSE)
}

stop_if_missing(c(vapply(targets, f_po, character(1)),
                  file.path(paths$derived, unique(c(tables$responses, tables$covariates))), f_dist))

# sites and their biome ------------------------------------------------------

smp <- dplyr::bind_rows(lapply(seq_len(nrow(tables)), function(i) {
  t <- tables$target_var[i]
  ids <- unique(as.character(rd_cols(f_po(t), "sample_id")$sample_id))
  y <- rd_cols(file.path(paths$derived, tables$responses[i]), c("sample_id", t)) %>%
    dplyr::transmute(sample_id = as.character(sample_id), value = to_unit(.data[[t]], t))
  x <- rd_cols(file.path(paths$derived, tables$covariates[i]),
               c("sample_id", "x_8857", "y_8857", "location_status")) %>%
    dplyr::mutate(sample_id = as.character(sample_id))
  tibble::tibble(target_var = t, sample_id = ids) %>%
    dplyr::left_join(y %>% dplyr::distinct(sample_id, .keep_all = TRUE), by = "sample_id") %>%
    dplyr::left_join(x %>% dplyr::distinct(sample_id, .keep_all = TRUE), by = "sample_id")
}))
bad <- smp %>% dplyr::filter(!is.finite(value) | value <= 0 | !is.finite(x_8857) | !is.finite(y_8857))
if (nrow(bad) > 0) stop(nrow(bad), " sites without value or cell")
pts <- sf::st_as_sf(smp, coords = c("x_8857", "y_8857"), crs = grid$crs, remove = FALSE)

# biome of each site: the ecoregion of its cell, the nearest one when none
eco <- read_ecoregions()
hit <- sf::st_intersects(pts, eco)
idx <- vapply(hit, function(h) if (length(h) > 0) h[1] else NA_integer_, integer(1))
pts$biome_source <- ifelse(is.na(idx), "nearest", "inside")
miss <- which(is.na(idx))
if (length(miss) > 0) idx[miss] <- sf::st_nearest_feature(pts[miss, ], eco)
pts <- pts %>%
  dplyr::mutate(eco_id = eco$eco_id[idx], biome_code = eco$biome_code[idx], biome = eco$biome[idx],
                biome_group = eco$biome_group[idx])
tab_smp <- sf::st_drop_geometry(pts) %>%
  dplyr::mutate(response = abbrev_of(target_var), .before = 1) %>%
  dplyr::select(response, target_var, sample_id, value, x_8857, y_8857, location_status, eco_id, biome_code, biome,
                biome_group, biome_source)
write_csv_project(tab_smp, file.path(paths$figures, "fig01_locations_biomes.csv"))

# quantiles by biome in the unit shown (Extended Data Figs. 4 and 6)
stats_tab <- dplyr::bind_rows(lapply(targets, function(t) {
  biome_stats(tab_smp %>% dplyr::filter(target_var == t) %>% dplyr::select(biome_code, value)) %>%
    dplyr::mutate(response = abbrev_of(t), target_var = t, unit = unit_of(t), .before = 1)
})) %>%
  dplyr::left_join(biome_rows %>% dplyr::select(biome_code, biome, biome_group), by = "biome_code")
write_csv_project(stats_tab, file.path(paths$figures, "fig02_observed_biomes.csv"))

# extended data figure 3 -----------------------------------------------------

base <- map_layers()
map_sites <- tab_smp %>% dplyr::mutate(trait = trait_of(target_var))
n_sites <- table(factor(map_sites$target_var, levels = resp_info$target_var))
# one panel per property: the letter as a tag, the property with its n as
# the title
map_one <- function(i) {
  t <- targets[i]
  ggplot2::ggplot(map_sites %>% dplyr::filter(target_var == t)) +
    ggplot2::geom_sf(data = base$globe, inherit.aes = FALSE, fill = col_globe_fill, colour = "#D5DBD8",
                     linewidth = 0.18) +
    ggplot2::geom_sf(data = base$land, inherit.aes = FALSE, fill = col_land_sites, colour = NA) +
    ggplot2::geom_point(ggplot2::aes(x_8857, y_8857), colour = resp_colors[[t]], shape = 16, size = 0.58,
                        alpha = 0.53) +
    ggplot2::coord_sf(crs = grid$crs, datum = NA, xlim = c(grid$xmin, grid$xmax), ylim = c(grid$ymin, grid$ymax),
                      expand = FALSE) +
    ggplot2::labs(tag = letters[i], title = paste0(resp_info$label[i], " (n = ",
                                                   format(as.integer(n_sites[[t]]), big.mark = ","), ")")) +
    ggplot2::theme_void(base_size = 7, base_family = "sans") +
    theme_letter_void(title_margin_b = 3) +
    ggplot2::theme(legend.position = "none", plot.margin = ggplot2::margin(3, 4, 1, 4))
}
cnt <- tab_smp %>%
  dplyr::mutate(trait = trait_of(target_var), group = dplyr::coalesce(biome_group, "Unassigned")) %>%
  dplyr::count(trait, group)
cnt$group <- factor(cnt$group, levels = rev(c(biome_group_order, "Unassigned")))
# the rows of the bars: the groups with sites in any property
grp_rows <- levels(droplevels(cnt$group))
# an x axis per property (the D95 bars, 5 to 94 sites, were slivers on the
# axis of the rooting depth), bars slightly transparent, the counts in the
# table rather than at the tip of the bars
bar_one <- function(i) {
  p <- ggplot2::ggplot(cnt %>% dplyr::filter(trait == resp_info$label[i]), ggplot2::aes(n, group)) +
    ggplot2::geom_col(width = 0.60, alpha = 0.7, fill = resp_colors[[targets[i]]]) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.06))) +
    ggplot2::scale_y_discrete(limits = grp_rows) +
    ggplot2::labs(x = if (i == 2) "Field sites" else NULL, y = NULL, tag = letters[i + 3]) +
    ggplot2::theme(plot.margin = ggplot2::margin(2, 6, 3, 4))
  if (i > 1) p <- p + ggplot2::theme(axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank())
  p
}
row_maps <- patchwork::wrap_plots(lapply(seq_along(targets), map_one), nrow = 1)
fig_ed3 <- patchwork::wrap_plots(patchwork::wrap_elements(full = patchwork::patchworkGrob(row_maps)),
                                 patchwork::wrap_plots(lapply(seq_along(targets), bar_one), nrow = 1), ncol = 1,
                                 heights = c(0.8, 1))
save_figure_pair(fig_ed3, "fig01_field_coverage", fig_ed3_height_mm)
write_csv_project(cnt %>% dplyr::mutate(trait = as.character(trait), group = as.character(group)),
                  file.path(paths$figures, "fig01_site_counts.csv"))

# extended data figure 4 -----------------------------------------------------

raw_obs <- tab_smp %>%
  dplyr::filter(biome_code %in% seq_along(biome_label_short)) %>%
  dplyr::mutate(trait = trait_of(target_var),
                biome_row = factor(biome_label_short[biome_code], levels = rev(biome_label_short)))
med_obs <- raw_obs %>%
  dplyr::group_by(trait, target_var, biome_code, biome_row) %>%
  dplyr::summarise(m = stats::median(value), n = dplyr::n(), .groups = "drop")
# one panel per property, each x axis with its own title and unit; the 14
# biome rows kept in every panel, the names only on the first
x_titles <- c(rooting_depth = "Maximum rooting depth (m, log scale)", d95_extrapolated = "D95 (m, log scale)",
              root_shoot_ratio = "Root:shoot ratio (BGB / AGB, log scale)")
panels_ed4 <- lapply(seq_along(targets), function(i) {
  t <- targets[i]
  p <- ggplot2::ggplot(raw_obs %>% dplyr::filter(target_var == t), ggplot2::aes(value, biome_row)) +
    ggplot2::geom_blank() +
    row_bands(seq_along(biome_label_short)) +
    ggplot2::geom_point(position = ggplot2::position_jitter(width = 0, height = 0.26, seed = seed_jitter),
                        size = 0.65, alpha = 0.45, colour = resp_colors[[t]], shape = 16, stroke = 0) +
    ggplot2::geom_point(data = med_obs %>% dplyr::filter(target_var == t), ggplot2::aes(m, biome_row), shape = 95,
                        size = 3.6, colour = col_ink_r) +
    ggplot2::scale_x_log10(labels = lab_num) +
    ggplot2::scale_y_discrete(drop = FALSE) +
    ggplot2::labs(tag = letters[i], x = x_titles[[t]], y = NULL) +
    ggplot2::theme(plot.margin = ggplot2::margin(4, 6, 3, 2), axis.line.y = ggplot2::element_blank(),
                   axis.ticks.y = ggplot2::element_blank())
  if (i > 1) {
    p <- p + ggplot2::theme(axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank())
  }
  p
})
fig_ed4 <- patchwork::wrap_plots(panels_ed4, nrow = 1)
save_figure_pair(fig_ed4, "fig02_field_distributions", fig_ed4_height_mm)

# extended data figure 6 -----------------------------------------------------

biomes <- seq_along(biome_label_short)
dist <- arrow::read_parquet(f_dist)
# the mapped quantiles by biome (cells, q05 to q95 in the unit shown) and
# the share of the biome inside the AOA, from the counts of all the cells
# (a biome without cells gets NA)
map_by_biome <- function(t) {
  dm <- dist[dist$target_var == t & dist$band == "median" & dist$biome_code %in% biomes, ]
  da <- dist[dist$target_var == t & dist$band == "AOA" & dist$biome_code %in% biomes, ]
  dplyr::bind_rows(lapply(intersect(biomes, unique(dm$biome_code)), function(b) {
    v <- to_unit(dist_values(dist, t, "median", biome = b), t)
    a <- da[da$biome_code == b, ]
    tibble::tibble(biome_code = b, cells = sum(dm$count[dm$biome_code == b]),
                   q05 = stats::quantile(v, 0.05, names = FALSE), q25 = stats::quantile(v, 0.25, names = FALSE),
                   q50 = stats::median(v), q75 = stats::quantile(v, 0.75, names = FALSE),
                   q95 = stats::quantile(v, 0.95, names = FALSE),
                   share_aoa = sum(a$count[a$bin == 3]) / sum(a$count))
  }))
}
pr <- dplyr::bind_rows(lapply(targets, function(t) {
  tibble::tibble(biome_code = biomes) %>%
    dplyr::left_join(map_by_biome(t), by = "biome_code") %>%
    dplyr::left_join(stats_tab %>%
                       dplyr::filter(target_var == t) %>%
                       dplyr::transmute(biome_code, obs_median = q50, obs_n = as.numeric(n)), by = "biome_code") %>%
    dplyr::mutate(target_var = t, response = resp_info$abbrev[match(t, targets)], .before = 1)
})) %>%
  dplyr::mutate(obs_n = dplyr::coalesce(obs_n, 0),
                ratio = ifelse(obs_n >= min_obs & is.finite(q50), q50 / obs_median, NA_real_),
                d = log2(ratio),
                trait = trait_of(target_var),
                biome_row = factor(biome_label_short[biome_code], levels = rev(biome_label_short)),
                txt = ifelse(is.na(d), "\u2014", sprintf("%.2f\u00d7", ratio)))
if (any(!is.finite(pr$d[!is.na(pr$d)]))) stop("ratios not finite")
bound <- max(abs(pr$d), na.rm = TRUE)
p_ed6 <- ggplot2::ggplot(pr, ggplot2::aes(trait, biome_row)) +
  ggplot2::geom_tile(ggplot2::aes(fill = d), width = 0.97, height = 0.92) +
  ggplot2::geom_text(ggplot2::aes(label = txt, colour = abs(d) > 0.64 * bound), size = 6.5 / ggplot2::.pt,
                     show.legend = FALSE) +
  ggplot2::scale_colour_manual(values = c("TRUE" = "white", "FALSE" = col_ink_r), na.value = col_muted_r) +
  ggplot2::scale_fill_gradient2(low = "#387D93", mid = "#FAF7F2", high = "#9B4D38", midpoint = 0,
                                limits = c(-bound, bound), na.value = "#EBEAE6", breaks = c(-1, 0, 1),
                                labels = c("0.5\u00d7", "1\u00d7", "2\u00d7"), name = "Mapped / observed median") +
  ggplot2::scale_x_discrete(position = "top") +
  ggplot2::labs(x = NULL, y = NULL,
                # the number in words (journal style below ten)
                caption = paste0("Dashes: fewer than ",
                                 c("one", "two", "three", "four", "five", "six", "seven", "eight", "nine")[min_obs],
                                 " field sites in the biome.")) +
  ggplot2::theme(legend.position = "bottom", axis.line = ggplot2::element_blank(),
                 axis.ticks = ggplot2::element_blank(), axis.text.x = ggplot2::element_text(face = "bold", size = 7),
                 axis.text.y = ggplot2::element_text(size = 6.2), legend.title = ggplot2::element_text(size = 6),
                 plot.caption = ggplot2::element_text(size = 6, hjust = 0, colour = col_muted_r))
save_figure_pair(p_ed6, "fig07_biome_contrast", fig_ed6_height_mm, width_mm = fig_ed6_width_mm)
write_csv_project(pr %>%
                    dplyr::mutate(biome_row = as.character(biome_row), trait = as.character(trait)) %>%
                    dplyr::select(-txt),
                  file.path(paths$figures, "fig07_biome_contrasts.csv"))

# check ----------------------------------------------------------------------
# expected: 1,843, 202 and 701 sites (the final models); few by the nearest
# ecoregion (coast), none in lakes; in Extended Data Fig. 6 the rooting
# depth ratios 1.09 (tropical moist), 0.67 (tropical dry), 2.70 (flooded
# grasslands), 0.52 (mediterranean), all between ~0.5 and ~2.7, and ~2.08
# billion 250 m cells in biomes 1 to 14

print(tab_smp %>%
        dplyr::group_by(response) %>%
        dplyr::summarise(n = dplyr::n(), nearest = sum(biome_source == "nearest"),
                         lakes = sum(biome_code == 98, na.rm = TRUE), median = stats::median(value),
                         .groups = "drop"))
if (!all(table(tab_smp$target_var)[names(n_expected)] == n_expected)) {
  message("WARNING: counts differ from the final models")
}
print(pr %>%
        dplyr::select(response, biome_code, cells, q50, obs_median, obs_n, ratio, share_aoa) %>%
        dplyr::mutate(dplyr::across(c(q50, obs_median, ratio, share_aoa), ~ round(.x, 3))), n = Inf)
