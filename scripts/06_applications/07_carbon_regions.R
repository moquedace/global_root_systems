rm(list = ls()); gc()

# where the forest root carbon estimates part: the tropical moist forests by
# continent and the African rainforest zone, a biome table of field ratios,
# the regional and national differences that cancel in the global total,
# and the forest biomass far from the ratio measurements
#
# Part 1, tropics and the field biome table (from the strata sums of
# 04_carbon_sums.R, ESA forest):
# - tropical moist broadleaf forests (WWF biome 1) by continent and AOA, and
#   Africa by IPCC zone (the tropical rainforest zone being the Congo basin
#   and the Guinean forests): AGB, this study (lognormal mean), the expanded
#   IPCC (all strata) and the strict one (on the strata it covers, with this
#   study on the same strata), and the differences; the ratio sites by
#   continent and biome (all, and in ESA tree cells)
# - the carbon with a table by biome of field ratios instead of the map: the
#   ratio of each WWF biome (all ratio sites, and those in ESA tree cells),
#   by median, geometric mean and arithmetic mean (the analogue of the
#   lognormal mean of this study), with the substitution rule of the biome
#   table of the validation (fewer than 5 sites: the biome group, then all);
#   BGB = that ratio x the Spawn AGB of the biome and AOA
#
# Part 2, regional differences that cancel in the global total (rules fixed
# before running):
# - estimates as in 04_carbon_sums.R: this study = the lognormal mean of each
#   cell; IPCC = AGB x R (strict, expanded); Spawn = its BGB; Huang = its
#   own ratio on the Spawn AGB of the cells it covers
# - each comparison on the domain of the other estimate (the rows of
#   stratum x biome x AOA with an R for the IPCC; for Huang, our BGB of a
#   row scaled to the AGB Huang covers in it)
# - groupings: globe, biome, continent x FAO zone, stratum x biome; per
#   region the difference this study minus the other; the sum of the
#   absolute differences minus the absolute global difference is what
#   cancels
# - uncertainty of the IPCC: the Monte Carlo of 04_carbon_sums.R (10,000
#   draws, the same seed, so the global quantiles equal n8_bgb_global.csv);
#   per region its 5-95 % interval; "beyond" = our value outside it; the
#   sum of the absolute differences per draw
# - uncertainty of this study: only by biome, from the interval with the
#   error growing with the distance to the data (06_carbon_interval.R, main
#   fit; sd per biome scaled to the domain of each comparison), drawn
#   independent between biomes and between the two estimates; "beyond, both"
#   = the 5-95 % interval of the difference excludes 0
# - judged with both uncertainties only where the interval of this study has
#   the biome (round 1 of the co-authors, 2026-12-01): the interval has rows
#   for the 14 biomes only, so the regions 98 Lakes, 99 Rock and Ice and
#   "none" (no biome) took an sd of 0 on our side and were judged on the
#   other estimate alone; with AGB below 0.3 Pg C they did not move the
#   shares, but they inflated the counts. beyond_both is NA there, and
#   regions_beyond_both, agb_beyond_both_pct and sum_abs_diff_beyond_both_pgc
#   count the judged biomes only (the denominator of the share is still the
#   AGB of the whole domain). Discarded: giving them the relative sd of the
#   globe (an sd they do not have); dropping them from the regions (their
#   differences still enter the sums of the absolute differences)
# - the same comparisons with the sum of the cell medians, the total of the
#   article since round 1, and with both uncertainties also for the globe:
#   08_carbon_median_total.R (its mean rows reproduce the tables of this
#   script)
# - countries: the print grid of the carbon sums (2,595 x 1,147 pixels,
#   ~14 km, each holding the sums of its 250 m cells), the country of the
#   pixel centre in the Natural Earth countries; a centre in the sea takes
#   the nearest country (border pixels go whole to one country); no
#   uncertainty
# - the estimates on the domain of the strict IPCC
#
# Part 3, forest AGB and root carbon far from the ratio data:
# - the forest pixels of the print grid (n8_interval_sums.parquet: Spawn AGB
#   in the ESA tree classes and the expected BGB of this study), the
#   great-circle distance from the centre of each pixel to the nearest of
#   the ratio sites of the models
# - thresholds 400 and 1,600 km (where the error of the ratio starts to rise
#   and where the map gets worse than the training mean), and the distance
#   classes of the error by distance
# - groups: globe, WWF biome, continent (layer of 02_carbon_layers.R) and
#   Siberia, approximated as Asia north of 50 N and east of 60 E
# - land area: the 10,000 equal-area cells of the distance diagnostic, with
#   their distance to the nearest site of each property
#
# usage: source() it, after 04_carbon_sums.R, 05_carbon_at_sites.R and
#   06_carbon_interval.R, and scripts/03_modeling/06_error_with_distance.R
# cost: a few minutes
#
# inputs:
#   paths$tables/n8_strata_sums.csv, n8_bgb_by_biome.csv, n8_bgb_global.csv
#     (04_carbon_sums.R); n8_ipcc_table44.csv, n8_ipcc_lookup_rows.csv
#     (03_ipcc_lookup.R); n8_bgb_interval_distance.csv (06_carbon_interval.R);
#     ipcc_points.csv (05_carbon_at_sites.R); holdout_location_biomes.csv;
#     distance_diagnostic_points.parquet
#   paths$outputs/performance_models_final/qrf/root_shoot_ratio/performance/
#     pred_obs/pred_obs_full.csv (field ratio of each site)
#   paths$figures/data/n8_print_sums.parquet, n8_interval_sums.parquet
#   paths$outputs/n8_layers/continent_250m.tif
#   file_countries (00_config.R: paths$grid/vector/global_4326.gpkg; Natural
#     Earth countries, fields name and continent)
# outputs (paths$tables; sep ";", decimal ",", UTF-8 BOM; Pg C):
#   n8_tropics_by_continent.csv          biome 1 by continent (and Africa by
#                                        zone) and AOA: area, AGB, BGB of this
#                                        study and the IPCC, differences
#   n8_ratio_locations_by_continent.csv  ratio sites by continent and biome
#   n8_biome_table_ratios.csv            field ratio by biome: n, median,
#                                        geometric and arithmetic mean, level
#   n8_biome_table_bgb.csv               BGB by biome and AOA (and totals) of
#                                        the table versions beside the others
#   carbon_regional_summary.csv          grouping x comparison: regions,
#                                        totals, global and absolute
#                                        differences, Monte Carlo, regions
#                                        beyond the intervals
#   carbon_regional_by_region.csv        every region of every grouping
#   carbon_regional_countries.csv        countries
#   carbon_regional_countries_summary.csv  sums over the countries, pixels
#                                        and AGB placed by the nearest country
#   carbon_strict_domain.csv             the estimates on the domain of the
#                                        strict IPCC
#   agb_far_from_ratio_data.csv          AGB and BGB beyond 400 and 1,600 km
#                                        by globe, continent, Siberia, biome
#   agb_by_distance_class.csv            the same by distance class
#   land_far_from_data.csv               share of the land beyond 400 and
#                                        1,600 km, per property
# supports: Results (African tropical rainforest zone: the expanded IPCC of
#   Fig. 5d, 10.4 Pg C, and 3 of the 701 ratio sites in Africa;
#   nine-tenths of the biomass of the African tropical moist forests inside
#   the AOA; almost three-quarters of the forest AGB beyond 400 km, African
#   forest biomass beyond 2,000 km); Fig. 5d (the expanded IPCC and the
#   ratio sites; this study by the medians from 08_carbon_median_total.R);
#   Fig. 6d; Methods "Forest root carbon" (field biome table; regional
#   differences by biome, continent x FAO zone, stratum x biome and country;
#   the African tropical rainforest zone inside biome 1) and "Error with
#   distance, area of applicability and gaps" (Siberia box; fractions from
#   the 10,000 cells); Supplementary Note 9 (field biome table 55 and 66 Pg
#   C; with the lognormal mean, 14.8 of the 16.3 Pg C of absolute
#   differences by biome cancel and four small biomes are told apart from
#   the expanded IPCC)

library(dplyr)
library(tidyr)
library(readr)
library(tibble)
library(terra)
library(arrow)

source(file.path(getOption("root_systems.root", "."), "scripts/00_config.R"))
source(file.path(project_root, "scripts/functions/roots_figure.R"))
source(file.path(project_root, "scripts/functions/carbon.R"))

options(scipen = 999)

# settings ---------------------------------------------------------------------

f_strata <- file.path(paths$tables, "n8_strata_sums.csv")
f_biome <- file.path(paths$tables, "n8_bgb_by_biome.csv")
f_global <- file.path(paths$tables, "n8_bgb_global.csv")
f_t44 <- file.path(paths$tables, "n8_ipcc_table44.csv")
f_rows <- file.path(paths$tables, "n8_ipcc_lookup_rows.csv")
# the interval of this study (lognormal mean, the estimate of this script)
# with the error growing with the distance to the data; figure 5a and the
# text take the interval of the medians, 08_carbon_median_total.R
f_interval <- file.path(paths$tables, "n8_bgb_interval_distance.csv")
f_pts <- file.path(paths$tables, "ipcc_points.csv")
f_loc <- file.path(paths$tables, "holdout_location_biomes.csv")
f_points <- file.path(paths$tables, "distance_diagnostic_points.parquet")
f_po <- file.path(paths$outputs, "performance_models_final", "qrf", "root_shoot_ratio", "performance",
                  "pred_obs", "pred_obs_full.csv")
f_print <- file.path(paths$figures, "data", "n8_print_sums.parquet")
f_sums <- file.path(paths$figures, "data", "n8_interval_sums.parquet")
f_cont <- file.path(paths$outputs, "n8_layers", "continent_250m.tif")
f_countries <- file_countries
# part 1
min_locations <- 5
# part 2
mask_main <- "esa"
n_sim <- 10000
seed_mc <- 20261118
seed_ours <- 20261123
interval_version <- "main (equal weights)"
# part 3
thr_km <- c(400, 1600)
dist_breaks <- c(0, 50, 100, 200, 400, 800, 1600, Inf)
dist_labels <- c("< 50", "50-100", "100-200", "200-400", "400-800", "800-1600", ">= 1600")
siberia_lat <- 50
siberia_lon <- 60
chunk <- 5000
earth_km <- 6371.0088

stop_if_missing(c(f_strata, f_biome, f_global, f_t44, f_rows, f_interval, f_pts, f_loc, f_points, f_po, f_print,
                  f_sums, f_cont, f_countries))
pg <- function(x) x / 1e9
q <- function(x, p) stats::quantile(x, p, names = FALSE, na.rm = TRUE)

st <- readr::read_csv2(f_strata, col_types = readr::cols(
  .default = "d", mask = "c", gez_name = "c", zone_ipcc = "c", continent = "c", origin_name = "c", leaf_name = "c",
  agb_class = "c", strict_rows = "c", expanded_rows = "c", biome = "c", aoa = "c",
  combo_id = "i", gez = "i", cont = "i", biome_code = "i")) %>%
  dplyr::filter(mask == mask_main) %>%
  dplyr::mutate(huang_on_spawn = ifelse(agbh_huang > 0, agb_huang * bgb_huang / agbh_huang, 0),
                agb_huang_cov = ifelse(agbh_huang > 0, agb_huang, 0))
if (anyNA(st$agb) || anyNA(st$bgb_ours_mean)) stop("strata sums with NA")

# part 1: tropical moist forests by continent and AOA --------------------------

sum_trop <- function(d) {
  d %>%
    dplyr::summarise(area_km2 = sum(area_km2), agb_pgc = pg(sum(agb)), ours_pgc = pg(sum(bgb_ours_mean)),
                     expanded_pgc = pg(sum(agb * expanded_r, na.rm = TRUE)),
                     strict_agb_pgc = pg(sum(agb[!is.na(strict_r)])),
                     strict_pgc = pg(sum(agb * strict_r, na.rm = TRUE)),
                     ours_on_strict_pgc = pg(sum(bgb_ours_mean[!is.na(strict_r)])), .groups = "drop") %>%
    dplyr::mutate(diff_expanded_pgc = ours_pgc - expanded_pgc, diff_strict_pgc = ours_on_strict_pgc - strict_pgc,
                  ratio_ours = ours_pgc / agb_pgc, ratio_expanded = expanded_pgc / agb_pgc,
                  ratio_strict = strict_pgc / strict_agb_pgc)
}
trop <- st %>% dplyr::filter(biome_code == 1)
by_cont <- dplyr::bind_rows(
  trop %>% dplyr::group_by(grouping = "continent", group = continent, aoa) %>% sum_trop(),
  trop %>% dplyr::group_by(grouping = "continent", group = continent) %>% sum_trop() %>% dplyr::mutate(aoa = "all"),
  trop %>% dplyr::filter(continent == "Africa") %>%
    dplyr::group_by(grouping = "Africa by IPCC zone", group = zone_ipcc, aoa) %>% sum_trop(),
  trop %>% dplyr::filter(continent == "Africa") %>%
    dplyr::group_by(grouping = "Africa by IPCC zone", group = zone_ipcc) %>% sum_trop() %>% dplyr::mutate(aoa = "all"),
  trop %>% dplyr::group_by(grouping = "biome", group = "Tropical moist broadleaf", aoa) %>% sum_trop(),
  trop %>% dplyr::group_by(grouping = "biome", group = "Tropical moist broadleaf") %>% sum_trop() %>%
    dplyr::mutate(aoa = "all")
) %>%
  dplyr::group_by(grouping, aoa) %>%
  dplyr::mutate(share_of_diff_expanded_pct = 100 * diff_expanded_pgc /
                  sum(diff_expanded_pgc[grouping != "biome"])) %>%
  dplyr::ungroup() %>%
  dplyr::relocate(grouping, group, aoa)
by_cont$share_of_diff_expanded_pct[by_cont$grouping == "biome"] <- 100
# share of the AOA in the African tropical moist forest (area and AGB)
af_aoa <- trop %>%
  dplyr::filter(continent == "Africa") %>%
  dplyr::summarise(area_inside_pct = 100 * sum(area_km2[aoa == "inside"]) / sum(area_km2),
                   agb_inside_pct = 100 * sum(agb[aoa == "inside"]) / sum(agb))
write_table(by_cont, "n8_tropics_by_continent.csv", digits = 4)

# field sites of the ratio by continent and biome
pts <- read_csv_pt(f_pts)
loc_cont <- dplyr::bind_rows(
  pts %>% dplyr::mutate(set = "all locations"),
  pts %>% dplyr::filter(forest) %>% dplyr::mutate(set = "ESA tree cells")
) %>%
  dplyr::mutate(continent = dplyr::coalesce(continent, "none"),
                biome = ifelse(!is.na(biome_code) & biome_code <= 14, biome_label_short[biome_code], "other or none")) %>%
  dplyr::count(set, continent, biome, name = "locations")
write_table(loc_cont, "n8_ratio_locations_by_continent.csv", digits = 4)

# part 1: the carbon with a table by biome from the field ----------------------

obs <- read_csv_pt(f_po) %>%
  dplyr::distinct(sample_id = as.character(sample_id), obs) %>%
  dplyr::left_join(read_csv_pt(f_loc) %>%
                     dplyr::filter(target_var == "root_shoot_ratio") %>%
                     dplyr::transmute(sample_id = as.character(sample_id), biome_code, biome_group),
                   by = "sample_id") %>%
  dplyr::left_join(pts %>% dplyr::transmute(sample_id = as.character(sample_id), forest), by = "sample_id")
if (anyDuplicated(obs$sample_id) > 0) stop("more than one field value per site")
stat3 <- function(x) c(n = length(x), median = exp(stats::median(x)), geometric = exp(mean(x)), arithmetic = mean(exp(x)))
ratio_table <- dplyr::bind_rows(lapply(c("all locations", "ESA tree cells"), function(s) {
  o <- if (s == "all locations") obs else dplyr::filter(obs, forest %in% TRUE)
  all_s <- stat3(o$obs)
  grp_s <- lapply(split(o$obs, o$biome_group), stat3)
  bio_s <- lapply(split(o$obs, o$biome_code), stat3)
  dplyr::bind_rows(lapply(biome_info$biome_code[biome_info$biome_code <= 14], function(b) {
    g <- biome_info$biome_group[biome_info$biome_code == b]
    sb <- bio_s[[as.character(b)]]
    sg <- grp_s[[g]]
    lev <- if (!is.null(sb) && sb[["n"]] >= min_locations) "biome" else
      if (!is.null(sg) && sg[["n"]] >= min_locations) "group" else "all"
    use <- switch(lev, biome = sb, group = sg, all = all_s)
    tibble::tibble(set = s, biome_code = b, biome = biome_label_short[b], n_biome = if (is.null(sb)) 0 else sb[["n"]],
                   level = lev, n_used = use[["n"]], median = use[["median"]], geometric = use[["geometric"]],
                   arithmetic = use[["arithmetic"]])
  }))
}))
write_table(ratio_table, "n8_biome_table_ratios.csv", digits = 4)

agb_ba <- st %>%
  dplyr::filter(!is.na(biome_code), biome_code <= 14) %>%
  dplyr::group_by(biome_code, aoa) %>%
  dplyr::summarise(agb = sum(agb), ours_mean = sum(bgb_ours_mean), ours_median = sum(bgb_ours_med), .groups = "drop")
bb <- read_csv_pt(f_biome) %>%
  dplyr::filter(!is.na(biome_code), biome_code <= 14) %>%
  dplyr::select(biome_code, aoa, strict, expanded, spawn, huang)
tbl_bgb <- agb_ba %>%
  dplyr::left_join(ratio_table %>%
                     tidyr::pivot_wider(id_cols = biome_code, names_from = set,
                                        values_from = c(median, geometric, arithmetic)), by = "biome_code") %>%
  dplyr::left_join(bb, by = c("biome_code", "aoa")) %>%
  dplyr::mutate(biome = biome_label_short[biome_code], agb_pgc = pg(agb), ours_mean_pgc = pg(ours_mean),
                ours_median_pgc = pg(ours_median),
                dplyr::across(c(dplyr::starts_with("median_"), dplyr::starts_with("geometric_"),
                                dplyr::starts_with("arithmetic_")), ~ pg(.x * agb), .names = "table_{.col}_pgc"),
                strict_pgc = strict, expanded_pgc = expanded, spawn_pgc = spawn, huang_pgc = huang) %>%
  dplyr::select(biome_code, biome, aoa, agb_pgc, ours_mean_pgc, ours_median_pgc, dplyr::starts_with("table_"),
                strict_pgc, expanded_pgc, spawn_pgc, huang_pgc)
names(tbl_bgb) <- gsub(" ", "_", names(tbl_bgb))
num_cols <- names(tbl_bgb)[vapply(tbl_bgb, is.numeric, logical(1)) & !names(tbl_bgb) %in% "biome_code"]
totals <- dplyr::bind_rows(
  tbl_bgb %>% dplyr::group_by(biome_code, biome) %>% dplyr::summarise(dplyr::across(dplyr::all_of(num_cols), sum),
                                                                     .groups = "drop") %>% dplyr::mutate(aoa = "all"),
  tbl_bgb %>% dplyr::group_by(aoa) %>% dplyr::summarise(dplyr::across(dplyr::all_of(num_cols), sum), .groups = "drop") %>%
    dplyr::mutate(biome_code = 0, biome = "All forest"),
  tbl_bgb %>% dplyr::summarise(dplyr::across(dplyr::all_of(num_cols), sum)) %>%
    dplyr::mutate(biome_code = 0, biome = "All forest", aoa = "all")
)
tbl_out <- dplyr::bind_rows(tbl_bgb, totals) %>%
  dplyr::arrange(biome_code, match(aoa, c("all", "inside", "outside", "no prediction")))
write_table(tbl_out, "n8_biome_table_bgb.csv", digits = 4)

# part 2: monte carlo of the IPCC (the code and seed of 04_carbon_sums.R) ------

t44 <- readr::read_csv2(f_t44, col_types = readr::cols(
  .default = "c", row = "i", r = "d", unc = "d", unc_lo = "d", unc_hi = "d"))
rw <- readr::read_csv2(f_rows, col_types = readr::cols(combo_id = "i", version = "c", row = "i", weight = "d"))
set.seed(seed_mc)
t44$grp <- as.integer(factor(paste(round(t44$r, 3), t44$unc, t44$unc_type, t44$unc_lo, t44$unc_hi, t44$refs)))
grp <- t44[!duplicated(t44$grp), ]
grp <- grp[order(grp$grp), ]
cv <- ifelse(grp$unc_type == "default90", 0.9 / 1.96, grp$unc / grp$r)
sdlog <- ifelse(grp$unc_type == "range", (log(grp$unc_hi) - log(grp$unc_lo)) / (2 * 1.96), sqrt(log(1 + cv^2)))
if (anyNA(sdlog)) stop("an estimate of Table 4.4 without uncertainty")
F_draw <- sapply(sdlog, function(s) exp(stats::rnorm(n_sim, -s^2 / 2, s)))
R_draw <- F_draw[, t44$grp, drop = FALSE] * matrix(t44$r, nrow = n_sim, ncol = nrow(t44), byrow = TRUE)
strat_w <- function(version) {
  w <- rw[rw$version == version, ]
  M <- matrix(0, nrow = n8_n_combos, ncol = nrow(t44))
  M[cbind(w$combo_id, match(w$row, t44$row))] <- w$weight
  M
}
M_of <- list(strict = strat_w("strict"), expanded = strat_w("expanded"))

# part 2: comparisons and groupings --------------------------------------------

# per row: the AGB of the domain, this study and the other estimate (Mg C)
comparisons <- list(
  expanded = st %>% dplyr::filter(!is.na(expanded_r)) %>%
    dplyr::mutate(agb_dom = agb, ours = bgb_ours_mean, other = agb * expanded_r),
  strict = st %>% dplyr::filter(!is.na(strict_r)) %>%
    dplyr::mutate(agb_dom = agb, ours = bgb_ours_mean, other = agb * strict_r),
  spawn = st %>% dplyr::mutate(agb_dom = agb, ours = bgb_ours_mean, other = bgb_spawn),
  huang = st %>% dplyr::filter(agb_huang_cov > 0) %>%
    dplyr::mutate(agb_dom = agb_huang_cov, ours = bgb_ours_mean * agb_huang_cov / agb, other = huang_on_spawn)
)
comp_label <- c(expanded = "IPCC Tier 1, expanded", strict = "IPCC Tier 1, strict (its domain)",
                spawn = "Spawn et al. 2020", huang = "Huang et al. 2021 (own ratio on the Spawn AGB)")
groupings <- list(
  global = function(d) rep("globe", nrow(d)),
  biome = function(d) ifelse(is.na(d$biome_code), "none", paste0(d$biome_code, " ", d$biome)),
  continent_zone = function(d) paste0(d$continent, " | ", d$gez_name),
  stratum_biome = function(d) paste0(d$combo_id, " | ", dplyr::coalesce(as.character(d$biome_code), "none"))
)

# sd of this study by biome (interval with the error growing with distance),
# on the full biome; scaled to each domain
iv <- read_csv_pt(f_interval) %>%
  dplyr::filter(version == interval_version, area %in% biome_label_short) %>%
  dplyr::transmute(biome_code = match(area, biome_label_short), total_60 = total_pgc * 1e9, sd_60 = sd_pgc * 1e9)
ours_biome_full <- st %>% dplyr::group_by(biome_code) %>% dplyr::summarise(ours_full = sum(bgb_ours_mean))
chk_60 <- iv %>% dplyr::inner_join(ours_biome_full, by = "biome_code")

by_region <- list()
summary_rows <- list()
for (cn in names(comparisons)) {
  dc <- comparisons[[cn]]
  is_ipcc <- cn %in% names(M_of)
  for (gn in names(groupings)) {
    dc$region <- groupings[[gn]](dc)
    reg <- dc %>%
      dplyr::group_by(region) %>%
      dplyr::summarise(agb_dom = sum(agb_dom), ours = sum(ours), other = sum(other),
                       biome_code = dplyr::first(biome_code), .groups = "drop") %>%
      dplyr::mutate(diff = ours - other)
    K <- nrow(reg)
    # the IPCC per region and draw
    diff_draw <- NULL
    if (is_ipcc) {
      A <- matrix(0, nrow = n8_n_combos, ncol = K)
      a <- dc %>% dplyr::group_by(combo_id, region) %>% dplyr::summarise(agb = sum(agb), .groups = "drop")
      A[cbind(a$combo_id, match(a$region, reg$region))] <- a$agb
      ipcc_draw <- R_draw %*% (t(M_of[[cn]]) %*% A)
      reg$other_mc_mean <- colMeans(ipcc_draw)
      reg$other_p05 <- apply(ipcc_draw, 2, q, 0.05)
      reg$other_p95 <- apply(ipcc_draw, 2, q, 0.95)
      reg$beyond_ipcc <- reg$ours < reg$other_p05 | reg$ours > reg$other_p95
      diff_draw <- -sweep(ipcc_draw, 2, reg$ours, "-")
      rm(ipcc_draw)
    }
    # this study and the other with their uncertainty, by biome only
    comb_draw <- NULL
    if (gn == "biome") {
      # judged only where the interval has the biome (header)
      sd_known <- reg$biome_code %in% stats::na.omit(iv$biome_code)
      reg <- reg %>%
        dplyr::left_join(iv, by = "biome_code") %>%
        dplyr::left_join(ours_biome_full, by = "biome_code") %>%
        dplyr::mutate(ours_sd = dplyr::coalesce(sd_60 * ours / ours_full, 0)) %>%
        dplyr::select(-total_60, -sd_60, -ours_full)
      set.seed(seed_ours)
      ours_sim <- matrix(stats::rnorm(n_sim * K, rep(reg$ours, each = n_sim), rep(reg$ours_sd, each = n_sim)),
                         nrow = n_sim)
      comb_draw <- if (is_ipcc) ours_sim - (matrix(rep(reg$ours, each = n_sim), nrow = n_sim) - diff_draw) else
        sweep(ours_sim, 2, reg$other, "-")
      reg$diff_comb_p05 <- apply(comb_draw, 2, q, 0.05)
      reg$diff_comb_p95 <- apply(comb_draw, 2, q, 0.95)
      reg$beyond_both <- ifelse(sd_known, reg$diff_comb_p05 > 0 | reg$diff_comb_p95 < 0, NA)
      rm(ours_sim)
    }
    by_region[[length(by_region) + 1]] <- reg %>%
      dplyr::mutate(comparison = cn, grouping = gn, .before = 1)
    s <- tibble::tibble(
      comparison = cn, comparison_label = unname(comp_label[cn]), grouping = gn, regions = K,
      agb_dom_pgc = pg(sum(reg$agb_dom)), agb_dom_share_pct = 100 * sum(reg$agb_dom) / sum(st$agb),
      ours_pgc = pg(sum(reg$ours)), other_pgc = pg(sum(reg$other)), diff_pgc = pg(sum(reg$diff)),
      sum_abs_diff_pgc = pg(sum(abs(reg$diff))), cancelled_pgc = pg(sum(abs(reg$diff)) - abs(sum(reg$diff))),
      sum_abs_share_of_ours_pct = 100 * sum(abs(reg$diff)) / sum(reg$ours),
      positive_pgc = pg(sum(reg$diff[reg$diff > 0])), negative_pgc = pg(sum(reg$diff[reg$diff < 0])))
    if (is_ipcc) {
      sa <- rowSums(abs(diff_draw))
      gd <- rowSums(diff_draw)
      s <- s %>% dplyr::mutate(
        mc_diff_p05_pgc = pg(q(gd, 0.05)), mc_diff_p95_pgc = pg(q(gd, 0.95)),
        mc_sum_abs_mean_pgc = pg(mean(sa)), mc_sum_abs_p05_pgc = pg(q(sa, 0.05)), mc_sum_abs_p95_pgc = pg(q(sa, 0.95)),
        regions_beyond_ipcc = sum(reg$beyond_ipcc),
        agb_beyond_ipcc_pct = 100 * sum(reg$agb_dom[reg$beyond_ipcc]) / sum(reg$agb_dom),
        sum_abs_diff_beyond_ipcc_pgc = pg(sum(abs(reg$diff[reg$beyond_ipcc]))))
    }
    if (!is.null(comb_draw)) {
      sc <- rowSums(abs(comb_draw))
      s <- s %>% dplyr::mutate(
        both_sum_abs_p05_pgc = pg(q(sc, 0.05)), both_sum_abs_p95_pgc = pg(q(sc, 0.95)),
        regions_beyond_both = sum(reg$beyond_both, na.rm = TRUE),
        agb_beyond_both_pct = 100 * sum(reg$agb_dom[which(reg$beyond_both)]) / sum(reg$agb_dom),
        sum_abs_diff_beyond_both_pgc = pg(sum(abs(reg$diff[which(reg$beyond_both)]))))
    }
    summary_rows[[length(summary_rows) + 1]] <- s
    rm(diff_draw, comb_draw)
    gc(verbose = FALSE)
  }
}
summ <- dplyr::bind_rows(summary_rows)
write_table(summ, "carbon_regional_summary.csv", na = "", digits = 4)
regions_out <- dplyr::bind_rows(by_region) %>%
  dplyr::filter(grouping != "global") %>%
  dplyr::mutate(dplyr::across(c(agb_dom, ours, other, diff, dplyr::any_of(c("other_mc_mean", "other_p05", "other_p95",
                                                                             "ours_sd", "diff_comb_p05",
                                                                             "diff_comb_p95"))), pg)) %>%
  dplyr::rename_with(~ paste0(.x, "_pgc"), dplyr::any_of(c("agb_dom", "ours", "other", "diff", "other_mc_mean",
                                                          "other_p05", "other_p95", "ours_sd", "diff_comb_p05",
                                                          "diff_comb_p95"))) %>%
  dplyr::select(-biome_code)
write_table(regions_out, "carbon_regional_by_region.csv", na = "", digits = 4)

# part 2: the domain of the strict IPCC ----------------------------------------

dom <- st %>% dplyr::filter(!is.na(strict_r))
a2 <- tibble::tibble(
  estimate = c("forest AGB of the domain", "share of the forest AGB (%)", "this study (mean)", "IPCC strict",
               "IPCC expanded", "Spawn et al. 2020", "Huang et al. 2021 (own ratio, on the cells it covers)",
               "this study on the same cells as Huang"),
  value = c(pg(sum(dom$agb)), 100 * sum(dom$agb) / sum(st$agb), pg(sum(dom$bgb_ours_mean)),
            pg(sum(dom$agb * dom$strict_r)), pg(sum(dom$agb * dom$expanded_r, na.rm = TRUE)), pg(sum(dom$bgb_spawn)),
            pg(sum(dom$huang_on_spawn)), pg(sum(dom$bgb_ours_mean * dom$agb_huang_cov / dom$agb))))
write_table(a2, "carbon_strict_domain.csv", na = "", digits = 4)

# part 2: countries (print grid of the carbon sums) ----------------------------

pgd <- arrow::read_parquet(f_print, col_select = c("x", "y", "agb", "bgb_ours_mean", "agb_strict", "bgb_strict",
                                                   "agb_exp", "bgb_exp", "bgb_spawn", "agb_huang", "bgb_huang",
                                                   "agbh_huang")) %>%
  dplyr::filter(agb > 0)
ctry <- terra::makeValid(terra::vect(f_countries))
pv <- terra::project(terra::vect(as.data.frame(pgd[, c("x", "y")]), geom = c("x", "y"), crs = grid$crs),
                     "EPSG:4326")
ex <- terra::extract(ctry[, c("name", "continent")], pv)
id_col <- names(ex)[1]
ex <- ex[!duplicated(ex[[id_col]]), ]
ex <- ex[order(ex[[id_col]]), ]
if (nrow(ex) != nrow(pgd)) stop("country extraction: one row per pixel expected")
pgd$country <- ex$name
pgd$continent_ne <- ex$continent
pgd$by_nearest <- is.na(pgd$country)
if (any(pgd$by_nearest)) {
  k <- which(pgd$by_nearest)
  nr <- terra::nearest(pv[k], ctry)
  pgd$country[k] <- ctry$name[nr$to_id]
  pgd$continent_ne[k] <- ctry$continent[nr$to_id]
}
ctab <- pgd %>%
  dplyr::mutate(huang_own = ifelse(agbh_huang > 0, agb_huang * bgb_huang / agbh_huang, 0),
                agb_huang_cov = ifelse(agbh_huang > 0, agb_huang, 0),
                ratio_ours = bgb_ours_mean / agb) %>%
  dplyr::group_by(country, continent_ne) %>%
  # ours_on_strict before agb_strict: inside summarise a new column is seen
  # by the next arguments, so agb_strict first would make ours_on_strict use
  # the country total
  dplyr::summarise(pixels = dplyr::n(), pixels_by_nearest = sum(by_nearest),
                   ours = sum(bgb_ours_mean),
                   ours_on_expanded = sum(ratio_ours * agb_exp), expanded = sum(bgb_exp),
                   ours_on_strict = sum(ratio_ours * agb_strict), agb_strict = sum(agb_strict),
                   strict = sum(bgb_strict), spawn = sum(bgb_spawn),
                   ours_on_huang = sum(ratio_ours * agb_huang_cov), huang = sum(huang_own), agb = sum(agb),
                   .groups = "drop") %>%
  dplyr::relocate(agb, .after = pixels_by_nearest) %>%
  dplyr::mutate(diff_expanded = ours_on_expanded - expanded, diff_strict = ours_on_strict - strict,
                diff_spawn = ours - spawn, diff_huang = ours_on_huang - huang,
                strict_share_pct = 100 * agb_strict / agb) %>%
  dplyr::arrange(dplyr::desc(abs(diff_expanded)))
pgc_cols <- c("agb", "ours", "ours_on_expanded", "expanded", "agb_strict", "ours_on_strict", "strict", "spawn",
              "ours_on_huang", "huang", "diff_expanded", "diff_strict", "diff_spawn", "diff_huang")
ctab <- ctab %>%
  dplyr::mutate(dplyr::across(dplyr::all_of(pgc_cols), pg)) %>%
  dplyr::rename_with(~ paste0(.x, "_pgc"), dplyr::all_of(pgc_cols))
write_table(ctab, "carbon_regional_countries.csv", na = "", digits = 4)
csum <- tibble::tibble(
  comparison = c("expanded", "strict", "spawn", "huang"),
  countries = nrow(ctab),
  diff_pgc = c(sum(ctab$diff_expanded_pgc), sum(ctab$diff_strict_pgc), sum(ctab$diff_spawn_pgc),
               sum(ctab$diff_huang_pgc)),
  sum_abs_diff_pgc = c(sum(abs(ctab$diff_expanded_pgc)), sum(abs(ctab$diff_strict_pgc)),
                       sum(abs(ctab$diff_spawn_pgc)), sum(abs(ctab$diff_huang_pgc))),
  # pixels whose centre falls in no country and take the nearest one, and
  # their share of the forest AGB (Supplementary Note 9)
  pixels = nrow(pgd),
  pixels_by_nearest = sum(pgd$by_nearest),
  pixels_by_nearest_pct = 100 * sum(pgd$by_nearest) / nrow(pgd),
  agb_by_nearest_pct = 100 * sum(pgd$agb[pgd$by_nearest]) / sum(pgd$agb))
write_table(csum, "carbon_regional_countries_summary.csv", na = "", digits = 4)

# part 3: forest pixels with their distance, continent and region --------------

hav_mat <- function(lat1, lon1, lat2, lon2) {
  r <- pi / 180
  dlat <- outer(lat1 * r, lat2 * r, "-")
  dlon <- outer(lon1 * r, lon2 * r, "-")
  a <- sin(dlat / 2)^2 + outer(cos(lat1 * r), cos(lat2 * r)) * sin(dlon / 2)^2
  2 * earth_km * asin(pmin(sqrt(a), 1))
}
w_median <- function(x, w) {
  o <- order(x)
  x <- x[o]
  cw <- cumsum(w[o]) / sum(w)
  x[which(cw >= 0.5)[1]]
}
d <- arrow::read_parquet(f_sums, col_select = c("pid", "x", "y", "biome_code", "agb", "w0"))
px <- d %>% dplyr::distinct(pid, x, y)
ll <- terra::crds(terra::project(terra::vect(cbind(px$x, px$y), crs = grid$crs), "EPSG:4326"))
px$lon <- ll[, 1]
px$lat <- ll[, 2]
rs <- read_csv_pt(f_loc) %>% dplyr::filter(target_var == "root_shoot_ratio")
px$dist_km <- NA_real_
for (ch in split(seq_len(nrow(px)), ceiling(seq_len(nrow(px)) / chunk))) {
  px$dist_km[ch] <- apply(hav_mat(px$lat[ch], px$lon[ch], rs$latitude, rs$longitude), 1, min)
}
r_cont <- terra::rast(f_cont)
cont <- terra::extract(r_cont, terra::project(terra::vect(cbind(px$x, px$y), crs = grid$crs), terra::crs(r_cont)),
                       ID = FALSE)[[1]]
px$continent <- n8_cont_names[ifelse(is.na(cont), 0, cont) + 1]
px$siberia <- px$continent == "Asia" & px$lat >= siberia_lat & px$lon >= siberia_lon
d <- d %>% dplyr::left_join(px %>% dplyr::select(pid, dist_km, continent, siberia), by = "pid")

# part 3: AGB and BGB far from the ratio data ----------------------------------

far_of <- function(x) {
  x %>%
    dplyr::summarise(agb_pgc = sum(agb) / 1e9, bgb_pgc = sum(w0) / 1e9,
                     agb_gt400_pgc = sum(agb[dist_km > thr_km[1]]) / 1e9,
                     agb_gt1600_pgc = sum(agb[dist_km > thr_km[2]]) / 1e9,
                     bgb_gt400_pgc = sum(w0[dist_km > thr_km[1]]) / 1e9,
                     bgb_gt1600_pgc = sum(w0[dist_km > thr_km[2]]) / 1e9,
                     median_dist_km_agb = w_median(dist_km, agb), .groups = "drop") %>%
    dplyr::mutate(agb_gt400_pct = 100 * agb_gt400_pgc / agb_pgc, agb_gt1600_pct = 100 * agb_gt1600_pgc / agb_pgc,
                  bgb_gt400_pct = 100 * bgb_gt400_pgc / bgb_pgc, bgb_gt1600_pct = 100 * bgb_gt1600_pgc / bgb_pgc)
}
far <- dplyr::bind_rows(
  far_of(d) %>% dplyr::mutate(group_type = "globe", group = "globe"),
  far_of(d %>% dplyr::filter(biome_code %in% seq_along(biome_label_short)) %>%
           dplyr::group_by(group = biome_label_short[biome_code])) %>% dplyr::mutate(group_type = "biome"),
  far_of(d %>% dplyr::group_by(group = continent)) %>% dplyr::mutate(group_type = "continent"),
  far_of(d %>% dplyr::filter(siberia)) %>%
    dplyr::mutate(group_type = "region", group = "Siberia (Asia >= 50 N, >= 60 E, approx.)")
) %>%
  dplyr::select(group_type, group, agb_pgc, bgb_pgc, agb_gt400_pgc, agb_gt400_pct, agb_gt1600_pgc, agb_gt1600_pct,
                bgb_gt400_pgc, bgb_gt400_pct, bgb_gt1600_pgc, bgb_gt1600_pct, median_dist_km_agb) %>%
  dplyr::arrange(match(group_type, c("globe", "continent", "region", "biome")), dplyr::desc(agb_pgc))
write_table(far, "agb_far_from_ratio_data.csv", digits = 4)
by_class_of <- function(x, type, grp) {
  x %>%
    dplyr::mutate(distance_class = factor(as.character(cut(dist_km, dist_breaks, labels = dist_labels,
                                                           right = FALSE)), levels = dist_labels)) %>%
    dplyr::group_by(distance_class, .drop = FALSE) %>%
    dplyr::summarise(agb_pgc = sum(agb) / 1e9, bgb_pgc = sum(w0) / 1e9, .groups = "drop") %>%
    dplyr::mutate(group_type = type, group = grp, agb_pct = 100 * agb_pgc / sum(agb_pgc),
                  bgb_pct = 100 * bgb_pgc / sum(bgb_pgc), .before = 1)
}
by_class <- dplyr::bind_rows(
  by_class_of(d, "globe", "globe"),
  dplyr::bind_rows(lapply(setdiff(n8_cont_names, "none"), function(cn) {
    by_class_of(d %>% dplyr::filter(continent == cn), "continent", cn)
  })),
  by_class_of(d %>% dplyr::filter(siberia), "region", "Siberia (Asia >= 50 N, >= 60 E, approx.)")
)
write_table(by_class, "agb_by_distance_class.csv", digits = 4)

# part 3: land area far from the data of each property -------------------------

land <- arrow::read_parquet(f_points) %>%
  dplyr::filter(what == "prediction-to-sample") %>%
  dplyr::group_by(target_var) %>%
  dplyr::summarise(cells = dplyr::n(), land_gt400_pct = 100 * mean(dist_km > thr_km[1]),
                   land_gt1600_pct = 100 * mean(dist_km > thr_km[2]), median_dist_km = stats::median(dist_km),
                   .groups = "drop") %>%
  dplyr::mutate(response = resp_info$abbrev[match(target_var, resp_info$target_var)], .before = 1) %>%
  dplyr::arrange(match(target_var, resp_info$target_var))
write_table(land, "land_far_from_data.csv", digits = 4)

# check ------------------------------------------------------------------------
# expected, part 1: biome 1 totals equal to the carbon sums (this study 29.3
# Pg C, expanded 34.3, strict 31.9 on 93 % of the AGB); the all-forest total
# of this study 69.5 Pg C and of the expanded IPCC 70.9; 2 of the 72
# tropical moist forest sites in Africa. Part 2: the global Monte Carlo of
# the IPCC equal to n8_bgb_global.csv (same draws); the global totals 69.5
# this study, 70.9 expanded, 56.0 strict on 81.3 % of the AGB, 75.0 Spawn,
# 58.0 Huang on 97.7 %; against the expanded IPCC -1.5 and 16.3, 23.3, 24.5
# Pg C; 4 biomes told apart with both uncertainties against the expanded
# IPCC (98, 99 and none not judged); on the strict domain 56.2, 56.0,
# 56.0. Part 3: AGB 232.6 and BGB
# 69.5 Pg C for the globe; the land of the ratio beyond 400 km near 73 %;
# most of the AGB of Africa and Siberia far from the ratio data

message("tropical moist broadleaf forests (ESA), by continent (aoa all), Pg C:")
print(by_cont %>% dplyr::filter(grouping != "Africa by IPCC zone", aoa == "all") %>%
        dplyr::select(group, area_km2, agb_pgc, ours_pgc, expanded_pgc, diff_expanded_pgc, share_of_diff_expanded_pct,
                      strict_agb_pgc, strict_pgc, ours_on_strict_pgc, diff_strict_pgc),
      n = Inf, width = Inf)
print(by_cont %>% dplyr::filter(grouping == "Africa by IPCC zone", aoa == "all") %>%
        dplyr::select(group, area_km2, agb_pgc, ours_pgc, expanded_pgc, diff_expanded_pgc, ratio_ours, ratio_expanded),
      n = Inf, width = Inf)
message("African tropical moist forest inside the AOA of the ratio: ", round(af_aoa$area_inside_pct, 1),
        " % of the area, ", round(af_aoa$agb_inside_pct, 1), " % of the AGB")
print(loc_cont %>% dplyr::filter(continent == "Africa"), n = Inf)
print(ratio_table %>% dplyr::filter(set == "all locations") %>%
        dplyr::select(biome, n_biome, level, n_used, median, geometric, arithmetic), n = Inf, width = Inf)
print(tbl_out %>% dplyr::filter(aoa == "all") %>%
        dplyr::select(biome, agb_pgc, ours_mean_pgc, ours_median_pgc, table_arithmetic_all_locations_pgc,
                      table_arithmetic_ESA_tree_cells_pgc, table_median_all_locations_pgc, expanded_pgc, strict_pgc,
                      spawn_pgc, huang_pgc),
      n = Inf, width = Inf)
message("this study by biome: the interval table against the strata sums (largest relative difference, ",
        "expected ~0): ", signif(max(abs(chk_60$total_60 / chk_60$ours_full - 1)), 3))
glob <- read_csv_pt(f_global) %>%
  dplyr::filter(mask == mask_main, version == "JRC origin", estimate %in% c("IPCC strict", "IPCC expanded")) %>%
  dplyr::transmute(comparison = ifelse(estimate == "IPCC strict", "strict", "expanded"), bgb_pgc, mc_p05_pgc,
                   mc_p95_pgc)
gl <- dplyr::bind_rows(by_region) %>%
  dplyr::filter(grouping == "global", comparison %in% c("strict", "expanded")) %>%
  dplyr::transmute(comparison, other_pgc = pg(other), p05_here = pg(other_p05), p95_here = pg(other_p95)) %>%
  dplyr::inner_join(glob, by = "comparison")
print(as.data.frame(gl), row.names = FALSE)
print(as.data.frame(summ %>% dplyr::select(comparison, grouping, regions, agb_dom_share_pct, ours_pgc, other_pgc,
                                           diff_pgc, sum_abs_diff_pgc, cancelled_pgc, sum_abs_share_of_ours_pct)),
      row.names = FALSE)
print(as.data.frame(summ %>% dplyr::filter(grouping == "biome") %>%
                      dplyr::select(comparison, both_sum_abs_p05_pgc, both_sum_abs_p95_pgc, regions_beyond_both,
                                    agb_beyond_both_pct, sum_abs_diff_beyond_both_pgc)), row.names = FALSE)
print(as.data.frame(a2), row.names = FALSE)
message("countries: ", nrow(ctab), "; pixels placed by the nearest country: ", sum(pgd$by_nearest), " (",
        round(100 * sum(pgd$agb[pgd$by_nearest]) / sum(pgd$agb), 2), " % of the AGB)")
print(as.data.frame(csum), row.names = FALSE)
print(as.data.frame(ctab %>% dplyr::slice_head(n = 15) %>%
                      dplyr::select(country, agb_pgc, ours_on_expanded_pgc, expanded_pgc, diff_expanded_pgc,
                                    diff_spawn_pgc, diff_huang_pgc)), row.names = FALSE)
message(nrow(px), " forest pixels; AGB ", round(sum(d$agb) / 1e9, 2), " Pg C, BGB ", round(sum(d$w0) / 1e9, 2),
        " Pg C; pixels without continent: ", sum(px$continent == "none"))
print(far %>% dplyr::select(group_type, group, agb_pgc, agb_gt400_pct, agb_gt1600_pct, bgb_pgc, bgb_gt400_pct,
                            bgb_gt1600_pct, median_dist_km_agb), n = Inf, width = Inf)
print(land, width = Inf)
