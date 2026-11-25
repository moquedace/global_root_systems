rm(list = ls()); gc()

# Field-site table of the Zenodo record of the maps: one row per site of the
# three models, with its coordinates, the observed value, the source
# compilation, the study, the terms of use and the DOI of the source data
# set.
#
# The Data availability puts the site table in the same Zenodo record as
# the maps (01_distribution_copy.R). Licences of the sources:
# - the table under CC BY 4.0 except where a row says otherwise: column
#   terms with the terms of the source of each row and column source_doi
#   with the data set (functions/site_terms.R, the same terms as the source
#   data of the figures, 07_figures_tables/12_source_data.R)
# - the rows of CForBioData (Luo et al. 2014; 273 ratio sites) in a separate
#   file, under the terms of its authors (non-commercial scientific use,
#   with citation)
# - Anaktuvuk River fire site (Arctic LTER, knb-lter-arc.10202; one D95
#   site): coordinates and reference, the value blank with a note (its data
#   policy forbids redistribution); the model keeps the site
# Choices:
# - the sites of the models (1,843 + 202 + 701), values in the unit of the
#   maps (m, m, ratio) from fig01_locations_biomes.csv, coordinates from
#   holdout_location_biomes.csv (four decimals, WGS84)
# - property named as the map files (max_rooting_depth, d95,
#   root_shoot_ratio), so the table and the maps join by name
# - study: the study of origin as kept by the source tables (D95 and the
#   ratio) and, for the maximum rooting depth, the study of each FRED and
#   Mailloux site of the compilation (variant fred_mailloux of
#   responses_test.csv, the same link that counts the studies of the text);
#   NA where the sources keep none (the new sources of the depth, whose
#   reference is the source itself)
# - rooting_depth_status: whether the excavation reached the end of the
#   roots (complete, partly complete or lower bound; the lower bounds of the
#   Notes for users of the Zenodo README); NA for D95 and the ratio
# - value with six significant digits (the records have at most four)
# - CSV with comma separator and decimal point, UTF-8 without BOM, NA as an
#   empty field: a public file read the same way by R, Python and
#   spreadsheets in English (the tables of the project keep ";" and ",")
#
# usage: source() after 06_applications/01_water_balance.R and
#   07_figures_tables/07_ed3_ed4_ed6_sites_biomes.R; runs in seconds
# inputs: paths$figures/fig01_locations_biomes.csv
#   (07_figures_tables/07_ed3_ed4_ed6_sites_biomes.R); paths$tables/
#   holdout_location_biomes.csv (03_modeling/05_holdout_metrics.R) and
#   stocker_depth_points.csv (06_applications/01_water_balance.R);
#   paths$outputs/test4/responses_test.csv (02_responses/
#   03_depth_d95_table.R); the source tables of the sites
#   (functions/site_terms.R)
# outputs (paths$distribution):
#   zenodo/roots_field_sites.csv              CC BY 4.0 (terms per row)
#   zenodo/roots_field_sites_cforbiodata.csv  the CForBioData rows
#   distribution_sites_checks.csv             the checks, TRUE or FALSE
#   distribution_sites_summary.csv            rows by property and terms
#   distribution_sites_md5.csv                md5 of the two files
# supports: Data availability (field-site table of the Zenodo record; the
#   value of the Anaktuvuk River fire site left blank)

library(dplyr)
library(tibble)
library(readr)

source(file.path(getOption("root_systems.root", "."), "scripts/00_config.R"))
source(file.path(project_root, "scripts/functions/roots_figure.R"))
source(file.path(project_root, "scripts/functions/site_terms.R"))

options(scipen = 999)

# settings -------------------------------------------------------------------

dir_dist <- paths$distribution
dir_zenodo <- file.path(dir_dist, "zenodo")
f_values <- file.path(paths$figures, "fig01_locations_biomes.csv")
f_loc <- file.path(paths$tables, "holdout_location_biomes.csv")
f_depth_points <- file.path(paths$tables, "stocker_depth_points.csv")
f_depth_study <- file.path(paths$outputs, "test4", "responses_test.csv")
f_main <- file.path(dir_zenodo, "roots_field_sites.csv")
f_cfor <- file.path(dir_zenodo, "roots_field_sites_cforbiodata.csv")
key_cfor <- "luo_2014_cforbiodata"
prop_tbl <- tibble::tribble(
  ~target_var, ~property, ~unit,
  "rooting_depth", "max_rooting_depth", "m",
  "d95_extrapolated", "d95", "m",
  "root_shoot_ratio", "root_shoot_ratio", "dimensionless"
)
# counts of the text: sites of the models, CForBioData rows, blank values
# (Anaktuvuk) and depth sites where the excavation did not reach the end of
# the roots (Zenodo README, Notes for users: 710 = lower bound 673 + partly
# complete 37; the other statuses: complete 1,008, indirect record 83, no
# flag (new sources) 42)
expected <- c(max_rooting_depth = 1843, d95 = 202, root_shoot_ratio = 701, cforbiodata = 273, blank = 1,
              censored = 710)
status_censored <- c("lower bound (censored)", "partly complete (censored)")
# coordinates against the sample_id: within one unit of the fourth decimal
# (the sample_id and the coordinate of one Mailloux site were rounded from
# different digits upstream, 0.0001 degree apart, about 11 m)
tol_coord <- 1e-4 + 1e-9
note_blank <- "value not redistributed (Arctic LTER data policy); available from the source"

stop_if_missing(c(f_values, f_loc, f_depth_points, f_depth_study, f_site_src))
ensure_dir(dir_zenodo)

write_public <- function(x, f) {
  readr::write_csv(x, f, na = "")
  message(basename(f), " (", nrow(x), " rows)")
  invisible(f)
}

# rows ------------------------------------------------------------------------

terms <- read_site_terms(prop_tbl$target_var)
loc_xy <- read_csv_pt(f_loc) %>%
  dplyr::transmute(target_var, sample_id = as.character(sample_id), latitude, longitude)
# the study of each depth site of FRED and Mailloux (one per site; the check
# below stops if that changes)
depth_study <- read_csv_pt(f_depth_study) %>%
  dplyr::filter(response == "rooting_depth", variant == "fred_mailloux") %>%
  dplyr::transmute(sample_id = as.character(loc), study_depth = as.character(study)) %>%
  dplyr::filter(!is.na(study_depth), study_depth != "") %>%
  dplyr::distinct()
if (any(duplicated(depth_study$sample_id))) stop("depth sites with more than one study in responses_test.csv")
depth_status <- read_csv_pt(f_depth_points) %>%
  dplyr::transmute(sample_id = as.character(sample_id), target_var = "rooting_depth", rooting_depth_status = pit,
                   obs_med_m)

sites <- read_csv_pt(f_values) %>%
  dplyr::transmute(target_var, sample_id = as.character(sample_id), value) %>%
  dplyr::inner_join(prop_tbl, by = "target_var") %>%
  dplyr::left_join(loc_xy, by = c("target_var", "sample_id")) %>%
  dplyr::left_join(terms, by = c("target_var", "sample_id")) %>%
  dplyr::left_join(depth_study, by = "sample_id") %>%
  dplyr::left_join(depth_status, by = c("target_var", "sample_id")) %>%
  dplyr::mutate(
    study = dplyr::if_else(target_var == "rooting_depth", dplyr::coalesce(study, study_depth), study),
    value_kept = value,
    value = dplyr::if_else(redistribute, signif(value, 6), NA_real_),
    note = dplyr::if_else(redistribute, NA_character_, note_blank),
    cforbiodata = grepl(key_cfor, source, fixed = TRUE)
  )

# checks ----------------------------------------------------------------------

# the coordinates against the sample_id ("lat lon", the coordinates of the
# compilation): within the rounding to four decimals
id_xy <- do.call(rbind, lapply(strsplit(sites$sample_id, " ", fixed = TRUE), as.numeric))
n_by <- table(factor(sites$property, levels = prop_tbl$property))
depth_rows <- sites$target_var == "rooting_depth"
checks <- tibble::tribble(
  ~check, ~value, ~ok,
  "rows max_rooting_depth", n_by[["max_rooting_depth"]],
  n_by[["max_rooting_depth"]] == expected[["max_rooting_depth"]],
  "rows d95", n_by[["d95"]], n_by[["d95"]] == expected[["d95"]],
  "rows root_shoot_ratio", n_by[["root_shoot_ratio"]], n_by[["root_shoot_ratio"]] == expected[["root_shoot_ratio"]],
  "rows cforbiodata", sum(sites$cforbiodata), sum(sites$cforbiodata) == expected[["cforbiodata"]],
  "cforbiodata only in the ratio", sum(sites$cforbiodata & sites$target_var != "root_shoot_ratio"),
  !any(sites$cforbiodata & sites$target_var != "root_shoot_ratio"),
  "duplicated property and sample_id", sum(duplicated(sites[, c("property", "sample_id")])),
  !any(duplicated(sites[, c("property", "sample_id")])),
  "rows without terms", sum(is.na(sites$terms)), !anyNA(sites$terms),
  "rows without coordinates", sum(is.na(sites$latitude) | is.na(sites$longitude)),
  !anyNA(sites$latitude) && !anyNA(sites$longitude),
  "max |coordinate - sample_id|", max(abs(c(sites$latitude - id_xy[, 1], sites$longitude - id_xy[, 2]))),
  max(abs(c(sites$latitude - id_xy[, 1], sites$longitude - id_xy[, 2]))) <= tol_coord,
  "blank values", sum(is.na(sites$value)), sum(is.na(sites$value)) == expected[["blank"]],
  "blank only where not redistributed", sum(is.na(sites$value) != !sites$redistribute),
  all(is.na(sites$value) == !sites$redistribute),
  "values <= 0", sum(sites$value <= 0, na.rm = TRUE), !any(sites$value <= 0, na.rm = TRUE),
  "max relative change by the 6 digits", max(abs(sites$value / sites$value_kept - 1), na.rm = TRUE),
  max(abs(sites$value / sites$value_kept - 1), na.rm = TRUE) < 1e-5,
  "depth value against the water balance table (max |diff| m)",
  max(abs(sites$value_kept - sites$obs_med_m)[depth_rows]),
  isTRUE(max(abs(sites$value_kept - sites$obs_med_m)[depth_rows]) < 1e-4),
  "depth rows without status", sum(is.na(sites$rooting_depth_status[depth_rows])),
  !anyNA(sites$rooting_depth_status[depth_rows]),
  "depth censored (lower bound or partly complete)", sum(sites$rooting_depth_status %in% status_censored),
  sum(sites$rooting_depth_status %in% status_censored) == expected[["censored"]],
  "rows with study, depth", sum(!is.na(sites$study[depth_rows])), TRUE,
  "rows with study, d95", sum(!is.na(sites$study[sites$property == "d95"])), TRUE,
  "rows with study, ratio", sum(!is.na(sites$study[sites$property == "root_shoot_ratio"])), TRUE
)
write_csv_project(checks, file.path(dir_dist, "distribution_sites_checks.csv"), na = "")

# files -----------------------------------------------------------------------

out <- sites %>%
  dplyr::mutate(property = factor(property, levels = prop_tbl$property)) %>%
  dplyr::arrange(property, dplyr::desc(latitude), longitude) %>%
  dplyr::mutate(property = as.character(property)) %>%
  dplyr::select(property, sample_id, latitude, longitude, value, unit, rooting_depth_status, source, study, terms,
                source_doi, note, cforbiodata)
write_public(out %>% dplyr::filter(!cforbiodata) %>% dplyr::select(-cforbiodata), f_main)
write_public(out %>% dplyr::filter(cforbiodata) %>% dplyr::select(-cforbiodata), f_cfor)

summary_tbl <- out %>%
  dplyr::mutate(file = ifelse(cforbiodata, basename(f_cfor), basename(f_main))) %>%
  dplyr::count(file, property, terms, name = "rows")
write_csv_project(summary_tbl, file.path(dir_dist, "distribution_sites_summary.csv"), na = "")
# md5 of the two files, for the upload to Zenodo
md5_tbl <- tibble::tibble(file = basename(c(f_main, f_cfor)), bytes = file.size(c(f_main, f_cfor)),
                          md5 = unname(tools::md5sum(c(f_main, f_cfor))))
write_csv_project(md5_tbl, file.path(dir_dist, "distribution_sites_md5.csv"), na = "")

# check ----------------------------------------------------------------------
# expected: 1,843 + 202 + 701 rows (2,473 in roots_field_sites.csv, 273 in
# roots_field_sites_cforbiodata.csv); one blank value (Anaktuvuk, D95); 710
# depth sites censored (673 lower bound + 37 partly complete); coordinates
# within 0.0001 degree of the sample_id; study filled for 1,801 depth sites
# and all of D95 and the ratio

print(as.data.frame(checks))
print(as.data.frame(md5_tbl))
message("site table ok: ", all(checks$ok))
