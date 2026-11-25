rm(list = ls()); gc()

# chapter table of maximum rooting depth and D95
#
# One row per location (sample_id = coordinate rounded to 4 decimals) with
# the two properties on the modelling scale (natural log), from FRED 4.0,
# Mailloux et al. 2025 and the independent sources of 02_new_sources.R.
# - base filters of FRED: in situ, a coordinate, no duplicate flag (F00010),
#   no treated plot (treatment type F01159 empty or a control, ambient,
#   natural, gradient or seasonal level)
# - maximum rooting depth: FRED F00954 of total roots (F00055 "TR..."),
#   0 < depth <= 7,000 cm, and the observations of Mailloux et al. 2025
#   from number 2,022 on (1 to 2,021 are those of Fan et al. 2017, already
#   in FRED through GRooT and RSIP), depth in m to cm, text such as ">5"
#   keeps the first number, dropped when within 0.01 degree of a FRED
#   location; value of a location = median of its plants. Quality of each
#   row (for the checks): "confirmed" (FRED sampled beyond the deepest root,
#   F00962; Mailloux at a known barrier, depth within 25 % of the water
#   table, hardpan or bedrock), "indirect" (tracers, isotopes), "observed"
#   (the rest). The independent sources enter only at locations still
#   without a value (median of their plants)
# - D95: the EXTRAPOLATED D95 of FRED (F00960, to the total root amount of
#   the fitted curve) and of the fitted profiles of the independent
#   sources. A unit (FRED row or profile) enters when its profile was dug
#   to 100 cm or more (the truncation check, scripts/09_checks: from there
#   the extrapolated D95 moves -7 % at the median when the pit goes on to
#   150 cm) or, below that, when it is documented as complete: FRED F00962
#   "sampled beyond the maximum rooting depth" = yes, Schenk and Jackson
#   Sampmax = yes, or a fitted profile whose deepest increment has no roots.
#   Stopping at rock or permafrost alone does not count. Value of a
#   location = mean of its units; sampling_depth_d95_cm = mean dug depth
#   (not a covariate)
# - modelling scale: log (log1p would be used if a value were <= 0)
# - study of a D95 location: the most frequent reference of its units
#   (responses_chapter_sources.csv); counts of units, studies, locations
#   and biomes after each D95 rule (rule_counts_chapter.csv)
#
# usage: source() it, after 02_new_sources.R
# cost: a few minutes (reading FRED)
#
# inputs: paths$roots_raw/fred4/FRED4_Entire_Database_2026.csv;
#   paths$roots_raw/mailloux_2025/S1-RootingDepthDataset.xls (by hand);
#   paths$derived/new_sources_units.csv and new_sources_papers_units.csv
#   (02_new_sources.R); paths$raw/wwf_terrestrial_ecoregions/wwf_terr_ecos.shp
#   (biomes, functions/biome.R)
# outputs:
#   paths$derived/responses_chapter.csv          sample_id, latitude,
#     longitude, rooting_depth, d95_extrapolated (log scale),
#     sampling_depth_d95_cm
#   paths$derived/response_scales_chapter.csv    response, scale, n
#   paths$derived/responses_chapter_sources.csv  sample_id, response,
#     sources, new_only (only independent sources), study, n_studies
#   paths$derived/d95_exempted_units.csv         D95 units kept only as
#     complete profiles dug < 100 cm
#   paths$derived/rule_counts_chapter.csv        D95 units, studies,
#     locations, biomes and tropical locations after each rule
#   paths$outputs/test4/rooting_depth_rows.csv   rooting-depth rows of FRED
#     and Mailloux (loc, lat, lon, value in cm, ref, origin, quality,
#     method, obs_id)
#   paths$outputs/test4/responses_test.csv       the same per location
#     (response rooting_depth, variant fred_mailloux: median, rows, study =
#     most frequent reference, origin)
#   paths$outputs/audit/rooting_depth_locations.csv  rows per location,
#     median and deepest record, share confirmed and indirect, origin, biome
#   paths$outputs/audit/d95_rows.csv             FRED rows with a D95 or D50
#     after the base filters (interpolated and extrapolated, profile depth,
#     F00962, biome)
# supports: Methods "Field measurements" (FRED and Mailloux rules, 0.01
#   degree, median of the plants; extrapolated D95, the 100 cm rule and the
#   complete profiles; 1,852 sites from FRED 1,619, Mailloux 191 and 42
#   other; 202 D95 sites from 133 studies); Supplementary Notes 1 and 2;
#   Supplementary Tables 1 and 2 (with 05_compilation_flow.R)

library(dplyr)
library(tidyr)
library(readr)
library(readxl)
library(tibble)
library(sf)

source(file.path(getOption("root_systems.root", "."), "scripts/00_config.R"))

# settings ---------------------------------------------------------------------

options(scipen = 999)

file_fred <- file.path(paths$roots_raw, "fred4", "FRED4_Entire_Database_2026.csv")
file_mailloux <- file.path(paths$roots_raw, "mailloux_2025", "S1-RootingDepthDataset.xls")
files_new_units <- file.path(paths$derived, c("new_sources_units.csv", "new_sources_papers_units.csv"))
file_wwf <- file.path(paths$raw, "wwf_terrestrial_ecoregions", "wwf_terr_ecos.shp")
dir_test4 <- file.path(paths$outputs, "test4")
dir_audit <- file.path(paths$outputs, "audit")

treat_keep <- "control|ambient|none|unmanipulated|natural|no treatment|gradient|seasonal"
rooting_depth_cap <- 7000      # cm
tropic_lat <- 23.44
mailloux_new_from <- 2022      # observations 1 to 2,021 are Fan et al. 2017
dedupe_deg <- 0.01             # Mailloux rows near a FRED location are dropped
limit_tolerance <- 0.25        # "limited": depth within 25 % of a known barrier
indirect_pattern <- "isotop|tracer|label|deuter|18o|2h|15n|chemical|uptake"
bottom_share <- 0.9            # interpolated D95 within this share of the profile depth = "at the bottom"
d95_min_dug_cm <- 100          # minimum dug depth of a D95 profile (truncation check)

stop_if_missing(c(file_fred, file_mailloux, files_new_units, file_wwf))
t1 <- Sys.time()

# helpers ----------------------------------------------------------------------

num <- function(x) suppressWarnings(as.numeric(x))
mode1 <- function(x) {
  x <- x[!is.na(x) & x != ""]
  if (length(x) == 0) NA_character_ else names(sort(table(x), decreasing = TRUE))[1]
}
mean_or_na <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0) NA_real_ else mean(x)
}
# WWF biome of a set of locations (biome_of: loc, lon, lat -> loc,
# biome_code, biome, forest_biome); it reads file_wwf of the settings
source(file.path(project_root, "scripts/functions/biome.R"))

# FRED 4.0 ---------------------------------------------------------------------

fred_cols <- c("F00001", "F00004", "F00010", "F00027", "F00055", "F00064", "F00067", "F00068", "F00069",
               "F00071", "F00954", "F00957", "F00958", "F00959", "F00960", "F00961", "F00962", "F01146",
               "F01149", "F01156", "F01159", "F01160", "F01161", "F01165", "F01185", "F01186", "F01187",
               "F01188", "F01287")
fr <- readr::read_csv(file_fred, col_types = readr::cols(.default = "c"), col_select = dplyr::all_of(fred_cols),
                      progress = FALSE)
# the first rows of the CSV repeat names, long names and units: data rows
# have a FRED version number in F00001
fr <- fr[grepl("^[0-9]", fr$F00001), ]

# maximum rooting depth: FRED -------------------------------------------------

d10 <- tibble::tibble(
  ref = fr$F00004, lat = num(fr$F01185), lon = num(fr$F01186),
  src = !is.na(num(fr$F01187)) & !is.na(num(fr$F01188)),
  insitu = tolower(fr$F01156) %in% "in situ", multi = tolower(fr$F00027) %in% "multiple species",
  part = fr$F00055, sampled_max = tolower(fr$F00962), method = tolower(fr$F00071), trt = fr$F01159,
  dup = fr$F00010, value = num(fr$F00954)
) %>%
  dplyr::mutate(loc = paste(round(lat, 4), round(lon, 4)),
                ok = insitu & !is.na(lat) & !is.na(lon) & (is.na(dup) | dup == "") &
                  (is.na(trt) | grepl(treat_keep, tolower(trt))))
rd <- d10 %>%
  dplyr::filter(ok, !is.na(value), grepl("^TR", part)) %>%
  dplyr::transmute(loc, lat, lon, value, ref, multi, src, sampled_max, origin = "FRED", method) %>%
  dplyr::filter(value > 0, value <= rooting_depth_cap) %>%
  dplyr::mutate(quality = dplyr::case_when(grepl(indirect_pattern, method) ~ "indirect",
                                           sampled_max %in% "yes" ~ "confirmed",
                                           TRUE ~ "observed"),
                obs_id = NA_real_)

# maximum rooting depth: Mailloux et al. 2025 ---------------------------------
# reliability (README of the dataset: most depths are the depth of the
# excavation): "indirect" (tracers, isotopes), "limited" (depth within
# limit_tolerance of the water table, hardpan or bedrock depth: the barrier
# is known), "observed" (the rest, mostly lower bounds)

first_num <- function(x) num(sub("^[^0-9.]*([0-9]+[.]?[0-9]*).*$", "\\1", x))
near <- function(a, b) !is.na(a) & !is.na(b) & abs(a - b) <= limit_tolerance * pmax(a, b)
mx <- readxl::read_excel(file_mailloux, sheet = 1, col_types = "text")
ml <- mx %>%
  dplyr::transmute(obs_id = num(`Observation Reference Number`), ref = Reference,
                   lat = num(`Latitude (degree)`), lon = num(`Longitude (degree)`),
                   dm = first_num(`Max Rooting Depth (m)`), method = tolower(Method),
                   wt = first_num(`Mean WT Depth (m)`), hp = first_num(`Hardpan Depth (m)`),
                   br = first_num(`Bedrock Depth (m)`)) %>%
  dplyr::mutate(reliability = dplyr::case_when(
    grepl(indirect_pattern, method) ~ "indirect",
    near(dm, wt) | near(dm, hp) | near(dm, br) ~ "limited",
    TRUE ~ "observed"))
fred_cells <- unique(paste(round(rd$lat / dedupe_deg), round(rd$lon / dedupe_deg)))
ml_new <- ml %>%
  dplyr::filter(obs_id >= mailloux_new_from, !is.na(lat), !is.na(lon), abs(lat) <= 90, abs(lon) <= 180,
                !is.na(dm), dm > 0, 100 * dm <= rooting_depth_cap) %>%
  dplyr::mutate(dup_fred = paste(round(lat / dedupe_deg), round(lon / dedupe_deg)) %in% fred_cells)
message("Mailloux rows: ", nrow(mx), " | new with coordinate and depth: ", nrow(ml_new),
        " | near a FRED location (dropped): ", sum(ml_new$dup_fred))
ml_rows <- ml_new %>%
  dplyr::filter(!dup_fred) %>%
  dplyr::transmute(loc = paste(round(lat, 4), round(lon, 4)), lat, lon, value = 100 * dm, ref,
                   multi = FALSE, src = FALSE, sampled_max = ifelse(reliability == "limited", "yes", NA),
                   origin = "Mailloux", method,
                   quality = ifelse(reliability == "limited", "confirmed", reliability), obs_id)
rd_all <- dplyr::bind_rows(rd, ml_rows)

# location table of FRED and Mailloux: median of the plants, study = most
# frequent reference, origin (the layout of the screening tables, variant
# fred_mailloux, read by the checks and by the site table)
loc_rd <- rd_all %>%
  dplyr::group_by(loc) %>%
  dplyr::summarise(lat = mean(lat), lon = mean(lon), value = stats::median(value), n_obs = dplyr::n(),
                   n_refs = dplyr::n_distinct(ref), study = mode1(ref), share_multi = mean(multi),
                   share_srccoord = mean(src), origin = paste(sort(unique(origin)), collapse = "+"),
                   .groups = "drop") %>%
  dplyr::mutate(response = "rooting_depth", variant = "fred_mailloux", unit = "cm", tropics = abs(lat) <= tropic_lat) %>%
  dplyr::relocate(response, variant, unit, loc, lat, lon, value)

ensure_dir(dir_test4)
readr::write_excel_csv2(rd_all %>% dplyr::select(loc, lat, lon, value, ref, origin, quality, method, obs_id),
                        file.path(dir_test4, "rooting_depth_rows.csv"), na = "")
readr::write_excel_csv2(loc_rd, file.path(dir_test4, "responses_test.csv"), na = "")

# rooting depth on the modelling scale
scale_rd <- if (any(loc_rd$value <= 0)) "log1p" else "log"
tri <- loc_rd %>%
  dplyr::transmute(sample_id = loc, latitude = lat, longitude = lon,
                   rooting_depth = if (scale_rd == "log1p") log1p(value) else log(value))
scales_tri <- tibble::tibble(response = "rooting_depth", scale = scale_rd, n = nrow(tri))

# audit tables: D95 rows and rooting-depth locations --------------------------

d18 <- tibble::tibble(
  ref = fr$F00004, lat = num(fr$F01185), lon = num(fr$F01186),
  insitu = tolower(fr$F01156) %in% "in situ", multi = tolower(fr$F00027) %in% "multiple species",
  species = fr$F01287, part = fr$F00055, vital = fr$F00064,
  depth_sampled = num(fr$F00067), top = num(fr$F00068), bottom = num(fr$F00069),
  method = fr$F00071, year = dplyr::coalesce(fr$F01146, fr$F01149),
  trt = fr$F01159, dup = fr$F00010, trt_group = fr$F01160, trt_extent = fr$F01161, stand_age = num(fr$F01165),
  rd_max = num(fr$F00954), d50_int = num(fr$F00957), d95_int = num(fr$F00958),
  d50_ext = num(fr$F00959), d95_ext = num(fr$F00960), rd_notes = fr$F00961, sampled_max = fr$F00962
) %>%
  dplyr::mutate(geo = !is.na(lat) & !is.na(lon) & abs(lat) <= 90 & abs(lon) <= 180,
                loc = paste(round(lat, 4), round(lon, 4)),
                treated = !is.na(trt) & !grepl(treat_keep, tolower(trt)),
                is_dup = !is.na(dup) & dup != "")
base <- d18$insitu & d18$geo & !d18$is_dup & !d18$treated
rm(fr)

# D95 in m, sampling depth in cm
d95 <- d18[base & (!is.na(d18$d95_int) | !is.na(d18$d95_ext) | !is.na(d18$d50_int) | !is.na(d18$d50_ext)), ] %>%
  dplyr::mutate(depth_profile = dplyr::coalesce(depth_sampled, bottom),
                d95_over_depth = 100 * d95_int / depth_profile,
                at_bottom = !is.na(d95_over_depth) & d95_over_depth >= bottom_share,
                ext_over_int = d95_ext / d95_int)
d95 <- d95 %>% dplyr::left_join(biome_of(d95), by = "loc")

rd_loc <- rd_all %>%
  dplyr::group_by(loc) %>%
  dplyr::summarise(lat = mean(lat), lon = mean(lon), n_rows = dplyr::n(), n_refs = dplyr::n_distinct(ref),
                   median_cm = stats::median(value), max_cm = max(value),
                   share_confirmed = mean(quality == "confirmed"), share_indirect = mean(quality == "indirect"),
                   origin = mode1(origin), .groups = "drop")
rd_loc <- rd_loc %>% dplyr::left_join(biome_of(rd_loc), by = "loc")

ensure_dir(dir_audit)
readr::write_excel_csv2(d95 %>% dplyr::select(ref, loc, lat, lon, biome, forest_biome, species, multi, part, vital,
                                              depth_sampled, top, bottom, depth_profile, rd_max, d50_int, d95_int,
                                              d50_ext, d95_ext, d95_over_depth, at_bottom, ext_over_int,
                                              sampled_max, rd_notes, method, year, trt, trt_group, trt_extent,
                                              stand_age),
                        file.path(dir_audit, "d95_rows.csv"), na = "")
readr::write_excel_csv2(rd_loc, file.path(dir_audit, "rooting_depth_locations.csv"), na = "")

# units of the independent sources (02_new_sources.R) -------------------------

read_units <- function(f) {
  x <- readr::read_csv2(f, show_col_types = FALSE, guess_max = 100000,
                        locale = readr::locale(decimal_mark = ",", encoding = "UTF-8"))
  if (!"complete" %in% names(x)) x$complete <- NA
  x %>%
    dplyr::transmute(variable, source, ref, unit_id = as.character(unit_id), loc, lat, lon, value,
                     depth_cm = as.numeric(depth_cm), complete = as.logical(complete), kept = as.logical(kept))
}
new_units <- dplyr::bind_rows(lapply(files_new_units, read_units)) %>%
  dplyr::filter(kept, !is.na(loc), !is.na(value))
message("units of the independent sources (kept):")
print(as.data.frame(new_units %>% dplyr::count(variable, source)), right = FALSE)

# D95: minimum dug depth and complete profiles --------------------------------

d95r <- d95 %>% dplyr::filter(!is.na(d95_ext), d95_ext > 0)
d95_u <- dplyr::bind_rows(
  d95r %>%
    dplyr::transmute(loc, lat, lon, value = d95_ext, depth = depth_profile, src = "FRED", study = ref,
                     complete_reason = dplyr::if_else(sampled_max %in% "yes",
                                                      "FRED F00962: sampled beyond the maximum rooting depth",
                                                      NA_character_)),
  new_units %>%
    dplyr::filter(variable == "d95_extrapolated") %>%
    dplyr::transmute(loc, lat, lon, value, depth = depth_cm, src = source, study = ref,
                     complete_reason = dplyr::case_when(
                       !dplyr::coalesce(complete, FALSE) ~ NA_character_,
                       source == "schenk_jackson_root_data" ~ "Schenk and Jackson Sampmax: sampled to the maximum depth",
                       TRUE ~ "deepest increment without roots"))
) %>%
  dplyr::mutate(keep_strict = !is.na(depth) & depth >= d95_min_dug_cm,
                exempt = !keep_strict & !is.na(complete_reason),
                keep_main = keep_strict | exempt)
# n_studies is counted after study has been replaced by its mode, so it is
# 1 for every location (no model or table of the article reads it)
d95_loc <- function(x) {
  x %>%
    dplyr::group_by(loc) %>%
    dplyr::summarise(lat = mean(lat), lon = mean(lon), value = mean(value), depth = mean_or_na(depth),
                     study = mode1(study), n_studies = dplyr::n_distinct(study), .groups = "drop")
}
d95_main <- d95_loc(d95_u %>% dplyr::filter(keep_main))
d95_exempted <- d95_u %>%
  dplyr::filter(exempt) %>%
  dplyr::select(src, study, loc, lat, lon, depth_cm = depth, d95_m = value, complete_reason)

# chapter table ----------------------------------------------------------------

new_long <- d95_main %>% dplyr::transmute(loc, lat, lon, response = "d95_extrapolated", value)
scales_new <- new_long %>%
  dplyr::group_by(response) %>%
  dplyr::summarise(scale = if (any(value <= 0)) "log1p" else "log", n = dplyr::n(), .groups = "drop")
# one coordinate per location
coords_new <- new_long %>%
  dplyr::group_by(sample_id = loc) %>%
  dplyr::summarise(latitude = mean(lat), longitude = mean(lon), .groups = "drop")
new_wide <- new_long %>%
  dplyr::left_join(scales_new %>% dplyr::select(response, scale), by = "response") %>%
  dplyr::mutate(value = dplyr::case_when(scale == "log1p" ~ log1p(value), scale == "log" ~ log(value),
                                         TRUE ~ value)) %>%
  dplyr::select(sample_id = loc, response, value) %>%
  tidyr::pivot_wider(names_from = response, values_from = value) %>%
  dplyr::left_join(coords_new, by = "sample_id")
depth_d95 <- d95_main %>%
  dplyr::filter(!is.na(depth)) %>%
  dplyr::transmute(sample_id = loc, sampling_depth_d95_cm = depth)

# rooting depth of the independent sources: median of the plants of a
# location, only where FRED and Mailloux give no value
rd_new <- new_units %>%
  dplyr::filter(variable == "rooting_depth") %>%
  dplyr::group_by(sample_id = loc) %>%
  dplyr::summarise(latitude_rd = mean(lat), longitude_rd = mean(lon), value = stats::median(value),
                   src = paste(sort(unique(source)), collapse = "; "), .groups = "drop") %>%
  dplyr::mutate(rooting_depth_rd = if (identical(scale_rd, "log1p")) log1p(value) else log(value))

# the coordinate of a location present in both comes from the rooting depth
responses_chapter <- c("rooting_depth", scales_new$response)
chapter <- tri %>%
  dplyr::full_join(new_wide, by = "sample_id", suffix = c("", "_new")) %>%
  dplyr::mutate(latitude = dplyr::coalesce(latitude, latitude_new),
                longitude = dplyr::coalesce(longitude, longitude_new)) %>%
  dplyr::select(-latitude_new, -longitude_new) %>%
  dplyr::full_join(rd_new %>% dplyr::select(sample_id, latitude_rd, longitude_rd, rooting_depth_rd), by = "sample_id") %>%
  dplyr::mutate(rd_from_new = is.na(rooting_depth) & !is.na(rooting_depth_rd),
                rooting_depth = dplyr::coalesce(rooting_depth, rooting_depth_rd),
                latitude = dplyr::coalesce(latitude, latitude_rd),
                longitude = dplyr::coalesce(longitude, longitude_rd))
message("rooting depth of the independent sources: ", sum(chapter$rd_from_new), " new locations; ",
        sum(!is.na(chapter$rooting_depth_rd) & !chapter$rd_from_new), " at locations that keep the FRED or Mailloux value")
chapter <- chapter %>%
  dplyr::select(-latitude_rd, -longitude_rd, -rooting_depth_rd, -rd_from_new) %>%
  dplyr::filter(dplyr::if_any(dplyr::all_of(responses_chapter), ~ !is.na(.x))) %>%
  dplyr::left_join(depth_d95, by = "sample_id")
if (anyDuplicated(chapter$sample_id)) stop("duplicated locations in the chapter table")
scales <- dplyr::bind_rows(scales_tri, scales_new)

# sources and study of each location and response -----------------------------

rd_used_new <- rd_new %>% dplyr::filter(!sample_id %in% tri$sample_id)
# origin of the FRED and Mailloux rooting depth, one per location
origin_rd <- loc_rd %>%
  dplyr::distinct(sample_id = loc, origin) %>%
  dplyr::transmute(sample_id, src = dplyr::if_else(origin == "Mailloux", "mailloux_2025", "FRED"))
if (anyDuplicated(origin_rd$sample_id)) stop("more than one origin for a rooting depth location")
base_sources <- c("FRED", "mailloux_2025")
# study: the most frequent reference of the units of the location; none for
# the rooting depth here (its study is in paths$outputs/test4)
study_tbl <- d95_main %>% dplyr::transmute(sample_id = loc, response = "d95_extrapolated", study, n_studies)
sources_tbl <- dplyr::bind_rows(
  tri %>%
    dplyr::select(sample_id) %>%
    dplyr::left_join(origin_rd, by = "sample_id") %>%
    dplyr::transmute(sample_id, response = "rooting_depth", src = dplyr::coalesce(src, "FRED")),
  rd_used_new %>% dplyr::transmute(sample_id, response = "rooting_depth", src),
  d95_u %>% dplyr::filter(keep_main) %>% dplyr::transmute(sample_id = loc, response = "d95_extrapolated", src)
) %>%
  dplyr::filter(sample_id %in% chapter$sample_id) %>%
  dplyr::group_by(sample_id, response) %>%
  dplyr::summarise(sources = paste(sort(unique(unlist(strsplit(src, "; ")))), collapse = "; "),
                   new_only = !any(src %in% base_sources), .groups = "drop") %>%
  dplyr::left_join(study_tbl, by = c("sample_id", "response"))

# D95 counts after each rule ---------------------------------------------------

biomes <- biome_of(d95_u %>% dplyr::select(loc, lat, lon) %>% dplyr::distinct(loc, .keep_all = TRUE))
count_step <- function(x, response, step) {
  x %>%
    dplyr::left_join(biomes %>% dplyr::select(loc, biome), by = "loc") %>%
    dplyr::summarise(response = response, step = step, units = dplyr::n(), studies = dplyr::n_distinct(study),
                     locations = dplyr::n_distinct(loc), biomes = dplyr::n_distinct(biome[!is.na(biome)]),
                     tropical_locations = dplyr::n_distinct(loc[grepl("^Tropical", biome)]))
}
rule_counts <- dplyr::bind_rows(
  count_step(d95_u, "d95", "0 units (rules of 2026-11-07)"),
  count_step(d95_u %>% dplyr::filter(keep_strict), "d95", "1 dug >= 100 cm (strict, sensitivity)"),
  count_step(d95_u %>% dplyr::filter(keep_main), "d95", "2 dug >= 100 cm or complete (main)")
)

# write ------------------------------------------------------------------------

readr::write_excel_csv2(chapter, file.path(paths$derived, "responses_chapter.csv"), na = "")
readr::write_excel_csv2(scales, file.path(paths$derived, "response_scales_chapter.csv"))
readr::write_excel_csv2(sources_tbl, file.path(paths$derived, "responses_chapter_sources.csv"), na = "")
readr::write_excel_csv2(d95_exempted, file.path(paths$derived, "d95_exempted_units.csv"), na = "")
readr::write_excel_csv2(rule_counts, file.path(paths$derived, "rule_counts_chapter.csv"), na = "")

# check ------------------------------------------------------------------------
# expected (article): rooting depth 1,852 locations (FRED 1,619, Mailloux
# 191, independent sources 42); D95 202 locations; D95 units 697 (232
# studies, 354 locations) before the rule, 332 (122, 189) dug >= 100 cm and
# 355 (133, 202) with the complete profiles

n_tab <- chapter %>%
  tidyr::pivot_longer(dplyr::all_of(responses_chapter), names_to = "response", values_to = "value") %>%
  dplyr::filter(!is.na(value)) %>%
  dplyr::count(response, name = "locations") %>%
  dplyr::left_join(scales %>% dplyr::select(response, scale), by = "response") %>%
  dplyr::left_join(sources_tbl %>%
                     dplyr::group_by(response) %>%
                     dplyr::summarise(only_new_sources = sum(new_only), .groups = "drop"),
                   by = "response")
print(as.data.frame(n_tab))
message("rooting-depth locations by source:")
print(as.data.frame(sources_tbl %>% dplyr::filter(response == "rooting_depth") %>% dplyr::count(sources)),
      right = FALSE)
message("D95 counts after each rule (units = rows or profiles):")
print(as.data.frame(rule_counts), right = FALSE)
message("D95 units kept only as complete profiles dug < ", d95_min_dug_cm, " cm: ", nrow(d95_exempted),
        " in ", dplyr::n_distinct(d95_exempted$loc), " locations")
print(table(d95_exempted$complete_reason))
message("D95 locations with sampling depth: ",
        sum(!is.na(chapter$d95_extrapolated) & !is.na(chapter$sampling_depth_d95_cm)), " of ",
        sum(!is.na(chapter$d95_extrapolated)))
message("outputs: ", paths$derived, ", ", dir_test4, ", ", dir_audit)
message("elapsed: ", format(Sys.time() - t1))
