rm(list = ls()); gc()

# flow of the compilation of the three mapped properties
#
# Records by source, the filters and what each one removed, and the final
# locations, studies and tropical locations, gathered from the tables
# written by the scripts that built the compilation (nothing is rebuilt
# here).
# - root:shoot ratio: rule_counts_candidates.csv (04_root_shoot_ratio.R),
#   the whole flow by source and step
# - D95: the FRED rows audited (d95_rows.csv), the units of the file
#   sources (new_sources_units.csv, kept or not, with the reason) and the
#   units after each rule (rule_counts_chapter.csv); final locations by
#   source
# - maximum rooting depth: the rows behind each FRED and Mailloux location
#   (the FRED filters, total roots, 0 < depth <= 7,000 cm and a coordinate,
#   are applied before and their intermediate counts are not kept), the
#   units of the file sources and the final locations by source
# - tropical: |latitude| <= 23.44
# - last step, the locations in the models: those with a cell of the 250 m
#   land grid (the locations of the hold-out runs, from
#   holdout_location_biomes.csv), with their studies and tropical locations
# - studies: every study with a measurement at the locations (the FRED and
#   Mailloux rows plus the kept units of the independent sources for the
#   rooting depth; the ratio units without the duplicates; the D95 units
#   of rule_counts_chapter.csv); the counts with one study label per
#   location stay in studies_labels and studies_models_labels
#
# usage: source() it, after scripts/03_modeling/05_holdout_metrics.R (it
#   reads the locations of the models)
# cost: seconds
#
# inputs: paths$derived/rule_counts_candidates.csv, inventory_candidates.csv,
#   responses_candidates.csv, responses_candidates_sources.csv,
#   candidate_units.csv (04_root_shoot_ratio.R); rule_counts_chapter.csv,
#   responses_chapter.csv, responses_chapter_sources.csv
#   (03_depth_d95_table.R); new_sources_units.csv and
#   new_sources_papers_units.csv (02_new_sources.R);
#   paths$outputs/audit/rooting_depth_locations.csv and d95_rows.csv,
#   paths$outputs/test4/responses_test.csv and rooting_depth_rows.csv
#   (03_depth_d95_table.R); paths$tables/holdout_location_biomes.csv
#   (scripts/03_modeling/05_holdout_metrics.R)
# outputs (paths$tables/):
#   compilation_flow.csv     property, source, step, records, studies,
#                            locations, note
#   compilation_summary.csv  property, target_var, final locations, studies,
#                            tropical locations, the same in the models,
#                            sources with their locations, and the label
#                            counts of studies
# supports: Supplementary Tables 1 and 2; Methods "Field measurements"
#   (1,852 sites from 664 studies; 202 D95 sites from 133 studies; 705
#   ratio sites from 666 studies; in the models 1,843 (660 studies), 202
#   and 701 (664 studies)); Supplementary Note 1

library(dplyr)
library(tidyr)
library(readr)
library(tibble)
library(readxl)

source(file.path(getOption("root_systems.root", "."), "scripts/00_config.R"))
source(file.path(project_root, "scripts/functions/roots_figure.R"))

# settings ---------------------------------------------------------------------

options(scipen = 999)

f <- c(rc_cand = file.path(paths$derived, "rule_counts_candidates.csv"),
       inv = file.path(paths$derived, "inventory_candidates.csv"),
       resp_cand = file.path(paths$derived, "responses_candidates.csv"),
       rc_chap = file.path(paths$derived, "rule_counts_chapter.csv"),
       resp_chap = file.path(paths$derived, "responses_chapter.csv"),
       src_chap = file.path(paths$derived, "responses_chapter_sources.csv"),
       new_units = file.path(paths$derived, "new_sources_units.csv"),
       rd_audit = file.path(paths$outputs, "audit", "rooting_depth_locations.csv"),
       d95_audit = file.path(paths$outputs, "audit", "d95_rows.csv"),
       test4 = file.path(paths$outputs, "test4", "responses_test.csv"),
       src_cand = file.path(paths$derived, "responses_candidates_sources.csv"),
       loc_models = file.path(paths$tables, "holdout_location_biomes.csv"),
       rd_rows = file.path(paths$outputs, "test4", "rooting_depth_rows.csv"),
       new_units_papers = file.path(paths$derived, "new_sources_papers_units.csv"),
       cand_units = file.path(paths$derived, "candidate_units.csv"))
step_models <- "locations in the models (a cell of the 250 m land grid; read_model_data_final)"
tropic_lat <- 23.44

stop_if_missing(f)
t1 <- Sys.time()

rd <- function(k) read_csv_pt(f[[k]])
flow <- list()
add <- function(property, source, step, records = NA_real_, studies = NA_real_, locations = NA_real_, note = "") {
  flow[[length(flow) + 1]] <<- tibble::tibble(property = property, source = source, step = step,
                                               records = as.numeric(records), studies = as.numeric(studies),
                                               locations = as.numeric(locations), note = note)
}

# root:shoot ratio -------------------------------------------------------------

rc <- rd("rc_cand") %>% dplyr::filter(response == "root_shoot_ratio")
for (i in seq_len(nrow(rc))) {
  add("Root:shoot ratio", rc$source[i], rc$step[i], rc$rows[i], rc$studies[i], rc$locations[i],
      if (grepl("^7", rc$step[i])) "records = units (source, study, location)" else "records = rows")
}

# D95 --------------------------------------------------------------------------

d95a <- rd("d95_audit")
add("D95", "FRED", "rows of FRED with D95 audited (18)", nrow(d95a), dplyr::n_distinct(d95a$ref), dplyr::n_distinct(d95a$loc))
nu <- rd("new_units")
nu_d95 <- nu %>% dplyr::filter(grepl("d95", variable))
for (s in sort(unique(nu_d95$source))) {
  x <- nu_d95 %>% dplyr::filter(source == s)
  add("D95", s, "units of the new source (21, 22)", nrow(x), dplyr::n_distinct(x$ref), dplyr::n_distinct(x$loc))
  k <- x %>% dplyr::filter(kept %in% TRUE)
  add("D95", s, "units kept", nrow(k), dplyr::n_distinct(k$ref), dplyr::n_distinct(k$loc),
      paste(names(table(x$reason[!(x$kept %in% TRUE)])), table(x$reason[!(x$kept %in% TRUE)]), sep = ": ",
            collapse = "; "))
}
rcc <- rd("rc_chap") %>% dplyr::filter(response == "d95")
for (i in seq_len(nrow(rcc))) {
  add("D95", "all", rcc$step[i], rcc$units[i], rcc$studies[i], rcc$locations[i], "records = units (19)")
}

# maximum rooting depth --------------------------------------------------------

rda <- rd("rd_audit")
for (o in sort(unique(rda$origin))) {
  x <- rda %>% dplyr::filter(origin == o)
  add("Maximum rooting depth", o, "rows that passed the filters of the 10 (audit of the 18)", sum(x$n_rows), NA,
      nrow(x), "FRED: total roots, 0 < depth <= 7,000 cm, a coordinate; median of the plants per location")
}
nu_rd <- nu %>% dplyr::filter(variable == "rooting_depth")
for (s in sort(unique(nu_rd$source))) {
  x <- nu_rd %>% dplyr::filter(source == s)
  add("Maximum rooting depth", s, "units of the new source (21, 22)", nrow(x), dplyr::n_distinct(x$ref),
      dplyr::n_distinct(x$loc))
  k <- x %>% dplyr::filter(kept %in% TRUE)
  add("Maximum rooting depth", s, "units kept", nrow(k), dplyr::n_distinct(k$ref), dplyr::n_distinct(k$loc),
      paste(names(table(x$reason[!(x$kept %in% TRUE)])), table(x$reason[!(x$kept %in% TRUE)]), sep = ": ",
            collapse = "; "))
}

# final tables and summary -----------------------------------------------------

chap <- rd("resp_chap")
src <- rd("src_chap") %>% dplyr::mutate(sample_id = as.character(sample_id))
t4 <- rd("test4") %>%
  dplyr::filter(response == "rooting_depth", variant == "fred_mailloux") %>%
  dplyr::distinct(loc, study)
locm <- rd("loc_models") %>% dplyr::mutate(sample_id = as.character(sample_id))
ids_models <- function(resp_col, ids, label) {
  m <- locm$sample_id[locm$target_var == resp_col]
  if (length(m) == 0 || !all(m %in% ids)) stop(label, ": locations of the models missing or not in the table")
  m
}
final_of <- function(resp_col, src_resp, label) {
  ids <- as.character(chap$sample_id[!is.na(chap[[resp_col]])])
  lat <- chap$latitude[!is.na(chap[[resp_col]])]
  s <- src %>% dplyr::filter(response == src_resp, sample_id %in% ids)
  by_src <- s %>% dplyr::count(sources, name = "locations")
  for (i in seq_len(nrow(by_src))) add(label, by_src$sources[i], "final locations by source (19)", NA, NA, by_src$locations[i])
  studies_of <- function(id) {
    st <- s$study[s$sample_id %in% id & !is.na(s$study) & s$study != ""]
    if (label == "Maximum rooting depth") {
      st <- c(st, t4$study[t4$loc %in% id & !is.na(t4$study)])
    }
    dplyr::n_distinct(st)
  }
  m <- ids_models(resp_col, ids, label)
  add(label, "all", step_models, NA, studies_of(m), length(m))
  tibble::tibble(property = label, target_var = resp_col, locations = length(ids), studies = studies_of(ids),
                 tropical_locations = sum(abs(lat) <= tropic_lat),
                 locations_models = length(m), studies_models = studies_of(m),
                 tropical_locations_models = sum(abs(lat[ids %in% m]) <= tropic_lat),
                 sources = paste(by_src$sources, by_src$locations, sep = " ", collapse = "; "))
}
summ <- dplyr::bind_rows(
  final_of("rooting_depth", "rooting_depth", "Maximum rooting depth"),
  final_of("d95_extrapolated", "d95_extrapolated", "D95")
)
# root:shoot ratio: locations and studies of the inventory; in the models,
# the study of each location in responses_candidates_sources.csv and the
# latitude of the hold-out table. Tropical by latitude, as the other two
# (the tropical_locations of the inventory count the WWF biomes "Tropical
# and subtropical ...", which reach about 30 degrees)
inv <- rd("inv") %>% dplyr::filter(response == "root_shoot_ratio")
rc_final <- rc %>% dplyr::filter(grepl("^7", step), source != "all")
sc <- rd("src_cand") %>%
  dplyr::filter(response == "root_shoot_ratio") %>%
  dplyr::mutate(sample_id = as.character(sample_id))
lat_cand <- rd("resp_cand") %>%
  dplyr::filter(!is.na(root_shoot_ratio)) %>%
  dplyr::pull(latitude)
if (nrow(sc) != inv$locations || dplyr::n_distinct(sc$study) != inv$studies || length(lat_cand) != inv$locations) {
  warning("ratio: responses_candidates_sources.csv gives ", nrow(sc), " locations and ", dplyr::n_distinct(sc$study),
          " studies, responses_candidates.csv ", length(lat_cand), " locations, the inventory ", inv$locations,
          " and ", inv$studies)
}
m_rs <- ids_models("root_shoot_ratio", sc$sample_id, "Root:shoot ratio")
lat_rs <- locm$latitude[locm$target_var == "root_shoot_ratio"]
add("Root:shoot ratio", "all", step_models, NA, dplyr::n_distinct(sc$study[sc$sample_id %in% m_rs]), length(m_rs))
summ <- dplyr::bind_rows(summ, tibble::tibble(
  property = "Root:shoot ratio", target_var = "root_shoot_ratio", locations = inv$locations, studies = inv$studies,
  tropical_locations = sum(abs(lat_cand) <= tropic_lat), locations_models = length(m_rs),
  studies_models = dplyr::n_distinct(sc$study[sc$sample_id %in% m_rs]),
  tropical_locations_models = sum(abs(lat_rs) <= tropic_lat),
  sources = paste(rc_final$source, rc_final$locations, sep = " ", collapse = "; ")))

# studies counted on the units: every study with a measurement at the
# locations (the depth rows of FRED and Mailloux plus the kept units of the
# independent sources; the ratio units without the duplicates); the counts
# with one study label per location stay in studies_labels and
# studies_models_labels
summ <- summ %>% dplyr::mutate(studies_labels = studies, studies_models_labels = studies_models)
keep_cols <- function(x) {
  if (!"sensitivity_only" %in% names(x)) x$sensitivity_only <- FALSE
  x %>% dplyr::transmute(variable, kept = as.logical(kept), sensitivity_only = as.logical(sensitivity_only),
                         loc = as.character(loc), study = as.character(ref))
}
units_rd <- dplyr::bind_rows(
  rd("rd_rows") %>% dplyr::transmute(loc = as.character(loc), study = as.character(ref)),
  dplyr::bind_rows(keep_cols(nu), keep_cols(rd("new_units_papers"))) %>%
    dplyr::filter(variable == "rooting_depth", kept %in% TRUE, !(sensitivity_only %in% TRUE)) %>%
    dplyr::select(loc, study)
)
units_rs <- rd("cand_units") %>%
  dplyr::filter(response == "root_shoot_ratio", is.na(duplicate) | duplicate == "") %>%
  dplyr::transmute(loc = as.character(loc), study = as.character(study))
n_studies_units <- function(u, ids) dplyr::n_distinct(u$study[u$loc %in% ids & !is.na(u$study) & u$study != ""])
ids_rd <- as.character(chap$sample_id[!is.na(chap$rooting_depth)])
m_rd <- ids_models("rooting_depth", ids_rd, "Maximum rooting depth")
i_rd <- summ$property == "Maximum rooting depth"
i_rs <- summ$property == "Root:shoot ratio"
summ$studies[i_rd] <- n_studies_units(units_rd, ids_rd)
summ$studies_models[i_rd] <- n_studies_units(units_rd, m_rd)
summ$studies[i_rs] <- n_studies_units(units_rs, sc$sample_id)
summ$studies_models[i_rs] <- n_studies_units(units_rs, m_rs)
if (!all(ids_rd %in% units_rd$loc)) stop("depth locations without rows or units: ", sum(!ids_rd %in% units_rd$loc))
if (!all(sc$sample_id %in% units_rs$loc)) stop("ratio locations without units: ", sum(!sc$sample_id %in% units_rs$loc))

# the studies of the D95 as the rule counts give them (the study of the
# FRED rows is not in responses_chapter_sources.csv); in the models the
# same when every location entered, else unknown here
d95_main <- rcc %>% dplyr::filter(grepl("main", step))
i_d95 <- summ$property == "D95"
summ$studies[i_d95] <- d95_main$studies[1]
summ$studies_models[i_d95] <- if (summ$locations_models[i_d95] == summ$locations[i_d95]) d95_main$studies[1] else NA
flow <- lapply(flow, function(r) {
  if (r$step == step_models) r$studies <- as.numeric(summ$studies_models[summ$property == r$property])
  r
})

flow <- dplyr::bind_rows(flow)
ensure_dir(paths$tables)
readr::write_excel_csv2(flow, file.path(paths$tables, "compilation_flow.csv"), na = "")
readr::write_excel_csv2(summ, file.path(paths$tables, "compilation_summary.csv"), na = "")

# Fan et al. 2017 and FRED -----------------------------------------------------
# the observations of Fan et al. 2017 (the first 2,021 of the Mailloux et al.
# 2025 compilation) are left out of the depth table because FRED gathers
# their studies; here, how many of those with coordinates fall in the
# 0.01- and 0.1-degree cell of a FRED location (rows that passed the
# filters of 03_depth_d95_table.R), and the FRED rows that cite Fan 2017
f_mailloux <- file.path(paths$roots_raw, "mailloux_2025", "S1-RootingDepthDataset.xls")
stop_if_missing(f_mailloux)
fan <- readxl::read_excel(f_mailloux, sheet = 1, col_types = "text") %>%
  dplyr::transmute(obs_id = as.numeric(`Observation Reference Number`),
                   lat = as.numeric(`Latitude (degree)`), lon = as.numeric(`Longitude (degree)`))
fan_all <- sum(fan$obs_id <= 2021, na.rm = TRUE)
fan <- fan %>% dplyr::filter(obs_id <= 2021, !is.na(lat), !is.na(lon))
fred_rows <- rd("rd_rows") %>% dplyr::filter(origin == "FRED")
cell_of <- function(lat, lon, d) paste(round(lat / d), round(lon / d))
fan_fred <- tibble::tibble(
  scale_deg = c(0.01, 0.1),
  fan_observations = fan_all,
  fan_with_coordinates = nrow(fan),
  fan_in_fred_cell = c(sum(cell_of(fan$lat, fan$lon, 0.01) %in% cell_of(fred_rows$lat, fred_rows$lon, 0.01)),
                       sum(cell_of(fan$lat, fan$lon, 0.1) %in% cell_of(fred_rows$lat, fred_rows$lon, 0.1))),
  # n_fred_rows, not fred_rows: inside tibble() a column named like the
  # table would mask it for the next column
  n_fred_rows = nrow(fred_rows),
  fred_rows_citing_fan_2017 = sum(grepl("Fan", fred_rows$ref) & grepl("2017", fred_rows$ref))
) %>%
  dplyr::mutate(share_pct = round(100 * fan_in_fred_cell / fan_with_coordinates, 1))
readr::write_excel_csv2(fan_fred, file.path(paths$tables, "compilation_fan_fred_overlap.csv"), na = "")

# check ------------------------------------------------------------------------
# expected: final locations 1,852 (rooting depth; 664 studies), 202 (D95;
# 133 studies, 53 tropical) and 705 (ratio; 666 studies, 53 tropical by
# latitude); in the models 1,843 (660 studies), 202 (133) and 701 (664);
# the sources of the depth FRED 1,619, Mailloux 191 and the independent
# ones; with one study label per location: 580 and 576 (depth), 518 and 517
# (ratio)

print(flow %>% dplyr::select(property, source, step, records, studies, locations), n = Inf, width = Inf)
print(summ, width = Inf)
message("Fan et al. 2017 in the cell of a FRED location (Methods: 1,677 of 1,896 at 0.01 degree):")
print(as.data.frame(fan_fred))
message("tables: ", paths$tables)
message("elapsed: ", format(Sys.time() - t1))
