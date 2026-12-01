rm(list = ls()); gc()

# flow of the compilation of the three mapped properties
#
# Records by source, the filters and what each one removed, and the final
# locations, studies and tropical locations, gathered from the tables
# written by the scripts that built the compilation (nothing is rebuilt
# here).
# - root:shoot ratio: rule_counts_candidates.csv (04_root_shoot_ratio.R),
#   the whole flow by source and step; the list of sources of the summary
#   leaves out a source with 0 locations (iversen_2015: the units of it that
#   passed the rules are all FRED units of the same study within 0.01
#   degree, and FRED comes first in the priority of the duplicates); its row
#   with 0 stays in the flow, at the step of the duplicates, where it is
#   explained
# - D95: the FRED rows audited (d95_rows.csv), the D95 units of both files
#   of the file sources (new_sources_units.csv and
#   new_sources_papers_units.csv, kept or not, with the reason), so that
#   every D95 source of Table S1 has its rows in Table S2, and the units
#   after each rule (rule_counts_chapter.csv); final locations by source.
#   The note of "units kept" says how many of the kept units pass the main
#   rule of the chapter table (03_depth_d95_table.R: dug >= 100 cm or
#   documented complete) and how many locations of the source are in that
#   table: a source can keep units at the fit step and have none in the
#   final list (units dug 20 to 34 cm, none complete)
# - maximum rooting depth: the rows behind each FRED and Mailloux location
#   (the FRED filters, total roots, 0 < depth <= 7,000 cm and a coordinate,
#   are applied before and their intermediate counts are not kept), with
#   the studies of those rows (test4/rooting_depth_rows.csv), the units of
#   the file sources and the final locations by source; the studies of the
#   final locations of a source count every study with a unit at them, the
#   rule of the total, and when those units come from more than one source
#   (a unit of a new source at a location of the FRED and Mailloux table,
#   which keeps the value of that table) the note gives the studies by
#   source. The D95 final locations by source stay without studies: the
#   units behind them come from the rule of 03_depth_d95_table.R, not
#   rebuilt here; the D95 total is that of rule_counts_chapter.csv
# - a location of two sources is written "A + B" (the chapter table joins
#   them with "; ", the separator of the list of sources of the summary)
# - tropical: |latitude| <= 23.44
# - last step, the locations in the models: those with a cell of the 250 m
#   land grid (the locations of the hold-out runs, from
#   holdout_location_biomes.csv), with their studies and tropical locations
# - studies: every study with a measurement at the locations (the FRED and
#   Mailloux rows plus the kept units of the independent sources for the
#   rooting depth; the ratio units without the duplicates; the D95 units
#   of rule_counts_chapter.csv)
# The steps and notes keep the numbers of the working scripts, as printed
# in Supplementary Table 2: 10, 18 and 19 are parts of 03_depth_d95_table.R
# (the rooting-depth rows of FRED and Mailloux, also called the triage
# table; the D95 audit; the chapter table), 21 and 22 of 02_new_sources.R
# (file and transcribed sources).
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
#   (scripts/03_modeling/05_holdout_metrics.R); paths$roots_raw/
#   mailloux_2025/S1-RootingDepthDataset.xls (02_responses/01_download_sources.R)
# outputs (paths$tables/):
#   compilation_flow.csv     property, source, step, records, studies,
#                            locations, note (Supplementary Table 2)
#   compilation_summary.csv  property, target_var, final locations, studies,
#                            tropical locations, the same in the models,
#                            sources with their locations (Supplementary
#                            Table 1)
#   compilation_fan_fred_overlap.csv  the Fan et al. 2017 observations of
#                            Mailloux et al. 2025 in the 0.01- and
#                            0.1-degree cell of a FRED location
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
step_models <- "locations in the models (with a cell of the 250 m land grid)"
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
add("D95", "FRED", "rows of FRED with D95, audited", nrow(d95a), dplyr::n_distinct(d95a$ref), dplyr::n_distinct(d95a$loc))
nu <- rd("new_units")
# the D95 units of both files of the new sources, so that every source of
# the D95 list of Table S1 has its rows in Table S2 (two sources are
# transcribed into new_sources_papers_units.csv, and one source there has
# no unit kept). The columns used here, with one type in both files; the
# file of the transcribed sources has no sensitivity_only (none of its
# units is). Locations counted without the units that have no coordinate
d95_units_of <- function(x) {
  if (!"sensitivity_only" %in% names(x)) x$sensitivity_only <- FALSE
  x %>%
    dplyr::filter(grepl("d95", variable)) %>%
    dplyr::transmute(variable, source, ref = as.character(ref), loc = as.character(loc), value = as.numeric(value),
                     depth_cm = as.numeric(depth_cm), complete = as.logical(complete), kept = as.logical(kept),
                     reason = as.character(reason), sensitivity_only = as.logical(sensitivity_only))
}
nu_d95 <- dplyr::bind_rows(d95_units_of(nu), d95_units_of(rd("new_units_papers")))
# the main rule of the chapter table on the kept units, in the note of
# "units kept": the units kept by the fit step of 02_new_sources.R then
# meet the rule of 03_depth_d95_table.R (dug >= 100 cm, or documented
# complete: the deepest increment without roots, or Sampmax of Schenk and
# Jackson), with its filters (kept, with location and value, not
# sensitivity_only); the locations in the chapter table come from
# responses_chapter_sources.csv, and the check compares the two
d95_min_dug_cm <- 100  # as d95_min_dug_cm of 03_depth_d95_table.R
src_d95 <- rd("src_chap") %>% dplyr::filter(response == "d95_extrapolated")
src_d95_list <- strsplit(src_d95$sources, "; ", fixed = TRUE)
chk19 <- list()
for (s in sort(unique(nu_d95$source))) {
  x <- nu_d95 %>% dplyr::filter(source == s)
  add("D95", s, "units of the new source, from files and article tables", nrow(x), dplyr::n_distinct(x$ref),
      dplyr::n_distinct(x$loc, na.rm = TRUE))
  k <- x %>% dplyr::filter(kept %in% TRUE)
  note_21 <- paste(names(table(x$reason[!(x$kept %in% TRUE)])), table(x$reason[!(x$kept %in% TRUE)]), sep = ": ",
                   collapse = "; ")
  # the reason of the units without a coordinate names an internal table of the
  # new sources; in Table S2 it reads "no coordinate" (2026-12-01)
  note_21 <- sub("coordinate pending (see coords_pending)", "no coordinate", note_21, fixed = TRUE)
  k19 <- k %>% dplyr::filter(!is.na(loc), !is.na(value), !(sensitivity_only %in% TRUE))
  is_complete <- as.logical(k19$complete) %in% TRUE
  ok19 <- (!is.na(k19$depth_cm) & k19$depth_cm >= d95_min_dug_cm) | is_complete
  dug_txt <- if (all(is.na(k19$depth_cm))) "no dug depth" else {
    dug <- round(range(k19$depth_cm, na.rm = TRUE), 1)
    if (dug[1] == dug[2]) paste0("dug ", dug[1], " cm") else paste0("dug ", dug[1], " to ", dug[2], " cm")
  }
  n_chap <- sum(vapply(src_d95_list, function(v) s %in% v, logical(1)))
  n_shared <- sum(vapply(src_d95_list, function(v) s %in% v && length(v) > 1, logical(1)))
  chap_txt <- if (n_chap == 0) "no location in the chapter table" else {
    paste0(n_chap, if (n_chap == 1) " location" else " locations", " in the chapter table",
           if (n_shared > 0) paste0(", ", n_shared, " shared with another source") else "")
  }
  note_19 <- if (nrow(k19) == 0) paste0("no unit kept; ", chap_txt) else {
    paste0("minimum excavation rule (excavated to \u2265 ", d95_min_dug_cm, " cm or documented as complete): ", sum(ok19), " of ",
           nrow(k19), " kept units pass (", dug_txt, ", ", sum(is_complete), " complete), at ",
           dplyr::n_distinct(k19$loc[ok19]), " of ", dplyr::n_distinct(k19$loc), " locations; ", chap_txt)
  }
  add("D95", s, "units kept", nrow(k), dplyr::n_distinct(k$ref), dplyr::n_distinct(k$loc, na.rm = TRUE),
      paste(c(note_21[nzchar(note_21)], note_19), collapse = "; "))
  chk19[[s]] <- tibble::tibble(source = s, kept = nrow(k19), pass_19 = sum(ok19),
                               locations_pass = dplyr::n_distinct(k19$loc[ok19]), locations_chapter = n_chap)
}
rcc <- rd("rc_chap") %>% dplyr::filter(response == "d95")
# steps of the chapter table (rule_counts_chapter.csv) in the words of the
# text and the Methods (2026-12-01, writing chat: no date of the rules nor
# internal wording in a published table)
rcc_text <- c("0 units (rules of 2026-11-07)" = "0 units of the D95 sources",
              "1 dug >= 100 cm (strict, sensitivity)" = "1 excavated to \u2265 100 cm (strict, sensitivity)",
              "2 dug >= 100 cm or complete (main)" =
                "2 excavated to \u2265 100 cm or documented as complete (main)")
if (!all(rcc$step %in% names(rcc_text))) {
  stop("steps of rule_counts_chapter.csv without a text: ", paste(setdiff(rcc$step, names(rcc_text)), collapse = "; "))
}
for (i in seq_len(nrow(rcc))) {
  add("D95", "all", rcc_text[[rcc$step[i]]], rcc$units[i], rcc$studies[i], rcc$locations[i],
      "records = units of the chapter table")
}

# maximum rooting depth --------------------------------------------------------

rda <- rd("rd_audit")
# the studies of these rows: the references of the rows that passed the
# filters (test4/rooting_depth_rows.csv, the same origins FRED and Mailloux)
rdr <- rd("rd_rows")
for (o in sort(unique(rda$origin))) {
  x <- rda %>% dplyr::filter(origin == o)
  ref_o <- rdr$ref[rdr$origin == o & !is.na(rdr$ref) & rdr$ref != ""]
  if (sum(rdr$origin == o) != sum(x$n_rows)) stop(o, ": rows of rooting_depth_rows.csv differ from the audit")
  add("Maximum rooting depth", o, "rows that passed the field and coordinate filters, audited", sum(x$n_rows),
      dplyr::n_distinct(ref_o), nrow(x),
      "FRED: total roots, 0 < depth <= 7,000 cm, a coordinate; median of the plants per location")
}
nu_rd <- nu %>% dplyr::filter(variable == "rooting_depth")
for (s in sort(unique(nu_rd$source))) {
  x <- nu_rd %>% dplyr::filter(source == s)
  add("Maximum rooting depth", s, "units of the new source, from files and article tables", nrow(x), dplyr::n_distinct(x$ref),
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
  # a location of two sources is "A + B": the chapter table joins them with
  # "; ", the separator of the list of sources of the summary, so "FRED;
  # werner_2026_abisko 1" read as two sources (the Stordalen mire location
  # of the D95, one FRED unit and one of the Abisko peatland data)
  by_src <- s %>%
    dplyr::mutate(sources = gsub("; ", " + ", sources, fixed = TRUE)) %>%
    dplyr::count(sources, name = "locations")
  for (i in seq_len(nrow(by_src))) add(label, by_src$sources[i], "final locations by source", NA, NA, by_src$locations[i])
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
# sources with locations only (iversen_2015 has 0, all its units being
# duplicates of FRED; header); rc_final feeds only the list of sources
rc_final <- rc %>% dplyr::filter(grepl("^7", step), source != "all", locations > 0)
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
# independent sources; the ratio units without the duplicates), not one
# study label per location. The origin of each unit (FRED or Mailloux for
# the rows of the triage table, the source for the new ones) serves only
# the note of the final locations by source
keep_cols <- function(x) {
  if (!"sensitivity_only" %in% names(x)) x$sensitivity_only <- FALSE
  x %>% dplyr::transmute(variable, kept = as.logical(kept), sensitivity_only = as.logical(sensitivity_only),
                         loc = as.character(loc), study = as.character(ref), origin = as.character(source))
}
units_rd <- dplyr::bind_rows(
  rd("rd_rows") %>%
    dplyr::transmute(loc = as.character(loc), study = as.character(ref), origin = as.character(origin)),
  dplyr::bind_rows(keep_cols(nu), keep_cols(rd("new_units_papers"))) %>%
    dplyr::filter(variable == "rooting_depth", kept %in% TRUE, !(sensitivity_only %in% TRUE)) %>%
    dplyr::select(loc, study, origin)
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
# studies of the final depth locations by source: every study with a unit
# at the locations of the source, the rule of the total; the studies by
# source of the units in the note when the units of those locations come
# from more than one source (for the depth, only a unit of a new source at
# a location of the triage table: the chapter table gives such a location
# the label and the value of the triage table)
src_rd <- src %>% dplyr::filter(response == "rooting_depth", sample_id %in% ids_rd)
flow <- lapply(flow, function(r) {
  if (r$property == "Maximum rooting depth" && r$step == "final locations by source") {
    ids_s <- src_rd$sample_id[gsub("; ", " + ", src_rd$sources, fixed = TRUE) == r$source]
    r$studies <- as.numeric(n_studies_units(units_rd, ids_s))
    by_o <- units_rd %>%
      dplyr::filter(loc %in% ids_s, !is.na(study), study != "") %>%
      dplyr::group_by(origin) %>%
      dplyr::summarise(n_st = dplyr::n_distinct(study), .groups = "drop")
    if (nrow(by_o) > 1) {
      r$note <- paste0("studies by source of the units at these locations: ",
                       paste(by_o$origin, by_o$n_st, collapse = "; "),
                       " (a unit of a new source at a site already in the table, which keeps the existing value)")
    }
  }
  r
})

flow <- dplyr::bind_rows(flow)
# words of the text in the published Tables S1 and S2 (2026-12-01, writing
# chat): "excavated to" for "dug", "compiled table" for "chapter table",
# the D95 data instead of "D95 base", and "sites" for "locations" in the
# texts and the column names; only the published copies change (the checks
# below and the readers of this script use the internal objects), the
# source names stay. Readers of compilation_summary.csv take the new column
# names (07_figures_tables/11_numbers_in_text.R)
to_text <- function(x) {
  x <- gsub("no dug depth", "no excavation depth", x, fixed = TRUE)
  x <- gsub("(dug ", "(excavated to ", x, fixed = TRUE)
  x <- gsub("chapter table", "compiled table", x, fixed = TRUE)
  x <- gsub("location in the D95 base (0.1 degree)", "site already in the D95 data (within 0.1\u00b0)", x,
            fixed = TRUE)
  x <- gsub("reference in the D95 base", "reference already in the D95 data", x, fixed = TRUE)
  x <- gsub("\\blocations\\b", "sites", x, perl = TRUE)
  gsub("\\blocation\\b", "site", x, perl = TRUE)
}
flow_out <- flow %>%
  dplyr::mutate(step = to_text(step), note = to_text(note)) %>%
  dplyr::rename(sites = locations)
summ_out <- summ %>%
  dplyr::rename(sites = locations, tropical_sites = tropical_locations, sites_models = locations_models,
                tropical_sites_models = tropical_locations_models)
ensure_dir(paths$tables)
readr::write_excel_csv2(flow_out, file.path(paths$tables, "compilation_flow.csv"), na = "")
readr::write_excel_csv2(summ_out, file.path(paths$tables, "compilation_summary.csv"), na = "")
# Tables S1 and S2 as published, with headers for the reader (2026-12-01,
# writing chat, every supplementary table): copies of the two tables above,
# which keep their column names for their readers (07_figures_tables/
# 11_numbers_in_text.R); target_var out of S1 (it repeats the property)
tab_s1 <- summ_out %>%
  dplyr::transmute(`Property` = property, `Sites` = sites, `Studies` = studies, `Tropical sites` = tropical_sites,
                   `Sites in the models` = sites_models, `Studies in the models` = studies_models,
                   `Tropical sites in the models` = tropical_sites_models, `Sources` = sources)
# the tropical columns say the rule of tropic_lat in the header (2026-12-01,
# external review: "tropical" by latitude, not by biome)
names(tab_s1) <- sub("^Tropical sites", "Tropical sites (|latitude| \u2264 23.44\u00b0)", names(tab_s1))
tab_s2 <- flow_out %>%
  dplyr::transmute(`Property` = property, `Source` = source, `Step` = step, `Records` = records,
                   `Studies` = studies, `Sites` = sites, `Note` = note)
readr::write_excel_csv2(tab_s1, file.path(paths$tables, "table_s_sources.csv"), na = "")
readr::write_excel_csv2(tab_s2, file.path(paths$tables, "table_s_compilation_flow.csv"), na = "")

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
# ones; the studies of the depth sources adding up to the total (664)

print(flow %>% dplyr::select(property, source, step, records, studies, locations), n = Inf, width = Inf)
print(summ, width = Inf)
fl_rd <- flow %>% dplyr::filter(property == "Maximum rooting depth", step == "final locations by source")
message("depth, final locations by source: studies summed ", sum(fl_rd$studies), " against the total ",
        summ$studies[summ$property == "Maximum rooting depth"], "; locations summed ", sum(fl_rd$locations),
        " against ", summ$locations[summ$property == "Maximum rooting depth"])
# the rule of the chapter table recomputed here against its own locations:
# the note of "units kept" would otherwise misreport a source
chk19 <- dplyr::bind_rows(chk19)
print(as.data.frame(chk19))
if (any(chk19$locations_pass != chk19$locations_chapter)) {
  stop("D95 sources where the rule recomputed here disagrees with the chapter table: ",
       paste(chk19$source[chk19$locations_pass != chk19$locations_chapter], collapse = ", "))
}
# every source of the D95 list of Table S1 with its rows in Table S2: the
# new sources by their "units kept" row, FRED by its audit row
d95_s1 <- sort(unique(unlist(src_d95_list)))
d95_s2 <- unique(flow$source[flow$property == "D95" &
                               flow$step %in% c("units kept", "rows of FRED with D95, audited")])
d95_gap <- setdiff(d95_s1, d95_s2)
if (length(d95_gap) > 0) stop("D95 sources of Table S1 without rows in Table S2: ", paste(d95_gap, collapse = ", "))
message("D95 sources of Table S1: ", length(d95_s1), ", all with rows in Table S2")
message("Fan et al. 2017 in the cell of a FRED location (Methods: 1,677 of 1,896 at 0.01 degree):")
print(as.data.frame(fan_fred))
message("tables: ", paths$tables)
message("elapsed: ", format(Sys.time() - t1))
