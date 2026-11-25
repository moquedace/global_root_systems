# terms of use and source data set of the sites of the three models ----------
#
# One copy for the source data of the figures
# (scripts/07_figures_tables/12_source_data.R) and the public site table
# (scripts/08_distribution/02_site_table.R), so the two cannot give
# different terms for the same site. Reads the source tables of the chapter
# table and of the candidate table (scripts/02_responses). Needs
# read_csv_pt (functions/roots_figure.R, sourced here when missing).
# Supports: Data availability (terms of the field-site table).
# This file never clears the workspace (it is sourced by other scripts).

if (!exists("paths") || !exists("protocol")) {
  source(file.path(getOption("root_systems.root", "."), "scripts/00_config.R"))
}
if (!exists("read_csv_pt")) source(file.path(project_root, "scripts/functions/roots_figure.R"))

# the source of each site: chapter table (rooting depth, D95) and candidate
# table (the ratio)
f_site_src <- c(chapter = file.path(paths$derived, "responses_chapter_sources.csv"),
                candidates = file.path(paths$derived, "responses_candidates_sources.csv"))

# terms and DOI of each source key; a value not redistributed is blanked
terms_tbl <- tibble::tribble(
  ~source, ~terms, ~source_doi, ~redistribute,
  "FRED", "CC BY 4.0", "10.15485/2587359", TRUE,
  "fred", "CC BY 4.0", "10.15485/2587359", TRUE,
  "mailloux_2025", "CC0", "10.5061/dryad.mgqnk99bg", TRUE,
  "rsip_2022", "CC0", "10.6073/pasta/f45d80898bd7c9c7f2b2fbda5dcec0eb", TRUE,
  "iversen_tundra_roots", "CC BY 4.0", "10.5440/1114222", TRUE,
  "ali_2015_korea", "CC BY 3.0", "10.1594/PANGAEA.848654", TRUE,
  "hewitt_2022_cherskiy", "CC0", "10.18739/A2000018G", TRUE,
  "smith_martin_2020_costa_rica", "CC0", "10.5061/dryad.6djh9w0x4", TRUE,
  "kajimoto_2003", "CC BY 4.0 (value transcribed from Kajimoto et al. 2003; cite the article)", NA, TRUE,
  "gong_2012", "CC BY 4.0 (value transcribed from Gong 2012; cite the article)", NA, TRUE,
  "moreno_2005", "CC BY 4.0 (value transcribed from Moreno et al. 2005; cite the article)", NA, TRUE,
  "werner_2026_abisko", "CC0", "10.5061/dryad.mw6m906cr", TRUE,
  "anaktuvuk_fire_roots", paste("not redistributed: Arctic LTER data policy (package knb-lter-arc.10202);",
                                "the value is available from the source"), "knb-lter-arc.10202.5 (EDI)", FALSE,
  "cordeiro_2024_panama", "CC BY 4.0", "10.15485/2446720", TRUE,
  "costa_2014", "CC BY 4.0 (value transcribed from Costa et al. 2014; cite the article)", NA, TRUE,
  "freycon_2015", "CC BY 4.0 (value transcribed from Freycon et al. 2015; cite the article)", NA, TRUE,
  "eight_mile_lake_2015", "CC BY 4.0", "10.18739/A2K06X08R", TRUE,
  "giacom_2026_cerrado", paste("Open Government Licence v3.0; contains data supplied by UK Centre for Ecology",
                               "and Hydrology"), "10.5285/fe698eec-2868-43bf-8029-faa823a6f7d9", TRUE,
  "le_stradic_2025_cerrado", "CC BY 4.0", "10.5281/zenodo.14947049", TRUE,
  "neon_dp1_10066", "CC BY 4.0 (NEON RELEASE-2026)", "10.48443/0vaj-3r77", TRUE,
  "schenk_jackson_root_data", "CC BY 4.0", "10.6084/m9.figshare.12840050", TRUE,
  "forc", "CC BY 4.0 (cite the required citations of ForC)", "10.5281/zenodo.13647060", TRUE,
  "luo_2014_cforbiodata", "non-commercial scientific use, cite Luo et al. 2014 (doi:10.1890/13-2089.1)",
  "10.1890/13-2089.1", TRUE,
  "schepaschenko_2017", "CC BY 3.0", "10.1594/PANGAEA.871492", TRUE
)

# one row per target_var and sample_id: source keys, study (as recorded by
# the chapter or candidate table; NA where they keep none), terms, DOI of
# the source data set and whether the value can be redistributed. A site can
# have more than one source ("FRED; werner_2026_abisko"): its terms and DOIs
# are those of every source, and its value is given only if every source
# allows it
read_site_terms <- function(targets, f_src = f_site_src) {
  site_terms <- dplyr::bind_rows(lapply(f_src, function(f) {
    read_csv_pt(f) %>% dplyr::mutate(study = as.character(study))
  })) %>%
    dplyr::filter(response %in% targets) %>%
    dplyr::transmute(target_var = response, sample_id = as.character(sample_id), source = sources, study) %>%
    dplyr::distinct(target_var, sample_id, .keep_all = TRUE)
  keys <- lapply(strsplit(site_terms$source, ";"), trimws)
  miss_terms <- setdiff(unique(unlist(keys)), terms_tbl$source)
  if (length(miss_terms) > 0) stop("source keys without terms: ", paste(miss_terms, collapse = ", "))
  of_keys <- function(k, col) terms_tbl[[col]][match(k, terms_tbl$source)]
  site_terms$terms <- vapply(keys, function(k) paste(unique(of_keys(k, "terms")), collapse = " | "), character(1))
  site_terms$source_doi <- vapply(keys, function(k) {
    v <- unique(stats::na.omit(of_keys(k, "source_doi")))
    if (length(v) == 0) NA_character_ else paste(v, collapse = "; ")
  }, character(1))
  site_terms$redistribute <- vapply(keys, function(k) all(of_keys(k, "redistribute")), logical(1))
  site_terms
}
