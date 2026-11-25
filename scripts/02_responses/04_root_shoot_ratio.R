rm(list = ls()); gc()

# table of the root:shoot ratio
#
# Root:shoot ratio = biomass of the roots (coarse and fine) / live
# aboveground biomass of the same stand at the same date (BGB / AGB), one
# row per location on the modelling scale (natural log, which is the logit
# of the root mass fraction). Sources: ForC v4.0, CForBioData (Luo et al.
# 2014), Schepaschenko et al. 2017, Iversen et al. 2015 (tundra, rows of the
# whole community) and FRED 4.0 (F00838, BGB / AGB per ground area, rows of
# the community). The rules, applied in this order (the first rule a row
# fails is recorded):
#   1 definition: stand level, both biomasses positive (ForC: pairs of live
#     aboveground and root biomass, total or coarse + fine, of the same
#     site, plot, date and currency, organic matter preferred to carbon;
#     records flagged suspicious or not preferred in a conflict group out)
#   2 field and control: no manipulated plot, treatment, pot, garden or
#     cropland (ForC management fields; FRED treatment type and group,
#     location notes and reference; Iversen manipulation and pots)
#   3 method: root biomass by harvest, excavation, coring or allometry
#     fitted to plants dug in the study itself; generic or regional
#     allometry, fixed ratios and an unknown method out. Accepted at the
#     source level, because the data paper states it for every record:
#     CForBioData (trees felled and weighed) and Schepaschenko et al. 2017
#     (in situ destructive sampling)
#   4 incubation >= 11 months (a rule of the decomposition candidate of the
#     screening; every ratio row passes it, kept so that the steps keep
#     their numbers)
#   5 coordinate error <= 10 km: latitude and longitude not both whole
#     degrees (error up to about 50 km), not 0, 0
#   6 study known: first author and year of the reference; references that
#     are compilations of other studies (compilation_refs) do not tell the
#     study of the record and are out, as the compilations of Ma et al.
#     2021 and Ding et al. 2025
#   7 unit = source, study and location (mean of the species, or rows); the
#     same study within 0.01 degree in two sources counts once, in the
#     source listed first in `priority`
# Value of a location = mean of its units; its study = that of the unit
# with most rows.
#
# usage: source() it
# cost: a minute or two
#
# inputs: paths$roots_raw/forc_v4/, luo_2014_cforbiodata/,
#   schepaschenko_2017_eurasia/, iversen_tundra_roots/ and
#   fred4/FRED4_Entire_Database_2026.csv (01_download_sources.R);
#   paths$raw/wwf_terrestrial_ecoregions/wwf_terr_ecos.shp (biomes of the
#   inventory, functions/biome.R)
# outputs (paths$derived/):
#   responses_candidates.csv          sample_id, latitude, longitude,
#                                     root_shoot_ratio (log scale)
#   response_scales_candidates.csv    response, scale, n
#   responses_candidates_sources.csv  sample_id, response, sources, study,
#                                     n_studies, n_units
#   candidate_rows.csv                every row read and the first rule it
#                                     fails (fails empty = kept)
#   candidate_units.csv               units (source, study, location) and
#                                     the duplicates between sources
#   rule_counts_candidates.csv        rows, studies and locations after
#                                     each rule, by source
#   inventory_candidates.csv          locations, studies, units, cells,
#                                     biomes, tropical locations, weight of
#                                     the largest study
# supports: Methods "Field measurements" (root:shoot ratio rules, the 10 km
#   coordinate rule, 705 sites from 666 studies, 688 from the three
#   databases); Supplementary Note 1; Supplementary Tables 1 and 2 (with
#   05_compilation_flow.R)

library(dplyr)
library(tidyr)
library(readr)
library(readxl)
library(tibble)
library(sf)

source(file.path(getOption("root_systems.root", "."), "scripts/00_config.R"))

# settings ---------------------------------------------------------------------

options(scipen = 999)

dir_raw_roots <- paths$roots_raw
file_fred <- file.path(dir_raw_roots, "fred4", "FRED4_Entire_Database_2026.csv")
file_wwf <- file.path(paths$raw, "wwf_terrestrial_ecoregions", "wwf_terr_ecos.shp")

candidates <- tibble::tribble(
  ~response, ~scale, ~definition,
  "root_shoot_ratio", "log", "BGB / AGB of the stand (root mass fraction on the logit scale)"
)

dup_tol_deg <- 0.01
max_error_km <- 10
min_studies <- 10            # goes_to_test of the inventory (screening rule)

# duplicates: the source listed first stays
priority <- list(
  root_shoot_ratio = c("forc", "fred", "iversen_2015", "luo_2014_cforbiodata", "schepaschenko_2017")
)
# references that are compilations of other studies (rows out): the 1,250
# Chinese plots of a thesis compilation in Schepaschenko et al. ("Luo, 1996;
# Ni et al., 2001"); Guo and Ren 2014 in ForC ("Guo_2014_part", 2,964 of the
# 3,314 root records that ForC loaded from Cook-Patton et al. 2020); Luo
# 1996 in ForC ("Luo_1996_ponp")
compilation_refs <- c("Luo, 1996; Ni et al., 2001", "Guo_2014_part", "Luo_1996_ponp")

# treatments: F01159 (treatment type) as in 03_depth_d95_table.R; the
# treated group of a row may be named only in F01160, and Iversen names it
# in Experimental_manipulation
treat_keep <- "control|ambient|none|unmanipulated|natural|no treatment|gradient|seasonal"
treat_words <- paste0("fertili|addition|warming|heating|drought|irrigat|removal|exclusion|exclosure|",
                      "thinning|harvest|clear.?cut|burn|fire|liming|shading|elevated|enrich|trench|",
                      "girdl|grazing|clipping|manipul")
# cropland and gardens in free text (FRED location notes and reference):
# "crop" alone is not used, because "standing crop" is the biomass
cropland_text_words <- paste0("cropland|crop field|crop species|crops\\b|arable|agro|agri|orchard|horticult|",
                              "vineyard|farmland|\\bfarm|cultivat")
garden_text_words <- "garden|botan|nursery"

stop_if_missing(c(file_fred, file_wwf))
t1 <- Sys.time()

# helpers ----------------------------------------------------------------------

num <- function(x) suppressWarnings(as.numeric(x))
mode1 <- function(x) {
  x <- x[!is.na(x) & x != ""]
  if (length(x) == 0) NA_character_ else names(sort(table(x), decreasing = TRUE))[1]
}
# encoding of a text file: UTF-8 when its bytes are valid UTF-8, else latin1
enc_of <- function(f) {
  x <- readBin(f, "raw", min(file.size(f), 6e7))
  x <- x[x != as.raw(0)]
  if (validUTF8(rawToChar(x))) "UTF-8" else "latin1"
}
# empty or repeated column names get a suffix, without the long message of
# the default repair (Iversen has 101 empty headers)
quiet_names <- function(x) make.unique(ifelse(is.na(x) | x == "", "unnamed", x), sep = "_")
rd_text <- function(f, delim = ",", skip = 0) {
  stop_if_missing(f)
  x <- readr::read_delim(f, delim = delim, skip = skip, col_types = readr::cols(.default = "c"),
                         locale = readr::locale(encoding = enc_of(f)), progress = FALSE,
                         show_col_types = FALSE, name_repair = quiet_names)
  names(x) <- trimws(names(x))
  x
}
# study = first author (letters only) and year of the reference; the part
# before "__" is dropped
study_key <- function(x) {
  x <- iconv(as.character(x), from = "UTF-8", to = "ASCII//TRANSLIT", sub = "")
  x <- trimws(sub("^.*__", "", x))
  p1 <- regexpr("[A-Za-z][A-Za-z'-]*", x)
  author <- ifelse(!is.na(p1) & p1 > 0, substr(x, p1, p1 + attr(p1, "match.length") - 1), "")
  author <- gsub("[^a-z]", "", tolower(author))
  p2 <- regexpr("(18|19|20)[0-9]{2}", x)
  year <- ifelse(!is.na(p2) & p2 > 0, substr(x, p2, p2 + 3), NA_character_)
  ifelse(is.na(x) | x == "" | author == "" | is.na(year), NA_character_, paste(author, year, sep = "_"))
}
whole_degree <- function(lat, lon) lat %% 1 == 0 & lon %% 1 == 0
coord_ok <- function(lat, lon) {
  !is.na(lat) & !is.na(lon) & abs(lat) <= 90 & abs(lon) <= 180 & !(lat == 0 & lon == 0) &
    !whole_degree(lat, lon)
}
# method of a root biomass, from the method text of the source
method_class <- function(txt) {
  txt <- tolower(dplyr::coalesce(txt, ""))
  dplyr::case_when(
    grepl("root:shoot|root-to-shoot|root to shoot|root/shoot|shoot ratio|expansion factor", txt) ~ "fixed ratio",
    grepl("generic|regional|ipcc|cairns|mokany|jenkins|chojnacky|pantropical|pan-tropical", txt) ~ "generic allometry",
    grepl("in-?growth", txt) ~ "in-growth cores",
    grepl(paste0("site-specific|site specific|direct-harvest|direct harvest|harvest|excavat|\\bpits?\\b|",
                 "cores?\\b|coring|destructiv|monolith|felled|felling|weigh"), txt) ~ "harvest or site-specific",
    TRUE ~ "unknown")
}
# joins that are many-to-many by design (duplicate search)
join_mm <- function(x, y, by) suppressWarnings(dplyr::inner_join(x, y, by = by))
# common layout of the rows of every source; a missing flag is FALSE (the
# rule is not shown), except ok_duration (step 4), which is TRUE
row_cols <- c("response", "source", "ref", "lat", "lon", "value", "species", "method", "duration_d",
              "coord_error_km", "unit_id", "ok_def", "ok_field", "ok_method", "ok_duration")
as_rows <- function(x) {
  for (cc in setdiff(row_cols, names(x))) x[[cc]] <- if (cc == "ok_duration") TRUE else NA
  x %>%
    dplyr::transmute(response = as.character(response), source = as.character(source), ref = as.character(ref),
                     lat = as.numeric(lat), lon = as.numeric(lon), value = as.numeric(value),
                     species = as.character(species), method = as.character(method),
                     duration_d = as.numeric(duration_d), coord_error_km = as.numeric(coord_error_km),
                     unit_id = as.character(unit_id),
                     dplyr::across(c(ok_def, ok_field, ok_method, ok_duration),
                                   ~ dplyr::coalesce(as.logical(.x), FALSE)))
}

# FRED 4.0 ---------------------------------------------------------------------

# F00004 reference, F01185/F01186 coordinate, F01156 in situ, F00010
# duplicate, F01159/F01160 treatment, F01287 species, F00071 collection
# method, F00838 BGB / AGB (g m-2 over g m-2), F00027 "multiple species" (a
# row of the community: the single-species rows of F00838 are species inside
# tundra communities, seedlings and a common garden), F01221 notes on the
# location (read with the reference for cropland and gardens)
fred_cols <- c("F00001", "F00004", "F01185", "F01186", "F01156", "F00010", "F01159", "F01160", "F01287",
               "F00071", "F00838", "F00027", "F01221")
fr <- readr::read_csv(file_fred, col_types = readr::cols(.default = "c"), col_select = dplyr::all_of(fred_cols),
                      progress = FALSE)
fr <- fr[grepl("^[0-9]", fr$F00001), ]
fd <- tibble::tibble(
  unit_id = fr$F00001, ref = fr$F00004, lat = num(fr$F01185), lon = num(fr$F01186),
  insitu = tolower(fr$F01156) %in% "in situ", dup = fr$F00010, trt = fr$F01159, trt_group = fr$F01160,
  species = fr$F01287, method = fr$F00071, rs = num(fr$F00838),
  community = tolower(fr$F00027) %in% "multiple species",
  site_text = tolower(paste(dplyr::coalesce(fr$F01221, ""), dplyr::coalesce(fr$F00004, "")))
) %>%
  dplyr::mutate(
    cropland = grepl(cropland_text_words, site_text),
    garden = grepl(garden_text_words, site_text),
    is_dup = !is.na(dup) & dup != "",
    treated = (!is.na(trt) & !grepl(treat_keep, tolower(trt))) |
      (!is.na(trt_group) & grepl(treat_words, tolower(trt_group)) & !grepl(treat_keep, tolower(trt_group)))) %>%
  # duplicates inside the FRED (F00010)
  dplyr::filter(!is_dup)
rm(fr)
gc()

# sources ----------------------------------------------------------------------

# ForC v4: pairs of live aboveground biomass and root biomass (total, or
# coarse + fine) of the same site, plot, date and currency (organic matter
# preferred to carbon); records flagged suspicious or not preferred in a
# ForC conflict group (D.precedence 0) out; plots with any manipulation
# (management.* of ForC_plots) are not control
fc_dir <- file.path(dir_raw_roots, "forc_v4")
fc_m <- rd_text(file.path(fc_dir, "ForC_measurements.csv"))
fc_sites <- rd_text(file.path(fc_dir, "ForC_sites.csv")) %>%
  dplyr::distinct(sites.sitename, .keep_all = TRUE) %>%
  dplyr::transmute(sites.sitename, lat = num(lat), lon = num(lon))
fc_plots <- rd_text(file.path(fc_dir, "ForC_plots.csv"))
mgmt_cols <- grep("^management\\.", names(fc_plots), value = TRUE)
fc_manip <- fc_plots %>%
  dplyr::mutate(manip = dplyr::if_any(dplyr::all_of(mgmt_cols), ~ !is.na(.x) & !.x %in% c("0", ""))) %>%
  dplyr::group_by(sites.sitename, plot.name) %>%
  dplyr::summarise(manip = any(manip), .groups = "drop")
fc_meth <- rd_text(file.path(fc_dir, "ForC_methodology.csv")) %>%
  dplyr::distinct(method.ID, .keep_all = TRUE) %>%
  dplyr::select(method.ID, method.notes)
ag_vars <- c("biomass_ag_OM", "biomass_ag_C")
root_vars <- c("biomass_root_OM", "biomass_root_C")
part_vars <- c("biomass_root_coarse_OM", "biomass_root_fine_OM", "biomass_root_coarse_C", "biomass_root_fine_C")
fc_key <- c("sites.sitename", "plot.name", "date", "currency")
fc <- fc_m %>%
  dplyr::filter(variable.name %in% c(ag_vars, root_vars, part_vars),
                dplyr::coalesce(flag.suspicious, "0") != "1", dplyr::coalesce(D.precedence, "1") != "0") %>%
  dplyr::mutate(value = num(mean), currency = sub("^.*_", "", variable.name), date = dplyr::coalesce(date, "NA"),
                comp = dplyr::case_when(variable.name %in% ag_vars ~ "ag", variable.name %in% root_vars ~ "root",
                                        grepl("coarse", variable.name) ~ "coarse", TRUE ~ "fine")) %>%
  dplyr::filter(!is.na(value), value > 0) %>%
  dplyr::left_join(fc_meth, by = "method.ID") %>%
  dplyr::mutate(mclass = method_class(paste(notes, method.notes)))
# the root records of a pair: the total when there is one, else coarse +
# fine
root_set <- function(comp) if (any(comp == "root")) comp == "root" else comp %in% c("coarse", "fine")
fc_ag <- fc %>%
  dplyr::filter(comp == "ag") %>%
  dplyr::group_by(dplyr::across(dplyr::all_of(fc_key))) %>%
  dplyr::summarise(agb = mean(value), .groups = "drop")
fc_root <- fc %>%
  dplyr::filter(comp != "ag") %>%
  dplyr::group_by(dplyr::across(dplyr::all_of(fc_key))) %>%
  dplyr::summarise(
    bgb = if (any(comp == "root")) mean(value[comp == "root"]) else
      if (any(comp == "coarse") && any(comp == "fine")) mean(value[comp == "coarse"]) + mean(value[comp == "fine"]) else
        NA_real_,
    method = paste(sort(unique(mclass[root_set(comp)])), collapse = "; "),
    ref = mode1(citation.ID[root_set(comp)]),
    .groups = "drop") %>%
  dplyr::filter(!is.na(bgb))
rmf_forc <- fc_ag %>%
  dplyr::inner_join(fc_root, by = fc_key) %>%
  dplyr::group_by(sites.sitename, plot.name, date) %>%
  dplyr::filter(currency == "OM" | !any(currency == "OM")) %>%
  dplyr::ungroup() %>%
  dplyr::left_join(fc_manip, by = c("sites.sitename", "plot.name")) %>%
  dplyr::left_join(fc_sites, by = "sites.sitename") %>%
  dplyr::transmute(response = "root_shoot_ratio", source = "forc", ref, lat, lon, value = bgb / agb,
                   unit_id = paste(sites.sitename, plot.name, date, sep = "|"), method,
                   ok_def = TRUE, ok_field = !dplyr::coalesce(manip, FALSE),
                   ok_method = method == "harvest or site-specific") %>%
  as_rows()
rm(fc_m, fc)

# CForBioData (Luo et al. 2014): tree aboveground (AGBt) and root (BGBt)
# biomass of the stand; the three methods fell and weigh trees, roots
# included (clearcut, average tree, or allometry fitted to those trees at
# the site: metadata of the data paper)
cf <- rd_text(file.path(dir_raw_roots, "luo_2014_cforbiodata", "CForBioData_v1.0.txt"), delim = "\t")
rmf_cfor <- cf %>%
  dplyr::transmute(ref = Sources, lat = num(Latitude), lon = num(Longitude), agb = num(AGBt), bgb = num(BGBt),
                   method = Method, unit_id = ID) %>%
  dplyr::filter(!is.na(bgb)) %>%
  dplyr::transmute(response = "root_shoot_ratio", source = "luo_2014_cforbiodata", ref, lat, lon,
                   value = bgb / agb, method, unit_id, ok_def = !is.na(agb) & agb > 0 & bgb > 0, ok_field = TRUE,
                   ok_method = method %in% c("Clearcutting", "Average", "Allometry")) %>%
  as_rows()

# Schepaschenko et al. 2017: stem, branches and foliage (aboveground) and
# stump and roots of the live trees; in situ destructive sampling (data
# paper)
sp <- readxl::read_excel(file.path(dir_raw_roots, "schepaschenko_2017_eurasia", "Biomass_plot_DB.xlsx"),
                         sheet = "Plot_DB", col_types = "text")
rmf_schep <- sp %>%
  dplyr::transmute(ref = Reference, lat = num(Latitude), lon = num(Longitude), st = num(`Stem & bark`),
                   br = num(`Wood & bark of crown`), fo = num(`Leaves & needles`), bgb = num(`Stump & Roots`),
                   unit_id = ID) %>%
  dplyr::filter(!is.na(bgb)) %>%
  dplyr::transmute(response = "root_shoot_ratio", source = "schepaschenko_2017", ref, lat, lon,
                   value = bgb / (st + br + fo), method = "destructive sampling (data paper)", unit_id,
                   ok_def = st > 0 & br > 0 & fo > 0 & bgb > 0, ok_field = TRUE, ok_method = TRUE) %>%
  as_rows()

# Iversen et al. 2015 (arctic tundra): rows of the whole community
# (species and plant functional type "Mixed"), aboveground and belowground
# biomass per ground area, field (Pot_Tiller 0), monolith or cores
iv <- rd_text(file.path(dir_raw_roots, "iversen_tundra_roots", "Plant_roots_in_arctic_tundra_20140827.csv"))
rmf_iversen <- iv %>%
  dplyr::transmute(ref = Author_year, lat = num(Latitude_Decimal), lon = num(Longitude_Decimal),
                   agb = num(Aboveground_biomass_g_m2), bgb = num(Belowground_biomass_g_m2),
                   sp_ = Species, pft = PFT, manip = Experimental_manipulation, pot = Pot_Tiller,
                   mono = `Soil monolith_Excavation`, cores = Soil_cores,
                   unit_id = paste(Study, Location_Place, Year_Initial, Species, PFT, sep = "|")) %>%
  dplyr::filter(!is.na(agb) | !is.na(bgb)) %>%
  dplyr::transmute(response = "root_shoot_ratio", source = "iversen_2015", ref, lat, lon, value = bgb / agb,
                   unit_id,
                   ok_def = agb > 0 & bgb > 0 & sp_ %in% "Mixed" & pft %in% "Mixed",
                   ok_field = dplyr::coalesce(pot, "0") %in% "0" &
                     !grepl(treat_words, tolower(dplyr::coalesce(manip, ""))),
                   ok_method = mono %in% "1" | cores %in% "1",
                   method = dplyr::case_when(mono %in% "1" ~ "monolith or excavation",
                                             cores %in% "1" ~ "soil cores", TRUE ~ "unknown")) %>%
  as_rows()

# FRED F00838 (BGB / AGB per ground area); the method of the roots from
# the collection method (F00071)
rmf_fred <- fd %>%
  dplyr::filter(!is.na(rs)) %>%
  dplyr::mutate(mclass = method_class(method)) %>%
  dplyr::transmute(response = "root_shoot_ratio", source = "fred", ref, lat, lon, value = rs, unit_id,
                   ok_def = rs > 0 & community, ok_field = insitu & !treated & !cropland & !garden,
                   ok_method = mclass == "harvest or site-specific",
                   method = paste0(mclass, ": ", dplyr::coalesce(method, ""))) %>%
  as_rows()

# rules, in order --------------------------------------------------------------

rows <- dplyr::bind_rows(rmf_forc, rmf_fred, rmf_iversen, rmf_cfor, rmf_schep) %>%
  dplyr::mutate(study = study_key(ref),
                compilation = ref %in% compilation_refs,
                ok_coord = coord_ok(lat, lon) & (is.na(coord_error_km) | coord_error_km <= max_error_km),
                ok_study = !is.na(study) & !compilation,
                loc = dplyr::if_else(is.na(lat) | is.na(lon), NA_character_, paste(round(lat, 4), round(lon, 4))))
if (any(!rows$response %in% candidates$response)) stop("a row of an unknown response")

steps <- tibble::tribble(
  ~flag, ~label,
  "ok_def", "1 definition of the candidate",
  "ok_field", "2 field and control (no treatment, pot, garden or cropland)",
  "ok_method", "3 method (root biomass: harvest, excavation or site-specific allometry)",
  "ok_duration", "4 decomposition: incubation >= 11 months",
  "ok_coord", "5 coordinate error <= 10 km (buffer; not whole degrees)",
  "ok_study", "6 study known (first author and year; not a compilation)"
)
count_by <- function(x, step) {
  dplyr::bind_rows(x, x %>% dplyr::mutate(source = "all")) %>%
    dplyr::group_by(response, source) %>%
    dplyr::summarise(step = step, rows = dplyr::n(), studies = dplyr::n_distinct(study, na.rm = TRUE),
                     locations = dplyr::n_distinct(loc, na.rm = TRUE), .groups = "drop")
}
rows$fails <- NA_character_
rows$pass <- TRUE
rc <- list(count_by(rows, "0 rows read"))
for (i in seq_len(nrow(steps))) {
  f <- steps$flag[i]
  rows$fails[rows$pass & !rows[[f]]] <- steps$label[i]
  rows$pass <- rows$pass & rows[[f]]
  rc[[i + 1]] <- count_by(rows[rows$pass, ], steps$label[i])
}

# units and duplicates ---------------------------------------------------------

# unit = source, study and location; its value is the mean of the species
# (the rows, when there is no species)
units <- rows %>%
  dplyr::filter(pass) %>%
  dplyr::mutate(sp_key = dplyr::coalesce(species, unit_id)) %>%
  dplyr::group_by(response, source, study, loc, sp_key) %>%
  dplyr::summarise(lat = mean(lat), lon = mean(lon), value = mean(value), n_rows = dplyr::n(),
                   ref = dplyr::first(ref), .groups = "drop") %>%
  dplyr::group_by(response, source, study, loc) %>%
  dplyr::summarise(lat = mean(lat), lon = mean(lon), value = mean(value), n_items = dplyr::n(),
                   n_rows = sum(n_rows), ref = dplyr::first(ref), .groups = "drop")
units$rank <- mapply(function(r, s) match(s, priority[[r]]), units$response, units$source)
if (anyNA(units$rank)) {
  stop("source without priority: ", paste(unique(units$source[is.na(units$rank)]), collapse = ", "))
}
units$uid <- seq_len(nrow(units))
near <- function(a, b) abs(a - b) <= dup_tol_deg + 1e-9
dup_study <- join_mm(units %>% dplyr::select(response, study, uid, rank, lat, lon),
                     units %>% dplyr::select(response, study, uid_o = uid, rank_o = rank, lat_o = lat, lon_o = lon),
                     by = c("response", "study")) %>%
  dplyr::filter(rank_o < rank, near(lat, lat_o), near(lon, lon_o))
units <- units %>%
  dplyr::mutate(duplicate = dplyr::if_else(uid %in% dup_study$uid,
                                           "same study within 0.01 degree in a source listed first", NA_character_))
kept <- units %>% dplyr::filter(is.na(duplicate))

rc_units <- dplyr::bind_rows(kept, kept %>% dplyr::mutate(source = "all")) %>%
  dplyr::group_by(response, source) %>%
  dplyr::summarise(step = "7 units (source, study, location) after the duplicates between sources",
                   rows = dplyr::n(), studies = dplyr::n_distinct(study), locations = dplyr::n_distinct(loc),
                   .groups = "drop")
rule_counts <- dplyr::bind_rows(rc, list(rc_units)) %>%
  tidyr::complete(tidyr::nesting(response, source), step, fill = list(rows = 0L, studies = 0L, locations = 0L)) %>%
  dplyr::arrange(response, source != "all", source, step)

# locations --------------------------------------------------------------------

# value of a location = mean of its units (natural scale); its study = that
# of the unit with most rows. n_studies is counted after study has been
# replaced by that one study, so it is 1 for every location (no model or
# table of the article reads it)
loc_tbl <- kept %>%
  dplyr::group_by(response, loc) %>%
  dplyr::arrange(dplyr::desc(n_rows), study, .by_group = TRUE) %>%
  dplyr::summarise(latitude = mean(lat), longitude = mean(lon), value = mean(value), n_units = dplyr::n(),
                   study = dplyr::first(study), n_studies = dplyr::n_distinct(study),
                   sources = paste(sort(unique(source)), collapse = "; "), .groups = "drop") %>%
  dplyr::left_join(candidates %>% dplyr::select(response, scale), by = "response") %>%
  dplyr::mutate(value_model = dplyr::case_when(scale == "log" ~ log(value), scale == "log1p" ~ log1p(value),
                                               TRUE ~ value))

coords <- loc_tbl %>%
  dplyr::group_by(sample_id = loc) %>%
  dplyr::summarise(latitude = mean(latitude), longitude = mean(longitude), .groups = "drop")
wide <- loc_tbl %>%
  dplyr::select(sample_id = loc, response, value_model) %>%
  tidyr::pivot_wider(names_from = response, values_from = value_model) %>%
  dplyr::left_join(coords, by = "sample_id")
for (r in setdiff(candidates$response, names(wide))) wide[[r]] <- NA_real_
wide <- wide %>% dplyr::select(sample_id, latitude, longitude, dplyr::all_of(candidates$response))
if (anyDuplicated(wide$sample_id)) stop("duplicated locations in the ratio table")
sources_tbl <- loc_tbl %>% dplyr::transmute(sample_id = loc, response, sources, study, n_studies, n_units)
scales_tbl <- candidates %>%
  dplyr::select(response, scale) %>%
  dplyr::left_join(loc_tbl %>% dplyr::count(response, name = "n"), by = "response") %>%
  dplyr::mutate(n = dplyr::coalesce(n, 0L))

# inventory --------------------------------------------------------------------

# WWF biome of the locations (biome_of: loc, lon, lat); it reads file_wwf
source(file.path(project_root, "scripts/functions/biome.R"))
biomes <- biome_of(coords %>% dplyr::transmute(loc = sample_id, lon = longitude, lat = latitude))
top_share <- function(st, k) {
  tb <- sort(table(st), decreasing = TRUE)
  sum(tb[seq_len(min(k, length(tb)))]) / length(st)
}
inv <- loc_tbl %>%
  dplyr::left_join(biomes %>% dplyr::select(loc, biome), by = "loc") %>%
  dplyr::group_by(response) %>%
  dplyr::summarise(locations = dplyr::n(), studies = dplyr::n_distinct(study), units = sum(n_units),
                   cells_05deg = dplyr::n_distinct(paste(floor(latitude / 0.5), floor(longitude / 0.5))),
                   cells_2deg = dplyr::n_distinct(paste(floor(latitude / 2), floor(longitude / 2))),
                   biomes = dplyr::n_distinct(biome[!is.na(biome)]),
                   tropical_locations = sum(grepl("^Tropical", biome)),
                   largest_study = mode1(study), largest_study_share = top_share(study, 1),
                   top5_share = top_share(study, 5), .groups = "drop")
inv <- candidates %>%
  dplyr::select(response) %>%
  dplyr::left_join(inv, by = "response") %>%
  dplyr::mutate(goes_to_test = dplyr::coalesce(studies, 0L) >= min_studies)
by_biome <- loc_tbl %>%
  dplyr::left_join(biomes %>% dplyr::select(loc, biome), by = "loc") %>%
  dplyr::count(response, biome) %>%
  tidyr::pivot_wider(names_from = response, values_from = n, values_fill = 0)

# write ------------------------------------------------------------------------

ensure_dir(paths$derived)
readr::write_excel_csv2(wide, file.path(paths$derived, "responses_candidates.csv"), na = "")
readr::write_excel_csv2(scales_tbl, file.path(paths$derived, "response_scales_candidates.csv"))
readr::write_excel_csv2(sources_tbl, file.path(paths$derived, "responses_candidates_sources.csv"), na = "")
readr::write_excel_csv2(rows %>% dplyr::select(response, source, ref, study, loc, lat, lon, value, species, method,
                                               duration_d, coord_error_km, unit_id, fails),
                        file.path(paths$derived, "candidate_rows.csv"), na = "")
readr::write_excel_csv2(units %>% dplyr::select(-uid), file.path(paths$derived, "candidate_units.csv"), na = "")
readr::write_excel_csv2(rule_counts, file.path(paths$derived, "rule_counts_candidates.csv"), na = "")
readr::write_excel_csv2(inv, file.path(paths$derived, "inventory_candidates.csv"), na = "")

# check ------------------------------------------------------------------------
# expected (article): 705 locations, Schepaschenko et al. 367, CForBioData
# 273, ForC 48 and FRED 17 (Supplementary Note 1); 666 studies counted on
# the units (05_compilation_flow.R)

message("largest references of each source, rows with the definition (a compilation hides its studies):")
print(as.data.frame(rows %>%
                      dplyr::filter(ok_def) %>%
                      dplyr::count(response, source, ref) %>%
                      dplyr::group_by(response, source) %>%
                      dplyr::mutate(share = round(n / sum(n), 3)) %>%
                      dplyr::slice_max(n, n = 2, with_ties = FALSE) %>%
                      dplyr::ungroup() %>%
                      dplyr::mutate(ref = substr(ref, 1, 60))), right = FALSE)
message("after each rule, all sources (rows, studies, locations):")
print(as.data.frame(rule_counts %>% dplyr::filter(source == "all") %>% dplyr::select(-source)), right = FALSE)
message("first rule failed, by source:")
print(as.data.frame(rows %>% dplyr::filter(!pass) %>% dplyr::count(response, source, fails)), right = FALSE)
message("duplicates between sources (units):")
print(as.data.frame(units %>% dplyr::filter(!is.na(duplicate)) %>% dplyr::count(response, source, duplicate)),
      right = FALSE)
message("locations by source:")
print(as.data.frame(loc_tbl %>% dplyr::count(sources)), right = FALSE)
message("inventory:")
print(as.data.frame(inv), digits = 3, right = FALSE)
message("locations by biome:")
print(as.data.frame(by_biome), right = FALSE)
message("outputs: ", paths$derived)
message("elapsed: ", format(Sys.time() - t1))
