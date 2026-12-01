rm(list = ls()); gc()

# rooting depth and D95 of the independent sources
#
# The sources outside FRED 4.0 and Mailloux et al. 2025 (files of
# 01_download_sources.R and files saved by hand, plus values and
# coordinates transcribed from papers) give one unit per plant, profile or
# stand, with the reason when a unit is left out. The units enter the
# chapter table in 03_depth_d95_table.R, which applies the rules of the
# chapter (D95: dug to 100 cm or a complete profile; rooting depth: only at
# locations still without a value).
# - maximum rooting depth: deepest root of each plant (or of the stand when
#   the source gives only that), cm, 0 < depth <= 7,000 cm, as FRED F00954;
#   sources whose depths are not the deepest root, reviews, pots, tillers,
#   experimental manipulation and references already in the compilation
#   are left out
# - D95: depth with 95 % of the TOTAL roots of the logistic dose-response
#   curve of Schenk and Jackson (2002) fitted with the total amount free,
#   as FRED F00960 (fit_sj and fit_profiles of functions/d95_fit.R): a
#   profile needs at least 3 increments and is left out when its
#   extrapolated D95 exceeds twice the D95 interpolated to the bottom of
#   the profile (our rule; Schenk and Jackson did not extend the
#   extrapolation beyond twice the sampled depth). The fit is checked first
#   on the Schenk and Jackson profiles: refitting their layer fractions must
#   give back their published extrapolated D95 (Spearman about 1, median
#   relative error about 0.01)
# - Schenk and Jackson profiles enter unless their location is within 0.1
#   degree of a FRED D95 location, their reference is already in the
#   compilation or they are flagged anthropogenic
# - location: coordinate rounded to 4 decimals; plots of one study area
#   (a few km) are one location at the mean coordinate; NEON: one location
#   per site, at the megapit coordinate
# - transcribed values (page and table cited in the code): Freycon et al.
#   2015 and Costa et al. 2014 (D95), Kajimoto et al. 2003, Gong et al.
#   2012 and Moreno et al. 2005 (rooting depth); coordinates of
#   Smith-Martin et al. 2020 from the paper; the Brunei peat swamp has no
#   published coordinate, so its profiles are fitted but none is kept
#
# usage: source() it
# cost: about a minute
#
# inputs: paths$roots_raw/<source>/ (01_download_sources.R and the manual
#   files); paths$roots_raw/fred4/FRED4_Entire_Database_2026.csv (FRED D95
#   locations, the same rows as d95_rows.csv of 03_depth_d95_table.R);
#   paths$raw/root_npp_by_depth_wang/Root Data.csv (Schenk and Jackson
#   profiles, with the deposit of Xiao et al. 2023);
#   paths$outputs/search/rooting_depth_refs_in_base.txt and
#   d95_refs_in_base.txt (references already in the compilation, one per
#   line; made by hand)
# outputs (paths$derived/):
#   new_sources_units.csv         units of the file sources (one row per
#                                 plant, profile or set of samples; kept and
#                                 reason; D95 units with depth_cm, n_inc,
#                                 d95_int, rmax, d50_ext and complete = the
#                                 deepest increment has no roots)
#   new_sources_papers_units.csv  units of the transcribed sources (same
#                                 columns)
# supports: Methods "Field measurements" (42 rooting-depth sites from other
#   sources, 32 of them from RSIP; D95 fit, at least three layers, twice
#   the interpolated D95); Supplementary Note 1; Supplementary Tables 1 and 2

library(dplyr)
library(tidyr)
library(readr)
library(readxl)
library(tibble)

source(file.path(getOption("root_systems.root", "."), "scripts/00_config.R"))

# settings ---------------------------------------------------------------------

options(scipen = 999, dplyr.summarise.inform = FALSE)

rooting_depth_cap <- 7000     # cm, as FRED F00954 in 03_depth_d95_table.R
min_increments <- 3           # increments needed to fit a profile
ext_max_ratio <- 2            # extrapolated / interpolated D95 (our rule)
base_digits <- 1              # decimals of the 0.1-degree match with the FRED D95 locations
treat_keep <- "control|ambient|none|unmanipulated|natural|no treatment|gradient|seasonal"

file_fred <- file.path(paths$roots_raw, "fred4", "FRED4_Entire_Database_2026.csv")
file_rootdata <- file.path(paths$raw, "root_npp_by_depth_wang", "Root Data.csv")
dir_search <- file.path(paths$outputs, "search")
file_refs_rd <- file.path(dir_search, "rooting_depth_refs_in_base.txt")
file_refs_d95 <- file.path(dir_search, "d95_refs_in_base.txt")
file_units <- file.path(paths$derived, "new_sources_units.csv")
file_units_papers <- file.path(paths$derived, "new_sources_papers_units.csv")
dir_raw <- paths$roots_raw

# rooting depth from studies whose depths are not the deepest root
exclude_refs_rooting <- tibble::tribble(
  ~pattern, ~reason,
  "^Jonasson and Callaghan, 1992", "tensile root strength study: 0.7-9.5 cm are not the deepest root"
)

# coordinates that are not in the data files
site_coords <- tibble::tribble(
  ~source, ~site, ~lat, ~lon, ~note,
  "hewitt_2022_cherskiy", "Cherskiy larch stands", 68.7464, 161.4806, "centre of the box of the ADC metadata (68.737-68.756 N, 161.456-161.506 E)",
  "kougarok_ngee", "Kougarok hillslope", 65.1623, -164.8199, "centre of the box of the ESS-DIVE metadata (Kougarok Road MM64)",
  "giacom_2026_cerrado", "Itirapina", -22.2200, -47.8970, "centre of the box of the EIDC metadata",
  "werner_2026_abisko", "Stordalen mire", 68.37, 19.05, "coordinate of Stordalen in the D95 base (Rosswall et al. 1975): the same mire",
  "anaktuvuk_fire_roots", "unburned tundra", 68.93444, -150.27278, "unburned flux tower, LTER site 1171 (Sites sheet of the file)"
)

# RSIP 2022 sources outside the compilation, without the RSIP flags F
# (fine-root profile, depth = sampling limit) and R (review); patterns on the
# Reference column of the RSIP
rsip_keep <- tibble::tribble(
  ~pattern, ~ref,
  "^Brown & Woods 1968", "Brown and Woods 1968",
  "^Dye 1996", "Dye 1996",
  "^Eamus et al\\. 2002", "Eamus et al. 2002",
  "^Ellsworth & Sternberg 2015", "Ellsworth and Sternberg 2015",
  "^February et al\\. 2013", "February et al. 2013",
  "^Fisher et al\\. 2007", "Fisher et al. 2007",
  "^Flombaum & Sala 2012", "Flombaum and Sala 2012",
  "^Frangi & Lugo 1985", "Frangi and Lugo 1985",
  "^Glover et al\\. 2010", "Glover et al. 2010",
  "^Greenland & Kowal 1960", "Greenland and Kowal 1960",
  "^Jackson et al\\. 2002", "Jackson et al. 2002",
  "^Jipp et al\\.? 1998", "Jipp et al. 1998",
  "^Nepstad et al\\. 1994", "Nepstad et al. 1994",
  "^Kellman 1990", "Kellman 1990",
  "^Kenzo et al\\. 2009", "Kenzo et al. 2009",
  "^Laclau et al\\. 2004 2001", "Laclau et al. 2001, 2004",
  "^Laclau et al\\. 2013", "Laclau et al. 2013",
  "^Mooney et al\\. 1980", "Mooney et al. 1980",
  "^Nobel & Franco 1986", "Nobel and Franco 1986",
  "^Roupsard et al\\. 1999", "Roupsard et al. 1999",
  "^Singh 1964", "Singh 1964"
)

# coordinates read in the papers; the Brunei plots (1,900 m from the
# drainage canal; Raczka et al., Ecology, in press) have none published
coords_pending <- tibble::tribble(
  ~source, ~site, ~lat, ~lon, ~where,
  "smith_martin_2020_costa_rica", "Horizontes, Guanacaste", 10.718, -85.594,
  "Smith-Martin et al. 2020, New Phytol, methods (10.718 N, 85.594 W): forest of about 30 years of natural regrowth",
  "brunei_peat_swamp", "plots 1,900 m from the canal", NA_real_, NA_real_,
  "Raczka et al. (Ecology, in press), Dryad qnk98sg0j: no coordinate published"
)

# transcribed values -----------------------------------------------------------

# Freycon et al. 2015, J Trop Ecol 31:13-23: D95 of the Schenk and Jackson
# curve fitted by the authors to the root intersect counts on the pit wall,
# sampling depth fixed at 3 m (Table 4, p. 18); pit coordinates (Table 2,
# p. 15). The pits were dug next to one tree, but the profile counts all
# roots of the wall
freycon <- tibble::tribble(
  ~pit, ~site, ~lat_dms, ~lon_dms, ~c, ~d50_cm, ~d95_cm,
  "Mbaiki 1", "Mbaiki", "3 52 39 N", "17 54 20 E", -1.642, 94, 564,
  "Mbaiki 2", "Mbaiki", "3 53 08 N", "17 54 13 E", -1.390, 58, 482,
  "Ngotto 1", "Ngotto", "4 01 15 N", "17 10 19 E", -1.331, 28, 258,
  "Ngotto 2", "Ngotto", "4 01 40 N", "17 09 36 E", -1.237, 37, 397
)

# Costa et al. 2014, Plant Soil: share (%) of the total root biomass (live
# and dead) per 20-cm layer of 0.7 x 0.7 x 1 m trenches (to 1 m or the
# bedrock), mean of 3 places per soil class x vegetation cover (Table 4,
# p. 8), as 8 class profiles at the centre of their places; the mature
# caatinga of Santa Terezinha (> 60 years, Table 2, p. 6: layers to 60 cm);
# the stands of 18 and 40 years regrow after clearing and stay out
costa_profiles <- tibble::tribble(
  ~class, ~d20, ~d40, ~d60, ~d80, ~d100,
  "L open", 83.7, 13.1, 3.2, 0, 0,
  "L dense", 48.4, 41.8, 9.9, 0, 0,
  "NL open", 53.6, 39.1, 6.2, 1.1, 0,
  "NL dense", 75.7, 20.0, 4.3, 0, 0,
  "NQ open", 18.6, 24.6, 30.1, 19.6, 7.2,
  "NQ dense", 21.9, 23.5, 31.1, 12.3, 11.2,
  "P open", 87.8, 10.8, 1.4, 0, 0,
  "P dense", 27.5, 64.4, 6.3, 1.9, 0,
  "Santa Terezinha mature", 90.0, 9.8, 0.2, NA, NA
)
# places of each class (Table 1, p. 4: first coordinate open, second dense);
# Santa Terezinha: centre of the farm Tamandua (p. 3; the paper prints N,
# but Paraiba is south of the equator)
costa_places <- tibble::tribble(
  ~class, ~place, ~lat_dms, ~lon_dms,
  "L open", "Betania", "8 09 58.53 S", "37 57 35.26 W",
  "L dense", "Betania", "8 09 53.53 S", "37 58 03.66 W",
  "L open", "Carnauba", "7 45 07.00 S", "37 43 31.40 W",
  "L dense", "Carnauba", "7 44 48.00 S", "37 42 39.00 W",
  "L open", "Custodia", "8 14 51.00 S", "37 33 20.40 W",
  "L dense", "Custodia", "8 15 06.90 S", "37 33 42.40 W",
  "NL open", "Itapetim", "7 22 59.48 S", "37 14 04.54 W",
  "NL dense", "Itapetim", "7 23 24.03 S", "37 14 33.68 W",
  "NL open", "Sao Jose do Egito 1", "7 31 01.42 S", "37 21 01.44 W",
  "NL dense", "Sao Jose do Egito 1", "7 29 33.35 S", "37 17 51.29 W",
  "NL open", "Sao Jose do Egito 2", "7 26 21.56 S", "37 23 07.58 W",
  "NL dense", "Sao Jose do Egito 2", "7 26 39.37 S", "37 22 40.54 W",
  "NQ open", "Buique", "8 33 10.10 S", "37 18 23.50 W",
  "NQ dense", "Buique", "8 32 49.90 S", "37 19 17.40 W",
  "NQ open", "Manari", "8 52 59.31 S", "37 42 09.99 W",
  "NQ dense", "Manari", "8 53 07.04 S", "37 42 55.08 W",
  "NQ open", "Tacaratu", "9 06 41.35 S", "38 12 27.68 W",
  "NQ dense", "Tacaratu", "9 04 45.69 S", "38 12 10.44 W",
  "P open", "Arcoverde", "8 26 04.11 S", "37 12 07.61 W",
  "P dense", "Arcoverde", "8 28 53.40 S", "37 12 05.60 W",
  "P open", "Iguaraci", "7 54 26.80 S", "37 27 45.40 W",
  "P dense", "Iguaraci", "7 54 39.90 S", "37 26 44.10 W",
  "P open", "Tuparetama", "7 39 59.77 S", "37 24 37.58 W",
  "P dense", "Tuparetama", "7 37 51.38 S", "37 23 18.87 W",
  "Santa Terezinha mature", "Fazenda Tamandua (PB)", "6 59 43.5 S", "37 19 23 W"
)

# Kajimoto et al. 2003, Plant Soil 255:281-292: vertical depth of the tap
# root of 10 excavated Larix gmelinii (Table 2, p. 285). Tura, central
# Siberia; the paper gives 64 N 100 E, here the Tura experimental site of
# the same group in the Schenk and Jackson profiles (64.30 N, 100.18 E)
kajimoto <- tibble::tribble(
  ~plant, ~value,
  "C1 tree 2", 40, "C1 tree 3", 36, "C1 tree 4", 23, "C1 tree 5", 19, "C1 tree 6", 25,
  "W1 tree 11", 22, "W1 tree 12", 19, "W1 tree 13", 13, "W1 tree 14", 15, "W1 tree 15", 18
)

# Gong et al. 2012, Chin Geogr Sci 22:541-549: root depth of the three shrub
# communities excavated to 5 m (Table 1, p. 544), south edge of the
# Gurbantunggut desert (44 17 N, 87 56 E, p. 542); only rooting depth (the
# D95 profile is only in a figure)
gong <- tibble::tribble(
  ~plant, ~value,
  "Reaumuria soongorica community", 478,
  "Haloxylon ammodendron + R. soongorica", 541,
  "Tamarix ramosissima + R. soongorica", 468
)

# Moreno et al. 2005, Plant Soil 277:153-162: maximum rooting depth in
# dehesas of central-western Spain (Table 1, p. 158; 39 41 N, 6 13 W,
# p. 154); the oats + weeds row (crop) and the aggregate row "herbaceous
# plants" are out; holm oak enters twice (cores and road cuts), as FRED keeps
# one row per method
moreno <- tibble::tribble(
  ~plant, ~value,
  "native grasses (mostly annual)", 80,
  "holm oak (soil cores)", 400,
  "holm oak (road cuts)", 450
)

stop_if_missing(c(file_fred, file_rootdata, file_refs_rd, file_refs_d95))
t1 <- Sys.time()

# helpers ----------------------------------------------------------------------

num <- function(x) suppressWarnings(as.numeric(gsub(",", ".", as.character(x))))
loc_key <- function(lat, lon) paste(round(lat, 4), round(lon, 4))
cell5 <- function(lat, lon) paste(floor(lat / 5), floor(lon / 5))
first_author <- function(x) sub("^([[:alpha:]'-]+).*$", "\\1", trimws(as.character(x)))
year_of <- function(x) ifelse(grepl("[0-9]{4}", x), sub("^.*([0-9]{4}).*$", "\\1", x), NA_character_)
rd2 <- function(file) {
  readr::read_csv2(file, col_types = readr::cols(.default = "c"), show_col_types = FALSE, progress = FALSE)
}
in_refs <- function(author, year, refs) {
  if (is.na(author) || is.na(year) || author == "" || year == "") return(FALSE)
  any(grepl(paste0("\\b", author, "\\b"), refs, ignore.case = TRUE) & grepl(year, refs, fixed = TRUE))
}
coord_of <- function(src, st = NULL) {
  x <- site_coords %>% dplyr::filter(source == src)
  if (!is.null(st)) x <- x %>% dplyr::filter(site == st)
  x
}
pending_xy <- function(src, st = NULL) {
  x <- coords_pending %>% dplyr::filter(source == src)
  if (!is.null(st)) x <- x[match(st, x$site), ]
  x
}
no_coord <- function(lat) ifelse(is.na(lat), "coordinate pending (see coords_pending)", NA_character_)
dms <- function(x) {
  vapply(strsplit(trimws(x), "\\s+"), function(v) {
    s <- as.numeric(v[1]) + as.numeric(v[2]) / 60 + as.numeric(v[3]) / 3600
    if (v[4] %in% c("S", "W")) -s else s
  }, numeric(1))
}

# D95 fit (logistic curve of Schenk and Jackson, total free) and the rules
# of a profile; it uses min_increments and ext_max_ratio of the settings
source(file.path(project_root, "scripts/functions/d95_fit.R"))

# unit rows of a fitted D95 source (.env: the arguments, not columns of fp
# with the same name)
d95_units <- function(fp, source, ref, site, lat, lon, part) {
  fp %>% dplyr::transmute(variable = "d95_extrapolated", source = .env$source, ref = .env$ref,
                          unit_id = as.character(id), site = .env$site, lat = .env$lat, lon = .env$lon,
                          value = d95_ext, unit = "m", depth_cm, part = .env$part, n_inc, d95_int, rmax,
                          d50_ext, complete = last_empty, kept = is.na(reason), reason)
}

# a source that fails is skipped with a warning (its files missing, for
# example); the list of skipped sources is repeated at the end
skipped <- character(0)
safe <- function(label, expr) {
  out <- tryCatch(expr, error = function(e) {
    warning("source skipped, ", label, ": ", conditionMessage(e), call. = FALSE)
    skipped <<- c(skipped, label)
    NULL
  })
  if (!is.null(out)) message(format(Sys.time(), "%H:%M:%S"), " ", label, ": ", nrow(out), " units")
  out
}

# check of the fit code --------------------------------------------------------
# the layer fractions of Root Data.csv come from the fitted curve of each
# profile (they sum to less than 1 when roots go below 2 m), so refitting
# them must give back the published extrapolated D95 (profiles with D95 up
# to 1.5 m, almost all roots within the 2 m of the fractions)

rdat <- readr::read_csv(file_rootdata, locale = readr::locale(encoding = "latin1"), na = c("-999", "NA", ""),
                        show_col_types = FALSE)
fr_cols <- c("fr0-0.2", "fr0.2-0.4", "fr0.4-0.6", "fr0.6-0.8", "fr0.8-1", "fr1-1.5", "fr1.5-2")
fr_bottom <- c(0.2, 0.4, 0.6, 0.8, 1, 1.5, 2)
chk <- rdat %>% dplyr::filter(!is.na(D95_extrapolated), D95_extrapolated <= 1.5)
chk_d95 <- vapply(seq_len(nrow(chk)), function(i) {
  fit_sj(fr_bottom, as.numeric(unlist(chk[i, fr_cols])))[["d95_ext"]]
}, numeric(1))
message("fit check on ", nrow(chk), " Schenk and Jackson profiles: Spearman ",
        round(stats::cor(chk_d95, chk$D95_extrapolated, method = "spearman", use = "complete.obs"), 3),
        " | median |refit - published| / published ",
        round(stats::median(abs(chk_d95 - chk$D95_extrapolated) / chk$D95_extrapolated, na.rm = TRUE), 3))
# expected: Spearman about 1 and median error about 0.01 (values are
# published with 2 decimals); a worse result means the fit is wrong and the
# D95 of the fitted sources below should not be used

refs_rd <- readLines(file_refs_rd, warn = FALSE, encoding = "UTF-8")
refs_d95 <- readLines(file_refs_d95, warn = FALSE, encoding = "UTF-8")

# FRED D95 locations -----------------------------------------------------------
# the FRED rows with an interpolated or extrapolated D95 or D50 after the
# base filters (in situ, coordinate, no duplicate flag, no treated plot):
# the rows of d95_rows.csv of 03_depth_d95_table.R, computed here so that
# this script does not wait for that one

num_fred <- function(x) suppressWarnings(as.numeric(x))
fr <- readr::read_csv(file_fred, col_types = readr::cols(.default = "c"),
                      col_select = dplyr::all_of(c("F00001", "F01185", "F01186", "F01156", "F00010", "F01159",
                                                   "F00957", "F00958", "F00959", "F00960")),
                      progress = FALSE)
fr <- fr[grepl("^[0-9]", fr$F00001), ]
fred_d95 <- tibble::tibble(
  lat = num_fred(fr$F01185), lon = num_fred(fr$F01186), insitu = tolower(fr$F01156) %in% "in situ",
  trt = fr$F01159, dup = fr$F00010, d50_int = num_fred(fr$F00957), d95_int = num_fred(fr$F00958),
  d50_ext = num_fred(fr$F00959), d95_ext = num_fred(fr$F00960)
) %>%
  dplyr::filter(insitu, !is.na(lat), !is.na(lon), abs(lat) <= 90, abs(lon) <= 180,
                is.na(dup) | dup == "", is.na(trt) | grepl(treat_keep, tolower(trt)),
                !is.na(d95_int) | !is.na(d95_ext) | !is.na(d50_int) | !is.na(d50_ext))
base01 <- unique(paste(round(fred_d95$lat, base_digits), round(fred_d95$lon, base_digits)))
rm(fr)
message("FRED D95 rows (base filters): ", nrow(fred_d95), " in ", length(base01), " cells of 0.1 degree")

# rooting depth, file sources --------------------------------------------------

u_rsip <- safe("rsip_2022", {
  rsip <- readr::read_csv(file.path(dir_raw, "rsip_2022", "hf426-01-rsip.csv"), locale = readr::locale(encoding = "latin1"),
                          col_types = readr::cols(.default = "c"), show_col_types = FALSE)
  rsip$keep_ref <- NA_character_
  for (i in seq_len(nrow(rsip_keep))) {
    k <- is.na(rsip$keep_ref) & grepl(rsip_keep$pattern[i], rsip$Reference)
    rsip$keep_ref[k] <- rsip_keep$ref[i]
  }
  # second look: first author and year anywhere in the list of references
  # already in the compilation (printed only; the list of RSIP sources was
  # cleaned by hand)
  chk_ref <- rsip_keep %>%
    dplyr::mutate(author = first_author(ref), year = year_of(ref),
                  rows = vapply(ref, function(r) sum(rsip$keep_ref %in% r), integer(1)),
                  name_year_in_base = mapply(in_refs, author, year, MoreArgs = list(refs = refs_rd)))
  message("RSIP sources kept (rows; first author and year found in the compilation?):")
  print(as.data.frame(chk_ref %>% dplyr::select(ref, rows, name_year_in_base)), right = FALSE)
  rsip %>%
    dplyr::filter(!is.na(keep_ref)) %>%
    dplyr::transmute(variable = "rooting_depth", source = "rsip_2022", ref = keep_ref,
                     unit_id = paste(ID, Species), site = Location, lat = num(Lat), lon = num(Long),
                     value = 100 * num(Dr), unit = "cm", part = "plant") %>%
    dplyr::mutate(reason = dplyr::case_when(
      is.na(lat) | is.na(lon) ~ "no coordinate",
      is.na(value) | value <= 0 | value > rooting_depth_cap ~ "no depth or outside (0, 7000] cm",
      TRUE ~ NA_character_), kept = is.na(reason))
})

u_hewitt <- safe("hewitt_2022_cherskiy", {
  xy <- coord_of("hewitt_2022_cherskiy")
  readr::read_csv(file.path(dir_raw, "hewitt_2022_cherskiy", "Hewitt_TTE_Sept_depths.csv"),
                  col_types = readr::cols(.default = "c"), show_col_types = FALSE) %>%
    dplyr::transmute(variable = "rooting_depth", source = "hewitt_2022_cherskiy",
                     ref = "Hewitt et al. 2022 (ADC doi:10.18739/A2000018G)", unit_id = site, site = xy$site,
                     lat = xy$lat, lon = xy$lon, value = num(max.root.observed), unit = "cm",
                     part = "stand (deepest root observed)") %>%
    dplyr::mutate(reason = ifelse(is.na(value) | value <= 0, "no depth", NA_character_), kept = is.na(reason))
})

u_ali <- safe("ali_2015_korea", {
  ln <- readLines(file.path(dir_raw, "ali_2015_korea", "pangaea_848654.tab"), warn = FALSE, encoding = "UTF-8")
  k <- which(grepl("^\\*/", ln))[1]
  ali <- utils::read.delim(text = ln[(k + 1):length(ln)], check.names = FALSE, stringsAsFactors = FALSE)
  # plots of one catchment (Haean): one location at the mean coordinate
  ali %>%
    dplyr::transmute(variable = "rooting_depth", source = "ali_2015_korea",
                     ref = "Ali et al. 2015 (PANGAEA doi:10.1594/PANGAEA.848654)",
                     unit_id = paste(ID, Species, dplyr::row_number()), site = "Haean catchment",
                     lat = mean(num(Latitude), na.rm = TRUE), lon = mean(num(Longitude), na.rm = TRUE),
                     value = num(`Root l [cm]`), unit = "cm", part = "plant (field margins)") %>%
    dplyr::mutate(reason = ifelse(is.na(value) | value <= 0, "no depth", NA_character_), kept = is.na(reason))
})

u_iversen <- safe("iversen_tundra_roots", {
  # about 100 unnamed flag columns: their renaming message is silenced
  iv <- suppressMessages(readr::read_csv(file.path(dir_raw, "iversen_tundra_roots",
                                                   "Plant_roots_in_arctic_tundra_20140827.csv"),
                                         col_types = readr::cols(.default = "c"), show_col_types = FALSE))
  excl_of <- function(ref) {
    hit <- rep(NA_character_, length(ref))
    for (i in seq_len(nrow(exclude_refs_rooting))) {
      k <- is.na(hit) & grepl(exclude_refs_rooting$pattern[i], ref)
      hit[k] <- exclude_refs_rooting$reason[i]
    }
    hit
  }
  iv %>%
    dplyr::mutate(value = num(Maximum_rooting_depth_cm)) %>%
    dplyr::filter(!is.na(value)) %>%
    dplyr::mutate(author = first_author(Author_year), year = Publication_year,
                  in_base = mapply(in_refs, author, year, MoreArgs = list(refs = refs_rd)),
                  excluded = excl_of(Author_year)) %>%
    dplyr::transmute(variable = "rooting_depth", source = "iversen_tundra_roots", ref = Author_year,
                     unit_id = paste(Study, Species, dplyr::row_number()), site = Location_Place,
                     lat = num(Latitude_Decimal), lon = num(Longitude_Decimal), value, unit = "cm",
                     part = "plant",
                     reason = dplyr::case_when(
                       Review_paper %in% "1" ~ "review",
                       Pot_Tiller %in% "1" ~ "pot or tiller",
                       !(is.na(Experimental_manipulation) | Experimental_manipulation %in% c("", "0")) ~
                         "experimental manipulation",
                       !is.na(excluded) ~ excluded,
                       in_base ~ "reference in the base",
                       is.na(lat) | is.na(lon) ~ "no coordinate",
                       value <= 0 | value > rooting_depth_cap ~ "outside (0, 7000] cm",
                       TRUE ~ NA_character_),
                     kept = is.na(reason))
})

# D95, file sources ------------------------------------------------------------

u_sj <- safe("schenk_jackson_root_data", {
  rdat %>%
    dplyr::mutate(author = first_author(Reference), year = year_of(Reference),
                  in_loc = paste(round(Latitude, base_digits), round(Longitude, base_digits)) %in% base01,
                  in_ref = mapply(in_refs, author, year, MoreArgs = list(refs = refs_d95))) %>%
    dplyr::transmute(variable = "d95_extrapolated", source = "schenk_jackson_root_data", ref = Reference,
                     unit_id = as.character(Code), site = location, lat = Latitude, lon = Longitude,
                     value = D95_extrapolated, unit = "m", depth_cm = 100 * Sampdepth,
                     part = ifelse(MaxDiameter %in% "Total", "total roots", paste0("roots <= ", MaxDiameter, " mm")),
                     d95_int = D95, d50_ext = D50_extrapolated, complete = Sampmax %in% "yes",
                     reason = dplyr::case_when(
                       in_loc ~ "location in the D95 base (0.1 degree)",
                       in_ref ~ "reference in the D95 base",
                       Anthropogenic %in% "Y" ~ "anthropogenic (Schenk and Jackson flag)",
                       is.na(value) ~ "no extrapolated D95",
                       TRUE ~ NA_character_),
                     kept = is.na(reason))
})

# NEON megapit (DP1.10066.001): increments of each pit profile
dir_n66 <- file.path(dir_raw, "neon_dp1_10066")
n_inc <- rd2(file.path(dir_n66, "mpr_perdepthincrement.csv")) %>%
  dplyr::transmute(siteID, pitProfileID, depthIncrementID, top = num(topDepth), bottom = num(bottomDepth)) %>%
  dplyr::distinct(depthIncrementID, .keep_all = TRUE)
n_smp <- rd2(file.path(dir_n66, "mpr_perrootsample.csv")) %>%
  dplyr::transmute(depthIncrementID, status = rootStatus, size = sizeCategory, mass = num(incrementRootBiomass))
pit_xy <- rd2(file.path(dir_n66, "mpr_perpitprofile.csv")) %>%
  dplyr::group_by(siteID) %>%
  dplyr::summarise(lat = mean(num(decimalLatitude), na.rm = TRUE), lon = mean(num(decimalLongitude), na.rm = TRUE),
                   .groups = "drop")

u_neon_d95 <- safe("neon_dp1_10066", {
  live <- n_smp %>% dplyr::filter(status %in% "live") %>%
    dplyr::group_by(depthIncrementID) %>% dplyr::summarise(mass = sum(mass, na.rm = TRUE), .groups = "drop")
  # every increment of the profile enters; one without live roots counts 0
  fp <- n_inc %>% dplyr::left_join(live, by = "depthIncrementID") %>%
    dplyr::transmute(id = pitProfileID, bottom_cm = bottom, mass = dplyr::coalesce(mass, 0)) %>%
    fit_profiles() %>%
    dplyr::mutate(siteID = sub("\\..*$", "", id)) %>%
    dplyr::left_join(pit_xy, by = "siteID")
  d95_units(fp, "neon_dp1_10066", "NEON megapit DP1.10066.001 (RELEASE-2026)", fp$siteID, fp$lat, fp$lon,
            "live roots, all sizes")
})

u_eml <- safe("eight_mile_lake_2015", {
  em <- readr::read_csv(file.path(dir_raw, "eight_mile_lake_2015", "DRP_EML_2015_root_012218.csv"),
                        col_types = readr::cols(.default = "c"), show_col_types = FALSE)
  xy <- readr::read_csv(file.path(dir_raw, "eight_mile_lake_2015", "DRP_EML_siteGPS.csv"),
                        col_types = readr::cols(.default = "c"), show_col_types = FALSE)
  # segments of each core from all rows (rhizomes included), root mass
  # without rhizomes (stems), 0 where a segment had none
  seg <- em %>% dplyr::distinct(plot, bottom = num(max.depth.sample.cm))
  roots <- em %>% dplyr::filter(grepl("root", size.class), !grepl("rhizome", size.class)) %>%
    dplyr::group_by(plot, bottom = num(max.depth.sample.cm)) %>%
    dplyr::summarise(mass = sum(num(`dry_g_m-2`), na.rm = TRUE), .groups = "drop")
  fp <- seg %>% dplyr::left_join(roots, by = c("plot", "bottom")) %>%
    dplyr::transmute(id = plot, bottom_cm = bottom, mass = dplyr::coalesce(mass, 0)) %>%
    fit_profiles()
  d95_units(fp, "eight_mile_lake_2015", "Eight Mile Lake 2015 (ADC doi:10.18739/A2K06X08R)", "Eight Mile Lake",
            mean(num(xy$lat), na.rm = TRUE), mean(num(xy$long), na.rm = TRUE), "roots < 2 and > 2 mm, without rhizomes")
})

u_kougarok <- safe("kougarok_ngee", {
  xy <- coord_of("kougarok_ngee")
  fp <- readr::read_csv(file.path(dir_raw, "kougarok_ngee", "NGEEArctic_Kougarok2016_FineRoots_v1.csv"),
                        col_types = readr::cols(.default = "c"), show_col_types = FALSE) %>%
    dplyr::transmute(id = paste(PlotID, CoreRep), bottom_cm = num(DepthBottom_cm), mass = num(FineRootBiomass_gperm2)) %>%
    dplyr::filter(!is.na(mass), mass >= 0) %>%
    fit_profiles()
  d95_units(fp, "kougarok_ngee", "Salmon et al. 2020, NGEE Arctic Kougarok (ESS-DIVE doi:10.5440/1735941)",
            xy$site, xy$lat, xy$lon, "live fine roots (cores to permafrost or rock)")
})

# Cordeiro et al. 2024 (Panama): per plot, 10-cm increments to 120 cm
u_cordeiro_d95 <- safe("cordeiro_2024_panama", {
  sites <- readr::read_csv(file.path(dir_raw, "cordeiro_2024_panama", "4__Sites_information.csv"), skip = 1,
                           col_types = readr::cols(.default = "c"), show_col_types = FALSE) %>%
    dplyr::filter(!is.na(Site), Site != "") %>%
    dplyr::transmute(Site, lat = num(`Latitude North`), lon = num(`Longitude East`))
  cor_d <- readr::read_csv(file.path(dir_raw, "cordeiro_2024_panama", "1__Dataset.csv"), skip = 1,
                           col_types = readr::cols(.default = "c"), show_col_types = FALSE) %>%
    dplyr::filter(!is.na(Site), Site %in% sites$Site) %>%
    dplyr::mutate(top = num(sub("^\\s*([0-9.]+)\\s*-.*$", "\\1", `Depth interval`)),
                  bottom = num(sub("^\\s*[0-9.]+\\s*-\\s*([0-9.]+).*$", "\\1", `Depth interval`)),
                  live = num(`Live fine root biomass (g)`), dead = num(`Dead fine root biomass (g)`),
                  coarse = num(`Coarse root biomass (g)`)) %>%
    dplyr::left_join(sites, by = "Site")
  fp <- cor_d %>% dplyr::transmute(id = paste(Site, Plot), bottom_cm = bottom,
                                   mass = dplyr::coalesce(live, 0) + dplyr::coalesce(coarse, 0)) %>%
    dplyr::group_by(id, bottom_cm) %>% dplyr::summarise(mass = sum(mass), .groups = "drop") %>%
    fit_profiles() %>%
    dplyr::mutate(Site = sub(" .*$", "", id)) %>%
    dplyr::left_join(cor_d %>% dplyr::distinct(Site, lat, lon), by = "Site")
  d95_units(fp, "cordeiro_2024_panama", "Cordeiro et al. 2024 (ESS-DIVE doi:10.15485/2446720)", fp$Site,
            fp$lat, fp$lon, "live fine and coarse roots")
})

u_lestradic <- safe("le_stradic_2025_cerrado", {
  rdl <- function(f) {
    x <- utils::read.delim(f, check.names = FALSE, stringsAsFactors = FALSE, strip.white = TRUE)
    names(x) <- trimws(gsub('"', "", names(x)))
    x[] <- lapply(x, function(v) trimws(gsub('"', "", as.character(v))))
    x
  }
  xy <- rdl(file.path(dir_raw, "le_stradic_2025_cerrado", "Sampling_data.txt")) %>%
    dplyr::filter(vegetation == "campo_sujo") %>%
    dplyr::group_by(site = tolower(site)) %>%
    dplyr::summarise(area = area[1], lat = mean(num(lat)), lon = mean(num(lon)), .groups = "drop")
  # non-invaded open savanna only; absorptive + transport roots, g/m3 in
  # 10-cm layers (depth = bottom of the layer)
  fp <- rdl(file.path(dir_raw, "le_stradic_2025_cerrado", "root_along_depth.txt")) %>%
    dplyr::filter(vegetation == "campo_sujo") %>%
    dplyr::transmute(site = tolower(site), id = paste(tolower(site), gsub("_", "", plot)), bottom_cm = num(depth),
                     mass = rowSums(cbind(num(DW_abs_total_g_m3), num(DW_trans_total_g_m3)), na.rm = TRUE) * 0.1)
  fp2 <- fp %>% dplyr::select(id, bottom_cm, mass) %>% fit_profiles() %>%
    dplyr::left_join(fp %>% dplyr::distinct(id, site), by = "id") %>%
    dplyr::left_join(xy, by = "site")
  d95_units(fp2, "le_stradic_2025_cerrado", "Le Stradic et al. 2025 (Zenodo 14947049)",
            paste(fp2$area, fp2$site), fp2$lat, fp2$lon, "all roots (absorptive + transport)")
  # note (2026-12-01, external review): both classes of this source are fine
  # roots (< 2 mm) in its metadata, so "all roots" in the part label means the two
  # fine-root classes, not coarse roots; the label stays (internal units table,
  # not printed in any published table)
})

u_giacom <- safe("giacom_2026_cerrado", {
  xy <- coord_of("giacom_2026_cerrado")
  zf <- file.path(dir_raw, "giacom_2026_cerrado", "eidc_fe698eec.zip")
  fp <- readr::read_csv(unz(zf, "data/root_biomass.csv"), col_types = readr::cols(.default = "c"), show_col_types = FALSE) %>%
    dplyr::filter(vegetation == "NAT") %>%
    dplyr::group_by(id = paste(patch, plot), bottom_cm = num(sub("^.*-", "", depth))) %>%
    dplyr::summarise(mass = sum(num(biomass), na.rm = TRUE), .groups = "drop") %>%
    fit_profiles()
  d95_units(fp, "giacom_2026_cerrado", "Giacom et al. 2026 (EIDC doi:10.5285/fe698eec-2868-43bf-8029-faa823a6f7d9)",
            xy$site, xy$lat, xy$lon, "fine and coarse roots, native savanna")
})

u_abisko <- safe("werner_2026_abisko", {
  xy <- coord_of("werner_2026_abisko")
  zf <- file.path(dir_raw, "werner_2026_abisko", "doi_10_5061_dryad_mw6m906cr__v20260910.zip")
  # total roots in g/m3 per 10-cm layer down to the frozen layer; Depth is
  # negative (-10 = 0-10 cm)
  fp <- readr::read_delim(unz(zf, "rootsoil.csv"), delim = ";", col_types = readr::cols(.default = "c"),
                          show_col_types = FALSE) %>%
    dplyr::transmute(id = Plot, bottom_cm = -num(Depth), mass = num(totrootm3) * 0.1) %>%
    dplyr::filter(!is.na(mass)) %>%
    fit_profiles()
  d95_units(fp, "werner_2026_abisko", "Abisko permafrost peatland (Dryad doi:10.5061/dryad.mw6m906cr)",
            xy$site, xy$lat, xy$lon, "total roots to the frozen layer")
})

u_anaktuvuk <- safe("anaktuvuk_fire_roots", {
  xy <- coord_of("anaktuvuk_fire_roots")
  # unburned control only. "Depth (cm)" behaves as the thickness of the
  # increment (mineral bin 15-37 has 22), so the bottoms are the cumulative
  # thickness: organic layer first, then the mineral one
  an <- readxl::read_excel(file.path(dir_raw, "anaktuvuk_fire_roots", "2011ARF_RootBiomassCN_ByDepth.xlsx"),
                           sheet = "Roots")
  fp <- an %>%
    dplyr::filter(`Fire disturbance` %in% "Unburned") %>%
    dplyr::mutate(id = paste(Transect, Plot), layer_order = ifelse(Layer %in% "Organic", 1, 2),
                  bin_top = num(sub("^([0-9.]+).*$", "\\1", `Depth bin (cm)`)), thick = num(`Depth (cm)`),
                  mass = num(`Total root biomass (g/m2)`)) %>%
    dplyr::filter(!is.na(thick), thick > 0) %>%
    dplyr::arrange(id, layer_order, bin_top) %>%
    dplyr::group_by(id) %>%
    dplyr::mutate(bottom_cm = cumsum(thick)) %>%
    dplyr::ungroup() %>%
    dplyr::select(id, bottom_cm, mass) %>%
    fit_profiles()
  d95_units(fp, "anaktuvuk_fire_roots", "Anaktuvuk River Fire 2011, unburned (knb-lter-arc.10202)",
            xy$site, xy$lat, xy$lon, "total roots, organic and mineral layers")
})

# transcribed sources ----------------------------------------------------------

# the D95 of Freycon follows from c and D50 (D95 = D50 * 19^(-1/c)); the
# printed difference checks the transcription (expected: a few cm, rounding)
message("Freycon: D95 of Table 4 minus D50 * 19^(-1/c) (cm): ",
        paste(round(freycon$d95_cm - freycon$d50_cm * 19^(-1 / freycon$c)), collapse = ", "))
u_freycon <- freycon %>%
  dplyr::mutate(lat_pit = dms(lat_dms), lon_pit = dms(lon_dms)) %>%
  dplyr::group_by(site) %>%
  dplyr::mutate(lat = mean(lat_pit), lon = mean(lon_pit)) %>%
  dplyr::ungroup() %>%
  dplyr::transmute(variable = "d95_extrapolated", source = "freycon_2015",
                   ref = "Freycon et al. 2015, J Trop Ecol 31:13 (Table 4)", unit_id = pit, site, lat, lon,
                   value = d95_cm / 100, unit = "m", depth_cm = 300, d50_ext = d50_cm / 100,
                   part = "root intersect counts on the pit wall (all diameters)", reason = NA_character_, kept = TRUE)

costa_xy <- costa_places %>%
  dplyr::mutate(lat = dms(lat_dms), lon = dms(lon_dms)) %>%
  dplyr::group_by(class) %>%
  dplyr::summarise(lat = mean(lat), lon = mean(lon), places = paste(place, collapse = ", "), .groups = "drop")
fp_costa <- costa_profiles %>%
  tidyr::pivot_longer(-class, names_to = "layer", values_to = "mass") %>%
  dplyr::transmute(id = class, bottom_cm = num(sub("^d", "", layer)), mass) %>%
  fit_profiles() %>%
  dplyr::left_join(costa_xy, by = c("id" = "class"))
u_costa <- fp_costa %>%
  dplyr::transmute(variable = "d95_extrapolated", source = "costa_2014",
                   ref = "Costa et al. 2014, Plant Soil (Tables 1, 2 and 4)", unit_id = id,
                   site = paste(id, "-", places), lat, lon, value = d95_ext, unit = "m",
                   depth_cm = ifelse(grepl("Santa Terezinha", id), 60, 100),
                   part = "total roots, live and dead", n_inc, d95_int, rmax, d50_ext, complete = last_empty, reason,
                   kept = is.na(reason))

u_brunei_d95 <- safe("brunei_peat_swamp", {
  zf <- file.path(dir_raw, "brunei_peat_swamp", "doi_10_5061_dryad_qnk98sg0j__v20260925.zip")
  br <- readr::read_csv(unz(zf, "allrootdata.csv"), col_types = readr::cols(.default = "c"), show_col_types = FALSE)
  xy <- pending_xy("brunei_peat_swamp")
  # plots 1,900 m from the canal; depth 1-4 = 0-10, 10-50, 50-100 and
  # 100-150 cm; fine root biomass (g/m2 of the layer)
  br %>%
    dplyr::filter(num(distancenum) == 1900) %>%
    dplyr::transmute(id = paste("transect", transect), bottom_cm = c(10, 50, 100, 150)[num(depth)], mass = num(fine)) %>%
    fit_profiles() %>%
    dplyr::transmute(variable = "d95_extrapolated", source = "brunei_peat_swamp",
                     ref = "Brunei peat swamp (Dryad doi:10.5061/dryad.qnk98sg0j)", unit_id = id, site = xy$site,
                     lat = xy$lat, lon = xy$lon, value = d95_ext, unit = "m", depth_cm, part = "live fine roots",
                     n_inc, d95_int, rmax, d50_ext, complete = last_empty,
                     reason = dplyr::coalesce(reason, no_coord(xy$lat)), kept = is.na(reason))
})

u_rd_papers <- dplyr::bind_rows(
  kajimoto %>% dplyr::mutate(source = "kajimoto_2003", ref = "Kajimoto et al. 2003, Plant Soil 255:281 (Table 2)",
                             site = "Tura, central Siberia", lat = 64.30, lon = 100.18,
                             part = "tap root of excavated Larix gmelinii"),
  gong %>% dplyr::mutate(source = "gong_2012", ref = "Gong et al. 2012, Chin Geogr Sci 22:541 (Table 1)",
                         site = "Gurbantunggut desert, south edge", lat = dms("44 17 0 N"), lon = dms("87 56 0 E"),
                         part = "deepest root of the excavated community (5-m profiles)"),
  moreno %>% dplyr::mutate(source = "moreno_2005", ref = "Moreno et al. 2005, Plant Soil 277:153 (Table 1)",
                           site = "dehesas Cerro Lobato and Sotillo", lat = dms("39 41 0 N"), lon = dms("6 13 0 W"),
                           part = "maximum rooting depth of the plant type")
) %>%
  dplyr::transmute(variable = "rooting_depth", source, ref, unit_id = plant, site, lat, lon, value, unit = "cm",
                   part, reason = NA_character_, kept = TRUE)

u_smith <- safe("smith_martin_2020_costa_rica", {
  zf <- file.path(dir_raw, "smith_martin_2020_costa_rica", "doi_10_5061_dryad_6djh9w0x4__v20191120.zip")
  sm <- readr::read_csv(unz(zf, "Horizontes_liana_tree_biomass.csv"), col_types = readr::cols(.default = "c"),
                        show_col_types = FALSE)
  names(sm) <- trimws(names(sm))
  xy <- pending_xy("smith_martin_2020_costa_rica")
  # adult plants only: the others are 1-2 years old
  sm %>%
    dplyr::filter(MatureJuvenile %in% "mature") %>%
    dplyr::transmute(variable = "rooting_depth", source = "smith_martin_2020_costa_rica",
                     ref = "Smith-Martin et al. 2020 (Dryad doi:10.5061/dryad.6djh9w0x4)",
                     unit_id = paste(Individual_ID, Species, Growth_Form), site = xy$site, lat = xy$lat, lon = xy$lon,
                     value = num(MaxRootDepth_cm), unit = "cm", part = "excavated adult plant",
                     reason = dplyr::case_when(is.na(value) ~ "no depth", TRUE ~ no_coord(xy$lat)),
                     kept = is.na(reason))
})

# all units --------------------------------------------------------------------

add_keys <- function(u) {
  u %>% dplyr::mutate(loc = ifelse(is.na(lat) | is.na(lon), NA_character_, loc_key(lat, lon)),
                      cell = ifelse(is.na(lat) | is.na(lon), NA_character_, cell5(lat, lon)))
}
out_cols <- c("variable", "source", "ref", "unit_id", "site", "lat", "lon", "loc", "cell", "value", "unit",
              "depth_cm", "part", "n_inc", "d95_int", "rmax", "kept", "reason", "complete", "d50_ext")
units <- dplyr::bind_rows(u_rsip, u_hewitt, u_ali, u_iversen, u_sj, u_neon_d95, u_eml, u_kougarok,
                          u_cordeiro_d95, u_lestradic, u_giacom, u_abisko, u_anaktuvuk) %>%
  add_keys()
units_papers <- dplyr::bind_rows(u_freycon, u_costa, u_brunei_d95, u_rd_papers, u_smith) %>%
  add_keys()

ensure_dir(paths$derived)
readr::write_excel_csv2(units %>% dplyr::select(dplyr::any_of(out_cols)), file_units, na = "")
readr::write_excel_csv2(units_papers %>% dplyr::select(dplyr::any_of(out_cols)), file_units_papers, na = "")

# check ------------------------------------------------------------------------
# expected: the fit check above near 1 and 0; the Brunei profiles left out
# ("coordinate pending"); what the kept units add to the chapter table is
# counted by 03_depth_d95_table.R (42 rooting-depth locations from these
# sources, 32 of them from RSIP)

all_units <- dplyr::bind_rows(units, units_papers)
by_src <- all_units %>%
  dplyr::group_by(variable, source) %>%
  # the median and the locations before "kept" is replaced by its count
  dplyr::summarise(units = dplyr::n(), median_value = stats::median(value[kept], na.rm = TRUE),
                   locations = dplyr::n_distinct(loc[kept & !is.na(loc)]), kept = sum(kept), .groups = "drop")
message("units, kept units and locations by source (value: cm or m):")
print(as.data.frame(by_src), right = FALSE)
message("why units were left out:")
print(as.data.frame(all_units %>% dplyr::filter(!kept) %>% dplyr::count(variable, source, reason)), right = FALSE)
message("D95 of the fitted profiles kept: extrapolated / interpolated and D95 / sampled depth:")
print(as.data.frame(all_units %>%
                      dplyr::filter(variable == "d95_extrapolated", kept, !is.na(d95_int)) %>%
                      dplyr::group_by(source) %>%
                      dplyr::summarise(profiles = dplyr::n(), ext_over_int = stats::median(value / d95_int),
                                       d95_over_depth = stats::median(100 * value / depth_cm),
                                       max_d95_over_depth = max(100 * value / depth_cm), .groups = "drop")),
      right = FALSE)
message("Costa et al. 2014 profiles (D95 extrapolated and interpolated, m):")
print(as.data.frame(fp_costa %>% dplyr::transmute(class = id, d95_ext = round(d95_ext, 2), d95_int = round(d95_int, 2),
                                                  ratio = round(d95_ext / d95_int, 2), reason)), right = FALSE)
if (length(skipped) > 0) warning("sources skipped: ", paste(skipped, collapse = ", "))
message("outputs: ", file_units, ", ", file_units_papers)
message("elapsed: ", format(Sys.time() - t1))
