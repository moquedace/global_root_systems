rm(list = ls()); gc()

# global representations of roots: downloads, manual inputs, and the values
# of the two biomass products and the overlap flags at the ratio sites
#
# The representations are tested as predictors of the roots measured at
# each site, which is how they are used (02_benchmark.R). This script
# gathers them:
# - downloads, checked against the repository (md5, or size where the
#   record gives none):
#     Lusk et al. 2026 (Zenodo 14646322, CC BY 4.0): X6 rooting depth, 1 km
#       community means of TRY species values (band 3 is its own AOA mask)
#     Han et al. 2025 (Zenodo 15361409, CC BY 4.0): History.rar with the
#       2015 maps of 13 plant functional types (estimate and uncertainty
#       index of each, 26 NetCDF, 0.05 degree); the SSP scenarios are not
#       needed. Extracted with libarchive (package archive)
#     Stocker et al. 2023 (Zenodo 10885724, the same zroot_cwd80.nc as v1.0,
#       record 5515246): zroot_cwd80.nc (apparent rooting depth, mm) and
#       cwdx80.nc (rooting-zone water storage capacity, mm), 0.05 degree;
#       cwdx80.nc is read by 06_applications/01_water_balance.R
# - manual inputs (listed with their folder at the end): the maps of Fan et
#   al. 2017 (sent by the authors; the portal of the article was not
#   accessible), ISLSCP II (Earthdata login), the Huang et al. 2021 zip
#   (figshare) and the Earth Engine export of gee/ma2021_sample_points.js
#   (Ma et al. 2021 at the ratio sites)
# - root:shoot ratio sites (one row per site with a measured ratio):
#     overlap flags: the site is within 0.01 degree (both axes) of a row of
#       the training tables of Ma et al. 2021 (their GitHub table), Ding et
#       al. 2025 (Rootshoot_source.csv: the Ma 2021, Huang 2021 and Guo 2022
#       compilations) or Huang et al. 2021 (their site table); matching by
#       study is not possible (Ma 2021 has no study per record)
#     ratios of two products: Huang et al. 2021, forest root over shoot
#       biomass per grid area (AROOT / ASHOOT, 1 km), and Spawn et al. 2020,
#       biomass_bgb_carbon_2010 / biomass_agb_carbon_2010 of the stack at
#       250 m (the values extracted with the covariates); non-positive values
#       as NA
#     the Huang netCDF coordinates are the north-west corners of the cells,
#       not the centres GDAL reads (five windows checked against the ESA
#       land cover): the grid is set to -180 to 180, -56 to 90, half a cell
#       east and south of the GDAL reading
#   Ding et al. 2025 and Ma et al. 2021 deposited no ratio map readable as
#   a file: they enter only the flags (Ma 2021 through Earth Engine, below)
#
# usage: source("scripts/05_representations/01_products_at_sites.R") from
#   the project root, after 02_responses (the ratio table and the Ma 2021 and
#   Ding 2025 tables) and 03_modeling/01_extract_covariates.R
# cost: a few GB of downloads; minutes after them
# rerunnable: a file with the md5 (or size) of the repository is not
#   downloaded again; the site table is always rebuilt.
#
# inputs:  Zenodo records above, into paths$roots_raw/lusk_2026, han_2025 and
#            stocker_2023
#          paths$derived/responses_candidates.csv,
#            responses_candidates_sources.csv, covariates_candidates_250m.csv
#            (02_responses/04_root_shoot_ratio.R, 03_modeling/
#            01_extract_covariates.R)
#          paths$roots_raw/ma_2021_root_shoot/Compiled_root_shoot_ratio_
#            table_of_forest_shrubland_and_grassland.csv and
#            ding_2025_root_shoot/extracted/data_code/RS_data/
#            Rootshoot_source.csv (02_responses/01_download_sources.R)
#          paths$roots_raw/huang_2021/data_code_to_submit.zip (manual)
# outputs: paths$roots_raw/lusk_2026/, han_2025/ (History.rar, the text of
#            the data, the 2015 NetCDF in History/), stocker_2023/
#          paths$derived/rmf_benchmark/benchmark_points.csv: per ratio site,
#            sample_id, latitude, longitude, obs (log ratio), sources, study,
#            in_ma2021, in_ding2025, in_huang2021, tropics, huang_ratio,
#            spawn_ratio
# supports: Methods "Global representations" (the products, their grids and
#   the overlap flag within 0.01 degree); Fig. 1 and the Results on the
#   representations (through 02_benchmark.R); Data availability (maps of Fan
#   et al. obtained from the authors)

library(dplyr)
library(readr)
library(tibble)
library(terra)
library(archive)

source(file.path(getOption("root_systems.root", "."), "scripts/00_config.R"))

options(timeout = 7200, scipen = 999)

# settings -------------------------------------------------------------------

# files and md5 of the Zenodo API; Lusk et al. 2026 by size (no md5 used)
files <- tibble::tribble(
  ~source, ~record, ~file, ~md5, ~bytes,
  "lusk_2026", "14646322", "X6_mean_Shrub_Tree_Grass_1km.tif", NA_character_, 538703951,
  "han_2025", "15361409", "History.rar", "a3ddf1a20334ada08b5525cecd82cb3c", NA_real_,
  "han_2025", "15361409", "Data Information for the rooting depth.txt", "40db10ffa28cbd43c3294e788cda771b", NA_real_,
  "stocker_2023", "10885724", "zroot_cwd80.nc", "7d3bb9d16b13a8ea504e44b0f8a30958", NA_real_,
  "stocker_2023", "10885724", "cwdx80.nc", "89fb8883eb25b2d307f4f24849576e60", NA_real_
) %>%
  dplyr::mutate(url = paste0("https://zenodo.org/records/", record, "/files/",
                             vapply(file, utils::URLencode, character(1), USE.NAMES = FALSE), "?download=1"),
                dest = file.path(paths$roots_raw, source, file))

# inputs that a script cannot fetch: put each file in the folder shown
manual <- tibble::tribble(
  ~input, ~file, ~how,
  "Fan et al. 2017, 95 % root uptake depth, annual mean",
  file.path(paths$roots_raw, "fan_2017_rooting_depth", "fan_2017_rooting_depth_annualmean.zip"),
  "from the authors: one zip with <AFRICA|EURASIA|NAMERICA|OCEANIA|SAMERICA>_ROOTINGDEPTH_annualmean.nc",
  "ISLSCP II Ecosystem Rooting Depths (Schenk and Jackson 2009)",
  file.path(paths$roots_raw, "islscp2_rooting_depth", "ecosystem_roots_1deg_929.zip"),
  "ORNL DAAC 929, doi:10.3334/ORNLDAAC/929, Earthdata login: the bundle zip of the data set",
  "Huang et al. 2021, forest biomass maps and site table",
  file.path(paths$roots_raw, "huang_2021", "data_code_to_submit.zip"),
  "figshare item 12199637: data_code_to_submit.zip",
  "Ma et al. 2021, first-round maps at the ratio sites",
  file.path(paths$roots_raw, "ma2021", "ma2021_rmf_points.csv"),
  "Earth Engine: export of scripts/05_representations/gee/ma2021_sample_points.js (Google Drive)"
)

target <- "root_shoot_ratio"
dup_tol_deg <- 0.01
tropic_lat <- 23.44
huang_zip <- file.path(paths$roots_raw, "huang_2021", "data_code_to_submit.zip")
huang_dir <- file.path(paths$roots_raw, "huang_2021", "extracted")
file_ma_table <- file.path(paths$roots_raw, "ma_2021_root_shoot",
                           "Compiled_root_shoot_ratio_table_of_forest_shrubland_and_grassland.csv")
file_ding_table <- file.path(paths$roots_raw, "ding_2025_root_shoot", "extracted", "data_code", "RS_data",
                             "Rootshoot_source.csv")
dir_out <- file.path(paths$derived, "rmf_benchmark")
t1 <- Sys.time()

# downloads ------------------------------------------------------------------

file_ok <- function(f, md5, bytes) {
  if (!file.exists(f)) return(FALSE)
  if (!is.na(md5)) return(identical(unname(tools::md5sum(f)), md5))
  isTRUE(file.size(f) == bytes)
}

log_dl <- list()
for (i in seq_len(nrow(files))) {
  f <- files[i, ]
  ensure_dir(dirname(f$dest))
  status <- "kept (checked)"
  if (!file_ok(f$dest, f$md5, f$bytes)) {
    part <- paste0(f$dest, "_part")
    status <- tryCatch({
      utils::download.file(f$url, part, mode = "wb", quiet = TRUE)
      if (!file_ok(part, f$md5, f$bytes)) stop("md5 or size differs from the repository")
      if (file.exists(f$dest)) file.remove(f$dest)
      if (!file.rename(part, f$dest)) stop("could not rename ", part)
      "downloaded (checked)"
    }, error = function(e) paste("error:", conditionMessage(e)))
  }
  log_dl[[i]] <- tibble::tibble(source = f$source, file = f$file, status = status)
  message(format(Sys.time(), "%H:%M:%S"), " ", f$source, "/", f$file, ": ", status)
}
log_dl <- dplyr::bind_rows(log_dl)

# the 2015 maps of Han et al. 2025: only the NetCDF entries of the RAR (the
# directory entries stop libarchive), into han_2025/History
dir_han <- file.path(paths$roots_raw, "han_2025", "History")
rar <- file.path(paths$roots_raw, "han_2025", "History.rar")
if (file_ok(rar, files$md5[files$file == "History.rar"], NA_real_) &&
    length(list.files(dir_han, pattern = "[.]nc$", recursive = TRUE)) < 26) {
  ensure_dir(dir_han)
  entries <- archive::archive(rar)$path
  nc_entries <- entries[grepl("[.]nc$", entries)]
  message("History.rar: ", length(entries), " entries, ", length(nc_entries), " NetCDF")
  archive::archive_extract(rar, dir = dir_han, files = nc_entries)
}

# manual inputs ----------------------------------------------------------------

manual$present <- file.exists(manual$file)
for (i in which(!manual$present)) {
  message("MANUAL: ", manual$input, "\n  ", manual$how, "\n  -> ", manual$file)
}

# ratio sites: overlap flags and two products ----------------------------------

stop_if_missing(c(file.path(paths$derived, c("responses_candidates.csv", "responses_candidates_sources.csv",
                                             "covariates_candidates_250m.csv")),
                  file_ma_table, file_ding_table, huang_zip))

num <- function(x) suppressWarnings(as.numeric(x))
rd_csv2 <- function(f, ...) {
  readr::read_delim(f, delim = ";", locale = readr::locale(decimal_mark = ",", grouping_mark = "."),
                    show_col_types = FALSE, guess_max = 100000, progress = FALSE, ...)
}
# TRUE for the rows of a within tol degree (both axes) of a row of b
near_any <- function(a_lat, a_lon, b_lat, b_lon, tol = dup_tol_deg) {
  b <- tibble::tibble(lat_b = b_lat, lon_b = b_lon) %>%
    dplyr::filter(!is.na(lat_b), !is.na(lon_b)) %>%
    dplyr::distinct() %>%
    dplyr::mutate(gi = floor(lat_b / tol), gj = floor(lon_b / tol))
  a <- tibble::tibble(row = seq_along(a_lat), lat = a_lat, lon = a_lon,
                      gi0 = floor(a_lat / tol), gj0 = floor(a_lon / tol))
  hit <- logical(length(a_lat))
  for (di in -1:1) for (dj in -1:1) {
    k <- suppressWarnings(dplyr::inner_join(a %>% dplyr::mutate(gi = gi0 + di, gj = gj0 + dj), b,
                                            by = c("gi", "gj")))
    ok <- abs(k$lat - k$lat_b) <= tol + 1e-9 & abs(k$lon - k$lon_b) <= tol + 1e-9
    hit[unique(k$row[ok])] <- TRUE
  }
  hit
}
# a member of a zip, extracted once
unzip_member <- function(zipfile, member, exdir) {
  out <- file.path(exdir, member)
  if (!file.exists(out)) {
    stop_if_missing(zipfile)
    ensure_dir(exdir)
    message("extracting ", member)
    utils::unzip(zipfile, files = member, exdir = exdir)
  }
  stop_if_missing(out)
  out
}

y <- rd_csv2(file.path(paths$derived, "responses_candidates.csv")) %>%
  dplyr::filter(!is.na(.data[[target]])) %>%
  dplyr::transmute(sample_id, latitude, longitude, obs = .data[[target]])
src <- rd_csv2(file.path(paths$derived, "responses_candidates_sources.csv")) %>%
  dplyr::filter(response == target) %>%
  dplyr::select(sample_id, sources, study)
cov <- rd_csv2(file.path(paths$derived, "covariates_candidates_250m.csv"),
               col_select = c("sample_id", "biomass_agb_carbon_2010", "biomass_bgb_carbon_2010"))
pts <- y %>%
  dplyr::left_join(src, by = "sample_id") %>%
  dplyr::left_join(cov, by = "sample_id")

# Ma et al. 2021 (GitHub table), Ding et al. 2025 (Rootshoot_source.csv),
# Huang et al. 2021 (sites)
ma <- readr::read_csv(file_ma_table, show_col_types = FALSE)
ding <- readr::read_csv(file_ding_table, show_col_types = FALSE)
huang_sites <- readr::read_csv(unzip_member(huang_zip, "data_code_to_submit/site_filled_1kmv1.csv", huang_dir),
                               show_col_types = FALSE)
pts <- pts %>%
  dplyr::mutate(
    in_ma2021 = near_any(latitude, longitude, num(ma$latitude), num(ma$longitude)),
    in_ding2025 = near_any(latitude, longitude, num(ding$Latitude), num(ding$Longitude)),
    in_huang2021 = near_any(latitude, longitude, num(huang_sites$lat), num(huang_sites$lon)),
    tropics = abs(latitude) < tropic_lat
  )

# Huang et al. 2021 maps (netCDF), read on their true grid
huang_val <- function(member, var) {
  r <- terra::rast(unzip_member(huang_zip, member, huang_dir))
  if (terra::nlyr(r) > 1) {
    k <- grep(var, names(r))
    if (length(k) != 1) stop("layers of ", member, ": ", paste(names(r), collapse = ", "))
    r <- r[[k]]
  }
  if (terra::crs(r) == "") terra::crs(r) <- "EPSG:4326"
  if (terra::nrow(r) != 17520 || terra::ncol(r) != 43200) {
    stop("grid of ", member, ": ", terra::nrow(r), " x ", terra::ncol(r), ", expected 17520 x 43200")
  }
  # the coordinates of the files are the north-west corners of the cells
  terra::ext(r) <- terra::ext(-180, 180, -56, 90)
  e <- terra::ext(r)
  lon <- if (e[2] > 180.5) pts$longitude %% 360 else pts$longitude
  message(member, ": ", paste(dim(r), collapse = " x "), " | extent ", paste(round(as.vector(e), 2), collapse = " "))
  v <- terra::extract(r, cbind(lon, pts$latitude))[, 1]
  v[!is.finite(v) | v <= 0] <- NA
  v
}
h_agb <- huang_val("data_code_to_submit/pergridarea_agb.nc", "ASHOOT")
h_bgb <- huang_val("data_code_to_submit/pergridarea_bgb.nc", "AROOT")
pts <- pts %>%
  dplyr::mutate(huang_ratio = h_bgb / h_agb,
                spawn_ratio = dplyr::if_else(biomass_agb_carbon_2010 > 0 & biomass_bgb_carbon_2010 > 0,
                                             biomass_bgb_carbon_2010 / biomass_agb_carbon_2010, NA_real_)) %>%
  dplyr::select(-biomass_agb_carbon_2010, -biomass_bgb_carbon_2010)
write_csv_project(pts, file.path(dir_out, "benchmark_points.csv"), na = "")

# Ma et al. 2021 at the sites --------------------------------------------------

# the export of gee/ma2021_sample_points.js: the 701 sites of the ratio map,
# once each (read by 02_benchmark.R)
f_ma_export <- manual$file[grepl("^Ma et al", manual$input)]
if (file.exists(f_ma_export)) {
  ma_x <- readr::read_csv(f_ma_export, show_col_types = FALSE,
                          col_types = readr::cols(sample_id = "c", .default = "d"))
  if (nrow(ma_x) != 701 || anyDuplicated(ma_x$sample_id) > 0) stop("the export should have the 701 ratio sites, once")
  if (!all(ma_x$sample_id %in% pts$sample_id)) stop("sites of the export not in the ratio table")
  message("Ma 2021 export: ", nrow(ma_x), " sites; with a forest value ", sum(is.finite(ma_x$forest_rmf)),
          ", with a shrub value ", sum(is.finite(ma_x$shrub_rmf)))
}

# check ----------------------------------------------------------------------
# expected: every download "downloaded (checked)" or "kept (checked)"; 26
# NetCDF of 2015 in han_2025/History, 13 Global_RD_EST_<type> and 13
# Global_RD_UI_<type>, each the size declared in the RAR; the ratio sites
# with their flags (most in the Ma 2021 table: 453 of the 502 sites with a
# Ma value), the Huang ratio at the forest sites only, the Spawn ratio at
# almost all; observed median ratio ~0.26, Huang ~0.2 to 0.3 in forests

print(log_dl, width = Inf)
nc <- list.files(dir_han, pattern = "[.]nc$", recursive = TRUE)
message("Han 2025, NetCDF in History: ", length(nc), " (estimate ", sum(grepl("_RD_EST_", nc)),
        ", uncertainty index ", sum(grepl("_RD_UI_", nc)), ")")
if (file.exists(rar)) {
  listing <- archive::archive(rar) %>%
    dplyr::filter(grepl("[.]nc$", path)) %>%
    dplyr::transmute(file = basename(path), size_rar = as.numeric(size))
  on_disk <- tibble::tibble(path = list.files(dir_han, pattern = "[.]nc$", recursive = TRUE, full.names = TRUE)) %>%
    dplyr::transmute(file = basename(path), size_disk = as.numeric(file.size(path)))
  size_check <- dplyr::full_join(listing, on_disk, by = "file") %>%
    dplyr::mutate(ok = !is.na(size_rar) & !is.na(size_disk) & size_rar == size_disk)
  message("Han 2025, size identical to the RAR listing: ", sum(size_check$ok), " of ", nrow(size_check))
}
print(manual %>% dplyr::select(input, present), width = Inf)
message("ratio sites: ", nrow(pts), " | in Ma 2021: ", sum(pts$in_ma2021), " | in Ding 2025: ", sum(pts$in_ding2025),
        " | in Huang 2021: ", sum(pts$in_huang2021), " | in any: ",
        sum(pts$in_ma2021 | pts$in_ding2025 | pts$in_huang2021), " | tropics: ", sum(pts$tropics))
print(pts %>%
        dplyr::mutate(source = sub(";.*", "", sources)) %>%
        dplyr::group_by(source) %>%
        dplyr::summarise(n = dplyr::n(), ma2021 = sum(in_ma2021), ding2025 = sum(in_ding2025),
                         huang2021 = sum(in_huang2021), .groups = "drop"),
      n = Inf, width = Inf)
print(pts %>%
        dplyr::summarise(observed_median = stats::median(exp(obs)),
                         huang_n = sum(!is.na(huang_ratio)),
                         huang_median = stats::median(huang_ratio, na.rm = TRUE),
                         spawn_n = sum(!is.na(spawn_ratio)),
                         spawn_median = stats::median(spawn_ratio, na.rm = TRUE)),
      width = Inf)
if (any(grepl("^error", log_dl$status))) message("downloads with error above: run again to retry them")
message("elapsed: ", format(Sys.time() - t1))
