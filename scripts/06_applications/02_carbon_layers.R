rm(list = ls()); gc()

# layers of the forest root carbon on the 250 m grid: sources with a direct
# link, then the land cover, forest origin, ecological zone, continent and
# Huang et al. (2021) biomass on the project grid
#
# The IPCC Tier 1 root:shoot ratios (Table 4.4 of the 2019 Refinement) are
# given by FAO global ecological zone, continent, origin (natural or
# planted), leaf type and aboveground biomass class. Every layer that
# defines those strata, and the forest mask, goes to the project grid once,
# here, so the carbon scripts read them all in blocks of rows on one grid.
#
# Downloads (a file already in place with the expected md5 or size is kept):
# - FAO global ecological zones 2010 (FAO 2012, FRA Working Paper 179; data
#   catalog 2fb209d0-fd34-4e5e-a3d8-a13c241eb61b, CC BY 4.0): gez2010.zip
#   (md5 of the storage) with gez_2010_wgs84.shp (21 multipart polygons,
#   EPSG:4326, gez_code), and the FAO report (no md5 published)
# - the IPCC chapters, kept as the source of the transcribed tables: 2019
#   Refinement Vol. 4 Ch. 4 (Forest Land, the corrected version of July
#   2023, with the fourth corrigendum of Table 4.4) and Ch. 6; 2006
#   Guidelines Vol. 4 Ch. 4 (Table 4.3, carbon fraction 0.47, "no
#   refinement" in 2019) and Ch. 6
# - ESA Land Cover CCI v2.0.7, annual map of 2010 (CEDA catalogue
#   b382ebe6679d44b8b0e68ea4ef4b701c; 311,971,087 bytes, no checksum
#   published): the land cover Spawn et al. (2020) built their 2010 biomass
#   maps on, the forest mask and the leaf type of the carbon scripts. CEDA
#   cuts long connections, so the file is resumed until it has its size
#
# Layers (outputs in paths$outputs/n8_layers):
#   esa_lc_2010_250m.tif   Byte, LCCS class (0 no data): ESA CCI 2010, 300 m
#                          EPSG:4326 -> nearest (a class; 300 m to 250 m)
#   jrc_counts_250m.tif    Float32, bands forest_n and planted_n: the counts
#                          of forest and planted 10 m pixels per 7.5
#                          arc-second cell of the JRC global map of forest
#                          types 2020 V2 (Earth Engine export of
#                          gee/jrc_gft2020_v2_counts_7p5s.js) averaged over
#                          each 250 m cell (0 to 625; the planted share of
#                          the forest is planted_n / forest_n). Earth Engine
#                          wrote six of the seven bands of the export on
#                          longitudes outside -180 to 180 (each band on the
#                          shortest span over its tiles, across the
#                          antimeridian), and one cell of 0 around each
#                          region: the parts of each file are moved back by
#                          whole turns of 360 degrees and each band is cut to
#                          its own latitudes before the warp (jrc_gee_vrt()
#                          of functions/carbon.R; parts listed in
#                          n8_jrc_gee_parts.csv). Made only when the export
#                          is in place; the other layers do not wait for it
#   gez_250m.tif           Byte, gez_code (0 none, 90 water): polygons taken
#                          to EPSG:8857 and rasterized (centre of the cell)
#   continent_250m.tif     Byte, 1 Africa, 2 Asia, 3 Europe, 4 N&S America,
#                          5 Oceania, 0 none: continents of Table 4.4 from the
#                          Natural Earth countries, with overrides 2 and 3
#   huang_agb_250m.tif,    Float32, Huang et al. (2021) forest shoot (ASHOOT)
#   huang_bgb_250m.tif     and root (AROOT) biomass, Mg dry matter/ha per grid
#                          area, 1/120 degree -> nearest (the published
#                          values; the carbon fraction 0.47 is applied later)
#
# overrides (evidence over declaration, each with its test or audit):
#   1 Huang grid. The netCDF coordinates are multiples of 1/120 from -180
#     and up to 90, read by GDAL as cell centres. In five test windows
#     (Para coast, Norway fjords, Finland lakes, Chile fjords, Borneo; an
#     audit made outside this pipeline, in Python), the correlation of the
#     Huang AGB with the ESA forest share of the cell, and of its data
#     cells with the ESA land share, was highest with the coordinates as
#     the north-west corners in all five windows (forest: Norway 0.674
#     against 0.596 as centres, Finland 0.788 against 0.697, Chile 0.669
#     against 0.595, Para 0.385 against 0.333, Borneo 0.517 against 0.510).
#     So the grid is set to -180 to 180, -56 to 90 (half a cell east and
#     south of the GDAL reading)
#   2 Russia. Natural Earth gives the whole of Russia to Europe; Table 4.4
#     has Asian rows for the temperate zones and the Russian Far East is in
#     Asia. Russia is split at 60 E (the Urals): 0 to 60 E stays in Europe,
#     the rest goes to Asia. Areas of the two parts in
#     n8_continent_override_audit.csv
#   3 overseas parts of European countries. Natural Earth keeps France,
#     Spain, Portugal and the Netherlands as one feature each, all "Europe"
#     (French Guiana, 82,617 km2 of tropical rainforest, would take the
#     European rows). Each polygon of continent Europe goes by the position
#     of its centre: west of 35 W to N&S America; south of 33 N and between
#     35 W and 60 E to Africa (the Azores and the Mediterranean islands stay
#     in Europe). The parts moved, with their area, in the same audit file
#   "Seven seas (open ocean)" (islands with no continent) get 0: no row of
#   Table 4.4, left to the rules of 03_ipcc_lookup.R
#
# valid area: the warps from EPSG:4326 onto the rectangle of the Equal Earth
# grid fill the corners outside the outline of the projection with data
# wrapped from the other side of the antimeridian (73.4 million ESA tree
# cells, copies of Yakutia, Kolyma and Alaska); every layer is masked with
# grid_valid_250m.tif, as the covariates are.
#
# usage: source() it. Before: the 250 m stack (scripts/01_covariates), the
#   Earth Engine export of gee/jrc_gft2020_v2_counts_7p5s.js placed in
#   paths$roots_raw/jrc_gft2020_v2_gee/ (by hand, from Google Drive), and
#   the Huang et al. zip (figshare 12199637, placed by hand; see
#   scripts/05_representations/01_products_at_sites.R). A layer already made
#   is kept unless overwrite is TRUE
# cost: the downloads (~0.4 GB), then tens of minutes with 6 processes of
#   4 threads each (the layers without the JRC took 17 min)
#
# inputs:
#   downloaded here: paths$roots_raw/fao_gez_2010/, ipcc_2019_refinement/,
#     ipcc_2006/, esa_cci_lc/
#   paths$roots_raw/jrc_gft2020_v2_gee/*.tif       Earth Engine export
#   paths$roots_raw/huang_2021/data_code_to_submit.zip (pergridarea_agb.nc,
#     pergridarea_bgb.nc, extracted to huang_2021/extracted/ if missing)
#   file_countries (00_config.R: paths$grid/vector/global_4326.gpkg)
#     Natural Earth countries (1:10m, no Antarctica; fields name and
#     continent), written by scripts/01_covariates/02_grid_domain.R
#   paths$grid/grid_valid_250m.tif                  valid area of the grid
#   paths$stack/biomass_agb_carbon_2010.tif         grid check (Spawn AGB)
# outputs:
#   paths$outputs/n8_layers/<layer>_250m.tif (above), with the intermediates
#     gez_8857.gpkg, continent_8857.gpkg and the VRTs of Huang and the JRC
#   paths$tables/n8_continent_override_audit.csv, n8_jrc_gee_parts.csv
# supports: Methods "Global representations" (IPCC strata: FAO zone, JRC
#   origin, ESA CCI leaf type) and "Forest root carbon" (forest mask, about
#   43.8 million km2; Huang et al. on the same grid); Supplementary Note 12;
#   Fig. 5; Extended Data Fig. 10

library(dplyr)
library(readr)
library(tibble)
library(sf)
library(terra)
library(curl)

source(file.path(getOption("root_systems.root", "."), "scripts/00_config.R"))
source(file.path(project_root, "scripts/functions/carbon.R"))

options(scipen = 999, timeout = 7200)
sf::sf_use_s2(FALSE)

# settings ---------------------------------------------------------------------

overwrite <- FALSE
n_workers <- min(n_cores, 6)
# threads of each gdalwarp (6 processes x 4 threads)
gdal_threads <- 4
gdal_wm_mb <- 2048
res <- grid$res
crs_grid <- grid$crs
te <- c(grid$xmin, grid$ymin, grid$xmax, grid$ymax)
dir_n8 <- file.path(paths$outputs, "n8_layers")
dir_raw_n8 <- paths$roots_raw

ipcc19 <- "https://www.ipcc-nggip.iges.or.jp/public/2019rf/pdf/4_Volume4/"
ipcc06 <- "https://www.ipcc-nggip.iges.or.jp/public/2006gl/pdf/4_Volume4/"
# md5 NA: none published (the file is only checked to exist)
carbon_sources <- tibble::tribble(
  ~folder,                 ~file,                         ~url,                                                    ~md5,
  "fao_gez_2010",          "gez2010.zip",                 paste0("https://storage.googleapis.com/fao-maps-catalog-data/uuid/",
                                                                 "2fb209d0-fd34-4e5e-a3d8-a13c241eb61b/resources/gez2010.zip"),
                                                                                                                   "f06eaa335229b8679746eeb654ceb4d8",
  "fao_gez_2010",          "ap861e00.pdf",                "https://www.fao.org/4/ap861e/ap861e00.pdf",             NA_character_,
  "ipcc_2019_refinement",  "19R_V4_Ch04_Forest_Land.pdf", paste0(ipcc19, "19R_V4_Ch04_Forest%20Land.pdf"),         "f61c756ea03fa0d8c786d80fba8ea11c",
  "ipcc_2019_refinement",  "19R_V4_Ch06_Grassland.pdf",   paste0(ipcc19, "19R_V4_Ch06_Grassland.pdf"),             "b252ab5f1c1e14f3d25bd562fc2518ec",
  "ipcc_2006",             "V4_04_Ch4_Forest_Land.pdf",   paste0(ipcc06, "V4_04_Ch4_Forest_Land.pdf"),             "77f0b1e7b7bc10021f5451a8c6f76c9a",
  "ipcc_2006",             "V4_06_Ch6_Grassland.pdf",     paste0(ipcc06, "V4_06_Ch6_Grassland.pdf"),               "a752b8c891360eb9c8e4c7d03d1be4dc"
) %>%
  dplyr::mutate(dest = file.path(dir_raw_n8, folder, file))
esa_file <- "ESACCI-LC-L4-LCCS-Map-300m-P1Y-2010-v2.0.7.tif"
esa_url <- paste0("https://dap.ceda.ac.uk/neodc/esacci/land_cover/data/land_cover_maps/v2.0.7/", esa_file,
                  "?download=1")
esa_bytes <- 311971087

f_esa <- file.path(dir_raw_n8, "esa_cci_lc", esa_file)
dir_gez <- file.path(dir_raw_n8, "fao_gez_2010")
f_gez <- file.path(dir_gez, "gez_2010_wgs84.shp")
f_global <- file_countries
huang_zip <- file.path(dir_raw_n8, "huang_2021", "data_code_to_submit.zip")
huang_dir <- file.path(dir_raw_n8, "huang_2021", "extracted")
f_huang <- c(agb = file.path(huang_dir, "data_code_to_submit", "pergridarea_agb.nc"),
             bgb = file.path(huang_dir, "data_code_to_submit", "pergridarea_bgb.nc"))
dir_gee <- file.path(dir_raw_n8, "jrc_gft2020_v2_gee")
f_ref <- file.path(paths$stack, "biomass_agb_carbon_2010.tif")
f_valid <- file.path(paths$grid, "grid_valid_250m.tif")
f_audit <- file.path(paths$tables, "n8_continent_override_audit.csv")
f_parts <- file.path(paths$tables, "n8_jrc_gee_parts.csv")

# override 1: Huang grid, upper-left x and y, lower-right x and y
huang_ullr <- c(-180, 90, 180, -56)
# continents of Table 4.4 from the field continent of Natural Earth
continent_codes <- tibble::tribble(
  ~continent_ne,               ~cont_code, ~cont_ipcc,
  "Africa",                    1L,         "Africa",
  "Asia",                      2L,         "Asia",
  "Europe",                    3L,         "Europe",
  "North America",             4L,         "N&S America",
  "South America",             4L,         "N&S America",
  "Oceania",                   5L,         "Oceania",
  "Seven seas (open ocean)",   0L,         "none"
)
# override 2: Russia split at 60 E (between 0 and 60 E Europe, the rest Asia)
russia_name <- "Russia"
russia_split_lon <- 60
# override 3: polygons of countries of continent Europe whose centre is west
# of 35 W go to N&S America; south of 33 N and between 35 W and 60 E, to
# Africa
overseas_america_lon <- -35
overseas_africa_lat <- 33
overseas_africa_lon <- 60

layers <- tibble::tribble(
  ~layer,         ~kind,        ~file,
  "esa_lc_2010",  "warp_class", "esa_lc_2010_250m.tif",
  "jrc_counts",   "jrc",        "jrc_counts_250m.tif",
  "gez",          "gez",        "gez_250m.tif",
  "continent",    "continent",  "continent_250m.tif",
  "huang_agb",    "huang",      "huang_agb_250m.tif",
  "huang_bgb",    "huang",      "huang_bgb_250m.tif"
) %>%
  dplyr::mutate(path = file.path(dir_n8, file))

ensure_dir(dir_n8)
ensure_dir(paths$tables)

# downloads: FAO zones and IPCC chapters (md5) ---------------------------------

md5_of <- function(f) if (file.exists(f)) unname(tools::md5sum(f)) else NA_character_
for (i in seq_len(nrow(carbon_sources))) {
  f <- carbon_sources[i, ]
  known <- !is.na(f$md5)
  have <- md5_of(f$dest)
  if ((known && identical(have, f$md5)) || (!known && !is.na(have))) next
  ensure_dir(dirname(f$dest))
  part <- paste0(f$dest, "_part")
  utils::download.file(f$url, part, mode = "wb", quiet = TRUE)
  if (known && !identical(md5_of(part), f$md5)) stop("md5 of ", f$file, " differs from the one read on 2026-11-17")
  if (file.exists(f$dest)) file.remove(f$dest)
  if (!file.rename(part, f$dest)) stop("could not rename ", part)
  message("downloaded: ", f$folder, "/", f$file)
}
if (!file.exists(f_gez)) utils::unzip(file.path(dir_gez, "gez2010.zip"), exdir = dir_gez)

# download: ESA CCI land cover 2010 (size) -------------------------------------

# curl into a _part file, each try resuming what is there (a part larger than
# expected, a resume answered with the whole file, is removed); renamed when
# it has the size of the server
if (!(file.exists(f_esa) && file.size(f_esa) == esa_bytes)) {
  ensure_dir(dirname(f_esa))
  part <- paste0(f_esa, "_part")
  for (k in seq_len(30)) {
    if (file.exists(part) && file.size(part) > esa_bytes) file.remove(part)
    tryCatch(curl::multi_download(esa_url, destfiles = part, resume = TRUE, progress = FALSE),
             error = function(e) message("  try ", k, ": ", conditionMessage(e)))
    if (file.exists(part) && file.size(part) == esa_bytes) break
    Sys.sleep(10)
  }
  if (!(file.exists(part) && file.size(part) == esa_bytes)) stop("ESA CCI land cover: size not reached in 30 tries")
  if (!file.rename(part, f_esa)) stop("could not rename ", part)
  message("downloaded: ", esa_file, " (md5 ", md5_of(f_esa), ")")
}

# huang et al. maps out of the zip (if not yet extracted) ----------------------

for (v in names(f_huang)) {
  if (!file.exists(f_huang[[v]])) {
    stop_if_missing(huang_zip)
    utils::unzip(huang_zip, files = paste0("data_code_to_submit/", basename(f_huang[[v]])), exdir = huang_dir)
  }
}
stop_if_missing(c(f_esa, f_gez, f_global, f_huang, f_ref, f_valid))

# jobs -------------------------------------------------------------------------

co_byte <- c("-co", "COMPRESS=DEFLATE", "-co", "TILED=YES", "-co", "BIGTIFF=YES")
co_float <- c("-co", "COMPRESS=DEFLATE", "-co", "PREDICTOR=3", "-co", "TILED=YES", "-co", "BIGTIFF=YES")
grid_opts <- function() c("-te", sprintf("%.0f", te), "-tr", sprintf("%.0f", res), sprintf("%.0f", res))
warp_threads <- function() c("-multi", "-wo", paste0("NUM_THREADS=", gdal_threads))
# cells outside the valid area of the grid (grid_valid 0) set to nodata, in a
# second file that replaces the first
mask_valid <- function(part, datatype, flag) {
  terra::terraOptions(memmax = 8, progress = 0)
  pm <- sub("\\.tif$", "_m.tif", part)
  if (file.exists(pm)) file.remove(pm)
  r <- terra::rast(part)
  mk <- terra::rast(f_valid)
  # the same grid written with another crs text
  if (!terra::compareGeom(r, mk, crs = FALSE, stopOnError = FALSE)) stop("grid_valid is not on the grid of ", part)
  terra::crs(mk) <- terra::crs(r)
  terra::mask(r, mk, maskvalues = 0, filename = pm, overwrite = TRUE,
              datatype = datatype, NAflag = flag,
              gdal = c("COMPRESS=DEFLATE", "TILED=YES", "BIGTIFF=YES",
                       if (datatype == "FLT4S") "PREDICTOR=3"))
  file.remove(part)
  if (!file.rename(pm, part)) stop("could not rename ", pm)
}

# the files of the Earth Engine export, with the band label in the name
gee_files <- function() {
  f <- list.files(dir_gee, pattern = "\\.tif$", full.names = TRUE)
  b <- sub(".*_counts_7p5s_([ns][0-9]{2}_[ns][0-9]{2}).*", "\\1", basename(f))
  f[grepl("^[ns][0-9]{2}_[ns][0-9]{2}$", b)]
}

# one layer, built into <file>_part.tif and renamed
run_layer <- function(i) {
  ly <- layers[i, ]
  out <- ly$path
  part <- sub("\\.tif$", "_part.tif", out)
  if (ly$kind == "jrc" && length(gee_files()) == 0) {
    return(tibble::tibble(layer = ly$layer, status = "waiting for the Earth Engine export"))
  }
  if (!overwrite && file.exists(out)) return(tibble::tibble(layer = ly$layer, status = "kept"))
  status <- tryCatch({
    if (file.exists(part)) file.remove(part)
    if (ly$kind == "warp_class") {
      sf::gdal_utils("warp", source = f_esa, destination = part, options = c(
        "-t_srs", crs_grid, grid_opts(), "-r", "near", "-ovr", "NONE", "-ot", "Byte",
        "-srcnodata", "0", "-dstnodata", "0", "-wm", sprintf("%.0f", gdal_wm_mb), warp_threads(), co_byte))
    } else if (ly$kind == "huang") {
      v <- sub("huang_", "", ly$layer)
      vrt <- file.path(dir_n8, paste0("huang_", v, "_nw_corner.vrt"))
      sf::gdal_utils("translate", source = f_huang[[v]], destination = vrt, options = c(
        "-of", "VRT", "-a_srs", "EPSG:4326", "-a_ullr", sprintf("%.10f", huang_ullr)))
      sf::gdal_utils("warp", source = vrt, destination = part, options = c(
        "-t_srs", crs_grid, grid_opts(), "-r", "near", "-ovr", "NONE", "-ot", "Float32",
        "-dstnodata", sprintf("%.0f", nodata_out), "-wm", sprintf("%.0f", gdal_wm_mb), warp_threads(), co_float))
    } else if (ly$kind == "gez") {
      sf::sf_use_s2(FALSE)
      gz <- sf::st_read(f_gez, quiet = TRUE)
      gz <- gz[, "gez_code"]
      gz$gez_code <- as.integer(round(gz$gez_code))
      gpkg <- file.path(dir_n8, "gez_8857.gpkg")
      sf::st_write(sf::st_transform(gz, crs_grid), gpkg, delete_dsn = TRUE, quiet = TRUE)
      sf::gdal_utils("rasterize", source = gpkg, destination = part, options = c(
        "-a", "gez_code", grid_opts(), "-ot", "Byte", "-a_nodata", "0", co_byte))
    } else if (ly$kind == "continent") {
      sf::sf_use_s2(FALSE)
      gl <- sf::st_read(f_global, quiet = TRUE)
      gl <- dplyr::left_join(gl, continent_codes, by = c("continent" = "continent_ne"))
      if (anyNA(gl$cont_code)) stop("continent without a code: ", paste(unique(gl$continent[is.na(gl$cont_code)]), collapse = ", "))
      # override 2: Russia split at 60 E
      ru <- gl[gl$name == russia_name, ]
      if (nrow(ru) != 1) stop(russia_name, " not found once in ", f_global)
      box_eu <- sf::st_as_sfc(sf::st_bbox(c(xmin = 0, ymin = -90, xmax = russia_split_lon, ymax = 90),
                                          crs = sf::st_crs(gl)))
      ru_eu <- sf::st_intersection(ru, box_eu)
      ru_as <- sf::st_difference(ru, box_eu)
      ru_eu$cont_code <- 3L
      ru_eu$cont_ipcc <- "Europe"
      ru_as$cont_code <- 2L
      ru_as$cont_ipcc <- "Asia"
      gl2 <- rbind(gl[gl$name != russia_name, c("name", "cont_code", "cont_ipcc")],
                   ru_eu[, c("name", "cont_code", "cont_ipcc")], ru_as[, c("name", "cont_code", "cont_ipcc")])
      audit <- tibble::tibble(
        name = russia_name, part = c("0 to 60 E", "rest (east of 60 E and west of 0)"),
        continent_ne = "Europe", continent_here = c("Europe", "Asia"),
        area_km2 = round(as.numeric(sf::st_area(sf::st_transform(rbind(ru_eu[, "name"], ru_as[, "name"]), crs_grid))) / 1e6),
        rule = paste0("Russia split at ", russia_split_lon, " E (line of the Urals), override 2 of 02_carbon_layers.R")
      )
      # override 3: the polygons of the Europe features, each by its centre
      eu_parts <- suppressWarnings(sf::st_cast(sf::st_collection_extract(gl2[gl2$cont_code == 3L, ], "POLYGON"),
                                               "POLYGON"))
      ctr <- suppressWarnings(sf::st_coordinates(sf::st_centroid(sf::st_geometry(eu_parts))))
      to_am <- ctr[, 1] < overseas_america_lon
      to_af <- !to_am & ctr[, 2] < overseas_africa_lat & ctr[, 1] <= overseas_africa_lon
      eu_parts$cont_code[to_am] <- 4L
      eu_parts$cont_ipcc[to_am] <- "N&S America"
      eu_parts$cont_code[to_af] <- 1L
      eu_parts$cont_ipcc[to_af] <- "Africa"
      moved <- to_am | to_af
      if (any(moved)) {
        audit <- dplyr::bind_rows(audit, tibble::tibble(
          name = eu_parts$name[moved],
          part = sprintf("polygon centred at %.2f, %.2f", ctr[moved, 1], ctr[moved, 2]),
          continent_ne = "Europe", continent_here = eu_parts$cont_ipcc[moved],
          area_km2 = round(as.numeric(sf::st_area(sf::st_transform(eu_parts[moved, ], crs_grid))) / 1e6, 1),
          rule = "overseas part of a European country by the centre of the polygon, override 3 of 02_carbon_layers.R"
        ))
      }
      gl2 <- rbind(gl2[gl2$cont_code != 3L, ], eu_parts)
      gl2 <- sf::st_transform(gl2, crs_grid)
      readr::write_excel_csv2(audit, f_audit)
      gpkg <- file.path(dir_n8, "continent_8857.gpkg")
      sf::st_write(gl2, gpkg, delete_dsn = TRUE, quiet = TRUE)
      sf::gdal_utils("rasterize", source = gpkg, destination = part, options = c(
        "-a", "cont_code", grid_opts(), "-ot", "Byte", "-a_nodata", "0", co_byte))
    } else if (ly$kind == "jrc") {
      # the parts of the files moved back to -180 to 180 and each band cut to
      # its latitudes (jrc_gee_vrt of functions/carbon.R); the counts of
      # each 7.5 arc-second cell averaged over the 250 m cell
      jv <- jrc_gee_vrt(gee_files(), dir_n8)
      readr::write_excel_csv2(jv$parts, f_parts)
      sf::gdal_utils("warp", source = jv$vrt, destination = part, options = c(
        "-t_srs", crs_grid, grid_opts(), "-r", "average", "-ovr", "NONE", "-ot", "Float32",
        "-dstnodata", sprintf("%.0f", nodata_out), "-wm", sprintf("%.0f", gdal_wm_mb), warp_threads(), co_float))
    }
    # nodata outside the valid area of the grid (see the header)
    if (ly$kind %in% c("huang", "jrc")) mask_valid(part, "FLT4S", nodata_out) else mask_valid(part, "INT1U", 0)
    if (file.exists(out)) file.remove(out)
    if (!file.rename(part, out)) stop("could not rename ", part)
    "done"
  }, error = function(e) paste("error:", conditionMessage(e)))
  tibble::tibble(layer = ly$layer, status = status)
}

# the layers in parallel -------------------------------------------------------

message(format(Sys.time(), "%H:%M:%S"), " ", nrow(layers), " layers (", min(n_workers, nrow(layers)), " processes)")
cl <- parallel::makeCluster(min(n_workers, nrow(layers)), type = "PSOCK")
log_jobs <- tryCatch({
  parallel::clusterEvalQ(cl, { library(dplyr); NULL })
  parallel::clusterExport(cl, c(
    "layers", "overwrite", "gdal_wm_mb", "res", "dir_n8", "f_esa", "f_gez", "f_global", "f_huang", "dir_gee", "te",
    "huang_ullr", "continent_codes", "russia_name", "russia_split_lon", "crs_grid", "nodata_out", "co_byte",
    "co_float", "grid_opts", "gee_files", "jrc_gee_vrt", "run_layer", "gdal_threads", "f_valid", "f_audit",
    "f_parts", "overseas_america_lon", "overseas_africa_lat", "overseas_africa_lon", "warp_threads", "mask_valid"
  ))
  dplyr::bind_rows(parallel::parLapplyLB(cl, seq_len(nrow(layers)), run_layer, chunk.size = 1))
}, finally = parallel::stopCluster(cl))
print(log_jobs, n = Inf)
if (any(grepl("^error", log_jobs$status))) stop("layers with error (above)")

# check ------------------------------------------------------------------------
# expected: every layer on the grid of the stack (137,960 x 61,000, same
# extent); at the points with a known answer, the values of their line (a
# flipped or shifted Huang grid, or a wrong split of Russia, shows there);
# in a regular sample of the cells: no value outside the valid area of the
# grid, ESA classes of the LCCS legend (tree classes 50-100, 160, 170), GEZ
# codes 11-50 and 90, continents 1-5, Huang AGB up to ~500-600 Mg/ha with a
# root:shoot near 0.2-0.3 in forests and in the same order as the Spawn AGB
# / 0.47 (Spearman well above 0.5), JRC forest_n 0-625, planted_n never
# above it, and the ESA tree cells with a JRC forest share far above the
# other cells

ref <- terra::rast(f_ref)
made <- layers %>% dplyr::filter(file.exists(path))
for (i in seq_len(nrow(made))) {
  r <- terra::rast(made$path[i])
  message(made$layer[i], ": ", terra::nlyr(r), " band(s), ", terra::ncol(r), " x ", terra::nrow(r),
          ", same grid as the stack: ", terra::compareGeom(r, ref, crs = FALSE, stopOnError = FALSE),
          ", type ", paste(unique(terra::datatype(r)), collapse = " "))
}
# one regular sample of the cells, the same cells in every layer (and in the
# Spawn AGB of the stack, Mg C/ha)
stk <- c(terra::rast(made$path), terra::rast(f_ref))
nm_bands <- unlist(lapply(seq_len(nrow(made)), function(i) {
  if (made$layer[i] == "jrc_counts") c("jrc_forest_n", "jrc_planted_n") else made$layer[i]
}))
names(stk) <- c(nm_bands, "spawn_agb_c")
pts_chk <- tibble::tribble(
  ~place,             ~lon,    ~lat,   ~expected,
  "Amazon",           -60.0,   -5.0,   "continent 4, gez 11, Huang AGB high (~200-400)",
  "Congo basin",       20.0,    0.0,   "continent 1, gez 11, Huang AGB high",
  "Borneo",           114.0,    1.0,   "continent 2, gez 11, Huang AGB high",
  "Sahara",            10.0,   23.0,   "continent 1, gez 15 or 24, Huang NA",
  "Greenland ice",    -40.0,   75.0,   "continent 4, gez 50, Huang NA",
  "Moscow region",     37.6,   55.75,  "continent 3 (Europe), gez 32",
  "Khabarovsk",       135.1,   48.5,   "continent 2 (Asia: split of Russia), gez 32 or 35",
  "Chukotka",        -175.0,   66.0,   "continent 2 (Asia: Russia west of 180 W), gez 42, 43 or 50",
  "Central Siberia",  100.0,   60.0,   "continent 2, gez 41, Huang AGB moderate (~30-150)",
  "French Guiana",    -53.0,    4.0,   "continent 4 (override 3), gez 11, ESA 50, JRC forest 625",
  "Reunion",           55.5,  -21.1,   "continent 1 (override 3)",
  "Tenerife",         -16.6,   28.3,   "continent 1 (override 3)"
)
pv <- terra::project(terra::vect(as.matrix(pts_chk[, c("lon", "lat")]), crs = "EPSG:4326"), crs_grid)
print(dplyr::bind_cols(pts_chk, terra::extract(stk, pv, ID = FALSE)), width = Inf)
n_sample <- 4e6
smp <- terra::spatSample(stk, n_sample, method = "regular", na.rm = FALSE, as.df = TRUE)
gv <- terra::rast(f_valid)
terra::crs(gv) <- terra::crs(stk)
smp_valid <- terra::spatSample(gv, n_sample, method = "regular", na.rm = FALSE, as.df = TRUE)[[1]]
if (length(smp_valid) == nrow(smp)) {
  out_valid <- smp_valid == 0
  message("cells of the sample outside the valid area: ", sum(out_valid), "; with a value there: ",
          paste(names(smp), vapply(smp[out_valid, , drop = FALSE], function(v) as.numeric(sum(!is.na(v))), numeric(1)),
                sep = " ", collapse = ", "), " (expected 0 in every layer)")
}
for (cl_name in intersect(c("esa_lc_2010", "gez", "continent"), names(smp))) {
  print(table(smp[[cl_name]], useNA = "ifany"))
}
if (all(c("huang_agb", "huang_bgb") %in% names(smp))) {
  ok <- !is.na(smp$huang_agb) & !is.na(smp$huang_bgb) & smp$huang_agb > 10
  message("Huang: root:shoot where both and AGB > 10 Mg/ha: median ",
          round(stats::median(smp$huang_bgb[ok] / smp$huang_agb[ok]), 3), " (", sum(ok), " cells)")
}
if (all(c("huang_agb", "spawn_agb_c") %in% names(smp))) {
  ok <- !is.na(smp$huang_agb) & !is.na(smp$spawn_agb_c) & smp$huang_agb > 0 & smp$spawn_agb_c > 0
  message("Huang AGB against Spawn AGB / 0.47 where both > 0 (", sum(ok), " cells): Spearman ",
          round(stats::cor(smp$huang_agb[ok], smp$spawn_agb_c[ok], method = "spearman"), 3),
          ", median of Huang / (Spawn / 0.47) ",
          round(stats::median(smp$huang_agb[ok] / (smp$spawn_agb_c[ok] / n8_carbon_fraction)), 3))
}
if (all(c("jrc_forest_n", "jrc_planted_n", "esa_lc_2010") %in% names(smp))) {
  tr <- smp$esa_lc_2010 %in% n8_esa_tree
  message("JRC forest share (forest_n / 625), mean in ESA tree cells ", round(mean(smp$jrc_forest_n[tr] / 625, na.rm = TRUE), 3),
          ", in other cells ", round(mean(smp$jrc_forest_n[!tr] / 625, na.rm = TRUE), 3),
          "; planted above forest: ", sum(smp$jrc_planted_n > smp$jrc_forest_n + 1e-6, na.rm = TRUE), " cells")
}
