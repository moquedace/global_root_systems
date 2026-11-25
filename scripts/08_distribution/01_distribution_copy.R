rm(list = ls()); gc()

# Distribution copies of the three root maps with their area of
# applicability: Zenodo and Google Earth Engine.
#
# One file per map, nine bands in this order: median, sd_log, q05, q25, q75,
# q95 (04_prediction/01_predict_tiles.R) and aoa, di, lpd
# (04_prediction/02_aoa.R), all as 16-bit integers with a scale per band:
#   stored = round(value / scale), NoData -32768, offset 0
# with the scale in the metadata of each band (GDAL and QGIS apply it; in
# Python and Earth Engine multiply by it).
# - median and quantiles in the unit of the text (m, m, ratio): the
#   predictions keep the natural log of the table unit (cm, m, ratio), and
#   exp() takes their quantiles exactly to the original unit (monotone);
#   value = exp(x) x to_unit (0.01 for cm to m)
# - the standard deviation stays on the log scale, where the forest gave it
#   (sd of the natural log of the value): band sd_log. A sd in the original
#   unit does not follow from the six bands (a lognormal formula would be an
#   approximation, not the sd of the forest)
# - scales: depth 0.01 m (1 cm, the unit of the records; 70 m, the deepest
#   record, is 7,000 steps; 0.001 m would overflow the int16 at 32.8 m);
#   D95 0.001 m (records 0.17 to 7.3 m); root:shoot ratio 0.001 (records
#   0.03 to 7.3); sd_log 0.001; aoa 1 (1 inside, 0 outside); di 0.001; lpd 1
#   (count of training sites). Maximum rounding error scale / 2; the exact
#   range of every band, from GDAL statistics of the whole source COGs,
#   must fit the int16 (distribution_range.csv)
# - how the integers are made: per tile of the prediction (tile_index_1024
#   .csv, the tiles with domain), the windows of the prediction and AOA
#   COGs read in R, the integers computed (R, exact in double) and written
#   as int16 tiles without scale (checked by reading back), then a VRT of
#   the tiles on the global grid with the band names and scales written in
#   it, and the COG by gdal_translate, which carries them. gdal_translate
#   -scale alone (the soil fungi copies) cannot do the exp(); a VRT pixel
#   function would depend on the GDAL build
# (a) Zenodo: int16 COG in EPSG:8857, the reference grid of the article,
#     DEFLATE with predictor, overviews by average: roots_<map>_250m.tif
# (b) Earth Engine, which does not parse EPSG:8857: EPSG:4326 at 0.00225
#     degrees (about 250 m at the equator) by nearest neighbour (each new
#     cell takes the integer of one original cell, no value changes), on the
#     global lon/lat grid cut into 12 strips of 13,334 columns (about 30
#     degrees), each under the 10 GB of an upload in the Code Editor, warped
#     from the VRT of the int16 tiles (the integers of the Zenodo copy) and
#     with the band names and scales written again through a VRT (not
#     trusting gdalwarp to carry them); overviews by nearest:
#     roots_<map>_4326_sNN.tif. Earth Engine keeps the integers and names the
#     bands b1 to b9. Upload and properties: scripts/08_distribution/gee
# Checks of the Zenodo copy: header read back (names, scales, offset 0,
# int16, NoData, COG); min and max of every band within one step of the
# source transformed and the same valid percent; n_check_points random
# cells equal to the sources transformed within scale / 2 (NA in both counts
# as equal). Earth Engine copy: header of every strip, largest strip below
# 9.5 GB, n_check_points cells equal, as stored integers, to the Zenodo copy
# at their centres.
# terra and the scales (terra issue rspatial/terra#2242): terra::extract()
# applied the scale of band 1 to every band of these files (one scale per
# band), by cell and by point, while crop() + values() read them right. So
# the point checks open the copies with rast(raw = TRUE) (stored integers)
# and apply the scale of each band here; terra_read_check records what
# terra reads with the scales (distribution_terra_read.csv; the note for
# users of terra in the README of the Zenodo record).
#
# usage: source() after 04_prediction/01_predict_tiles.R and 02_aoa.R. Cost:
#   2,818 tiles x 3 maps in n_workers processes, then three COGs of about
#   20 GB and 36 strips (hours with 30 processes). Rerunnable: tiles and
#   files already written are kept (overwrite_tiles, overwrite_full); the
#   tables are written again
# inputs: paths$outputs/predictions/<target_var>_qrf_8857_250m.tif and
#   tile_index_1024.csv (01_predict_tiles.R); paths$outputs/aoa_maps/
#   <target_var>_aoa_8857_250m.tif and paths$outputs/aoa/<target_var>/
#   <target_var>_aoa_thresholds.csv (02_aoa.R)
# outputs (paths$distribution):
#   zenodo/roots_<map>_250m.tif        Zenodo copy (EPSG:8857, 9 bands)
#   gee/roots_<map>_4326_sNN.tif       Earth Engine copy (EPSG:4326, 12 strips)
#   stage/tiles/<map>/<tile>.tif       int16 tiles without scale
#   stage/tiles_spec.csv               the spec the tiles were made with
#   stage/<map>_int16.vrt              VRT of the tiles of a map
#   distribution_spec.csv              one row per map and band: source,
#                                      unit, scale, steps per unit (k)
#   distribution_aoa_threshold.csv     DI threshold of each map (README)
#   distribution_source_stats.csv      exact min, max and valid percent of
#                                      every band of the six source COGs
#   distribution_range.csv             the same in the unit of the copy and
#                                      in steps, relative rounding error at
#                                      the minimum
#   distribution_tiles.csv             one row per tile converted in the run
#   distribution_full_build.csv        one row per file written
#   distribution_full_8857.csv, distribution_full_gee.csv  checks
#   distribution_md5.csv               md5 of every file (for the uploads)
#   distribution_terra_read.csv        what terra reads with the scales
# supports: Data availability (Zenodo record of the maps; Earth Engine
#   assets); README of the Zenodo record (bands, scales, DI thresholds,
#   terra note)

library(dplyr)
library(tibble)
library(readr)
library(tidyr)
library(terra)
library(sf)
library(jsonlite)
library(parallel)

source(file.path(getOption("root_systems.root", "."), "scripts/00_config.R"))
source(file.path(project_root, "scripts/functions/roots_figure.R"))

options(scipen = 999)
t1 <- Sys.time()
# the point checks read the stored integers with rast(raw = TRUE), new in
# terra 1.7-65
if (utils::packageVersion("terra") < "1.7.65") stop("terra >= 1.7-65 needed (rast with raw = TRUE)")

# settings -------------------------------------------------------------------

# TRUE: the tiles are made again (needed when a scale changes; the run stops
# and says so); TRUE: the COGs and strips are written again
overwrite_tiles <- FALSE
overwrite_full <- FALSE
# processes of every pool (one tile takes ~0.1 GB)
n_workers <- n_cores
# GDAL threads of a Zenodo COG and of an Earth Engine strip, written in the
# same pool (3 x 8 + 27 x 2 with 30 processes: a little above the cores)
threads_cog <- 8
threads_gee <- 2
gdal_cache_mb <- 2048
gee_res_deg <- 0.00225
# 12 strips of 30 degrees of the global lon/lat grid (160,000 columns)
gee_strip_cells <- 13334
n_check_points <- 2000
nodata_int <- -32768
int_max <- 32767
res <- grid$res

dir_dist <- paths$distribution
dir_stage <- file.path(dir_dist, "stage")
dir_tiles <- file.path(dir_stage, "tiles")
dir_terra_tmp <- file.path(dir_stage, "terra_tmp")
dir_zenodo <- file.path(dir_dist, "zenodo")
dir_gee <- file.path(dir_dist, "gee")
file_tile_index <- file.path(paths$outputs, "predictions", "tile_index_1024.csv")
file_spec_tiles <- file.path(dir_stage, "tiles_spec.csv")
file_aoa_thr <- function(t) file.path(paths$outputs, "aoa", t, paste0(t, "_aoa_thresholds.csv"))
for (d in c(dir_tiles, dir_terra_tmp, dir_zenodo, dir_gee)) ensure_dir(d)

# GDAL: no aux.xml written next to the files
gdal_cfg <- c(GDAL_PAM_ENABLED = "NO", GDAL_CACHEMAX = as.character(gdal_cache_mb))
terra::setGDALconfig("GDAL_PAM_ENABLED", "NO")

# specification -----------------------------------------------------------------

# map: the name in the files; unit: of the median and quantiles; to_unit:
# from the table unit of the predictions (after exp) to that unit; scale:
# unit per integer step of those bands
spec_tbl_map <- tibble::tribble(
  ~target_var,         ~map,                ~unit,   ~to_unit, ~scale,
  "rooting_depth",     "max_rooting_depth", "m",     0.01,     0.01,
  "d95_extrapolated",  "d95",               "m",     1,        0.001,
  "root_shoot_ratio",  "root_shoot_ratio",  "ratio", 1,        0.001
)

# bands of every map file, in this order. source: the prediction COG ("qrf",
# modelling scale) or the AOA COG ("aoa"); kind "exp": exp(x) x to_unit, in
# the unit and at the scale of the map; "as_is": the value of the source at
# the scale of the band
spec_tbl_band <- tibble::tribble(
  ~band,    ~source, ~source_band, ~kind,   ~band_scale, ~band_unit,
  "median", "qrf",   "median",     "exp",   NA,          NA,
  "sd_log", "qrf",   "sd",         "as_is", 0.001,       "natural log of the value",
  "q05",    "qrf",   "q05",        "exp",   NA,          NA,
  "q25",    "qrf",   "q25",        "exp",   NA,          NA,
  "q75",    "qrf",   "q75",        "exp",   NA,          NA,
  "q95",    "qrf",   "q95",        "exp",   NA,          NA,
  "aoa",    "aoa",   "AOA",        "as_is", 1,           "1 inside the AOA, 0 outside",
  "di",     "aoa",   "DI",         "as_is", 0.001,       "dissimilarity index",
  "lpd",    "aoa",   "LPD",        "as_is", 1,           "training locations"
)

# one row per map and band; k = integer steps per unit of the source after
# exp (exp bands) or as it is (rounded to 6 digits: 1 / 0.001 in double)
spec_tbl <- tidyr::expand_grid(spec_tbl_map, spec_tbl_band) %>%
  dplyr::mutate(
    band_index = match(band, spec_tbl_band$band),
    unit_band = dplyr::if_else(is.na(band_unit), unit, band_unit),
    scale_band = dplyr::if_else(is.na(band_scale), scale, band_scale),
    k = round(dplyr::if_else(kind == "exp", to_unit, 1) / scale_band, 6)
  ) %>%
  dplyr::select(target_var, map, band_index, band, source, source_band, kind, to_unit,
                scale = scale_band, unit = unit_band, k)

# helpers -----------------------------------------------------------------------

secs_since <- function(t0) as.numeric(difftime(Sys.time(), t0, units = "secs"))
all_ok <- function(x) isTRUE(all(x))
f_tile <- function(map, tile_id) file.path(dir_tiles, map, paste0(tile_id, ".tif"))
f_vrt <- function(map) file.path(dir_stage, paste0(map, "_int16.vrt"))
f_zenodo <- function(map) file.path(dir_zenodo, paste0("roots_", map, "_250m.tif"))
f_gee <- function(map, strip) file.path(dir_gee, sprintf("roots_%s_4326_s%02d.tif", map, strip))

write_out <- function(x, f) {
  write_csv_project(x, f)
  message(format(Sys.time(), "%H:%M:%S"), " ", basename(f), " (", nrow(x), " rows)")
  invisible(f)
}

tile_ext <- function(tile) {
  terra::ext(
    grid_xmin + (tile$col0 - 1) * res,
    grid_xmin + (tile$col0 - 1 + tile$ncols) * res,
    grid_ymax - (tile$row0 - 1 + tile$nrows) * res,
    grid_ymax - (tile$row0 - 1) * res
  )
}

open_src <- function(f, band_names) {
  r <- terra::rast(f)
  if (terra::nlyr(r) != length(band_names)) stop(f, ": ", terra::nlyr(r), " bands, expected ", length(band_names))
  names(r) <- band_names
  r
}

# the six sources of a process
open_sources <- function() {
  src <- lapply(spec_tbl_map$map, function(m) {
    list(qrf = open_src(src_qrf[[m]], stat_names), aoa = open_src(src_aoa[[m]], aoa_names))
  })
  names(src) <- spec_tbl_map$map
  assign("src_rasters", src, envir = .GlobalEnv)
  invisible(TRUE)
}

# a window of a source, as the prediction reads it
read_window <- function(r, tile) {
  on.exit(try(terra::readStop(r), silent = TRUE))
  terra::readStart(r)
  v <- terra::readValues(r, row = tile$row0, nrows = tile$nrows, col = tile$col0, ncols = tile$ncols,
                         mat = TRUE)
  colnames(v) <- names(r)
  v
}

# values expected in the copy (unit of the band) from the values of the
# sources (vq: predictions, va: AOA), one column per band of s
expected_values <- function(vq, va, s) {
  ex <- vapply(seq_len(nrow(s)), function(j) {
    x <- if (s$source[j] == "qrf") vq[, s$source_band[j]] else va[, s$source_band[j]]
    if (s$kind[j] == "exp") exp(x) * s$to_unit[j] else x
  }, numeric(nrow(vq)))
  matrix(ex, nrow = nrow(vq), dimnames = list(NULL, s$band))
}

# the integers of one tile of a map, one column per band
tile_ints <- function(m, tile) {
  s <- spec_tbl[spec_tbl$map == m, ]
  q <- read_window(src_rasters[[m]]$qrf, tile)
  a <- read_window(src_rasters[[m]]$aoa, tile)
  v <- matrix(NA_real_, nrow = nrow(q), ncol = nrow(s), dimnames = list(NULL, s$band))
  for (j in seq_len(nrow(s))) {
    x <- if (s$source[j] == "qrf") q[, s$source_band[j]] else a[, s$source_band[j]]
    if (s$kind[j] == "exp") x <- exp(x)
    v[, j] <- round(x * s$k[j])
  }
  v
}

# an int16 tile without scale (the scale goes to the VRT): the values are
# integers already, so the truncation of terra does not touch them; read
# back and compared before the rename
write_tile <- function(v, tile, f) {
  o <- terra::rast(nrows = tile$nrows, ncols = tile$ncols, nlyrs = ncol(v), extent = tile_ext(tile),
                   crs = grid_crs)
  terra::values(o) <- v
  names(o) <- colnames(v)
  part <- sub("\\.tif$", "_part.tif", f)
  if (file.exists(part)) file.remove(part)
  terra::writeRaster(o, part, datatype = "INT2S", NAflag = nodata_int, overwrite = TRUE,
                     gdal = c("COMPRESS=DEFLATE", "PREDICTOR=2", "TILED=YES"))
  # the handle released before the rename (Windows refuses to rename an open
  # file)
  rb <- terra::rast(part)
  b <- terra::values(rb, mat = TRUE)
  rm(rb)
  gc(verbose = FALSE)
  same <- (b == v) | (is.na(b) & is.na(v))
  same[is.na(same)] <- FALSE
  if (!all(same)) stop("tile read back differs from the values computed")
  if (file.exists(f)) file.remove(f)
  if (!file.rename(part, f)) stop("could not rename ", part)
  invisible(f)
}

# one tile of one map: read, integers, write. n_partial_na: cells with NA
# in some bands only (expected 0: one domain); n_out_of_range: values beyond
# the int16 (the tile is not written)
convert_tile <- function(job) {
  t0 <- Sys.time()
  m <- job$map
  tile <- job$tile
  row <- function(status, n_cells = NA_real_, n_partial = NA_real_, n_out = NA_real_) {
    tibble::tibble(map = m, tile_id = tile$tile_id, status = status, n_cells = n_cells,
                   n_partial_na = n_partial, n_out_of_range = n_out, seconds = round(secs_since(t0), 1))
  }
  v <- tryCatch(tile_ints(m, tile), error = function(e) conditionMessage(e))
  if (is.character(v)) return(row(paste("error: read:", v)))
  n_na <- rowSums(is.na(v))
  n_cells <- sum(n_na == 0)
  n_partial <- sum(n_na > 0 & n_na < ncol(v))
  n_out <- sum(abs(v) > int_max, na.rm = TRUE)
  if (n_out > 0) return(row("error: values beyond the int16", n_cells, n_partial, n_out))
  wr <- tryCatch({
    write_tile(v, tile, f_tile(m, tile$tile_id))
    "done"
  }, error = function(e) paste("error: write:", conditionMessage(e)))
  row(wr, n_cells, n_partial, n_out)
}

# band names, scales and offsets of a map written into a VRT, in place of
# any there (gdalbuildvrt and gdal_translate -of VRT leave them out or carry
# those of the source)
vrt_set_bands <- function(vrt, s) {
  x <- readLines(vrt)
  x <- x[!grepl("^\\s*<(Description|Scale|Offset)>", x)]
  i <- grep("<VRTRasterBand ", x, fixed = TRUE)
  if (length(i) != nrow(s)) stop(vrt, ": ", length(i), " bands for ", nrow(s), " in the spec")
  for (j in rev(seq_along(i))) {
    x <- append(x, c(paste0("    <Description>", s$band[j], "</Description>"),
                     "    <Offset>0</Offset>",
                     paste0("    <Scale>", format(s$scale[j], scientific = FALSE), "</Scale>")), after = i[j])
  }
  writeLines(x, vrt)
  invisible(vrt)
}

# VRT of int16 tiles on the whole grid (te), checked to hold every tile in
# every band (gdalbuildvrt skips a file it cannot open, with a warning only)
build_vrt <- function(files, vrt, s, te) {
  opt <- c("-tr", sprintf("%.0f", res), sprintf("%.0f", res), "-vrtnodata", sprintf("%.0f", nodata_int),
           "-te", sprintf("%.0f", te))
  if (file.exists(vrt)) file.remove(vrt)
  suppressWarnings(sf::gdal_utils("buildvrt", source = files, destination = vrt, options = opt,
                                  config_options = gdal_cfg))
  n_src <- sum(grepl("<SourceFilename", readLines(vrt), fixed = TRUE))
  if (n_src != length(files) * nrow(s)) stop(vrt, ": ", n_src, " sources for ", length(files), " tiles x ", nrow(s))
  vrt_set_bands(vrt, s)
}

# COG of a VRT, written as _part and renamed
cog_from_vrt <- function(vrt, f, resampling, threads) {
  part <- sub("\\.tif$", "_part.tif", f)
  if (file.exists(part)) file.remove(part)
  sf::gdal_utils("translate", source = vrt, destination = part, options = c(
    "-of", "COG", "-a_nodata", sprintf("%.0f", nodata_int),
    "-co", "COMPRESS=DEFLATE", "-co", "PREDICTOR=YES",
    "-co", paste0("OVERVIEW_RESAMPLING=", resampling), "-co", "BIGTIFF=YES",
    "-co", paste0("NUM_THREADS=", threads)
  ), config_options = gdal_cfg)
  if (file.exists(f)) file.remove(f)
  if (!file.rename(part, f)) stop("could not rename ", part)
  invisible(f)
}

# header of a copy: band names, scales, offsets, int16, NoData, compression
# and layout read back from the file
check_header <- function(f, s) {
  b <- terra::rast(f)
  sc <- terra::scoff(b)
  info <- terra::describe(f)
  tag <- function(key) {
    x <- grep(paste0(key, "="), info, value = TRUE)
    if (length(x) == 0) NA_character_ else trimws(sub(paste0(".*", key, "="), "", x[1]))
  }
  tibble::tibble(
    names_ok = identical(names(b), s$band),
    scale_ok = isTRUE(all(abs(sc[, 1] - s$scale) < 1e-12)),
    offset_ok = isTRUE(all(sc[, 2] == 0)),
    # the type stored, from gdalinfo (terra may report the type after the
    # scale)
    int16_ok = sum(grepl("Type=Int16", info, fixed = TRUE)) == nrow(s),
    nodata_ok = sum(grepl(paste0("NoData Value=", nodata_int), info, fixed = TRUE)) == nrow(s),
    compression = tag("COMPRESSION"),
    layout = tag("LAYOUT")
  )
}

# exact statistics read by GDAL (min and max from the STATISTICS_* metadata,
# at full precision), in the stored values
band_stats <- function(f) {
  js <- sf::gdal_utils("info", f, options = c("-stats", "-json"), quiet = TRUE, config_options = gdal_cfg)
  b <- jsonlite::fromJSON(js, simplifyVector = FALSE)$bands
  md <- function(x, key) as.numeric(x$metadata[[1]][[key]])
  tibble::tibble(
    band = seq_along(b),
    min = vapply(b, function(x) md(x, "STATISTICS_MINIMUM"), numeric(1)),
    max = vapply(b, function(x) md(x, "STATISTICS_MAXIMUM"), numeric(1)),
    valid_pct = vapply(b, function(x) md(x, "STATISTICS_VALID_PERCENT"), numeric(1))
  )
}

stats_job <- function(job) {
  t0 <- Sys.time()
  band_stats(job$file) %>%
    dplyr::mutate(map = job$map, source = job$source, source_band = job$bands[band], file = basename(job$file),
                  minutes = round(secs_since(t0) / 60, 1)) %>%
    dplyr::select(map, source, band, source_band, min, max, valid_pct, file, minutes)
}

# range of every band of the copy from the statistics of its source
make_range <- function(src_stats) {
  spec_tbl %>%
    dplyr::left_join(src_stats %>% dplyr::select(map, source, source_band, src_min = min, src_max = max),
                     by = c("map", "source", "source_band")) %>%
    dplyr::mutate(
      min_unit = dplyr::if_else(kind == "exp", exp(src_min) * to_unit, src_min),
      max_unit = dplyr::if_else(kind == "exp", exp(src_max) * to_unit, src_max),
      min_steps = round(min_unit / scale),
      max_steps = round(max_unit / scale),
      within_int16 = pmax(abs(min_steps), abs(max_steps)) <= int_max,
      max_rel_err_at_min = dplyr::if_else(min_unit > 0, 0.5 * scale / min_unit, NA_real_)
    ) %>%
    dplyr::select(map, band, unit, scale, src_min, src_max, min_unit, max_unit, min_steps, max_steps,
                  within_int16, max_rel_err_at_min)
}

# a job of the first pool: the exact statistics of a source COG (the longest
# jobs, first) or one tile
prep_job <- function(job) {
  if (job$kind == "stats") {
    tryCatch(stats_job(job), error = function(e) tibble::tibble(map = job$map, source = job$source,
                                                                 error = conditionMessage(e)))
  } else {
    convert_tile(job)
  }
}

init_worker <- function() {
  suppressPackageStartupMessages({
    library(terra)
    library(dplyr)
  })
  terra::terraOptions(progress = 0, memfrac = 0.02, tempdir = dir_terra_tmp)
  terra::setGDALconfig("GDAL_PAM_ENABLED", "NO")
  open_sources()
  Sys.getpid()
}

export_names <- c(
  "spec_tbl", "spec_tbl_map", "src_qrf", "src_aoa", "stat_names", "aoa_names", "grid_xmin", "grid_xmax",
  "grid_ymin", "grid_ymax", "grid_crs", "res", "nodata_int", "int_max", "dir_tiles", "dir_terra_tmp",
  "dir_stage", "dir_zenodo", "dir_gee", "gdal_cfg", "threads_cog", "threads_gee", "gee_res_deg",
  "gee_strip_cells", "n_check_points", "overwrite_full", "secs_since", "f_tile", "f_vrt", "f_zenodo", "f_gee",
  "tile_ext", "open_src", "open_sources", "read_window", "expected_values", "tile_ints", "write_tile",
  "convert_tile", "vrt_set_bands", "build_vrt", "cog_from_vrt", "check_header", "band_stats", "stats_job",
  "prep_job", "init_worker", "ensure_dir"
)

# a list of jobs in a cluster of PSOCK processes, each with the sources open
run_cluster <- function(x, fun, n, extra = character(0)) {
  cl <- parallel::makeCluster(min(n, length(x)), type = "PSOCK")
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterExport(cl, c(export_names, extra), envir = .GlobalEnv)
  parallel::clusterCall(cl, init_worker)
  parallel::parLapplyLB(cl, x, fun, chunk.size = 1)
}

# sources -----------------------------------------------------------------------

src_qrf <- stats::setNames(vapply(spec_tbl_map$target_var, file_cog, character(1)), spec_tbl_map$map)
src_aoa <- stats::setNames(vapply(spec_tbl_map$target_var, file_aoa, character(1)), spec_tbl_map$map)
stop_if_missing(c(src_qrf, src_aoa, file_tile_index, vapply(spec_tbl_map$target_var, file_aoa_thr, character(1))))
g <- grid_template(res)
for (f in c(src_qrf, src_aoa)) {
  r <- terra::rast(f)
  if (!isTRUE(terra::compareGeom(r, g, lyrs = FALSE, crs = FALSE, ext = TRUE, rowcol = TRUE,
                                 stopOnError = FALSE))) {
    stop(f, ": not on the 250 m grid of the project")
  }
}
rm(r, g)
tile_index <- readr::read_csv2(file_tile_index, col_types = readr::cols(tile_id = "c", .default = "d"))
tiles_domain <- tile_index %>% dplyr::filter(n_domain > 0)
spec_key <- spec_tbl %>% dplyr::select(map, band, source, source_band, kind, k)
maps <- spec_tbl_map$map
message("GDAL ", sf::sf_extSoftVersion()[["GDAL"]], "; tiles with domain: ", nrow(tiles_domain))

write_out(spec_tbl, file.path(dir_dist, "distribution_spec.csv"))

# DI threshold of each map (02_aoa.R, main variant), for the README
thr_tbl <- dplyr::bind_rows(lapply(seq_len(nrow(spec_tbl_map)), function(i) {
  tv <- spec_tbl_map$target_var[i]
  readr::read_csv2(file_aoa_thr(tv), col_types = readr::cols(threshold = "d", .default = "c")) %>%
    dplyr::filter(variant == "main") %>%
    dplyr::transmute(target_var, map = spec_tbl_map$map[i], weights, partitions, di_threshold = threshold)
}))
write_out(thr_tbl, file.path(dir_dist, "distribution_aoa_threshold.csv"))

# (a) statistics of the sources and tiles ---------------------------------------

# one pool: the exact statistics of the six source COGs (one full read each,
# the longest jobs, first) and the tiles of the three maps not made yet. A
# tile that fails stops the run after the pool (run again: the done ones are
# kept)
if (file.exists(file_spec_tiles) && !overwrite_tiles) {
  old <- readr::read_csv2(file_spec_tiles, col_types = readr::cols(k = "d", .default = "c"))
  if (!isTRUE(all.equal(as.data.frame(old), as.data.frame(spec_key), check.attributes = FALSE))) {
    stop("the spec changed since the tiles were made (", file_spec_tiles,
         "): set overwrite_tiles <- TRUE to make them again")
  }
}
for (m in maps) ensure_dir(file.path(dir_tiles, m))
stat_jobs <- c(
  lapply(maps, function(m) list(kind = "stats", map = m, source = "qrf", file = src_qrf[[m]], bands = stat_names)),
  lapply(maps, function(m) list(kind = "stats", map = m, source = "aoa", file = src_aoa[[m]], bands = aoa_names))
)
jobs <- tidyr::expand_grid(map = maps, tile_id = tiles_domain$tile_id)
todo <- jobs[overwrite_tiles | !file.exists(f_tile(jobs$map, jobs$tile_id)), ]
tile_jobs <- lapply(seq_len(nrow(todo)), function(i) {
  list(kind = "tile", map = todo$map[i], tile = tiles_domain[match(todo$tile_id[i], tiles_domain$tile_id), ])
})
message(format(Sys.time(), "%H:%M:%S"), " statistics of 6 sources and ", nrow(todo), " of ", nrow(jobs),
        " tiles (", nrow(jobs) - nrow(todo), " done before), ", n_workers, " processes")
res_prep <- run_cluster(c(stat_jobs, tile_jobs), prep_job, n_workers)
src_stats <- dplyr::bind_rows(res_prep[seq_along(stat_jobs)])
if ("error" %in% names(src_stats) && any(!is.na(src_stats$error))) {
  print(as.data.frame(src_stats %>% dplyr::filter(!is.na(error))))
  stop("statistics of the sources with error (above)")
}
write_out(src_stats, file.path(dir_dist, "distribution_source_stats.csv"))
range_tbl <- make_range(src_stats)
write_out(range_tbl, file.path(dir_dist, "distribution_range.csv"))
if (!all_ok(range_tbl$within_int16)) stop("bands beyond the int16 (distribution_range.csv)")

tile_log <- dplyr::bind_rows(res_prep[-seq_along(stat_jobs)])
if (nrow(tile_log) > 0) {
  write_out(tile_log, file.path(dir_dist, "distribution_tiles.csv"))
  bad <- tile_log %>% dplyr::filter(status != "done")
  if (nrow(bad) > 0) {
    print(as.data.frame(utils::head(bad, 20)))
    stop(nrow(bad), " tiles failed (above, all in distribution_tiles.csv); run again to retry them")
  }
  if (!all_ok(tile_log$n_partial_na == 0)) warning("tiles with NA in some bands only (distribution_tiles.csv)")
}
write_out(spec_key, file_spec_tiles)
for (m in maps) {
  n_miss <- sum(!file.exists(f_tile(m, tiles_domain$tile_id)))
  if (n_miss > 0) stop(m, ": ", n_miss, " tiles missing; run again")
}

# (b) VRT of each map on the whole grid ---------------------------------------------

vrt_job <- function(m) {
  tryCatch({
    build_vrt(f_tile(m, tiles_domain$tile_id), f_vrt(m), spec_tbl[spec_tbl$map == m, ],
              te = c(grid_xmin, grid_ymin, grid_xmax, grid_ymax))
    "done"
  }, error = function(e) paste(m, "VRT not written:", conditionMessage(e)))
}
vrt_status <- unlist(run_cluster(maps, vrt_job, length(maps), extra = c("vrt_job", "tiles_domain")))
if (any(vrt_status != "done")) stop(paste(vrt_status[vrt_status != "done"], collapse = "; "))

# (c) Zenodo COGs and Earth Engine strips in one pool ----------------------------

# the three Zenodo COGs first (the longest; threads_cog GDAL threads each)
# and the 36 strips beside them, warped from the same VRT (the integers of
# the Zenodo COG, so the strips do not wait for it): EPSG:4326 at
# gee_res_deg, nearest (integers unchanged), strips of the global grid with
# edges on multiples of the cell (they join without gap or overlap), a stage
# GeoTIFF wrapped in a VRT with the band names and scales, and the COG
# (overviews by nearest); stage and VRT removed after each strip

gee_strips <- function() {
  n_col <- round(360 / gee_res_deg)
  starts <- seq(0, n_col - 1, by = gee_strip_cells)
  tibble::tibble(
    strip = seq_along(starts),
    xmin = -180 + starts * gee_res_deg,
    xmax = -180 + pmin(starts + gee_strip_cells, n_col) * gee_res_deg
  )
}

# one strip from the VRT of the tiles of a map
warp_strip <- function(m, strip, f) {
  s <- spec_tbl[spec_tbl$map == m, ]
  st <- gee_strips()[strip, ]
  dir_st <- ensure_dir(file.path(dir_stage, "gee", m))
  stage <- file.path(dir_st, basename(f))
  vrt <- sub("\\.tif$", ".vrt", stage)
  res_txt <- format(gee_res_deg, scientific = FALSE)
  if (file.exists(stage)) file.remove(stage)
  sf::gdal_utils("warp", source = f_vrt(m), destination = stage, options = c(
    "-t_srs", "EPSG:4326", "-tr", res_txt, res_txt,
    "-te", sprintf("%.8f", c(st$xmin, -90, st$xmax, 90)),
    "-r", "near", "-ot", "Int16",
    "-srcnodata", sprintf("%.0f", nodata_int), "-dstnodata", sprintf("%.0f", nodata_int),
    "-co", "COMPRESS=DEFLATE", "-co", "TILED=YES", "-co", "BIGTIFF=YES",
    "-wo", paste0("NUM_THREADS=", threads_gee), "-multi",
    # warp memory of 1 GB (the default 64 MB cuts a strip of 13334 x 80000
    # cells in many small chunks)
    "-wm", "1024"
  ), config_options = gdal_cfg)
  if (file.exists(vrt)) file.remove(vrt)
  sf::gdal_utils("translate", source = stage, destination = vrt, options = c("-of", "VRT"),
                 config_options = gdal_cfg)
  vrt_set_bands(vrt, s)
  cog_from_vrt(vrt, f, "NEAREST", threads_gee)
  file.remove(c(vrt, stage))
  invisible(f)
}

# one job of the pool: a Zenodo COG or an Earth Engine strip
build_job <- function(job) {
  t0 <- Sys.time()
  row <- function(status) {
    tibble::tibble(kind = job$kind, map = job$map, strip = job$strip, file = basename(job$file),
                   status = status, gb = if (file.exists(job$file)) file.size(job$file) / 1e9 else NA_real_,
                   minutes = round(secs_since(t0) / 60, 1))
  }
  if (file.exists(job$file) && !overwrite_full) return(row("kept"))
  out <- tryCatch({
    if (job$kind == "zenodo") {
      cog_from_vrt(f_vrt(job$map), job$file, "AVERAGE", threads_cog)
    } else {
      warp_strip(job$map, job$strip, job$file)
    }
    "done"
  }, error = function(e) paste("error:", conditionMessage(e)))
  row(out)
}

strips <- gee_strips()
build_jobs <- c(
  lapply(maps, function(m) list(kind = "zenodo", map = m, strip = NA_integer_, file = f_zenodo(m))),
  unlist(lapply(maps, function(m) lapply(strips$strip, function(k) {
    list(kind = "gee", map = m, strip = k, file = f_gee(m, k))
  })), recursive = FALSE)
)
message(format(Sys.time(), "%H:%M:%S"), " ", length(build_jobs), " files (Zenodo COGs and Earth Engine strips), ",
        min(n_workers, length(build_jobs)), " processes")
build_log <- dplyr::bind_rows(run_cluster(build_jobs, build_job, n_workers,
                                          extra = c("build_job", "warp_strip", "gee_strips")))
write_out(build_log, file.path(dir_dist, "distribution_full_build.csv"))
if (any(!build_log$status %in% c("done", "kept"))) {
  print(as.data.frame(build_log %>% dplyr::filter(!status %in% c("done", "kept"))))
  stop("files with error (above); run again (the done ones are kept)")
}

# (d) checks and md5 --------------------------------------------------------------

zenodo_stats_check <- function(m) {
  t0 <- Sys.time()
  s <- spec_tbl[spec_tbl$map == m, ]
  f <- f_zenodo(m)
  st <- band_stats(f)
  src <- src_stats[src_stats$map == m, ]
  i_src <- match(paste(s$source, s$source_band), paste(src$source, src$source_band))
  steps_of <- function(x) ifelse(s$kind == "exp", round(exp(x) * s$k), round(x * s$k))
  dplyr::bind_cols(
    tibble::tibble(map = m, file = basename(f), gb = file.size(f) / 1e9),
    check_header(f, s),
    tibble::tibble(
      max_minmax_diff_steps = max(abs(st$min - steps_of(src$min[i_src])), abs(st$max - steps_of(src$max[i_src]))),
      max_valid_pct_diff = max(abs(st$valid_pct - src$valid_pct[i_src])),
      minutes_stats = round(secs_since(t0) / 60, 1)
    )
  )
}

# the stored integers at some cells or points (terra issue
# rspatial/terra#2242: the copies are opened with raw = TRUE, and each
# integer goes to its unit here by the scale of its band in the spec)
read_ints <- function(r, y) {
  v <- terra::extract(r, y)
  v <- as.matrix(v[, names(v) != "ID", drop = FALSE])
  v[v == nodata_int] <- NA
  v
}

points_check <- function(m) {
  s <- spec_tbl[spec_tbl$map == m, ]
  b <- terra::rast(f_zenodo(m), raw = TRUE)
  smp <- terra::spatSample(b[[1]], n_check_points, method = "random", na.rm = TRUE, cells = TRUE)
  cells <- smp$cell
  int_b <- read_ints(b, cells)[, s$band, drop = FALSE]
  vb <- int_b * matrix(s$scale, nrow(int_b), nrow(s), byrow = TRUE)
  vq <- as.matrix(terra::extract(src_rasters[[m]]$qrf, cells)[, stat_names, drop = FALSE])
  va <- as.matrix(terra::extract(src_rasters[[m]]$aoa, cells)[, aoa_names, drop = FALSE])
  ex <- expected_values(vq, va, s)
  err <- abs(vb - ex) / matrix(s$scale, nrow(vb), nrow(s), byrow = TRUE)
  ok <- (err <= 0.5 + 1e-6) | (is.na(vb) & is.na(ex))
  ok[is.na(ok)] <- FALSE
  tibble::tibble(map = m, points_checked = nrow(vb), points_equal = sum(rowSums(ok) == ncol(ok)),
                 points_max_err_steps = max(c(0, err), na.rm = TRUE),
                 points_inside_aoa = sum(int_b[, "aoa"] == 1, na.rm = TRUE))
}

gee_points_check <- function(m) {
  s <- spec_tbl[spec_tbl$map == m, ]
  files <- f_gee(m, gee_strips()$strip)
  z <- terra::rast(f_zenodo(m), raw = TRUE)
  # VRT of the strips (terra::vrt), opened again without the scales
  v <- terra::rast(terra::sources(terra::vrt(files))[1], raw = TRUE)
  pts <- terra::spatSample(v[[1]], n_check_points, method = "random", na.rm = TRUE, as.points = TRUE,
                           values = FALSE)
  ctr <- terra::xyFromCell(v, terra::cellFromXY(v, terra::crds(pts)))
  ctr_v <- terra::vect(ctr, crs = "EPSG:4326")
  # band by position (the VRT of terra may not carry the band names; the
  # names of the strips are checked by check_header below)
  int_g <- read_ints(v, ctr_v)
  int_z <- read_ints(z, terra::project(ctr_v, terra::crs(z)))
  if (ncol(int_g) != nrow(s) || ncol(int_z) != nrow(s)) stop(m, ": bands read differ from the spec")
  # equal integers, or NA in both; NA in only one of them is a mismatch
  eq <- (int_g == int_z) | (is.na(int_g) & is.na(int_z))
  eq[is.na(eq)] <- FALSE
  hdr <- dplyr::bind_rows(lapply(files, check_header, s = s))
  tibble::tibble(map = m, names_ok = all(hdr$names_ok), scale_ok = all(hdr$scale_ok),
                 offset_ok = all(hdr$offset_ok), int16_ok = all(hdr$int16_ok), nodata_ok = all(hdr$nodata_ok),
                 points_checked = nrow(int_g), points_equal = sum(rowSums(eq) == ncol(int_g)),
                 points_inside_aoa = sum(int_z[, match("aoa", s$band)] == 1, na.rm = TRUE))
}

# what terra reads with the scales, against the stored integers x the scale
# of each band, at the same cells: extract by cell and by point, and crop +
# values on the first n_crop cells; maximum difference in steps of the band
# (0 = right). For the users of terra (README of the Zenodo record)
terra_read_check <- function(m, n = 200, n_crop = 20) {
  s <- spec_tbl[spec_tbl$map == m, ]
  f <- f_zenodo(m)
  b <- terra::rast(f)
  b_raw <- terra::rast(f, raw = TRUE)
  cells <- terra::spatSample(b_raw[[1]], n, method = "random", na.rm = TRUE, cells = TRUE)$cell
  sc <- matrix(s$scale, length(cells), nrow(s), byrow = TRUE)
  right <- read_ints(b_raw, cells)[, s$band, drop = FALSE] * sc
  xy <- terra::xyFromCell(b, cells)
  by_cell <- as.matrix(terra::extract(b, cells)[, s$band, drop = FALSE])
  by_point <- as.matrix(terra::extract(b, terra::vect(xy, crs = terra::crs(b)))[, s$band, drop = FALSE])
  n_crop <- min(n_crop, length(cells))
  by_crop <- t(vapply(seq_len(n_crop), function(i) {
    e <- terra::ext(xy[i, 1] - res / 4, xy[i, 1] + res / 4, xy[i, 2] - res / 4, xy[i, 2] + res / 4)
    as.numeric(terra::values(terra::crop(b, e, snap = "out"), mat = TRUE)[1, s$band])
  }, numeric(nrow(s))))
  steps <- function(x) {
    k <- seq_len(nrow(x))
    apply(abs(x - right[k, , drop = FALSE]) / sc[k, , drop = FALSE], 2, function(z) max(c(0, z), na.rm = TRUE))
  }
  tibble::tibble(map = m, band = s$band, scale = s$scale, scale_scoff = terra::scoff(b)[, 1],
                 extract_cell_max_diff_steps = steps(by_cell), extract_point_max_diff_steps = steps(by_point),
                 crop_values_max_diff_steps = steps(by_crop), cells = length(cells), cells_crop = n_crop,
                 terra = as.character(utils::packageVersion("terra")), gdal = terra::gdal())
}

md5_row <- function(f) {
  tibble::tibble(folder = basename(dirname(f)), file = basename(f), bytes = file.size(f),
                 md5 = unname(tools::md5sum(f)))
}

# one job of the pool; an error comes back as a row, so one failed check
# does not stop the others
check_job <- function(job) {
  value <- tryCatch(
    switch(job$kind,
           zenodo_stats = zenodo_stats_check(job$map),
           zenodo_points = points_check(job$map),
           gee_points = gee_points_check(job$map),
           terra_read = terra_read_check(job$map),
           md5 = md5_row(job$file)),
    error = function(e) tibble::tibble(map = job$map, file = job$file, error = conditionMessage(e))
  )
  list(kind = job$kind, value = value)
}
pick_kind <- function(res_chk, k) dplyr::bind_rows(lapply(Filter(function(x) x$kind == k, res_chk), `[[`, "value"))

# the exact statistics of the three Zenodo copies first (the longest), then
# the md5 of every file and the point checks
f_all <- c(f_zenodo(maps), unlist(lapply(maps, function(m) f_gee(m, strips$strip))))
check_jobs <- c(
  lapply(maps, function(m) list(kind = "zenodo_stats", map = m, file = f_zenodo(m))),
  lapply(f_all, function(f) list(kind = "md5", map = NA_character_, file = f)),
  lapply(maps, function(m) list(kind = "zenodo_points", map = m, file = f_zenodo(m))),
  lapply(maps, function(m) list(kind = "gee_points", map = m, file = NA_character_)),
  lapply(maps, function(m) list(kind = "terra_read", map = m, file = f_zenodo(m)))
)
message(format(Sys.time(), "%H:%M:%S"), " ", length(check_jobs), " checks and md5")
res_chk <- run_cluster(check_jobs, check_job, n_workers,
                       extra = c("check_job", "zenodo_stats_check", "read_ints", "points_check",
                                 "gee_points_check", "terra_read_check", "gee_strips", "md5_row", "src_stats"))
errors <- dplyr::bind_rows(lapply(res_chk, function(x) if ("error" %in% names(x$value)) x$value))
if (nrow(errors) > 0) {
  message("\nchecks with error:")
  print(as.data.frame(errors))
}

md5_tbl <- pick_kind(res_chk, "md5")
write_out(md5_tbl, file.path(dir_dist, "distribution_md5.csv"))
terra_tbl <- pick_kind(res_chk, "terra_read")
write_out(terra_tbl, file.path(dir_dist, "distribution_terra_read.csv"))
full_tbl <- pick_kind(res_chk, "zenodo_stats") %>%
  dplyr::left_join(pick_kind(res_chk, "zenodo_points"), by = "map")
write_out(full_tbl, file.path(dir_dist, "distribution_full_8857.csv"))
gee_tbl <- build_log %>%
  dplyr::filter(kind == "gee") %>%
  dplyr::group_by(map) %>%
  dplyr::summarise(n_strips = dplyr::n(), gb_total = sum(gb), gb_largest_strip = max(gb),
                   minutes = sum(minutes), .groups = "drop") %>%
  dplyr::left_join(pick_kind(res_chk, "gee_points"), by = "map")
write_out(gee_tbl, file.path(dir_dist, "distribution_full_gee.csv"))

# check ----------------------------------------------------------------------
# expected: every band within the int16 (distribution_range.csv); 2,818
# tiles per map without error and without partial NA; three Zenodo files
# (about 20 GB each) with the header right, min and max within one step of
# the sources, the same valid percent and the 2,000 points equal; 36 strips,
# the largest under 9.5 GB, header right and the 2,000 points equal per map;
# in distribution_terra_read.csv, crop + values right (0 steps) and, with a
# terra affected by rspatial/terra#2242, extract wrong in the bands whose
# scale differs from that of band 1

zenodo_ok <- nrow(full_tbl) == length(maps) && all_ok(full_tbl$names_ok) && all_ok(full_tbl$scale_ok) &&
  all_ok(full_tbl$offset_ok & full_tbl$int16_ok & full_tbl$nodata_ok) && all_ok(full_tbl$layout == "COG") &&
  all_ok(full_tbl$max_minmax_diff_steps <= 1) && all_ok(full_tbl$max_valid_pct_diff < 1e-6) &&
  all_ok(full_tbl$points_equal == full_tbl$points_checked)
gee_ok <- nrow(gee_tbl) == length(maps) && all_ok(gee_tbl$n_strips == nrow(strips)) &&
  all_ok(gee_tbl$gb_largest_strip < 9.5) && all_ok(gee_tbl$names_ok & gee_tbl$scale_ok) &&
  all_ok(gee_tbl$offset_ok & gee_tbl$int16_ok & gee_tbl$nodata_ok) &&
  all_ok(gee_tbl$points_equal == gee_tbl$points_checked)

message("\nrange of every band in the unit of the copy (exact, whole maps):")
print(as.data.frame(range_tbl %>% dplyr::select(map, band, unit, scale, min_unit, max_unit, within_int16)))
message("\nDI thresholds (02_aoa.R, main):")
print(as.data.frame(thr_tbl %>% dplyr::select(map, di_threshold)))
message("\nZenodo copy (EPSG:8857):")
print(as.data.frame(full_tbl))
message("total: ", round(sum(full_tbl$gb, na.rm = TRUE), 1), " GB; Zenodo copy ok: ", zenodo_ok)
message("\nEarth Engine copy (EPSG:4326, strips):")
print(as.data.frame(gee_tbl))
message("Earth Engine copy ok: ", gee_ok)
message("\nterra reading the scales (difference in steps of the band; 0 = right):")
print(as.data.frame(terra_tbl %>% dplyr::select(map, band, scale, scale_scoff, extract_cell_max_diff_steps,
                                                extract_point_max_diff_steps, crop_values_max_diff_steps)))
message("elapsed: ", round(as.numeric(difftime(Sys.time(), t1, units = "mins")), 1), " min")
