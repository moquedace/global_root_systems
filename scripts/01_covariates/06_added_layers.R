rm(list = ls()); gc()

# three subsurface layers added to the covariate stack for the roots ----------
#
# Water table depth (Fan et al. 2017), depth to bedrock (Shangguan et al.
# 2017) and permafrost zonation index (Gruber 2012), layers that may limit
# how far roots reach, from the sources to the 5 km and 250 m grids, with
# the gap rules, into the stack folder of each grid. They join the stack as
# any other layer (same grid, final domain, COG format and folder), but are
# listed apart, in catalog_added.csv: catalog.csv stays the 146 layers of
# 05, and read_stack_catalog() (00_config.R) reads both as one catalog.
# Every layer covers the whole final domain of 05, which is never reduced
# here: what the local fill cannot close is filled by a class rule, and a
# fill layer marks where.
#
# Steps:
#   (0) download of the bedrock and permafrost files; fixes at the native
#       grid, once (what the files declare against what they hold: the
#       overrides table, written to auxiliary/overrides.csv): Fan, the five
#       continental NetCDFs with the water table only where their mask
#       variable is 1, as depth below the surface, without the band next to
#       the edges of each file and without the piece of Iceland and
#       Greenland of the Eurasian file; Gruber, a VRT with the cell size of
#       its README, then its background taken out (the 0 of the sea, of the
#       lakes and of the cold land the file does not cover; the index on ice
#       stays); Shangguan, a header check and a VRT without the defective
#       tile at 179-180 E;
#   (1) one gdalwarp per layer to the project grid, bilinear, with the
#       options of 04 and CHECK_WITH_INVERT_PROJ (edge of the map, see
#       resample_added);
#   (2) 5 km only: the fill source of the local rule (mean of the valid
#       neighbours in a 3 x 3 window, fill_iter_max passes, ~50 km, no domain
#       mask), as in 05, and the donor table of the class rule;
#   (3) one pass per layer over the final domain: the source value, else the
#       local fill (the 5 km cell of the fill source, as in 05), else the
#       class rule; COG of the layer and of its fill layer
#       auxiliary/<layer>_fill.tif (0 source value, 1 local fill, 2 class
#       rule; not a covariate). Permafrost first: its finished layer gives
#       the classes of the other two;
#   (4) catalog_added.csv.
#
# class rule: a cell of the final domain still empty after the local fill
# takes the median of the donor cells of its class. Donors: cells of the 5
# km final domain with a source value, a random sample of donor_target
# cells. One table per layer, made at 5 km and used at 5 km and at 250 m,
# so both grids fill a class with the same value. Classes:
#   pzi  permafrost zonation index: pzi1 < 0.01, pzi2 0.01-0.1, pzi3 0.1-0.5,
#        pzi4 0.5-0.9, pzi5 >= 0.9
#   t    mean annual temperature (chelsa_bio01), bins of 2 degrees (levels 1
#        and 2) or 4 degrees (level 3), named by the lower bound
#   p    annual rainfall (chelsa_bio12): p1 < 250, p2 250-500, p3 500-1000,
#        p4 1000-2000, p5 >= 2000 mm
# Levels (a class with fewer than min_donors donors falls to the next): 1
# all, 2 without the rainfall, 3 temperature in 4 degree bins, 4 permafrost
# only. Water table and bedrock use pzi x t x p; permafrost uses t x p (it
# cannot be its own class), so levels 1 to 3. A cell without a class at any
# level stops the run.
#
# manual input: the water table of Fan et al. 2017 has no download here: the
#   five continental NetCDFs of the annual mean water table depth
#   (AFRICA_WTD_annualmean.nc, EURASIA_, NAMERICA_, OCEANIA_ and
#   SAMERICA_WTD_annualmean.nc; EartH2Observe project; global attributes cite
#   Fan et al. 2017, PNAS 114:10572) go in paths$raw/water_table_depth_fan
#   before the run.
# usage: after 05 at 5 km and 250 m.
# cost: hours to download the bedrock file (8.5 GB); then about 0.5 h at
#   5 km and 1 h at 250 m for the three layers, three at a time
# inputs: paths$raw/water_table_depth_fan (manual),
#   paths$raw/depth_to_bedrock_shangguan and paths$raw/permafrost_zonation_gruber
#   (downloaded here); paths$grid/grid_valid_5km.tif, domain_land_250m.tif,
#   domain_final_5km.tif and domain_final_250m.tif (02, 05); chelsa_bio01,
#   chelsa_bio12 and catalog.csv of stack_dir(5000) and paths$stack (05)
# outputs: in stack_dir(res) (data/stack_5km, data/stack_250m):
#   <layer>.tif (COG, float32, -9999, empty outside the final domain),
#   catalog_added.csv and auxiliary/ (the fill layers <layer>_fill.tif, COG,
#   byte, 255 outside; overrides.csv; at 5 km the donor tables
#   class_rule_<layer>.csv); intermediates in data/intermediate/added_layers
# supports: Methods "Covariates" (the three subsurface layers);
#   Supplementary Note 4 (local and class rules, fill layers; the class rule
#   on about 0.3 % of the domain for the water table); Supplementary Table 3

library(dplyr)
library(tibble)
library(readr)
library(terra)
library(sf)
library(future)
library(future.apply)

source(file.path(getOption("root_systems.root", "."), "scripts/00_config.R"))

options(scipen = 999)
# the 5 km region codes (two vectors of 21 million integers) go to the
# parallel workers
options(future.globals.maxSize = 4 * 1024^3)

# settings -----------------------------------------------------------------------

# 5 km first: its fill sources and donor tables serve the 250 m run
res_run <- c(5000, 250)
fill_iter_max <- 10
donor_target <- 2e6
min_donors <- 500
seed_donors <- 20261107
# water table as depth below the surface, positive (the files store it
# negative: the level of the water table relative to the surface)
wtd_positive_down <- TRUE
# two continental files of Fan with a value in the same cell: more such
# cells than this stops the run (gdalwarp lets the last file win, so the
# continental model domains must split the land)
max_fan_overlap <- 1000
# Fan: where the rectangle of a continental file cuts land, its model holds
# the water table at the surface (first column of the files: median 0 to
# 0.4 m, against 2 to 4 m from 1 to 3 km inland). The band of fan_edge_deg
# inside every edge of every file is taken out and filled as any gap; at
# edges that cut no land nothing changes. 0.05 degree is 2.1 km at 67 N
fan_edge_deg <- 0.05
# the Eurasian file holds a piece of Iceland and of northeast Greenland east
# of -14, its west edge, and the rest of the two islands has no Fan value:
# the piece is taken out (west of lon_max and north of lat_min, in the
# Eurasian file only), and the two islands go whole by the class rule
# (otherwise a straight line at -14 on the map)
fan_drop_eurasia <- c(lon_max = -10, lat_min = 60)
# Gruber: the file stores 0 on the sea and the lakes as on land without
# permafrost (its background), and the bilinear warp would mix that 0 into
# coastal land cells. Taken out before the warp: a 0 on a pixel mostly off
# the land domain (fraction of land below pzi_land_min), and a 0 next to
# permafrost (a neighbour at pzi_perm_min or more) with background within
# one pixel, where the coasts of the file and of the land domain disagree. A
# 0 next to permafrost inland stays (real in mountains). A value above 0 off
# the land domain stays: the file has the index on ice, and it is what
# reaches nunataks of the domain
pzi_land_min <- 0.5
pzi_perm_min <- 0.1
# Gruber, cold zeros: where the land domain has land beyond the land mask of
# the file (islands, coastal strips, lake islands), the 0 of its background
# reads as land without permafrost deep in the continuous zone. A 0 on land
# below pzi_cold_max (mean annual temperature of the stack, chelsa_bio01,
# averaged to the grid of the file) with no 0 on land at pzi_cold_max or
# above within pzi_cold_px pixels is taken as that background. The distance
# keeps the zones without permafrost of the model in mountain valleys, whose
# cold margin is a few pixels from a warmer 0
pzi_cold_max <- -4
pzi_cold_px <- 5
# Shangguan: the tile 179-180 E holds 140 to 190 m from 62.7 to 71.3 N
# against 0 to 29 m in 178-179 E at the same rows, with a straight cut at
# 179.00; taken out and filled by the neighbours. The box ends at the east
# edge of the file
bedrock_drop_box <- c(lon_min = 179, lon_max = 180, lat_min = 60, lat_max = 72)
# three layers at most at a time, memory caps per process
n_workers <- min(n_cores, 3)
gdal_cache_mb <- 1024
terra_mem_gb <- 8

# downloads (bedrock and permafrost; sizes of the files of the article)
downloads <- tibble::tribble(
  ~source, ~file, ~url, ~bytes,
  "depth_to_bedrock_shangguan", "BDTICM_M_250m_ll.tif",
  "https://files.isric.org/soilgrids/former/2017-03-10/data/BDTICM_M_250m_ll.tif", 8480439859,
  "permafrost_zonation_gruber", "README.txt", "https://microsite.geo.uzh.ch/cryodata/pf_global/README.txt", 4417,
  "permafrost_zonation_gruber", "PZI.hdr", "https://microsite.geo.uzh.ch/cryodata/pf_global/PZI.hdr", 158,
  "permafrost_zonation_gruber", "PZI.flt", "https://microsite.geo.uzh.ch/cryodata/pf_global/PZI.flt", 3110400000
)
max_attempts <- 5

# overrides ----------------------------------------------------------------------

# what a source declares against what it holds (evidence over declaration);
# written to auxiliary/overrides.csv in each stack folder
overrides <- tibble::tribble(
  ~source, ~item, ~declared, ~used, ~evidence,
  "water_table_depth_fan", "reference",
  "Fan et al. 2013, Science",
  "Fan et al. 2017, PNAS 114:10572, doi:10.1073/pnas.1712381114",
  "global attributes of the five NetCDFs (reference and disclaimer; EartH2Observe project)",
  "water_table_depth_fan", "nodata",
  "none (GDAL takes -32767, the NetCDF default for int16)",
  "the mask variable: cells with mask 1 only",
  paste("stored 32767 (0 m after the scale) in every cell with mask 0 in the windows read",
        "(Labrador Sea, west Greenland, Sinai, Panama, north Borneo);",
        "inside the model domain 32767 is also a value (water table at the surface)"),
  "water_table_depth_fan", "crs", "none", "EPSG:4326",
  "latitude and longitude variables in degrees, 30 arc-seconds",
  "water_table_depth_fan", "sign",
  "negative, m (level of the water table relative to the surface)",
  "positive, m below the surface (wtd_positive_down)",
  "values from -694 to 0 m in the windows; positive like the rooting depth",
  "permafrost_zonation_gruber", "cell size", "0.008333 degree (PZI.hdr)",
  "1/120 degree: bounds -180, -60, 180, 90",
  paste("README: 0.008333333 degree, 43200 x 18000 cells, the globe north of 60 S",
        "(360 x 150 degrees); 0.008333 would move the east edge by 0.0144 degree",
        "(1.6 km at the equator) and the north edge by 0.006 degree"),
  "permafrost_zonation_gruber", "sea", "NODATA_value -9999 (PZI.hdr)",
  paste("no value on the background: a 0 on a pixel with a land fraction below",
        "pzi_land_min in domain_land_250m (sea, lakes, part of the ice), a 0 next to",
        "permafrost (pzi_perm_min or more) with background within one pixel, and a 0 on land",
        "below pzi_cold_max (chelsa_bio01 of the stack) with no 0 on warmer land within",
        "pzi_cold_px pixels; values above 0 kept everywhere (ice)"),
  paste("no -9999 in rows at 70 N, 60 N, 45 N, 0 and 40 S nor at points of the oceans,",
        "Baikal and the Caspian (README: the background value is 0); the 0 of the sea",
        "diluted coastal land cells (Zackenberg 0.51 against 0.99 in the file,",
        "Utqiagvik 0.90 against 1.00); the index on ice (1.00 at Summit, Austfonna,",
        "Devon; 0 at NGRIP and NEEM) is what reaches the nunataks; the 0 of the file on",
        "cold land it does not cover (north coast of Greenland, Yana delta, Yamal and",
        "Gydan, islands of Great Bear and Great Slave lakes)"),
  "depth_to_bedrock_shangguan", "nodata",
  "NO_DATA 255 and DATA_FORMAT Byte (descriptive tags of the GeoTIFF)",
  "-32768, the nodata of the file for GDAL (Int32)",
  paste("-32768 the only negative value in the 1/128 internal overview and in the rows at",
        "70 N, 45 N, 0 and 25 S; 255 an ordinary value there"),
  "depth_to_bedrock_shangguan", "range",
  "RANGE_DOMAIN_MAXIMUM 5000 (descriptive tag of the GeoTIFF)",
  "the values as they are (cm)",
  paste("0 to 59024 cm in the 1/128 overview, 23 % of the valid cells above 5000 (median",
        "2325; Sahara median 14544); 0 where the model puts the rock at the surface"),
  "depth_to_bedrock_shangguan", "tile 179-180 E",
  "none",
  "no value in 179-180 E, 60-72 N (bedrock_drop_box), filled by the neighbours",
  paste("median 14296 to 19336 cm in 179-180 E against 0 to 2856 cm in 178-179 E at the",
        "same rows from 62.75 to 69.25 N, straight cut at 179.00"),
  "water_table_depth_fan", "edges",
  "none (each file a rectangle around its continent)",
  paste("no value in the band of fan_edge_deg inside the edges of each file, nor in the",
        "Eurasian file west of -10 and north of 60 (Iceland, northeast Greenland)"),
  paste("first column at 180 E (Eurasia), -180 (North America), -14 (Eurasia) and 180",
        "(Oceania): median 0.09, 0.00, 0.05 and 0.40 m, 2 to 4 m from 1 to 3 km inland;",
        "the Eurasian piece of Iceland and Greenland met the class rule in a straight line",
        "at -14")
)

# layers ---------------------------------------------------------------------------

added_tbl <- tibble::tribble(
  ~layer, ~source, ~unit, ~class_vars, ~reference,
  "permafrost_zonation_index", "permafrost_zonation_gruber",
  "index 0-1 (0 no permafrost, 0.01 fringe of uncertainty, 0.1-1 zonation)",
  "temp;rain",
  "Gruber 2012, The Cryosphere 6:221, doi:10.5194/tc-6-221-2012",
  "bedrock_depth", "depth_to_bedrock_shangguan",
  "cm (absolute depth to bedrock)",
  "pzi;temp;rain",
  "Shangguan et al. 2017, J Adv Model Earth Syst 9:65, doi:10.1002/2016MS000686",
  "water_table_depth", "water_table_depth_fan",
  "m below the land surface (annual mean)",
  "pzi;temp;rain",
  "Fan et al. 2017, PNAS 114:10572, doi:10.1073/pnas.1712381114"
) %>%
  dplyr::mutate(
    # continuous sources of 250 m and 1 km
    resample = "bilinear",
    gap_rule = "local (D05), then class rule (D16)",
    added_on = "2026-11-07",
    requested_by = "roots (D16)"
  )

# class bins
pzi_breaks <- c(0.01, 0.1, 0.5, 0.9)
rain_breaks <- c(250, 500, 1000, 2000)

dir_added_int <- file.path(project_root, "data", "intermediate", "added_layers")
dir_fix_added <- file.path(dir_added_int, "source_fixes")
dir_fill_added <- file.path(dir_added_int, "filled_5km")
dir_res_added <- function(res) file.path(dir_added_int, paste0("resampled_", res_label(res)))
dir_stats_added <- function(res) file.path(dir_added_int, paste0("stats_", res_label(res)))
dir_aux <- function(res) file.path(stack_dir(res), "auxiliary")
file_domain_final <- function(res) {
  file.path(paths$grid, paste0("domain_final_", res_label(res), ".tif"))
}
file_layer <- function(layer, res) file.path(stack_dir(res), paste0(layer, ".tif"))
file_fill <- function(layer, res) file.path(dir_aux(res), paste0(layer, "_fill.tif"))
file_class_table <- function(layer) {
  file.path(dir_aux(5000), paste0("class_rule_", layer, ".csv"))
}

gdal_part <- c(gdal_opt, "NUM_THREADS=2")
gdal_part_byte <- c("COMPRESS=DEFLATE", "TILED=YES", "BIGTIFF=YES", "NUM_THREADS=2")
# COG overviews by average for the layers (as 05) and by the nearest code
# for the fill layers (an average of codes means nothing)
cog_opt <- c("-of", "COG", "-co", "COMPRESS=DEFLATE", "-co", "PREDICTOR=YES",
             "-co", "BIGTIFF=YES", "-co", "RESAMPLING=AVERAGE", "-co", "NUM_THREADS=2")
cog_opt_byte <- c("-of", "COG", "-co", "COMPRESS=DEFLATE", "-co", "BIGTIFF=YES",
                  "-co", "RESAMPLING=NEAREST", "-co", "NUM_THREADS=2")

# helpers --------------------------------------------------------------------------

# numbers for the gdalwarp command line, never in scientific notation (the
# parallel workers do not inherit options(scipen))
num_chr <- function(x) format(x, scientific = FALSE, trim = TRUE)

# memory caps of terra and of its GDAL in each process
worker_setup <- function() {
  terra::terraOptions(memmax = terra_mem_gb)
  terra::setGDALconfig("GDAL_CACHEMAX", as.character(gdal_cache_mb))
}

par_run <- function(idx, f, ...) {
  future::plan(future::multisession, workers = min(n_workers, length(idx)))
  on.exit(future::plan(future::sequential))
  future.apply::future_lapply(idx, f, ..., future.seed = TRUE, future.chunk.size = 1,
                              future.packages = c("terra", "sf", "dplyr", "tibble", "readr"))
}

replace_file <- function(tmp, out) {
  if (file.exists(out)) file.remove(out)
  if (!file.rename(tmp, out)) stop("could not replace ", out)
  invisible(out)
}

minutes_since <- function(t0) round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)

# a product is up to date when it exists and is newer than every input
# (delete a product to make it again)
up_to_date <- function(out, inputs) {
  file.exists(out) && all(file.exists(inputs)) && all(file.mtime(out) > file.mtime(inputs))
}

# "PROJ: eqearth: Invalid latitude": points of the grid corners outside the
# Equal Earth outline; expected, muffled (as in 04)
muffle_eqearth <- function(w) {
  if (grepl("eqearth: Invalid latitude", conditionMessage(w), fixed = TRUE)) {
    invokeRestart("muffleWarning")
  }
}

# (0) downloads ----------------------------------------------------------------------

# curl with resume (-C -), in up to max_attempts attempts (the ISRIC server
# is slow and long transfers drop); each file goes to <file>.part and is
# renamed only with the size of the file used in the article. A file already
# present with that size is skipped
download_added <- function() {
  curl_bin <- Sys.which("curl")
  if (curl_bin == "") stop("curl not found")
  for (i in seq_len(nrow(downloads))) {
    d <- file.path(paths$raw, downloads$source[i])
    ensure_dir(d)
    f <- file.path(d, downloads$file[i])
    if (file.exists(f) && file.size(f) == downloads$bytes[i]) next
    part <- paste0(f, ".part")
    message("downloading ", downloads$file[i], " (", round(downloads$bytes[i] / 1e9, 2), " GB)")
    for (attempt in seq_len(max_attempts)) {
      system2(curl_bin, c("-L", "--fail", "--retry", "20", "--retry-delay", "30", "-C", "-",
                          "-o", shQuote(part), shQuote(downloads$url[i])))
      if (file.exists(part) && file.size(part) >= downloads$bytes[i]) break
    }
    got <- if (file.exists(part)) file.size(part) else 0
    if (got != downloads$bytes[i]) {
      stop(downloads$file[i], ": ", got, " of ", downloads$bytes[i], " bytes; run again to resume")
    }
    file.rename(part, f)
  }
}

# (0) fixes at the native grid -------------------------------------------------------

fan_continents <- c("AFRICA", "EURASIA", "NAMERICA", "OCEANIA", "SAMERICA")

# Fan: WTD (int16, scale 0.01525902, offset -499.99237: -1000 to 0 m) only
# where the mask variable is 1. Out of the model domain the files store
# 32767, which is 0 m after the scale and is not declared as nodata, so
# without the mask the sea, Greenland and the edges of each continental file
# would read as a water table at the surface (and a mosaic by the mean would
# halve the water table where two files meet). The sign is changed to depth
# below the surface. No resampling here: the same grid as the NetCDF (one
# resampling step, in (1))
fix_fan <- function() {
  d_out <- file.path(dir_fix_added, "water_table_depth_fan")
  ensure_dir(d_out)
  src <- file.path(paths$raw, "water_table_depth_fan", paste0(fan_continents, "_WTD_annualmean.nc"))
  if (!all(file.exists(src))) {
    stop("manual input missing (see the header): ", paste(src[!file.exists(src)], collapse = ", "))
  }
  out <- stats::setNames(file.path(d_out, paste0(tolower(fan_continents), "_wtd_m.tif")),
                         tolower(fan_continents))
  sgn <- if (wtd_positive_down) -1 else 1
  for (k in seq_along(src)) {
    if (up_to_date(out[k], src[k])) next
    w <- terra::rast(src[k], subds = "WTD")
    m <- terra::rast(src[k], subds = "mask")
    # stored values; the scale and offset of the header applied below
    so <- terra::scoff(w)[1, ]
    sc <- unname(so[1])
    of <- unname(so[2])
    if (abs(sc - 0.01525902) > 1e-6 || abs(of + 499.99237) > 1e-3) {
      stop(basename(src[k]), ": scale ", sc, " and offset ", of, " differ from those of the five ",
           "files of the article (0.01525902, -499.99237)")
    }
    terra::scoff(w) <- cbind(1, 0)
    terra::crs(w) <- "EPSG:4326"
    terra::crs(m) <- "EPSG:4326"
    # cells taken out (fan_edge_deg and fan_drop_eurasia): the band inside
    # the four edges of the file, and in the Eurasian file the piece of
    # Iceland and Greenland
    e <- as.vector(terra::ext(w))
    d <- fan_edge_deg
    boxes <- list(c(e[1], e[1] + d, e[3], e[4]), c(e[2] - d, e[2], e[3], e[4]),
                  c(e[1], e[2], e[3], e[3] + d), c(e[1], e[2], e[4] - d, e[4]))
    if (fan_continents[k] == "EURASIA") {
      boxes <- c(boxes, list(c(e[1], fan_drop_eurasia[["lon_max"]],
                               fan_drop_eurasia[["lat_min"]], e[4])))
    }
    v_drop <- do.call(rbind, lapply(boxes, function(b) terra::vect(terra::ext(b), crs = "EPSG:4326")))
    drop <- terra::rasterize(v_drop, w, field = 1, background = 0)
    r <- c(w, m, drop)
    f <- function(stored, mask, drop) {
      v <- sgn * (stored * sc + of)
      keep <- !is.na(mask) & mask == 1
      v[!keep | drop == 1] <- NA
      v
    }
    tmp <- sub("\\.tif$", "_part.tif", out[k])
    terra::lapp(r, fun = f, filename = tmp, overwrite = TRUE,
                wopt = list(datatype = "FLT4S", NAflag = nodata_out, gdal = gdal_opt))
    rm(w, m, r, drop, v_drop)
    clean_terra_tmp()
    replace_file(tmp, out[k])
  }
  out
}

# the continental files overlap in their extents (Africa and Eurasia from 0
# to 38 N, North and South America from 5 to 15 N, Eurasia and Oceania from
# 0 to 7.5 N) and gdalwarp lets the last file win where two have a value:
# the masks must split the land. Counted at the native grid
check_fan_overlap <- function(fixed) {
  out <- file.path(dir_fix_added, "water_table_depth_fan", "fan_overlap_check.csv")
  if (up_to_date(out, fixed)) return(readr::read_csv2(out, show_col_types = FALSE))
  pairs <- list(c("africa", "eurasia"), c("namerica", "samerica"), c("eurasia", "oceania"))
  res <- lapply(pairs, function(p) {
    a <- terra::rast(fixed[[p[1]]])
    b <- terra::rast(fixed[[p[2]]])
    e <- terra::intersect(terra::ext(a), terra::ext(b))
    if (is.null(e)) {
      return(tibble::tibble(pair = paste(p, collapse = " x "), cells_both = 0))
    }
    ac <- terra::crop(a, e)
    bc <- terra::resample(terra::crop(b, e), ac, method = "near")
    va <- terra::values(ac, mat = FALSE)
    vb <- terra::values(bc, mat = FALSE)
    both <- !is.na(va) & !is.na(vb)
    tibble::tibble(
      pair = paste(p, collapse = " x "),
      cells_first = sum(!is.na(va)),
      cells_second = sum(!is.na(vb)),
      cells_both = sum(both),
      median_abs_diff_m = if (any(both)) stats::median(abs(va[both] - vb[both])) else NA_real_
    )
  }) %>%
    dplyr::bind_rows()
  write_csv_project(res, out)
  res
}

# Gruber: PZI.flt (float32, 43200 x 18000) read through a VRT with the bounds
# of the README; the .hdr has the cell size cut to 0.008333 (overrides).
# Values: 0 no permafrost (the sea and lakes too), 0.01 fringe of
# uncertainty, 0.1 to 1 the zonation index; the ice sheets and glaciers have
# the index too. Then the background taken out (pzi_land_min, pzi_perm_min,
# pzi_cold_max, pzi_cold_px): the fraction of land of each pixel in
# domain_land_250m and the mean annual temperature of the stack, both by
# gdalwarp average to the grid of the file, and a pass that leaves without
# value the zeros of the background; values above 0 stay wherever they are.
# The warp then mixes no background into the land; a cell of the final
# domain left empty is filled as any gap
fix_pzi <- function() {
  worker_setup()
  src <- file.path(paths$raw, "permafrost_zonation_gruber", c("PZI.flt", "PZI.hdr"))
  stop_if_missing(src)
  d_out <- file.path(dir_fix_added, "permafrost_zonation_gruber")
  ensure_dir(d_out)
  vrt <- file.path(d_out, "pzi_fixed.vrt")
  if (!up_to_date(vrt, src)) {
    tmp <- sub("\\.vrt$", "_part.vrt", vrt)
    sf::gdal_utils("translate", source = src[1], destination = tmp,
                   options = c("-of", "VRT", "-a_srs", "EPSG:4326",
                               "-a_ullr", "-180", "90", "180", "-60",
                               "-a_nodata", num_chr(-9999)))
    replace_file(tmp, vrt)
  }
  r <- terra::rast(vrt)
  # float32 through the .flt extension (EHdr driver; the .hdr has no pixel
  # type)
  ok <- terra::nrow(r) == 18000 && terra::ncol(r) == 43200 &&
    all(abs(as.vector(terra::ext(r)) - c(-180, 180, -60, 90)) < 1e-9) &&
    terra::datatype(r) == "FLT4S"
  if (!ok) {
    stop("PZI: unexpected grid in ", vrt, ": ", terra::nrow(r), " x ", terra::ncol(r), ", ",
         paste(as.vector(terra::ext(r)), collapse = " "), ", ", terra::datatype(r))
  }
  e <- as.vector(terra::ext(r))
  # fraction of land of each pixel of the file
  f_land <- file.path(paths$grid, "domain_land_250m.tif")
  stop_if_missing(f_land)
  f_frac <- file.path(d_out, "land_fraction.tif")
  if (!up_to_date(f_frac, c(vrt, f_land))) {
    tmp <- sub("\\.tif$", "_part.tif", f_frac)
    sf::gdal_utils("warp", source = f_land, destination = tmp, options = c(
      "-t_srs", "EPSG:4326",
      "-te", num_chr(e[1]), num_chr(e[3]), num_chr(e[2]), num_chr(e[4]),
      "-ts", num_chr(terra::ncol(r)), num_chr(terra::nrow(r)),
      "-r", "average", "-ot", "Float32", "-srcnodata", "255", "-dstnodata", num_chr(nodata_out),
      "-wo", "SAMPLE_GRID=YES", "-multi", "-wo", "NUM_THREADS=2", "-wm", "2048",
      "-co", "COMPRESS=DEFLATE", "-co", "PREDICTOR=3", "-co", "TILED=YES", "-co", "BIGTIFF=YES",
      "-overwrite"
    ), config_options = c(GDAL_CACHEMAX = as.character(gdal_cache_mb)))
    replace_file(tmp, f_frac)
  }
  # mean annual temperature of each pixel of the file (C), for the cold
  # rule: the layer of the stack, the same the class rule uses
  f_t250 <- file_layer("chelsa_bio01", 250)
  stop_if_missing(f_t250)
  f_temp <- file.path(d_out, "temperature.tif")
  if (!up_to_date(f_temp, c(vrt, f_t250))) {
    tmp <- sub("\\.tif$", "_part.tif", f_temp)
    sf::gdal_utils("warp", source = f_t250, destination = tmp, options = c(
      "-t_srs", "EPSG:4326",
      "-te", num_chr(e[1]), num_chr(e[3]), num_chr(e[2]), num_chr(e[4]),
      "-ts", num_chr(terra::ncol(r)), num_chr(terra::nrow(r)),
      "-r", "average", "-ot", "Float32", "-srcnodata", num_chr(nodata_out),
      "-dstnodata", num_chr(nodata_out),
      "-wo", "SAMPLE_GRID=YES", "-multi", "-wo", "NUM_THREADS=2", "-wm", "2048",
      "-co", "COMPRESS=DEFLATE", "-co", "PREDICTOR=3", "-co", "TILED=YES", "-co", "BIGTIFF=YES",
      "-overwrite"
    ), config_options = c(GDAL_CACHEMAX = as.character(gdal_cache_mb)))
    replace_file(tmp, f_temp)
  }
  # the file without its background
  out <- file.path(d_out, "pzi_land.tif")
  if (!up_to_date(out, c(vrt, f_frac, f_temp))) {
    lf <- terra::rast(f_frac)
    tc <- terra::rast(f_temp)
    pmax <- terra::focal(r, w = 3, fun = "max", na.rm = TRUE)
    # background: a 0 on a pixel mostly off the land domain; then whether a
    # pixel has background within one pixel
    bg <- terra::lapp(c(r, lf), fun = function(p, lf) {
      as.integer((is.na(lf) | lf < pzi_land_min) & p %in% 0)
    }, wopt = list(datatype = "INT1U"))
    bg_near <- terra::focal(bg, w = 3, fun = "max", na.rm = TRUE, wopt = list(datatype = "INT1U"))
    # cold rule: zeros on land at pzi_cold_max or above (zones without
    # permafrost of the model), then whether a pixel has one within
    # pzi_cold_px pixels (a square window, as a row pass and a column pass)
    warm0 <- terra::lapp(c(r, lf, tc), fun = function(p, lf, tc) {
      as.integer(!(is.na(lf) | lf < pzi_land_min) & p %in% 0 & (tc >= pzi_cold_max) %in% TRUE)
    }, wopt = list(datatype = "INT1U"))
    k <- 2 * pzi_cold_px + 1
    warm_row <- terra::focal(warm0, w = matrix(1, 1, k), fun = "max", na.rm = TRUE,
                             wopt = list(datatype = "INT1U"))
    warm_near <- terra::focal(warm_row, w = matrix(1, k, 1), fun = "max", na.rm = TRUE,
                              wopt = list(datatype = "INT1U"))
    f <- function(p, lf, pmax, bg_near, tc, warm_near) {
      off <- is.na(lf) | lf < pzi_land_min
      bg <- off & p %in% 0
      shore <- (!off & p %in% 0 & pmax >= pzi_perm_min & bg_near %in% 1) %in% TRUE
      cold <- (!off & p %in% 0 & !shore & tc < pzi_cold_max & warm_near %in% 0) %in% TRUE
      p[bg | shore | cold] <- NA
      p
    }
    tmp <- sub("\\.tif$", "_part.tif", out)
    terra::lapp(c(r, lf, pmax, bg_near, tc, warm_near), fun = f, filename = tmp, overwrite = TRUE,
                wopt = list(datatype = "FLT4S", NAflag = nodata_out, gdal = gdal_opt))
    rm(lf, tc, pmax, bg, bg_near, warm0, warm_row, warm_near)
    clean_terra_tmp()
    replace_file(tmp, out)
  }
  out
}

# Shangguan: the header must declare its nodata and no scale (Int32, nodata
# -32768, no scale, EPSG:4326, 67200 x 172800 cells of 1/480 degree, 84 N to
# 56 S; internal overviews that the warp never reads, -ovr NONE).
# Descriptive tags that do not match the data are in the overrides table. No
# value on glaciers (Greenland, most of Svalbard): class rule where the
# final domain has them. The defective tile (bedrock_drop_box) is left out
# by a VRT of three pieces of the file around it (gdal_translate -srcwin,
# then gdalbuildvrt): no copy of the 8.5 GB, and the tile reads as nodata
fix_bedrock <- function() {
  f <- file.path(paths$raw, "depth_to_bedrock_shangguan", "BDTICM_M_250m_ll.tif")
  stop_if_missing(f)
  info <- sf::gdal_utils("info", source = f, quiet = TRUE)
  nod <- regmatches(info, regexpr("NoData Value=[^\r\n]*", info))
  if (length(nod) == 0) {
    stop("bedrock: ", basename(f), " declares no nodata; add it to the overrides before warping")
  }
  r <- terra::rast(f)
  so <- terra::scoff(r)[1, ]
  if (so[1] != 1 || so[2] != 0) {
    stop("bedrock: scale ", so[1], " and offset ", so[2], " in the header: apply them before warping")
  }
  b <- bedrock_drop_box
  nc <- terra::ncol(r)
  nr <- terra::nrow(r)
  c0 <- round((b[["lon_min"]] - terra::xmin(r)) / terra::xres(r))
  c1 <- round((b[["lon_max"]] - terra::xmin(r)) / terra::xres(r))
  r0 <- round((terra::ymax(r) - b[["lat_max"]]) / terra::yres(r))
  r1 <- round((terra::ymax(r) - b[["lat_min"]]) / terra::yres(r))
  if (c1 != nc || r0 < 1 || r1 >= nr) {
    stop("bedrock_drop_box must end at the east edge of the file and lie inside its rows")
  }
  d_out <- file.path(dir_fix_added, "depth_to_bedrock_shangguan")
  ensure_dir(d_out)
  out <- file.path(d_out, "bdticm_fixed.vrt")
  if (!up_to_date(out, f)) {
    pieces <- list(c(0, 0, c0, nr), c(c0, 0, nc - c0, r0), c(c0, r1, nc - c0, nr - r1))
    f_pieces <- file.path(d_out, paste0("bdticm_piece", seq_along(pieces), ".vrt"))
    for (k in seq_along(pieces)) {
      sf::gdal_utils("translate", source = f, destination = f_pieces[k],
                     options = c("-of", "VRT", "-srcwin", num_chr(pieces[[k]])))
    }
    # nodata of the mosaic: that of the pieces (-32768), the default of
    # gdalbuildvrt; where no piece covers (the tile) the VRT reads nodata
    tmp <- sub("\\.vrt$", "_part.vrt", out)
    sf::gdal_utils("buildvrt", source = f_pieces, destination = tmp)
    replace_file(tmp, out)
  }
  v <- terra::rast(out)
  ok <- terra::nrow(v) == nr && terra::ncol(v) == nc &&
    all(abs(as.vector(terra::ext(v)) - as.vector(terra::ext(r))) < 1e-9)
  if (!ok) stop("bedrock: the grid of ", basename(out), " differs from the source")
  out
}

# (1) to the project grid ----------------------------------------------------------

# one gdalwarp from the sources (several files in one call for Fan), the
# options of 04 (SAMPLE_GRID, no overviews, float32, nodata -9999); the
# values are already physical (Fan scaled in the fix; PZI and bedrock have no
# scale). CHECK_WITH_INVERT_PROJ: gdalwarp works in chunks and sizes the
# kernel of each chunk from its source window. In chunks at the edge of the
# map, cells outside the Equal Earth outline went back to the source with the
# longitude wrapped to the other side of the world, the window took the
# whole width and the bilinear spread values over hundreds of km (5 km
# bedrock near 180 degrees). The option drops the points whose inverse does
# not give them back; inside the map the result is the same
resample_added <- function(i, res, src_list) {
  t0 <- Sys.time()
  row <- added_tbl[i, ]
  src <- unname(src_list[[row$layer]])
  d <- dir_res_added(res)
  ensure_dir(d)
  out <- file.path(d, paste0(row$layer, ".tif"))
  if (up_to_date(out, src)) {
    return(tibble::tibble(layer = row$layer, res = res, skipped = TRUE, minutes = 0))
  }
  worker_setup()
  tmp <- sub("\\.tif$", "_warp_part.tif", out)
  opts <- c(
    "-t_srs", grid$crs,
    "-te", num_chr(grid$xmin), num_chr(grid$ymin), num_chr(grid$xmax), num_chr(grid$ymax),
    "-tr", num_chr(res), num_chr(res),
    "-r", row$resample,
    "-ot", "Float32",
    "-dstnodata", num_chr(nodata_out),
    "-ovr", "NONE",
    "-wo", "SAMPLE_GRID=YES",
    "-multi",
    "-wo", "NUM_THREADS=2",
    "-wm", "2048",
    "-co", "COMPRESS=DEFLATE", "-co", "PREDICTOR=3", "-co", "TILED=YES", "-co", "BIGTIFF=YES",
    "-overwrite"
  )
  withCallingHandlers(
    sf::gdal_utils("warp", source = src, destination = tmp, options = opts,
                   config_options = c(GDAL_CACHEMAX = as.character(gdal_cache_mb),
                                      CHECK_WITH_INVERT_PROJ = "YES")),
    warning = muffle_eqearth
  )
  replace_file(tmp, out)
  tibble::tibble(layer = row$layer, res = res, skipped = FALSE, minutes = minutes_since(t0))
}

# (2) fill source and donor table, 5 km ---------------------------------------------

# local rule, as in 05: always fill_iter_max passes, no domain mask (the fill
# source also serves coastal cells of the 250 m grid)
make_fill_source <- function(i) {
  worker_setup()
  row <- added_tbl[i, ]
  f_src <- file.path(dir_res_added(5000), paste0(row$layer, ".tif"))
  out <- file.path(dir_fill_added, paste0(row$layer, ".tif"))
  if (up_to_date(out, f_src)) return(invisible(out))
  r <- terra::rast(f_src)
  for (k in seq_len(fill_iter_max)) {
    r <- terra::focal(r, w = matrix(1, 3, 3), fun = "mean", na.policy = "only", na.rm = TRUE)
  }
  tmp <- sub("\\.tif$", "_part.tif", out)
  terra::writeRaster(r, tmp, overwrite = TRUE, datatype = "FLT4S", NAflag = nodata_out,
                     gdal = gdal_opt)
  rm(r)
  clean_terra_tmp()
  replace_file(tmp, out)
}

# levels of the class rule from the class variables of a layer
class_levels <- function(row) {
  v <- strsplit(row$class_vars, ";", fixed = TRUE)[[1]]
  base <- c(if ("pzi" %in% v) "pzi", if ("temp" %in% v) "t2", if ("rain" %in% v) "rain")
  lv <- list(
    base,
    setdiff(base, "rain"),
    sub("^t2$", "t4", setdiff(base, "rain")),
    intersect(base, "pzi")
  )
  lv <- lv[lengths(lv) > 0]
  lv[!duplicated(lv)]
}

# class key of each cell at one level (cv: data frame with pzi, temp, rain)
class_key <- function(cv, vars) {
  parts <- lapply(vars, function(v) {
    switch(
      v,
      pzi = paste0("pzi", findInterval(cv$pzi, pzi_breaks) + 1L),
      t2 = paste0("t", 2 * floor(cv$temp / 2)),
      t4 = paste0("t", 4 * floor(cv$temp / 4)),
      rain = paste0("p", findInterval(cv$rain, rain_breaks) + 1L)
    )
  })
  do.call(paste, c(parts, sep = "_"))
}

# files of the class variables at one grid: permafrost from this script,
# temperature and rainfall of the stack (complete in the final domain)
class_var_files <- function(row, res) {
  v <- strsplit(row$class_vars, ";", fixed = TRUE)[[1]]
  f <- c(
    pzi = file_layer("permafrost_zonation_index", res),
    temp = file_layer("chelsa_bio01", res),
    rain = file_layer("chelsa_bio12", res)
  )
  f[intersect(names(f), v)]
}

# value of the class rule: the first level at which the class of the cell
# has min_donors donors or more
class_fill <- function(cv, tab, levs) {
  value <- rep(NA_real_, nrow(cv))
  level <- rep(NA_integer_, nrow(cv))
  for (L in seq_along(levs)) {
    todo <- which(is.na(value))
    if (length(todo) == 0) break
    t <- tab[tab$level == L & tab$n_donors >= min_donors, ]
    m <- match(class_key(cv[todo, , drop = FALSE], levs[[L]]), t$key)
    ok <- !is.na(m)
    value[todo[ok]] <- t$median[m[ok]]
    level[todo[ok]] <- L
  }
  list(value = value, level = level)
}

# donors: cells of the 5 km final domain with a source value (before any
# fill), random sample of donor_target, the same cells in every run
make_donor_table <- function(i) {
  row <- added_tbl[i, ]
  out <- file_class_table(row$layer)
  f_src <- file.path(dir_res_added(5000), paste0(row$layer, ".tif"))
  f_cv <- class_var_files(row, 5000)
  if (up_to_date(out, c(f_src, f_cv, file_domain_final(5000)))) return(invisible(out))
  x0 <- terra::values(terra::rast(f_src), mat = FALSE)
  dom <- terra::values(terra::rast(file_domain_final(5000)), mat = FALSE) %in% 1
  donors <- which(dom & !is.na(x0))
  set.seed(seed_donors)
  if (length(donors) > donor_target) donors <- sort(sample(donors, donor_target))
  cv <- as.data.frame(terra::values(terra::rast(f_cv))[donors, , drop = FALSE])
  names(cv) <- names(f_cv)
  levs <- class_levels(row)
  tab <- lapply(seq_along(levs), function(L) {
    tibble::tibble(key = class_key(cv, levs[[L]]), x = x0[donors]) %>%
      dplyr::group_by(key) %>%
      dplyr::summarise(n_donors = dplyr::n(), median = stats::median(x), .groups = "drop") %>%
      dplyr::mutate(level = L, class_vars = paste(levs[[L]], collapse = " x "), .before = 1)
  }) %>%
    dplyr::bind_rows() %>%
    dplyr::mutate(usable = n_donors >= min_donors)
  write_csv_project(tab, out)
  invisible(out)
}

# report labels, from the centre of the 5 km cell: Greenland east of a line
# through Davis Strait, Baffin Bay and the Nares Strait and west of 10 W;
# Iceland in its box; Chukotka east of 180 (the Eurasian file of Fan stops
# at 180 E)
region_names <- c("other", "greenland", "iceland", "chukotka_e180")

region_of <- function(lon, lat) {
  mid <- dplyr::case_when(
    lat < 66 ~ -57,
    lat < 76 ~ -57 - (lat - 66) * 1.5,
    lat < 78 ~ -72 - (lat - 76) * 0.9,
    TRUE ~ -73.8 + (lat - 78) * 3
  )
  out <- rep(1L, length(lon))
  out[lat >= 59.5 & lon > mid & lon <= -10 & !(lat < 67.5 & lon > -25)] <- 2L
  out[lat >= 63 & lat <= 67 & lon >= -25 & lon <= -13] <- 3L
  out[lat >= 64 & lon <= -168.5] <- 4L
  out
}

tile_code <- function(lon, lat) {
  as.integer((floor(lat / 5) + 18) * 100 + (floor(lon / 5) + 36))
}
tile_label <- function(code) {
  paste0("lat ", (code %/% 100 - 18) * 5, " lon ", (code %% 100 - 36) * 5)
}

# region and 5 degree tile of every valid 5 km cell; a cell of any grid
# takes those of its 5 km cell
make_region5 <- function() {
  g <- terra::rast(file.path(paths$grid, "grid_valid_5km.tif"))
  cells <- which(terra::values(g, mat = FALSE) %in% 1)
  ll <- withCallingHandlers(
    sf::sf_project(grid$crs, "EPSG:4326", terra::xyFromCell(g, cells)),
    warning = muffle_eqearth
  )
  region <- rep(NA_integer_, terra::ncell(g))
  tile <- rep(NA_integer_, terra::ncell(g))
  region[cells] <- region_of(ll[, 1], ll[, 2])
  tile[cells] <- tile_code(ll[, 1], ll[, 2])
  list(region = region, tile = tile)
}

# (3) write --------------------------------------------------------------------------

# one pass over the grid: source value, else the local fill, else the class
# rule, in the final domain; the fill layer in the same pass. Statistics over
# the final domain computed in the pass (spatSample on a COG may read its
# overviews), as in 05
write_added_layer <- function(i, res, reg5, n_final) {
  t0 <- Sys.time()
  row <- added_tbl[i, ]
  out <- file_layer(row$layer, res)
  out_fill <- file_fill(row$layer, res)
  f_stats <- file.path(dir_stats_added(res), paste0(row$layer, ".rds"))
  f_src <- file.path(dir_res_added(res), paste0(row$layer, ".tif"))
  f_fs <- file.path(dir_fill_added, paste0(row$layer, ".tif"))
  f_cv <- class_var_files(row, res)
  inputs <- c(f_src, f_fs, file_class_table(row$layer), f_cv, file_domain_final(res))
  if (up_to_date(out, inputs) && up_to_date(out_fill, inputs) && file.exists(f_stats)) {
    st <- readRDS(f_stats)
    st$skipped <- TRUE
    return(st)
  }
  worker_setup()
  x <- terra::rast(c(f_src, file_domain_final(res)))
  r5 <- terra::rast(f_fs)
  cvr <- terra::rast(f_cv)
  tab <- readr::read_csv2(file_class_table(row$layer), show_col_types = FALSE)
  levs <- class_levels(row)
  fac <- 5000 / res
  nc <- terra::ncol(x)
  nc5 <- terra::ncol(r5)
  # quantiles from every step-th cell of the final domain (~2 million)
  step <- max(1, floor(n_final / 2e6))
  o <- terra::rast(x[[1]])
  names(o) <- row$layer
  fl <- terra::rast(x[[1]])
  names(fl) <- paste0(row$layer, "_fill")
  ensure_dir(dir_aux(res))
  tmp <- sub("\\.tif$", "_part.tif", out)
  tmp_fill <- sub("\\.tif$", "_part.tif", out_fill)
  b <- terra::writeStart(o, tmp, overwrite = TRUE, n = 16, datatype = "FLT4S",
                         NAflag = nodata_out, gdal = gdal_part)
  terra::writeStart(fl, tmp_fill, overwrite = TRUE, n = 16, datatype = "INT1U", NAflag = 255,
                    gdal = gdal_part_byte)
  terra::readStart(x)
  terra::readStart(r5)
  terra::readStart(cvr)
  n <- c(domain = 0, gaps_before = 0, filled_local = 0, filled_class = 0, gaps_left = 0)
  s <- c(n = 0, sum = 0, min = Inf, max = -Inf)
  n_level <- integer(length(levs))
  n_region <- integer(length(region_names))
  tiles <- list()
  smp <- vector("list", b$n)
  for (k in seq_len(b$n)) {
    row1 <- b$row[k]
    nr <- b$nrows[k]
    v <- terra::readValues(x, row = row1, nrows = nr, mat = TRUE)
    dom <- v[, 2] %in% 1
    xo <- v[, 1]
    code <- rep(NA_integer_, length(xo))
    code[dom] <- 0L
    kl <- which(dom & is.na(xo))
    n[["domain"]] <- n[["domain"]] + sum(dom)
    n[["gaps_before"]] <- n[["gaps_before"]] + length(kl)
    # local fill: the value of the 5 km cell in the fill source, by integer
    # division of row and column (the grids nest), as in 05
    if (length(kl) > 0) {
      first5 <- (row1 - 1) %/% fac + 1
      last5 <- (row1 + nr - 2) %/% fac + 1
      v5 <- terra::readValues(r5, row = first5, nrows = last5 - first5 + 1)
      row5 <- (row1 - 1 + (kl - 1) %/% nc) %/% fac + 1
      col5 <- ((kl - 1) %% nc) %/% fac + 1
      xo[kl] <- v5[(row5 - first5) * nc5 + col5]
      got <- kl[!is.na(xo[kl])]
      code[got] <- 1L
      n[["filled_local"]] <- n[["filled_local"]] + length(got)
    }
    # class rule, with the class variables of the same cells
    kc <- which(dom & is.na(xo))
    if (length(kc) > 0) {
      cv <- as.data.frame(terra::readValues(cvr, row = row1, nrows = nr, mat = TRUE)[kc, , drop = FALSE])
      names(cv) <- names(f_cv)
      cf <- class_fill(cv, tab, levs)
      ok <- !is.na(cf$value)
      xo[kc[ok]] <- cf$value[ok]
      code[kc[ok]] <- 2L
      n[["filled_class"]] <- n[["filled_class"]] + sum(ok)
      n_level <- n_level + tabulate(cf$level[ok], nbins = length(levs))
      # region and 5 degree tile of the 5 km cell of each cell filled
      c5 <- ((row1 - 1 + (kc[ok] - 1) %/% nc) %/% fac) * nc5 + ((kc[ok] - 1) %% nc) %/% fac + 1
      n_region <- n_region + tabulate(reg5$region[c5], nbins = length(region_names))
      tiles[[length(tiles) + 1]] <- reg5$tile[c5]
    }
    xo[!dom] <- NA
    n[["gaps_left"]] <- n[["gaps_left"]] + sum(dom & is.na(xo))
    terra::writeValues(o, xo, row1, nr)
    terra::writeValues(fl, code, row1, nr)
    w <- which(dom)
    xf <- xo[w]
    okf <- !is.na(xf)
    if (any(okf)) {
      s[["n"]] <- s[["n"]] + sum(okf)
      s[["sum"]] <- s[["sum"]] + sum(xf[okf])
      s[["min"]] <- min(s[["min"]], xf[okf])
      s[["max"]] <- max(s[["max"]], xf[okf])
    }
    smp[[k]] <- xf[((as.numeric(row1) - 1) * nc + w) %% step == 0]
  }
  terra::readStop(x)
  terra::readStop(r5)
  terra::readStop(cvr)
  terra::writeStop(o)
  terra::writeStop(fl)
  rm(o, fl, x, r5, cvr)
  clean_terra_tmp()
  if (n[["gaps_left"]] > 0) {
    file.remove(c(tmp, tmp_fill))
    stop(row$layer, " ", res_label(res), ": ", n[["gaps_left"]], " cells of the final domain ",
         "still empty after the local fill and the class rule (a class without enough donors ",
         "at every level)")
  }
  for (p in list(c(tmp, out, "float"), c(tmp_fill, out_fill, "byte"))) {
    cog <- sub("\\.tif$", "_cog_part.tif", p[2])
    sf::gdal_utils("translate", source = p[1], destination = cog,
                   options = if (p[3] == "float") cog_opt else cog_opt_byte,
                   config_options = c(GDAL_CACHEMAX = as.character(gdal_cache_mb)))
    file.remove(p[1])
    replace_file(cog, p[2])
  }
  q <- stats::quantile(unlist(smp), c(0.01, 0.5, 0.99), na.rm = TRUE, names = FALSE)
  tl <- unlist(tiles)
  top <- if (length(tl) > 0) utils::head(sort(table(tl), decreasing = TRUE), 15) else integer(0)
  st <- tibble::tibble(
    layer = row$layer,
    res_m = res,
    skipped = FALSE,
    domain_cells = n[["domain"]],
    gaps_before = n[["gaps_before"]],
    filled_local = n[["filled_local"]],
    filled_class = n[["filled_class"]],
    gaps_left = n[["gaps_left"]],
    gaps_in_final = n[["gaps_left"]],
    class_by_level = paste0(seq_along(levs), " (", vapply(levs, paste, "", collapse = " x "),
                            "): ", n_level, collapse = " | "),
    class_greenland = n_region[2],
    class_iceland = n_region[3],
    class_chukotka_e180 = n_region[4],
    class_other = n_region[1],
    class_top_tiles = if (length(top) > 0) {
      paste0(tile_label(as.integer(names(top))), ": ", as.integer(top), collapse = " | ")
    } else {
      NA_character_
    },
    min = s[["min"]],
    p01 = q[1],
    median = q[2],
    p99 = q[3],
    max = s[["max"]],
    mean = s[["sum"]] / s[["n"]],
    write_minutes = minutes_since(t0)
  )
  ensure_dir(dir_stats_added(res))
  saveRDS(st, f_stats)
  message("written: ", row$layer, " ", res_label(res), " (", st$write_minutes, " min; local ",
          st$filled_local, " cells, class rule ", st$filled_class, ")")
  st
}

# run ----------------------------------------------------------------------------------

ensure_dir(dir_fix_added)
ensure_dir(dir_fill_added)
stop_if_missing(c(file.path(paths$grid, "grid_valid_5km.tif"), file_domain_final(5000)))

# the added names must not be layers of catalog.csv (the 146 layers of 05 are
# never overwritten)
for (r in res_run) {
  f_cat <- stop_if_missing(file.path(stack_dir(r), "catalog.csv"))
  clash <- intersect(added_tbl$layer, readr::read_csv2(f_cat, show_col_types = FALSE)$layer)
  if (length(clash) > 0) stop("added layers already in catalog.csv (", res_label(r), "): ", paste(clash, collapse = ", "))
}

run_idx <- seq_len(nrow(added_tbl))
i_pzi <- which(added_tbl$layer == "permafrost_zonation_index")
i_rest <- setdiff(run_idx, i_pzi)

# (0) downloads and fixes, once and before the parallel part
download_added()
src_list <- list(permafrost_zonation_index = fix_pzi(), bedrock_depth = fix_bedrock(),
                 water_table_depth = fix_fan())
fan_overlap <- check_fan_overlap(src_list$water_table_depth)
if (any(fan_overlap$cells_both > max_fan_overlap, na.rm = TRUE)) {
  print(as.data.frame(fan_overlap))
  stop("continental files of Fan with values in the same cells (above): decide which one holds ",
       "there before warping (gdalwarp lets the last file win)")
}

n_final_5km <- sum(terra::values(terra::rast(file_domain_final(5000)), mat = FALSE) %in% 1)
reg5 <- make_region5()

for (res in res_run) {
  ensure_dir(dir_aux(res))
  ensure_dir(dir_stats_added(res))
  stop_if_missing(c(file_domain_final(res), file_layer(c("chelsa_bio01", "chelsa_bio12"), res)))
  write_csv_project(overrides, file.path(dir_aux(res), "overrides.csv"))

  # (1) to the grid, the three layers at once
  invisible(par_run(run_idx, resample_added, res = res, src_list = src_list))

  # (2) 5 km: fill sources (the 250 m run uses them)
  if (res == 5000) invisible(par_run(run_idx, make_fill_source))
  stop_if_missing(file.path(dir_fill_added, paste0(added_tbl$layer, ".tif")))

  # (3) permafrost, then bedrock and water table, whose classes use it
  n_final <- n_final_5km * (5000 / res)^2
  if (res == 5000) make_donor_table(i_pzi)
  stop_if_missing(file_class_table(added_tbl$layer[i_pzi]))
  worker_setup()
  log_write <- write_added_layer(i_pzi, res, reg5, n_final)
  stop_if_missing(file_layer("permafrost_zonation_index", res))
  if (res == 5000) for (i in i_rest) make_donor_table(i)
  stop_if_missing(file_class_table(added_tbl$layer[i_rest]))
  log_write <- dplyr::bind_rows(
    log_write,
    par_run(i_rest, write_added_layer, res = res, reg5 = reg5, n_final = n_final) %>% dplyr::bind_rows()
  )

  # (4) catalog_added.csv: every added layer and its fill layer (not a
  # covariate), with the statistics of its last write; file is the path
  # inside the stack folder
  stats_done <- dplyr::bind_rows(lapply(added_tbl$layer, function(ly) {
    readRDS(file.path(dir_stats_added(res), paste0(ly, ".rds")))
  })) %>%
    dplyr::mutate(written_now = layer %in% log_write$layer[!log_write$skipped])
  catalog_added <- dplyr::bind_rows(
    added_tbl %>%
      dplyr::transmute(layer, role = "covariate", source, reference, unit, resample, gap_rule,
                       class_vars = gsub(";", " x ", class_vars, fixed = TRUE), added_on,
                       requested_by, file = paste0(layer, ".tif")),
    added_tbl %>%
      dplyr::transmute(
        # file before layer: transmute evaluates in order, and layer becomes
        # <layer>_fill
        file = file.path("auxiliary", paste0(layer, "_fill.tif")),
        layer = paste0(layer, "_fill"),
        role = "fill layer (not a covariate)",
        source,
        reference,
        unit = "0 source value, 1 local fill (D05), 2 class rule (D16); 255 outside the final domain",
        resample = NA_character_,
        gap_rule = NA_character_,
        class_vars = NA_character_,
        added_on,
        requested_by
      )
  ) %>%
    dplyr::left_join(stats_done %>% dplyr::select(-res_m, -skipped), by = "layer") %>%
    dplyr::mutate(res_m = res)
  write_csv_project(catalog_added, file.path(stack_dir(res), "catalog_added.csv"))

  # the whole stack as one catalog: 146 + 3 covariates, every file present
  cat_all <- read_stack_catalog(res, with_fill = TRUE)
  stop_if_missing(cat_all$file)
  message("stack ", res_label(res), ": ", sum(cat_all$role == "covariate"), " covariates (",
          sum(cat_all$added & cat_all$role == "covariate"), " added)")
}
