# forest root carbon: IPCC strata and the Earth Engine export of the JRC -------
# forest types
#
# Two parts, sourced by the carbon scripts (scripts/06_applications):
# 1. the codes of the strata of the IPCC Tier 1 comparison (zone, continent,
#    origin, leaf type, class of above-ground biomass), shared by the lookup
#    of Table 4.4, the sums over the 250 m grid and the carbon at the sites,
#    so they cannot disagree on a code;
# 2. jrc_gee_vrt(), the reading of the Earth Engine export of the JRC forest
#    types 2020 V2 counts (06_applications/gee/jrc_gft2020_v2_counts_7p5s.js)
#    as VRTs moved back by whole turns of 360 degrees.
# Needs terra and sf for part 2.
# Supports: Methods "Forest root carbon"; Supplementary Notes 4 and 12.
# This file never clears the workspace (it is sourced by other scripts).

# strata of the IPCC comparison ---------------------------------------------------
#
# Rules: forest and leaf type from the ESA CCI land cover 2010; origin
# planted when the planted share of the JRC GFT2020 V2 forest is >= 50 % (no
# JRC forest in the cell: natural); above-ground biomass of Spawn et al.
# 2020 in dry matter (C / 0.47) in the classes <= 75, 75 to 125 and > 125
# t/ha (each row of Table 4.4 uses its own threshold).

# carbon fraction of the biomass (IPCC 2006 Table 4.3, default; no
# refinement in 2019)
n8_carbon_fraction <- 0.47
# FAO GEZ 2010 codes of the zone layer (0 none, 90 water)
n8_gez_codes <- c(0L, 11L, 12L, 13L, 14L, 15L, 16L, 21L, 22L, 23L, 24L, 25L, 31L, 32L, 33L, 34L, 35L,
                  41L, 42L, 43L, 50L, 90L)
# continents of the continent layer (0 none)
n8_cont_names <- c("none", "Africa", "Asia", "Europe", "N&S America", "Oceania")
n8_origins <- c("natural", "planted")
n8_leaves <- c("conifer", "broadleaf", "mixed")
n8_agb_classes <- c("le75", "75to125", "gt125")
# ESA CCI land cover classes with trees: the forest of the main version, and
# their leaf type (mixed: 90 mixed leaf type, 100 mosaic of trees and shrubs
# with herbaceous cover, leaf type not given)
n8_esa_conifer <- c(70L, 71L, 72L, 80L, 81L, 82L)
n8_esa_broadleaf <- c(50L, 60L, 61L, 62L, 160L, 170L)
n8_esa_mixed <- c(90L, 100L)
n8_esa_tree <- c(n8_esa_conifer, n8_esa_broadleaf, n8_esa_mixed)
n8_planted_share_min <- 0.5

# leaf type of ESA classes: 1 conifer, 2 broadleaf, 3 mixed or not given
n8_leaf_of_esa <- function(esa) {
  out <- rep(3L, length(esa))
  out[esa %in% n8_esa_conifer] <- 1L
  out[esa %in% n8_esa_broadleaf] <- 2L
  out
}
# class of above-ground biomass in t dry matter/ha: 1 <= 75, 2 75 to 125,
# 3 > 125
n8_agb_class <- function(agb_dm) 1L + as.integer(agb_dm > 75) + as.integer(agb_dm > 125)
# one integer per stratum: zone (position in n8_gez_codes) x continent (0-5)
# x origin (1 natural, 2 planted) x leaf (1-3) x biomass class (1-3)
n8_n_combos <- length(n8_gez_codes) * 6L * 2L * 3L * 3L
n8_combo_id <- function(gez, cont, origin, leaf, agbc) {
  g <- match(gez, n8_gez_codes)
  g[is.na(g)] <- 1L
  cont[is.na(cont) | cont < 0L | cont > 5L] <- 0L
  ((((g - 1L) * 6L + cont) * 2L + (origin - 1L)) * 3L + (leaf - 1L)) * 3L + agbc
}

# Earth Engine export of the JRC forest types ------------------------------------------
#
# Earth Engine wrote six of the seven latitude bands of the export on
# longitudes outside -180 to 180, each on the shortest span over its tiles,
# across the antimeridian (e.g. n60_n40 from -380 to -40, so Europe and Asia
# at -380 to -180), and n80_n60, whose tiles go all around the globe, twice
# around; the region of each export was the box from -180 to 180. The cells
# are right, only 360 degrees off. A VRT cut to -180 to 180 keeps only the
# cells there, and a VRT without nodata gives 0 where no file is.
#
# So each file is cut where it crosses -180 or 180 and each part moved back
# by whole turns of 360 degrees (172800 cells: the 1/480 degree grid is
# kept), through a VRT per part (gdal_translate -srcwin -a_ullr, no copy of
# the data). Where two parts give the same longitudes (n80_n60, twice
# around) the part with the smaller move is kept. Each band is cut to its
# own latitudes (drops the border of one cell of 0 that Earth Engine writes
# around the region) and the VRTs get nodata 65535 where no file is (gaps
# between the tiles), so a missing part shows as NA.
#
# jrc_gee_vrt(f_gee, dir_out): f_gee the tif files of the export (band label
# in the name, as jrc_gft2020_v2_counts_7p5s_n60_n40...); writes in dir_out
# one VRT per part kept, one per band (jrc_band_<band>.vrt) and
# jrc_counts_7p5s.vrt (the 7 bands, -180 to 180, 60 S to 80 N); returns the
# path of that last VRT and the table of the parts (band, file, turn moved,
# columns of the file, longitudes after the move, kept)
jrc_gee_vrt <- function(f_gee, dir_out) {
  band_of <- sub(".*_counts_7p5s_([ns][0-9]{2}_[ns][0-9]{2}).*", "\\1", basename(f_gee))
  bad <- !grepl("^[ns][0-9]{2}_[ns][0-9]{2}$", band_of)
  if (any(bad)) stop("files without the band label: ", paste(basename(f_gee)[bad], collapse = ", "))
  lat_of <- function(s) (if (substr(s, 1, 1) == "n") 1 else -1) * as.numeric(substr(s, 2, 3))
  cell <- 1 / 480
  num <- function(x) sprintf("%.12f", x)
  int <- function(x) sprintf("%.0f", x)
  dir.create(dir_out, showWarnings = FALSE, recursive = TRUE)
  # VRTs of an earlier run are made again (gdalbuildvrt may refuse to
  # overwrite)
  old <- list.files(dir_out, pattern = "^jrc_(part_.*|band_.*|counts_7p5s)\\.vrt$", full.names = TRUE)
  if (length(old) > 0) file.remove(old)
  tab <- list()
  vrt_b <- character(0)
  for (b in sort(unique(band_of))) {
    # parts of each file inside -180 + 360 k to 180 + 360 k, moved by -360 k
    parts <- list()
    for (f in f_gee[band_of == b]) {
      r <- terra::rast(f)
      e <- as.vector(terra::ext(r))
      for (k in seq(floor((e[1] + 180) / 360), ceiling((e[2] - 180) / 360))) {
        a <- max(e[1], -180 + 360 * k)
        z <- min(e[2], 180 + 360 * k)
        if (z - a < cell / 2) next
        parts[[length(parts) + 1]] <- data.frame(
          band = b, file = basename(f), path = f, turn = -k,
          col0 = round((a - e[1]) / cell), ncol = round((z - a) / cell), nrow = terra::nrow(r),
          xmin = a - 360 * k, xmax = z - 360 * k, ymin = e[3], ymax = e[4], stringsAsFactors = FALSE)
      }
    }
    parts <- do.call(rbind, parts)
    parts <- parts[order(abs(parts$turn), parts$xmin), ]
    # a part whose longitudes a kept part already has is left out
    parts$kept <- FALSE
    for (i in seq_len(nrow(parts))) {
      k <- parts$kept
      parts$kept[i] <- !any(parts$xmin[i] < parts$xmax[k] - cell / 2 & parts$xmax[i] > parts$xmin[k] + cell / 2)
    }
    parts$vrt <- NA_character_
    for (i in which(parts$kept)) {
      vp <- file.path(dir_out, sprintf("jrc_part_%s_%02d.vrt", b, i))
      sf::gdal_utils("translate", source = parts$path[i], destination = vp, options = c(
        "-of", "VRT", "-srcwin", int(parts$col0[i]), "0", int(parts$ncol[i]), int(parts$nrow[i]),
        "-a_ullr", num(parts$xmin[i]), num(parts$ymax[i]), num(parts$xmax[i]), num(parts$ymin[i])))
      parts$vrt[i] <- vp
    }
    la <- strsplit(b, "_")[[1]]
    vb <- file.path(dir_out, paste0("jrc_band_", b, ".vrt"))
    sf::gdal_utils("buildvrt", source = parts$vrt[parts$kept], destination = vb, options = c(
      "-te", num(c(-180, lat_of(la[2]), 180, lat_of(la[1]))), "-tr", num(cell), num(cell),
      "-vrtnodata", "65535"))
    vrt_b <- c(vrt_b, vb)
    tab[[b]] <- parts
  }
  vrt <- file.path(dir_out, "jrc_counts_7p5s.vrt")
  sf::gdal_utils("buildvrt", source = vrt_b, destination = vrt, options = c("-vrtnodata", "65535"))
  pieces <- do.call(rbind, tab)
  rownames(pieces) <- NULL
  list(vrt = vrt, parts = pieces[, c("band", "file", "turn", "col0", "ncol", "xmin", "xmax", "kept")])
}
