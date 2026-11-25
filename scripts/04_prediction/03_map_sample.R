rm(list = ls()); gc()

# light data of the map figures and of the numbers by biome, read once from
# the 250 m COGs of the predictions (01_predict_tiles.R) and of the area of
# applicability (02_aoa.R)
#
# The COGs have 137,960 x 61,000 cells per band; the figures and the numbers
# of the text by biome need a light product, read once.
# Part 1, sample:
# - maps at 5 km: the mean of the 250 m cells in each 5 km cell (in the AOA
#   map the AOA band becomes the fraction of the cells inside)
# - a systematic sample of the 250 m cells: the cell at rows and columns 10,
#   30, 50, ... (every 20th, 5 km apart; ~5.2 million cells of the
#   equal-area grid, each standing for 25 km2, so the sample is weighted by
#   area by construction), with the six bands of the prediction and DI, AOA
#   and LPD of each property, the median, q05 and q95 in the original unit
#   (m, m and ratio), the relative width of the 90 % interval,
#   (q95 - q05) / median, and the WWF ecoregion of the cell (the polygon
#   holding its centre). Single cells, not averages, so the distributions
#   keep their tails. A random sample and point-in-polygon biomes were
#   discarded
# - summaries per property for the whole domain, each biome group and each
#   biome (cells without an ecoregion as "none"): area, median and P05-P95 of
#   the predicted median in the original unit, median relative width of the
#   90 % interval, share inside the AOA, median LPD and share with LPD 0
# Part 2, all the 250 m cells:
# - maps at the pixel grid of the printed figure, each pixel the mean of all
#   the 250 m cells under it (gdalwarp average at full resolution; the
#   overviews of the COGs are means of 2^k cells): the predictions for Fig. 2
#   and Extended Data Fig. 5 (fig45: 2,595 pixels across, ~13.3 km; bands on
#   the modelling scale, so the median shown is the geometric mean of the
#   cells) and the AOA for Extended Data Fig. 2 (fig6: 1,257 pixels across,
#   ~27 km; the AOA band the share of the cells inside, the LPD band the
#   mean). The grids were measured on the PNGs at 600 dpi of the final layout,
#   the height from the aspect of the grid; measure again if the layout
#   changes. fig45 and fig6 are the names of the working layout
# - distributions per property over every cell of the domain and by biome
#   (WWF, the polygon holding the centre of the cell, rasterized on the 250 m
#   grid): counts in n_bins fine bins of the predicted median (modelling
#   scale) and of the log of the relative width of the 90 % interval, and
#   the cells outside and inside the AOA. Bins: the range of the sample of
#   part 1 widened by half of it on each side, with an underflow and an
#   overflow bin (expected empty). The AOA as band "AOA" of the same table:
#   bin 2 outside, bin 3 inside (lo -0.5, w 1). The classes and quantiles of
#   the figures come from these counts (dist_values of
#   functions/figure_common.R), exact to the width of a bin
# The relative width of a print pixel is that of its averaged quantiles (the
# same reading as the geometric-mean median), not the mean of the widths of
# its cells, which the widest cells would pull.
#
# usage: source("scripts/04_prediction/03_map_sample.R") from the project
#   root, after 01_predict_tiles.R and 02_aoa.R
# cost: one process per raster job (up to 6); part 1 minutes to an hour, part
#   2 one pass over the 2.08 billion cells of each property (hours)
# rerunnable: a raster newer than its inputs is not made again
#   (overwrite_data <- TRUE makes it again); the tables are always rebuilt.
#
# inputs:  <target_var>_qrf_8857_250m.tif (paths$outputs/predictions,
#            01_predict_tiles.R) and <target_var>_aoa_8857_250m.tif and
#            aoa_summary.csv (paths$outputs/aoa_maps, 02_aoa.R), the COGs
#            through file_cog() and file_aoa() of functions/roots_figure.R;
#          the WWF terrestrial ecoregions (file_ecoregions and
#            read_ecoregions() of functions/figure_common.R)
# outputs (paths$figures/data):
#   maps_5km/<target_var>_qrf_8857_5km.tif   bands median, sd, q05, q25, q75,
#                                            q95 (modelling scale, float32)
#   maps_5km/<target_var>_aoa_8857_5km.tif   bands DI, AOA (fraction), LPD
#   sample_5km/<target_var>_<qrf|aoa>_sample_5km.tif   the sampled cells
#   map_sample_5km.parquet       one row per sampled cell: cell_250m, x, y,
#                                eco_id, eco_name, biome_code, biome,
#                                biome_group and, per property, the six bands,
#                                DI, AOA, LPD, median_u, q05_u, q95_u, relw90
#   map_sample_5km_info.csv      n, mean and quantiles per property and column
#   map_sample_5km_biomes.csv    cells and km2 per biome
#   map_sample_5km_by_biome.csv  summaries per property for the whole domain,
#                                each biome group and biome
#   maps_print/<target_var>_qrf_8857_fig45.tif   bands as the COG
#   maps_print/<target_var>_aoa_8857_fig6.tif    bands DI, AOA (share), LPD
#   map_distribution_250m.parquet  target_var, band (median, relw90_log,
#                                  AOA), biome_code (NA: no ecoregion), bin,
#                                  count, lo, w (bin 1 underflow, 2 to
#                                  n_bins + 1 from lo + w (bin - 2),
#                                  n_bins + 2 overflow)
#   biome_250m.tif               WWF biome of every 250 m cell (also read by
#                                the carbon sums, 06_applications)
#   ecoregions_8857.gpkg and dist_250m/<target_var>.rds (intermediates)
# supports: Fig. 2 and Extended Data Figs. 2, 5 and 6 (07_figures_tables);
#   Results, the paragraph of Fig. 2 (patterns by biome,
#   map_sample_5km_by_biome.csv); the map cells of the distances of Extended
#   Data Fig. 8 and the 5 km domain of Fig. 6 (03_modeling/
#   06_error_with_distance.R, 07_figures_tables); the biome of each cell in
#   the forest root carbon (06_applications)

library(terra)
library(sf)
library(dplyr)
library(tidyr)
library(readr)
library(tibble)
library(arrow)
library(parallel)

source(file.path(getOption("root_systems.root", "."), "scripts/00_config.R"))
source(file.path(project_root, "scripts/functions/figure_common.R"))
source(file.path(project_root, "scripts/functions/roots_figure.R"))

options(scipen = 999)
# planar geometry for the ecoregions, already on the project crs
sf::sf_use_s2(FALSE)

# settings -------------------------------------------------------------------

overwrite_data <- FALSE
# one process per raster job (3 properties x 2 sources x map and sample)
n_workers <- min(n_cores, 6)
res <- 250
res_map <- 5000
# every step-th cell of the 250 m grid in rows and columns, from the
# (step / 2)-th: 5 km apart
step <- 20
gdal_wm_mb <- 2048
# pixel grids (columns, rows) of the printed figures and the COG they read
print_grids <- list(fig45 = c(2595, 1147), fig6 = c(1257, 556))
print_source <- c(fig45 = "qrf", fig6 = "aoa")
dist_bands <- c("median", "relw90_log")
n_bins <- 20000
block_rows <- 256

targets <- resp_info$target_var
sources <- c("qrf", "aoa")
# the COGs of 01_predict_tiles.R ("qrf") and 02_aoa.R ("aoa")
cog_files <- vapply(targets, file_cog, character(1))
aoa_files <- vapply(targets, file_aoa, character(1))
src_of <- function(target, source) if (source == "qrf") cog_files[[target]] else aoa_files[[target]]
bands_of <- function(source) if (source == "qrf") stat_names else aoa_names

dir_data <- file.path(paths$figures, "data")
file_sample <- file.path(dir_data, "map_sample_5km.parquet")
file_info <- file.path(dir_data, "map_sample_5km_info.csv")
file_biomes <- file.path(dir_data, "map_sample_5km_biomes.csv")
file_by_biome <- file.path(dir_data, "map_sample_5km_by_biome.csv")
file_eco_gpkg <- file.path(dir_data, "ecoregions_8857.gpkg")
file_biome250 <- file.path(dir_data, "biome_250m.tif")
file_dist <- file.path(dir_data, "map_distribution_250m.parquet")
file_aoa_summary <- file.path(paths$outputs, "aoa_maps", "aoa_summary.csv")
map_file <- function(target, source) {
  file.path(dir_data, "maps_5km", paste0(target, "_", source, "_8857_5km.tif"))
}
sample_file <- function(target, source) {
  file.path(dir_data, "sample_5km", paste0(target, "_", source, "_sample_5km.tif"))
}
print_file <- function(target, fig) {
  file.path(dir_data, "maps_print", paste0(target, "_", print_source[[fig]], "_8857_", fig, ".tif"))
}
count_file <- function(target) file.path(dir_data, "dist_250m", paste0(target, ".rds"))
newer <- function(out, inputs) file.exists(out) && all(file.mtime(out) > file.mtime(inputs))

for (d in c("maps_5km", "sample_5km", "maps_print", "dist_250m")) ensure_dir(file.path(dir_data, d))
stop_if_missing(c(cog_files, aoa_files, file_ecoregions, file_aoa_summary))
t1 <- Sys.time()

# jobs -----------------------------------------------------------------------

# one raster of a property by gdalwarp, written as _part and renamed: "map",
# the mean of the 250 m cells in each 5 km cell; "sample", the 250 m cell at
# the centre of each cell of a 5 km grid moved by half a 250 m cell up and to
# the left (never a tie). Both read the full resolution (-ovr NONE: the
# overviews are averages of 2^k cells, 5 km is 20)
warp_job <- function(job) {
  t0 <- Sys.time()
  out <- if (job$kind == "map") map_file(job$target, job$source) else sample_file(job$target, job$source)
  src <- src_of(job$target, job$source)
  if (!overwrite_data && newer(out, src)) {
    return(tibble::tibble(target_var = job$target, source = job$source, kind = job$kind, status = "kept",
                          minutes = 0))
  }
  if (job$kind == "map") {
    te <- c(grid$xmin, grid$ymin, grid$xmax, grid$ymax)
    rs <- "average"
  } else {
    te <- c(grid$xmin - res / 2, grid$ymin + res / 2, grid$xmax - res / 2, grid$ymax + res / 2)
    rs <- "near"
  }
  part <- sub("\\.tif$", "_part.tif", out)
  status <- tryCatch({
    if (file.exists(part)) file.remove(part)
    sf::gdal_utils("warp", source = src, destination = part, options = c(
      "-r", rs, "-ovr", "NONE",
      "-tr", sprintf("%.0f", res_map), sprintf("%.0f", res_map),
      "-te", sprintf("%.0f", te),
      "-ot", "Float32", "-dstnodata", sprintf("%.0f", nodata_out), "-wm", sprintf("%.0f", gdal_wm_mb),
      "-co", "COMPRESS=DEFLATE", "-co", "PREDICTOR=3", "-co", "TILED=YES"
    ))
    if (file.exists(out)) file.remove(out)
    if (!file.rename(part, out)) stop("could not rename ", part)
    "done"
  }, error = function(e) paste("error:", conditionMessage(e)))
  tibble::tibble(target_var = job$target, source = job$source, kind = job$kind, status = status,
                 minutes = round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1))
}

# counts of one property: blocks of rows of its COG (median, q05, q95), of
# its AOA COG (band AOA) and of the biome raster, tabulated by biome and bin
count_job <- function(target) {
  t0 <- Sys.time()
  out <- count_file(target)
  if (!overwrite_data && newer(out, c(cog_files[[target]], aoa_files[[target]], file_biome250))) {
    return(tibble::tibble(job = paste("counts", target), status = "kept", minutes = 0))
  }
  status <- tryCatch({
    r <- terra::rast(cog_files[[target]])
    ra <- terra::rast(aoa_files[[target]])
    rb <- terra::rast(file_biome250)
    if (terra::nlyr(r) != length(stat_names) || terra::nlyr(ra) != length(aoa_names)) stop("bands of the COGs")
    # same extent and rows and columns (the crs is not compared: the biome
    # raster gets the crs of the gpkg, the same grid written in another form)
    same_grid <- function(a, b) terra::compareGeom(a, b, crs = FALSE, ext = TRUE, rowcol = TRUE, stopOnError = FALSE)
    if (!same_grid(r, ra) || !same_grid(r, rb)) stop("the COGs and the biome raster are not on the same grid")
    r <- r[[match(c("median", "q05", "q95"), stat_names)]]
    ra <- ra[[match("AOA", aoa_names)]]
    rg <- ranges[ranges$target_var == target, ]
    rg <- rg[match(dist_bands, rg$band), ]
    codes <- c(NA, biome_info$biome_code)
    nb2 <- n_bins + 2
    counts <- matrix(0, nrow = length(codes) * nb2, ncol = length(dist_bands))
    # outside and inside the AOA, by biome
    counts_aoa <- matrix(0, nrow = length(codes), ncol = 2)
    terra::readStart(r)
    terra::readStart(ra)
    terra::readStart(rb)
    for (row in seq(1, terra::nrow(r), by = block_rows)) {
      n <- min(block_rows, terra::nrow(r) - row + 1)
      v <- terra::readValues(r, row = row, nrows = n, mat = TRUE)
      ok <- !is.na(v[, 1])
      if (!any(ok)) next
      bi <- match(terra::readValues(rb, row = row, nrows = n)[ok], codes)
      # no ecoregion: the first block of bins (code NA)
      bi[is.na(bi)] <- 1L
      vals <- list(v[ok, 1], log(relative_width90(v[ok, 1], v[ok, 2], v[ok, 3])))
      for (j in seq_along(dist_bands)) {
        idx <- floor((vals[[j]] - rg$lo[j]) / rg$w[j]) + 2
        idx <- pmin(pmax(idx, 1), nb2)
        idx[is.na(idx)] <- 1
        counts[, j] <- counts[, j] + tabulate((bi - 1L) * nb2 + idx, nbins = nrow(counts))
      }
      av <- terra::readValues(ra, row = row, nrows = n)[ok]
      if (anyNA(av) || any(!av %in% c(0, 1))) stop("AOA not 0 or 1 where there is a prediction, rows from ", row)
      counts_aoa <- counts_aoa + matrix(tabulate((bi - 1L) * 2L + as.integer(av) + 1L, nbins = 2L * length(codes)),
                                        ncol = 2, byrow = TRUE)
    }
    terra::readStop(r)
    terra::readStop(ra)
    terra::readStop(rb)
    saveRDS(list(counts = counts, counts_aoa = counts_aoa, codes = codes), paste0(out, "_part"))
    if (file.exists(out)) file.remove(out)
    if (!file.rename(paste0(out, "_part"), out)) stop("could not rename ", out)
    "done"
  }, error = function(e) paste("error:", conditionMessage(e)))
  tibble::tibble(job = paste("counts", target), status = status,
                 minutes = round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1))
}

# map of one property at the pixel grid of a figure: mean of the 250 m cells
print_job <- function(target, fig) {
  t0 <- Sys.time()
  out <- print_file(target, fig)
  src <- src_of(target, print_source[[fig]])
  if (!overwrite_data && newer(out, src)) {
    return(tibble::tibble(job = paste("map", target, fig), status = "kept", minutes = 0))
  }
  part <- sub("\\.tif$", "_part.tif", out)
  status <- tryCatch({
    if (file.exists(part)) file.remove(part)
    sf::gdal_utils("warp", source = src, destination = part, options = c(
      "-r", "average", "-ovr", "NONE",
      "-ts", sprintf("%.0f", print_grids[[fig]]),
      "-te", sprintf("%.0f", c(grid$xmin, grid$ymin, grid$xmax, grid$ymax)),
      "-ot", "Float32", "-dstnodata", sprintf("%.0f", nodata_out), "-wm", sprintf("%.0f", gdal_wm_mb),
      "-co", "COMPRESS=DEFLATE", "-co", "PREDICTOR=3", "-co", "TILED=YES"
    ))
    if (file.exists(out)) file.remove(out)
    if (!file.rename(part, out)) stop("could not rename ", part)
    "done"
  }, error = function(e) paste("error:", conditionMessage(e)))
  tibble::tibble(job = paste("map", target, fig), status = status,
                 minutes = round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1))
}

run_final <- function(job) if (job$kind == "counts") count_job(job$target) else print_job(job$target, job$fig)

# jobs on a cluster of processes, each with the objects it needs
run_parallel <- function(jobs, fun, objects) {
  cl <- parallel::makeCluster(min(n_workers, length(jobs)), type = "PSOCK")
  on.exit(parallel::stopCluster(cl))
  parallel::clusterExport(cl, objects)
  dplyr::bind_rows(parallel::parLapplyLB(cl, jobs, fun, chunk.size = 1))
}
common_objects <- c("overwrite_data", "res", "gdal_wm_mb", "grid", "nodata_out", "dir_data", "cog_files",
                    "aoa_files", "src_of", "newer")

# part 1: maps at 5 km and sample rasters ------------------------------------

# the AOA jobs first (they take longer)
jobs <- tidyr::expand_grid(source = rev(sources), target = targets, kind = c("map", "sample"))
jobs <- lapply(seq_len(nrow(jobs)), function(k) as.list(jobs[k, ]))
message(format(Sys.time(), "%H:%M:%S"), " ", length(jobs), " rasters from the COGs (", n_workers, " processes)")
warps <- run_parallel(jobs, warp_job, c(common_objects, "res_map", "map_file", "sample_file", "warp_job"))
print(warps, n = Inf)
if (any(grepl("^error", warps$status))) stop("rasters with error (above); run again to retry them")

# part 1: sample table -------------------------------------------------------

message(format(Sys.time(), "%H:%M:%S"), " sample table")
r_first <- terra::rast(sample_file(targets[1], "qrf"))
nc_s <- terra::ncol(r_first)
keep <- which(!is.na(terra::values(r_first[[1]], mat = FALSE)))
row_s <- (keep - 1) %/% nc_s + 1
col_s <- (keep - 1) %% nc_s + 1
row_250 <- step / 2 + step * (row_s - 1)
col_250 <- step / 2 + step * (col_s - 1)
ncol_250 <- round((grid$xmax - grid$xmin) / res)
tab <- tibble::tibble(
  cell_250m = (row_250 - 1) * ncol_250 + col_250,
  x = grid$xmin + res * (col_250 - 0.5),
  y = grid$ymax - res * (row_250 - 0.5)
)
# the centres of the sampled cells, from the raster: the same points
xy_r <- terra::xyFromCell(r_first, keep)
diff_xy <- max(abs(xy_r[, 1] - tab$x), abs(xy_r[, 2] - tab$y))
if (diff_xy > 1e-6) stop("sampled cells off the 250 m grid by ", diff_xy, " m")

# the same cells with a value in every band of every property and source
# (one domain): cells without a value inside it, plus cells with a value
# outside it
n_na <- c()
for (target in targets) {
  for (source in sources) {
    v <- terra::values(terra::rast(sample_file(target, source)))
    if (ncol(v) != length(bands_of(source))) {
      stop(sample_file(target, source), ": ", ncol(v), " bands, expected ", length(bands_of(source)))
    }
    n_na[paste(target, source)] <- sum(is.na(v[keep, ])) + sum(!is.na(v[-keep, 1]))
    colnames(v) <- paste0(target, "_", bands_of(source))
    tab <- dplyr::bind_cols(tab, tibble::as_tibble(v[keep, , drop = FALSE]))
    rm(v)
    gc()
  }
}

# the original unit and the relative width of the 90 % interval
for (target in targets) {
  m <- tab[[paste0(target, "_median")]]
  a <- tab[[paste0(target, "_q05")]]
  b <- tab[[paste0(target, "_q95")]]
  tab[[paste0(target, "_median_u")]] <- to_unit(m, target)
  tab[[paste0(target, "_q05_u")]] <- to_unit(a, target)
  tab[[paste0(target, "_q95_u")]] <- to_unit(b, target)
  tab[[paste0(target, "_relw90")]] <- relative_width90(m, a, b)
}

# the ecoregion of each sampled cell: the polygon holding its centre
eco <- read_ecoregions()
r_eco <- terra::rasterize(terra::vect(eco), r_first[[1]], field = "eco_id")
eco_tab <- eco %>%
  sf::st_drop_geometry() %>%
  dplyr::distinct(eco_id, .keep_all = TRUE)
tab <- tab %>%
  dplyr::mutate(eco_id = terra::values(r_eco, mat = FALSE)[keep], .after = y) %>%
  dplyr::left_join(eco_tab, by = "eco_id") %>%
  dplyr::relocate(eco_name, biome_code, biome, biome_group, .after = eco_id)

part <- paste0(file_sample, "_part")
arrow::write_parquet(tab, part)
if (file.exists(file_sample)) file.remove(file_sample)
if (!file.rename(part, file_sample)) stop("could not rename ", part)

# part 1: info and summaries by biome ----------------------------------------

cols_info <- c(stat_names, aoa_names, "median_u", "q05_u", "q95_u", "relw90")
probs_info <- c(0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99)
info <- tidyr::expand_grid(target_var = targets, column = cols_info) %>%
  dplyr::rowwise() %>%
  dplyr::mutate(
    v = list(tab[[paste0(target_var, "_", column)]]),
    n = length(v),
    mean = mean(v),
    q = list(stats::quantile(v, probs_info, names = FALSE))
  ) %>%
  dplyr::ungroup() %>%
  dplyr::select(-v) %>%
  tidyr::unnest_wider(q, names_sep = "_")
names(info) <- sub("^q_", "p", names(info))
i_p <- names(info) %in% paste0("p", seq_along(probs_info))
names(info)[i_p] <- paste0("p", sprintf("%02d", round(probs_info * 100)))
biomes <- tab %>%
  dplyr::count(biome_code, biome, biome_group, name = "cells") %>%
  dplyr::mutate(km2 = cells * (res_map^2 / 1e6), share = round(100 * cells / sum(cells), 2))

# per property, for the whole domain, each biome group and each biome: the
# area, the median and P05-P95 of the predicted median in the original unit,
# the median relative width of the 90 % interval, the share inside the AOA,
# the median LPD and the share with LPD 0. Each sampled cell stands for
# 25 km2 (equal-area grid)
summ_by <- function(level, key) {
  groups <- split(seq_len(nrow(tab)), key)
  dplyr::bind_rows(lapply(names(groups), function(g) {
    i <- groups[[g]]
    dplyr::bind_rows(lapply(targets, function(target) {
      mu <- tab[[paste0(target, "_median_u")]][i]
      lpd <- tab[[paste0(target, "_LPD")]][i]
      tibble::tibble(
        target_var = target, level = level, group = g,
        cells = length(i), km2 = length(i) * res_map^2 / 1e6, share_domain = length(i) / nrow(tab),
        median_u = stats::median(mu),
        p05_u = stats::quantile(mu, 0.05, names = FALSE),
        p95_u = stats::quantile(mu, 0.95, names = FALSE),
        relw90_median = stats::median(tab[[paste0(target, "_relw90")]][i]),
        share_aoa = mean(tab[[paste0(target, "_AOA")]][i] == 1),
        lpd_median = stats::median(lpd),
        share_lpd0 = mean(lpd == 0)
      )
    }))
  }))
}
by_biome <- dplyr::bind_rows(
  summ_by("all", rep("all", nrow(tab))),
  summ_by("biome_group", ifelse(is.na(tab$biome_group), "none", tab$biome_group)),
  summ_by("biome", ifelse(is.na(tab$biome), "none", tab$biome))
)

write_csv_project(info, file_info)
write_csv_project(biomes, file_biomes)
write_csv_project(by_biome, file_by_biome)

# part 2: biome of every 250 m cell ------------------------------------------

# gdal_rasterize writes by blocks (terra::rasterize would hold the 8.4
# billion cells in memory)
if (overwrite_data || !newer(file_biome250, file_ecoregions)) {
  message(format(Sys.time(), "%H:%M:%S"), " biome raster at 250 m")
  sf::st_write(eco %>% dplyr::select(biome_code), file_eco_gpkg, delete_dsn = TRUE, quiet = TRUE)
  part <- sub("\\.tif$", "_part.tif", file_biome250)
  if (file.exists(part)) file.remove(part)
  sf::gdal_utils("rasterize", source = file_eco_gpkg, destination = part, options = c(
    "-a", "biome_code", "-te", sprintf("%.0f", c(grid$xmin, grid$ymin, grid$xmax, grid$ymax)),
    "-tr", sprintf("%.0f", res), sprintf("%.0f", res), "-ot", "Byte", "-a_nodata", "0",
    "-co", "COMPRESS=DEFLATE", "-co", "TILED=YES", "-co", "BIGTIFF=YES"
  ))
  if (file.exists(file_biome250)) file.remove(file_biome250)
  if (!file.rename(part, file_biome250)) stop("could not rename ", part)
}

# part 2: counts of all the cells and print maps -----------------------------

# bins: the range of each property and band in the sample, widened
ranges <- dplyr::bind_rows(lapply(targets, function(t) {
  v <- list(median = tab[[paste0(t, "_median")]], relw90_log = log(tab[[paste0(t, "_relw90")]]))
  tibble::tibble(target_var = t, band = dist_bands,
                 vmin = vapply(dist_bands, function(b) min(v[[b]]), numeric(1)),
                 vmax = vapply(dist_bands, function(b) max(v[[b]]), numeric(1)))
})) %>%
  dplyr::mutate(lo = vmin - 0.5 * (vmax - vmin), w = 2 * (vmax - vmin) / n_bins)
if (any(!is.finite(c(ranges$lo, ranges$w))) || any(ranges$w <= 0)) stop("bins without a finite range")

# the counts first (the longest), then the maps
jobs_final <- c(
  lapply(targets, function(t) list(kind = "counts", target = t)),
  unlist(lapply(targets, function(t) lapply(names(print_grids), function(f) {
    list(kind = "map", target = t, fig = f)
  })), recursive = FALSE)
)
message(format(Sys.time(), "%H:%M:%S"), " ", length(jobs_final), " jobs over all the cells (", n_workers,
        " processes)")
done_final <- run_parallel(jobs_final, run_final, c(
  common_objects, "file_biome250", "print_grids", "print_source", "print_file", "count_file", "dist_bands",
  "n_bins", "block_rows", "ranges", "stat_names", "aoa_names", "biome_info", "relative_width90", "count_job",
  "print_job", "run_final"
))
print(done_final, n = Inf)
if (any(grepl("^error", done_final$status))) stop("jobs with error (above); run again to retry them")

# table of the distributions (the bins with cells)
dist <- list()
for (target in targets) {
  cn <- readRDS(count_file(target))
  nb2 <- n_bins + 2
  for (j in seq_along(dist_bands)) {
    k <- which(cn$counts[, j] > 0)
    rg <- ranges[ranges$target_var == target & ranges$band == dist_bands[j], ]
    dist[[paste(target, j)]] <- tibble::tibble(
      target_var = target, band = dist_bands[j],
      biome_code = cn$codes[(k - 1) %/% nb2 + 1], bin = (k - 1) %% nb2 + 1,
      count = cn$counts[k, j], lo = rg$lo, w = rg$w
    )
  }
  dist[[paste(target, "aoa")]] <- tibble::tibble(
    target_var = target, band = "AOA", biome_code = rep(cn$codes, 2), bin = rep(c(2, 3), each = length(cn$codes)),
    count = as.vector(cn$counts_aoa), lo = -0.5, w = 1
  ) %>%
    dplyr::filter(count > 0)
}
dist <- dplyr::bind_rows(dist)
part <- paste0(file_dist, "_part")
arrow::write_parquet(dist, part)
if (file.exists(file_dist)) file.remove(file_dist)
if (!file.rename(part, file_dist)) stop("could not rename ", part)

# check ----------------------------------------------------------------------
# expected, part 1: the sample with ~5.2 million cells (the 2,079,562,848
# cells of the domain / 400) and ~130 million km2; cells off the 250 m grid
# 0; cells without a value, or with a value off the domain, 0 for every
# property and source (the AOA has the domain of the predictions); the AOA
# band of the sample only 0 or 1; the median inside q05-q95 in every cell;
# the share inside the AOA of the sample within 0.005 of that of all the
# cells (aoa_summary.csv: about 0.916, 0.896 and 0.524); few cells without
# an ecoregion (coast); the 5 km maps 6,898 x 3,050.
# part 2: 2,079,562,848 cells in every property and band; underflow and
# overflow 0; the share inside the AOA of all the cells equal to
# aoa_summary.csv (the same cells); the print maps 2,595 x 1,147 (fig45) and
# 1,257 x 556 (fig6), the AOA band of the maps between 0 and 1

aoa_all <- readr::read_csv2(file_aoa_summary, show_col_types = FALSE) %>%
  dplyr::select(target_var, share_aoa_all_cells = share_aoa)
message("sample: ", format(nrow(tab), big.mark = ","), " cells, ", format(nrow(tab) * res_map^2 / 1e6, big.mark = ","),
        " km2; off the 250 m grid: ", diff_xy, " m")
message("cells without a value or off the domain, by property and source: ",
        paste(names(n_na), n_na, sep = " ", collapse = "; "))
message("cells without an ecoregion: ", sum(is.na(tab$eco_id)), " (", round(100 * mean(is.na(tab$eco_id)), 2), " %)")
chk <- tibble::tibble(
  target_var = targets,
  aoa_values_not_0_1 = vapply(targets, function(t) sum(!tab[[paste0(t, "_AOA")]] %in% c(0, 1)), numeric(1)),
  median_off_q05_q95 = vapply(targets, function(t) {
    sum(tab[[paste0(t, "_median")]] < tab[[paste0(t, "_q05")]] | tab[[paste0(t, "_median")]] > tab[[paste0(t, "_q95")]])
  }, numeric(1)),
  relw90_not_positive = vapply(targets, function(t) sum(!(tab[[paste0(t, "_relw90")]] > 0)), numeric(1))
) %>%
  dplyr::left_join(by_biome %>%
                     dplyr::filter(level == "all") %>%
                     dplyr::select(target_var, share_aoa_sample = share_aoa), by = "target_var") %>%
  dplyr::left_join(aoa_all, by = "target_var") %>%
  dplyr::mutate(diff_share_aoa = share_aoa_sample - share_aoa_all_cells)
message("checks of the sample by property (expected: 0, 0, 0 and |diff_share_aoa| < 0.005):")
print(chk, width = Inf)
print(biomes, n = Inf, width = Inf)
message("by biome group (original unit: m, m, ratio):")
print(by_biome %>%
        dplyr::filter(level %in% c("all", "biome_group")) %>%
        dplyr::select(target_var, group, km2, median_u, p05_u, p95_u, relw90_median, share_aoa, lpd_median),
      n = Inf, width = Inf)
for (target in targets) {
  for (source in sources) {
    r <- terra::rast(map_file(target, source))
    message(basename(map_file(target, source)), ": ", terra::ncol(r), " x ", terra::nrow(r), ", ", terra::nlyr(r),
            " bands; cells with a value ", format(terra::global(r[[1]], "notNA")[[1]], big.mark = ","))
  }
}
chk_dist <- dist %>%
  dplyr::group_by(target_var, band) %>%
  dplyr::summarise(cells = sum(count), under = sum(count[bin == 1 & band != "AOA"]),
                   over = sum(count[bin == n_bins + 2 & band != "AOA"]),
                   no_ecoregion = sum(count[is.na(biome_code)]),
                   share_inside = if (band[1] == "AOA") sum(count[bin == 3]) / sum(count) else NA_real_,
                   .groups = "drop") %>%
  dplyr::left_join(aoa_all, by = "target_var") %>%
  dplyr::mutate(share_aoa_all_cells = ifelse(band == "AOA", share_aoa_all_cells, NA_real_))
print(chk_dist, n = Inf, width = Inf)
for (target in targets) {
  for (fig in names(print_grids)) {
    r <- terra::rast(print_file(target, fig))
    note <- ""
    if (print_source[[fig]] == "aoa") {
      rng <- terra::global(r[[match("AOA", aoa_names)]], "range", na.rm = TRUE)
      note <- paste0("; AOA share from ", signif(rng[[1]], 3), " to ", signif(rng[[2]], 3))
    }
    message(basename(print_file(target, fig)), ": ", terra::ncol(r), " x ", terra::nrow(r), ", ", terra::nlyr(r),
            " bands", note)
  }
}
message("results: ", dir_data)
message("elapsed: ", format(Sys.time() - t1))
