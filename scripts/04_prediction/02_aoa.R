rm(list = ls()); gc()

# area of applicability (AOA) of the three map models: the DI of the
# training data and the threshold, then the DI, AOA and LPD of every cell of
# the 250 m stack
#
# The AOA of Meyer and Pebesma (2021) computed with CAST 1.1.2 through
# functions/aoa.R (its header gives the audit of CAST and why
# CAST::aoa(model) alone is not used: with "repeatedcv" it drops the folds,
# and for a qrf it weighs the predictors by filterVarImp, both without a
# warning).
# - weights: permutation importance of the forest, unscaled (%IncMSE, the
#   importance reported for the models); negative weights set to 0
# - training DI and threshold: the cross-validation of the final model (20
#   folds by 2-degree block x 10 repeats); each repeat is one partition given
#   to CAST::trainDI, and the training DI of the 10 partitions are pooled
#   before the rule: 75 % quantile + 1.5 IQR, at most the maximum
# - LPD (Schumacher et al. 2025): training locations within the threshold
#   (DI < threshold), of the training data and of every cell
# - per cell of the final domain: DI and AOA (1 inside, DI <= threshold; 0
#   outside) by CAST::aoa with the trainDI of the first part, LPD by blocks
#   of matrix products (aoa_predict). In every tile the DI of the blocks must
#   equal the DI of CAST at every cell and the LPD of CAST::aoa(LPD = TRUE)
#   at n_check cells drawn in the tile (seed from the digits of the tile id),
#   otherwise the tile fails
# - tiles as in 01_predict_tiles.R (same grid, domain, tile index and
#   rounding of the covariates to 4 decimals), then one COG per property
#   with the bands DI, AOA and LPD
# The DI is on its own scale (distance over the mean distance between the
# training points); the threshold of each property is in
# <target_var>_aoa_thresholds.csv.
#
# usage: source("scripts/04_prediction/02_aoa.R") from the project root,
#   after 01_predict_tiles.R (it reuses the tile index)
# cost: the training part takes minutes; the maps about 3.7 GB per process
#   at the peak and about 19 h for the three properties with 28 processes
#   (32 cores, 128 GB)
# rerunnable: the training part is always rebuilt (minutes, deterministic);
#   tiles already written (with their row in aoa_tiles.csv) are skipped. After
#   refitting a model, delete paths$outputs/aoa_maps/tiles/<target_var>, its
#   COG and aoa_tiles.csv.
#
# inputs:  paths$outputs/spatial_models_final/qrf/<target_var>/model/
#            <target_var>_model_bundle.rds (03_modeling/02_fit_final_model.R:
#            training data, resampling indices and forest)
#          paths$stack (catalog.csv, catalog_added.csv and the layers)
#          paths$grid/domain_final_250m.tif
#          paths$outputs/predictions/tile_index_1024.csv (01_predict_tiles.R;
#            counted again when missing)
# outputs: paths$outputs/aoa/<target_var>/
#            <target_var>_train_di.rds        trainDI of CAST (pooled threshold
#                                             and training LPD; details in
#                                             attr "aoa")
#            <target_var>_aoa_weights.csv     importance and weights
#            <target_var>_aoa_thresholds.csv  the threshold, the mean distance
#                                             and the spread over the partitions
#            <target_var>_aoa_partitions.csv  threshold of each partition
#            <target_var>_aoa_train_di.csv    DI and LPD of the held-out
#                                             locations in each repeat
#            <target_var>_aoa_protocol.rds    settings and versions
#          paths$outputs/aoa_maps/
#            tiles/<target_var>/<tile_id>.tif (float32, NoData -9999, bands
#              DI, AOA, LPD)
#            <target_var>_aoa_8857_250m.vrt and .tif
#            aoa_tiles.csv    one row per tile and property: counts and the
#                             checks against CAST
#            aoa_summary.csv  per property: share of the cells inside the AOA,
#                             mean DI, mean LPD, share with LPD 0, checks
# supports: Methods "Error with distance, area of applicability and gaps"
#   (DI, weights, threshold from the pooled repeats, LPD); Extended Data
#   Fig. 2 (aoa_summary.csv and the AOA COGs, through 03_map_sample.R);
#   Results "nine-tenths of the mapped area for rooting depth and D95, but
#   only half of it for the ratio"; forest root carbon inside and outside the
#   AOA (06_applications); the aoa, di and lpd bands of the deposited maps
#   and the DI thresholds of their README (08_distribution)

library(dplyr)
library(tidyr)
library(readr)
library(tibble)
library(terra)
library(sf)
library(CAST)
library(FNN)
library(matrixStats)
library(parallel)

source(file.path(getOption("root_systems.root", "."), "scripts/00_config.R"))
file_aoa_functions <- file.path(project_root, "scripts/functions/aoa.R")
source(file_aoa_functions)

options(scipen = 999)

# settings -------------------------------------------------------------------

targets <- final_targets$target_var
aoa_method <- "L2"
knn_algorithm <- "brute"
res <- 250
tile_size <- 1024
# cells per block of the LPD: squared distances to every training point
# (rooting depth: 1,843), ~150 MB per matrix of the block
chunk_rows <- 10000
# cells of each tile where the LPD of CAST::aoa (LPD = TRUE, a loop in R per
# cell) is computed to check the LPD of the blocks
n_check <- 200
# bands of the tiles and of the COG
stat_names <- c("DI", "AOA", "LPD")
# rounding of the model table (prepare_target, functions/model_common.R):
# the training data of the trainDI were rounded the same way
round_digits <- 4
terra_mem_gb <- 2
gdal_cache_mb <- 512
gdal_cache_mosaic_mb <- 2048
overwrite_mosaic <- FALSE
# COG as in the stack: overviews by average
cog_opt <- c("-of", "COG", "-co", "COMPRESS=DEFLATE", "-co", "PREDICTOR=YES", "-co", "BIGTIFF=YES",
             "-co", "RESAMPLING=AVERAGE", "-co", "NUM_THREADS=4")

dir_models <- file.path(paths$outputs, "spatial_models_final", "qrf")
dir_aoa <- file.path(paths$outputs, "aoa")
dir_maps <- file.path(paths$outputs, "aoa_maps")
dir_tiles <- file.path(dir_maps, "tiles")
file_domain <- file.path(paths$grid, paste0("domain_final_", res_label(res), ".tif"))
file_tile_index <- file.path(paths$outputs, "predictions", paste0("tile_index_", tile_size, ".csv"))
file_tile_stats <- file.path(dir_maps, "aoa_tiles.csv")
file_bundle <- function(target) {
  file.path(dir_models, target, "model", paste0(target, "_model_bundle.rds"))
}
file_map <- function(target) file.path(dir_maps, paste0(target, "_aoa_8857_", res_label(res), ".tif"))

stop_if_missing(c(file_bundle(targets), file_domain))
for (target in targets) ensure_dir(file.path(dir_tiles, target))
t1 <- Sys.time()
message("CAST ", aoa_check_cast(), ", FNN ", utils::packageVersion("FNN"))

# training DI ----------------------------------------------------------------

pack <- list()
thr_all <- list()
for (target in targets) {
  t0 <- Sys.time()
  dir_t <- ensure_dir(file.path(dir_aoa, target))
  b <- readRDS(file_bundle(target))
  mf <- b$model_fit
  vars <- setdiff(names(mf$trainingData), ".outcome")
  if (!setequal(vars, b$predictors) || !setequal(vars, rownames(mf$finalModel$importance))) {
    stop(target, ": predictors of the training data, the bundle and the forest differ")
  }
  train <- as.data.frame(mf$trainingData)[, vars, drop = FALSE]
  n <- nrow(train)
  if (n != length(b$samples)) stop(target, ": rows of the training data and samples of the bundle differ")
  message(target, ": ", n, " locations, ", length(vars), " predictors")

  # weights: unscaled permutation importance, negative to 0
  w_main <- aoa_weights_rf(mf, vars, scaled = FALSE)
  z <- dplyr::filter(w_main$table, !is.na(set_to_zero))
  message("  weights set to 0: ", nrow(z), if (nrow(z) > 0) paste0(" (", paste(z$variable, collapse = ", "), ")"))

  # partitions: the 10 repeats of the cross-validation of the final model
  parts <- aoa_partitions_caret(mf)
  message("  partitions: ", length(parts), " repeats (folds: ",
          paste(vapply(parts, `[[`, numeric(1), "n_folds"), collapse = " "), "; locations never held out: ",
          sum(vapply(parts, `[[`, numeric(1), "n_untested")), ")")

  td <- aoa_train_di(train, vars, w_main$weight, parts, aoa_method, knn_algorithm, lpd = TRUE)
  a <- attr(td, "aoa")
  message("  checks: own threshold rule vs CAST ", signif(a$checks$max_diff_threshold_rule, 3),
          "; training LPD vs CAST, rows ", a$checks$lpd_rows_checked, ", mismatches ", a$checks$lpd_mismatch,
          "; own distances vs CAST ", signif(a$checks$max_diff_di_own, 3))

  # tables. variant "main" and partitions "cv27_repeats" keep the labels of
  # the published tables (cv27: the cross-validation of the final model)
  thr_tab <- tibble::tibble(
    target_var = target,
    variant = "main",
    weights = "unscaled",
    partitions = "cv27_repeats",
    threshold = td$threshold,
    avrgmean = td$trainDist_avrgmean,
    n_partitions = nrow(a$partitions),
    n_di = length(td$trainDI),
    threshold_partition_min = min(a$partitions$threshold_partition),
    threshold_partition_median = stats::median(a$partitions$threshold_partition),
    threshold_partition_max = max(a$partitions$threshold_partition),
    n_untested = sum(a$partitions$n_untested),
    share_train_di_above = mean(td$trainDI > td$threshold),
    avrg_lpd = if (is.null(td$avrgLPD)) NA_real_ else td$avrgLPD
  )
  di_tab <- a$di_long %>%
    dplyr::mutate(sample_id = b$samples[row], inside = di <= td$threshold) %>%
    dplyr::select(partition, row, sample_id, di, lpd, inside)
  write_csv_project(w_main$table %>% dplyr::mutate(target_var = target, .before = 1),
                    file.path(dir_t, paste0(target, "_aoa_weights.csv")))
  write_csv_project(thr_tab, file.path(dir_t, paste0(target, "_aoa_thresholds.csv")))
  write_csv_project(a$partitions %>% dplyr::mutate(target_var = target, .before = 1),
                    file.path(dir_t, paste0(target, "_aoa_partitions.csv")))
  write_csv_project(di_tab, file.path(dir_t, paste0(target, "_aoa_train_di.csv")))
  saveRDS(td, file.path(dir_t, paste0(target, "_train_di.rds")))
  saveRDS(
    list(
      variables = vars,
      method = aoa_method,
      algorithm = knn_algorithm,
      weights = "permutation importance of the forest, unscaled (%IncMSE), negative to 0",
      threshold = "75 % quantile + 1.5 IQR of the training DI pooled over the repeats of the CV, at most the maximum",
      threshold_value = td$threshold,
      cast = aoa_check_cast(),
      fnn = as.character(utils::packageVersion("FNN")),
      date = Sys.time()
    ),
    file.path(dir_t, paste0(target, "_aoa_protocol.rds"))
  )
  # CAST::aoa reads the threshold as trainDI$thres (partial matching)
  if (!identical(td$thres, td$threshold)) stop(target, ": trainDI$thres does not give the threshold")
  pack[[target]] <- list(train_di = td, variables = td$variables)
  thr_all[[target]] <- thr_tab
  message("  done in ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")
  rm(b, mf, train, td, a)
  gc()
}

# expected main thresholds (independent numpy replica): rooting_depth
# 0.49778, d95_extrapolated 0.52992, root_shoot_ratio 0.50858; locations
# never held out: D95 1 (a fold of repeat 8 dropped as degenerate)
print(dplyr::bind_rows(thr_all) %>% dplyr::mutate(dplyr::across(where(is.double), ~ signif(.x, 6))),
      n = Inf, width = Inf)

# the predictors of the three models in the stack
catalog <- read_stack_catalog(res)
for (target in targets) {
  miss <- setdiff(pack[[target]]$variables, catalog$layer)
  if (length(miss) > 0) stop(target, ": predictors not in the stack: ", paste(miss, collapse = ", "))
}
layers_use <- catalog$layer[catalog$layer %in% unique(unlist(lapply(pack, `[[`, "variables")))]
files_layer <- catalog$file[match(layers_use, catalog$layer)]
stop_if_missing(files_layer)
message(length(layers_use), " of the ", nrow(catalog), " layers of the stack used by the models")

# the trainDI go to the processes through a file, read once by each
file_pack <- tempfile("aoa_pack_", fileext = ".rds")
saveRDS(pack, file_pack)

# functions of the maps ------------------------------------------------------

secs_since <- function(t0) round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)

# values of every layer of r in the window of a tile, cells in row order
read_window <- function(r, tile) {
  on.exit(try(terra::readStop(r), silent = TRUE))
  terra::readStart(r)
  v <- terra::readValues(r, row = tile$row0, nrows = tile$nrows, col = tile$col0, ncols = tile$ncols,
                         mat = TRUE)
  colnames(v) <- names(r)
  v
}

# cells of the domain in the window of a tile
domain_cells <- function(tile) {
  d <- read_window(r_dom, tile)[, 1]
  which(!is.na(d) & d == 1)
}

count_domain <- function(tile) length(domain_cells(tile))

file_tile <- function(target, tile_id) file.path(dir_tiles, target, paste0(tile_id, ".tif"))

# the tile on the project grid, one band per statistic, written as _part
# and renamed
write_tile <- function(st, tile, file) {
  o <- terra::rast(
    nrows = tile$nrows,
    ncols = tile$ncols,
    nlyrs = ncol(st),
    xmin = grid$xmin + (tile$col0 - 1) * res,
    xmax = grid$xmin + (tile$col0 - 1 + tile$ncols) * res,
    ymin = grid$ymax - (tile$row0 - 1 + tile$nrows) * res,
    ymax = grid$ymax - (tile$row0 - 1) * res,
    crs = grid$crs
  )
  terra::values(o) <- st
  names(o) <- colnames(st)
  tmp <- sub("\\.tif$", "_part.tif", file)
  terra::writeRaster(o, tmp, datatype = "FLT4S", NAflag = nodata_out, gdal = gdal_opt, overwrite = TRUE)
  if (file.exists(file)) file.remove(file)
  if (!file.rename(tmp, file)) stop("could not rename ", tmp)
  invisible(file)
}

# one tile and the properties still missing in it: the domain and the layers
# read once; per property the DI, AOA and LPD of aoa_predict (checked against
# CAST in the tile) written as a tile; one log row per property (an error, a
# failed check included, stays in its row; the other tiles go on)
aoa_tile <- function(tile) {
  t0 <- Sys.time()
  rd <- tryCatch({
    cells <- domain_cells(tile)
    v <- read_window(r_stack, tile)
    # the cleaning of the model table: 4 decimals, NaN and Inf as NA
    x <- round(v[cells, , drop = FALSE], round_digits)
    rm(v)
    x[!is.finite(x)] <- NA
    list(cells = cells, x = x)
  }, error = function(e) e)
  sec_read <- secs_since(t0)
  if (inherits(rd, "error")) {
    return(tibble::tibble(tile_id = tile$tile_id, target_var = tile$targets, status = "error",
                          message = paste("read:", conditionMessage(rd))))
  }
  rows <- lapply(tile$targets, function(target) {
    t2 <- Sys.time()
    tryCatch({
      p <- pack[[target]]
      xm <- rd$x[, p$variables, drop = FALSE]
      # the cells of the check of the LPD drawn the same way in every run;
      # the seed from the digits of the tile id (r11_c072: 11072)
      set.seed(as.integer(gsub("[^0-9]", "", tile$tile_id)))
      a <- aoa_predict(xm, p$train_di, lpd = TRUE, chunk_rows = chunk_rows, n_check = n_check)
      st <- matrix(NA_real_, nrow = tile$nrows * tile$ncols, ncol = length(stat_names),
                   dimnames = list(NULL, stat_names))
      st[rd$cells, "DI"] <- a$DI
      st[rd$cells, "AOA"] <- a$AOA
      st[rd$cells, "LPD"] <- a$LPD
      ok <- which(!is.na(a$DI))
      sec_aoa <- secs_since(t2)
      t3 <- Sys.time()
      write_tile(st, tile, file_tile(target, tile$tile_id))
      tibble::tibble(
        tile_id = tile$tile_id,
        target_var = target,
        status = "done",
        message = NA_character_,
        n_domain = length(rd$cells),
        n_data = length(ok),
        n_na_cov = length(rd$cells) - length(ok),
        n_aoa_in = sum(a$AOA[ok] == 1),
        n_lpd_zero = sum(a$LPD[ok] == 0),
        sum_di = sum(a$DI[ok]),
        sum_lpd = sum(a$LPD[ok]),
        max_diff_di = a$checks$max_diff_di,
        lpd_checked = a$checks$lpd_checked,
        lpd_mismatch = a$checks$lpd_mismatch,
        sec_aoa = sec_aoa,
        sec_write = secs_since(t3)
      )
    }, error = function(e) {
      tibble::tibble(tile_id = tile$tile_id, target_var = target, status = "error",
                     message = conditionMessage(e))
    })
  })
  dplyr::bind_rows(rows) %>%
    dplyr::mutate(sec_read = sec_read, sec_tile = secs_since(t0), time = format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
}

# packages, the AOA functions, the stack, the domain and the trainDI in each
# process
init_worker <- function(file_pack, files_layer, layers, file_domain, file_functions) {
  suppressPackageStartupMessages({
    library(dplyr)
    library(terra)
    library(CAST)
    library(FNN)
    library(matrixStats)
  })
  options(scipen = 999)
  terra::terraOptions(memmax = terra_mem_gb, progress = 0)
  terra::setGDALconfig("GDAL_CACHEMAX", as.character(gdal_cache_mb))
  source(file_functions)
  r <- terra::rast(files_layer)
  names(r) <- layers
  assign("r_stack", r, envir = .GlobalEnv)
  assign("r_dom", terra::rast(file_domain), envir = .GlobalEnv)
  assign("pack", readRDS(file_pack), envir = .GlobalEnv)
  Sys.getpid()
}

# band names in a VRT (gdalbuildvrt leaves them out)
set_vrt_band_names <- function(vrt, band_names) {
  x <- readLines(vrt)
  if (any(grepl("<Description>", x, fixed = TRUE))) return(invisible(vrt))
  i <- grep("<VRTRasterBand ", x, fixed = TRUE)
  if (length(i) != length(band_names)) stop(vrt, ": ", length(i), " bands for ", length(band_names), " names")
  for (k in rev(seq_along(i))) {
    x <- append(x, paste0("    <Description>", band_names[k], "</Description>"), after = i[k])
  }
  writeLines(x, vrt)
  invisible(vrt)
}

# VRT of the tiles of a property on the whole grid, checked, then its COG
# written as _part and renamed; the COG is made again only when missing,
# older than a tile or with overwrite_mosaic
mosaic_one <- function(job) {
  t0 <- Sys.time()
  status <- tryCatch({
    n_miss <- sum(!file.exists(job$files))
    if (n_miss > 0) stop(n_miss, " tiles missing: run this script again")
    if (!overwrite_mosaic && file.exists(job$cog) && file.mtime(job$cog) > max(file.mtime(job$files))) {
      "kept"
    } else {
      opt <- c("-tr", sprintf("%.0f", res), sprintf("%.0f", res),
               "-te", sprintf("%.0f", c(grid$xmin, grid$ymin, grid$xmax, grid$ymax)),
               "-vrtnodata", sprintf("%.0f", nodata_out))
      if (file.exists(job$vrt)) file.remove(job$vrt)
      suppressWarnings(sf::gdal_utils("buildvrt", source = job$files, destination = job$vrt, options = opt))
      n_src <- sum(grepl("<SourceFilename", readLines(job$vrt), fixed = TRUE))
      if (n_src != length(job$files) * length(job$bands)) {
        stop("VRT with ", n_src, " sources for ", length(job$files), " tiles x ", length(job$bands), " bands")
      }
      set_vrt_band_names(job$vrt, job$bands)
      part <- sub("\\.tif$", "_part.tif", job$cog)
      if (file.exists(part)) file.remove(part)
      sf::gdal_utils("translate", source = job$vrt, destination = part, options = cog_opt,
                     config_options = c(GDAL_CACHEMAX = as.character(gdal_cache_mosaic_mb)))
      if (file.exists(job$cog)) file.remove(job$cog)
      if (!file.rename(part, job$cog)) stop("could not rename ", part)
      "done"
    }
  }, error = function(e) paste("error:", conditionMessage(e)))
  tibble::tibble(target_var = job$target, status = status, tiles = length(job$files),
                 cog_gb = if (file.exists(job$cog)) round(file.size(job$cog) / 1e9, 1) else NA_real_,
                 minutes = round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1))
}

tile_stats_types <- readr::cols(tile_id = "c", target_var = "c", status = "c", message = "c", time = "c",
                                .default = "d")

# rows of the tiles computed, one per tile and property, kept across runs
# (the summary covers every tile, not only those of the last run); a new row
# replaces the old one of the same tile and property
update_tile_stats <- function(new_rows) {
  new_done <- dplyr::filter(new_rows, status == "done")
  old <- NULL
  if (file.exists(file_tile_stats)) {
    old <- readr::read_csv2(file_tile_stats, col_types = tile_stats_types) %>%
      dplyr::anti_join(new_done, by = c("tile_id", "target_var"))
  }
  all_rows <- dplyr::bind_rows(old, new_done)
  if (nrow(all_rows) > 0) write_csv_project(all_rows %>% dplyr::arrange(target_var, tile_id), file_tile_stats)
}

# tiles ----------------------------------------------------------------------

g <- grid_template(res)
# stack and domain on the project grid (extent, rows, columns, resolution);
# stops otherwise
terra::compareGeom(terra::rast(files_layer[1]), g, crs = FALSE, res = TRUE)
terra::compareGeom(terra::rast(file_domain), g, crs = FALSE, res = TRUE)
tiles <- tidyr::expand_grid(
  tile_row = seq_len(ceiling(terra::nrow(g) / tile_size)),
  tile_col = seq_len(ceiling(terra::ncol(g) / tile_size))
) %>%
  dplyr::mutate(
    tile_id = sprintf("r%02d_c%03d", tile_row, tile_col),
    row0 = (tile_row - 1) * tile_size + 1,
    col0 = (tile_col - 1) * tile_size + 1,
    nrows = pmin(tile_size, terra::nrow(g) - row0 + 1),
    ncols = pmin(tile_size, terra::ncol(g) - col0 + 1)
  )

# maps -----------------------------------------------------------------------

log_run <- NULL
mosaics <- NULL
cl <- parallel::makeCluster(n_cores, type = "PSOCK")
tryCatch({
  parallel::clusterExport(cl, c(
    "grid", "res", "nodata_out", "gdal_opt", "terra_mem_gb", "gdal_cache_mb", "round_digits", "chunk_rows",
    "n_check", "stat_names", "dir_tiles", "secs_since", "read_window", "domain_cells", "count_domain",
    "file_tile", "write_tile", "aoa_tile", "gdal_cache_mosaic_mb", "overwrite_mosaic", "cog_opt",
    "set_vrt_band_names", "mosaic_one"
  ))
  invisible(parallel::clusterCall(cl, init_worker, file_pack, files_layer, layers_use, file_domain,
                                  file_aoa_functions))

  # cells of the final domain per tile: the index of 01_predict_tiles.R,
  # counted again only when missing or older than the domain
  if (file.exists(file_tile_index) && file.mtime(file_tile_index) > file.mtime(file_domain)) {
    tile_index <- readr::read_csv2(file_tile_index, show_col_types = FALSE)
  } else {
    message(format(Sys.time(), "%H:%M:%S"), " counting the domain cells of ", nrow(tiles), " tiles")
    n_dom <- parallel::parLapplyLB(cl, split(tiles, seq_len(nrow(tiles))), count_domain, chunk.size = 20)
    tile_index <- tiles %>%
      dplyr::mutate(n_domain = as.numeric(unlist(n_dom)))
    write_csv_project(tile_index, file_tile_index)
  }
  scope <- tile_index %>%
    dplyr::filter(n_domain > 0)
  message(nrow(scope), " of ", nrow(tile_index), " tiles with domain; ",
          format(sum(scope$n_domain), big.mark = ","), " cells")

  # a tile is done when its file exists and its row is in aoa_tiles.csv (a
  # tile written by a run stopped before the row was saved is made again)
  stats_old <- if (file.exists(file_tile_stats)) {
    readr::read_csv2(file_tile_stats, col_types = tile_stats_types)
  } else {
    tibble::tibble(tile_id = character(0), target_var = character(0))
  }
  done <- lapply(targets, function(target) {
    on_disk <- sub("\\.tif$", "", list.files(file.path(dir_tiles, target), pattern = "^r[0-9]+_c[0-9]+\\.tif$"))
    intersect(on_disk, stats_old$tile_id[stats_old$target_var == target])
  })
  names(done) <- targets
  jobs <- lapply(seq_len(nrow(scope)), function(k) {
    tg <- targets[!vapply(targets, function(target) scope$tile_id[k] %in% done[[target]], logical(1))]
    if (length(tg) == 0) return(NULL)
    c(as.list(scope[k, c("tile_id", "row0", "col0", "nrows", "ncols", "n_domain")]), list(targets = tg))
  })
  jobs <- jobs[!vapply(jobs, is.null, logical(1))]
  # the largest tiles first: the last ones of each batch are the quick ones
  n_job <- vapply(jobs, function(j) as.numeric(j$n_domain), numeric(1))
  jobs <- jobs[order(-n_job)]
  message(format(Sys.time(), "%H:%M:%S"), " ", length(jobs), " tiles to compute with ", n_cores, " processes")

  # batches of 8 tiles per process: the tile table saved after each one
  batches <- split(seq_along(jobs), ceiling(seq_along(jobs) / (n_cores * 8)))
  for (bi in seq_along(batches)) {
    out <- dplyr::bind_rows(parallel::parLapplyLB(cl, jobs[batches[[bi]]], aoa_tile, chunk.size = 1))
    log_run <- dplyr::bind_rows(log_run, out)
    update_tile_stats(out)
    message(format(Sys.time(), "%H:%M:%S"), " batch ", bi, "/", length(batches),
            "; errors so far: ", sum(log_run$status == "error"))
  }

  # mosaic -------------------------------------------------------------------

  jobs_m <- lapply(targets, function(target) {
    list(target = target, files = file_tile(target, scope$tile_id), bands = stat_names,
         vrt = sub("\\.tif$", ".vrt", file_map(target)), cog = file_map(target))
  })
  message(format(Sys.time(), "%H:%M:%S"), " mosaic of ", length(jobs_m), " properties, ", nrow(scope),
          " tiles each")
  mosaics <- dplyr::bind_rows(parallel::parLapplyLB(cl, jobs_m, mosaic_one, chunk.size = 1))
}, finally = {
  parallel::stopCluster(cl)
  unlink(file_pack)
})

# check ----------------------------------------------------------------------
# per property, over the tiles with domain: tiles written, cells of the
# domain and with data (equal: a cell of the final domain has every
# covariate); share of the cells inside the AOA, mean DI, mean LPD, share of
# cells with LPD 0; the checks of every tile: largest difference between the
# DI of the blocks and of CAST (expected below 1e-6) and the cells where the
# LPD of CAST was compared, with the mismatches (expected 0); hours of
# process. Expected share inside the AOA: about 0.92, 0.90 and 0.52. The
# mosaics with status done (or kept)

if (!is.null(log_run) && any(log_run$status == "error")) {
  message("tiles with error (run again to retry them):")
  print(log_run %>%
          dplyr::filter(status == "error") %>%
          dplyr::count(message = substr(message, 1, 150), sort = TRUE), n = 20, width = Inf)
}
stats_scope <- readr::read_csv2(file_tile_stats, col_types = tile_stats_types) %>%
  dplyr::filter(tile_id %in% scope$tile_id, target_var %in% targets)
written <- tibble::tibble(
  target_var = targets,
  tiles_written = vapply(targets, function(target) sum(file.exists(file_tile(target, scope$tile_id))), numeric(1))
)
summ <- stats_scope %>%
  dplyr::group_by(target_var) %>%
  dplyr::summarise(
    tiles = dplyr::n(),
    cells_domain = sum(n_domain),
    cells_data = sum(n_data),
    share_aoa = sum(n_aoa_in) / sum(n_data),
    mean_di = sum(sum_di) / sum(n_data),
    mean_lpd = sum(sum_lpd) / sum(n_data),
    share_lpd_zero = sum(n_lpd_zero) / sum(n_data),
    max_diff_di = max(max_diff_di, na.rm = TRUE),
    lpd_checked = sum(lpd_checked),
    lpd_mismatch = sum(lpd_mismatch, na.rm = TRUE),
    hours_process = round(sum(sec_aoa + sec_write) / 3600, 2),
    .groups = "drop"
  ) %>%
  dplyr::left_join(written, by = "target_var")
print(summ, n = Inf, width = Inf)
if (any(summ$tiles < nrow(scope))) message("aoa_summary.csv covers only part of the tiles: run again")
write_csv_project(summ, file.path(dir_maps, "aoa_summary.csv"))
if (!is.null(mosaics)) print(mosaics, width = Inf)
message("results: ", dir_aoa, " and ", dir_maps)
message("elapsed: ", format(Sys.time() - t1))
