rm(list = ls()); gc()

# prediction of the three QRF map models over the 250 m stack, in tiles
#
# Applies the final model of each property (03_modeling/02_fit_final_model.R)
# to every cell of the final domain and writes, per tile and property, six
# bands: the median, the standard deviation and the quantiles q05, q25, q75
# and q95 of the conditional distribution of the quantile regression forest
# (q25-q75 and q05-q95 are the 50 % and 90 % intervals checked by the
# spatial hold-out). The tiles of each property are then joined into one
# Cloud Optimized GeoTIFF on the whole grid.
#
# - the values stay on the modelling scale of each property (natural log of
#   the table unit: rooting depth in cm, D95 in m, root:shoot ratio as
#   BGB / AGB); the back-transformation is left to the maps, the figures and
#   the distribution copies (quantiles pass exactly through exp)
# - one pass per tile for the three properties: the window is read once,
#   with only the layers used by the three models; the stack is read as
#   one, catalog.csv plus catalog_added.csv (read_stack_catalog)
# - covariates rounded to 4 decimals, NaN and Inf as NA, as in the model
#   table: the forests learned their splits on the rounded values
# - valuesNodes padded with NA (pad_values_nodes, functions/model_common.R):
#   a tree reaching a terminal node without stored training values abstains
#   there
# - quantiles by the function of quantregForest 1.4-0 behind
#   predict(what = probs), the same as the hold-out; sd over the trees with
#   a value (matrixStats::rowSds)
# - cells outside the domain stay NoData; tiles without domain are skipped
# - mosaic: a VRT of the tiles on the whole grid, checked to hold every tile
#   in every band (gdalbuildvrt skips a file it cannot open with a warning
#   only), then its COG (DEFLATE, overviews by average, as the stack)
#
# usage: source("scripts/04_prediction/01_predict_tiles.R") from the project
#   root, with options(root_systems.cores = ...) set to fit the RAM
# cost: about 3.5 GB per process at the peak; with 24 processes (32 cores,
#   128 GB) about 15 h for two properties over the 2,818 tiles with domain
#   (2.08 billion cells), the COGs included (36 to 43 GB each)
# rerunnable: tiles already written are skipped; a COG is made again when a
#   tile is newer (or with overwrite_mosaic). After refitting a model,
#   delete the tiles folder and the COG of that property.
#
# inputs:  paths$outputs/spatial_models_final/qrf/<target_var>/model/
#            <target_var>_model_bundle.rds (03_modeling/02_fit_final_model.R)
#          paths$stack (catalog.csv, catalog_added.csv and the layers)
#          paths$grid/domain_final_250m.tif
# outputs: paths$outputs/predictions/tiles/<target_var>/<tile_id>.tif
#            (float32, NoData -9999, bands median, sd, q05, q25, q75, q95)
#          paths$outputs/predictions/tile_index_1024.csv (domain cells per
#            tile; also read by 02_aoa.R)
#          paths$outputs/predictions/<target_var>_qrf_8857_250m.vrt and .tif
# supports: Methods "Models and maps" (models applied to all cells of the
#   domain; median and the 5 %, 25 %, 75 % and 95 % quantiles of the
#   predicted distribution); Fig. 2 and Extended Data Figs. 5 and 6
#   (through 03_map_sample.R); forest root carbon (06_applications); Data
#   availability (median, sd and quantile bands of the deposited maps,
#   08_distribution)

library(dplyr)
library(tidyr)
library(readr)
library(tibble)
library(terra)
library(sf)
library(randomForest)
library(quantregForest)
library(matrixStats)
library(parallel)

source(file.path(getOption("root_systems.root", "."), "scripts/00_config.R"))
source(file.path(project_root, "scripts/functions/roots_model.R"))

options(scipen = 999)

# settings -------------------------------------------------------------------

targets <- final_targets$target_var
res <- 250
# 1024 x 1024 cells: two 512-cell blocks of the stack COGs per side
tile_size <- 1024
# cells per predict call: the per-tree values of 50,000 cells and 500 trees
# take about 200 MB
chunk_rows <- 50000
# per cell: the median and the quantiles of the conditional distribution and
# its standard deviation, in the band order of stat_names
probs <- c(median = 0.5, q05 = 0.05, q25 = 0.25, q75 = 0.75, q95 = 0.95)
stat_names <- c("median", "sd", "q05", "q25", "q75", "q95")
# rounding of the model table (prepare_target, functions/model_common.R)
round_digits <- 4
terra_mem_gb <- 2
gdal_cache_mb <- 512
# GDAL cache of each COG of the mosaic (the three at once, after the
# prediction)
gdal_cache_mosaic_mb <- 2048
overwrite_mosaic <- FALSE
# COG as in the stack: overviews by average
cog_opt <- c("-of", "COG", "-co", "COMPRESS=DEFLATE", "-co", "PREDICTOR=YES", "-co", "BIGTIFF=YES",
             "-co", "RESAMPLING=AVERAGE", "-co", "NUM_THREADS=4")

dir_models <- file.path(paths$outputs, "spatial_models_final", "qrf")
dir_pred <- file.path(paths$outputs, "predictions")
dir_tiles <- file.path(dir_pred, "tiles")
file_domain <- file.path(paths$grid, paste0("domain_final_", res_label(res), ".tif"))
file_tile_index <- file.path(dir_pred, paste0("tile_index_", tile_size, ".csv"))
file_bundle <- function(target) {
  file.path(dir_models, target, "model", paste0(target, "_model_bundle.rds"))
}
file_map <- function(target) file.path(dir_pred, paste0(target, "_qrf_8857_", res_label(res), ".tif"))

# the quantiles come from a function inside quantregForest 1.4-0, the
# version that fitted the models
if (utils::packageVersion("quantregForest") != "1.4.0") {
  stop("quantregForest 1.4.0 expected (the version of the fits), found ", utils::packageVersion("quantregForest"))
}
stop_if_missing(c(file_bundle(targets), file_domain))
for (target in targets) ensure_dir(file.path(dir_tiles, target))
t1 <- Sys.time()

# functions ------------------------------------------------------------------

# per-tree values of a QRF at the rows of x: the lookup of
# predict.quantregForest 1.4-0 itself (a padded node gives NA)
qrf_values <- function(model, x) {
  rf <- model
  class(rf) <- "randomForest"
  nodes <- attr(stats::predict(rf, newdata = x, nodes = TRUE), "nodes")
  vn <- model$valuesNodes
  v <- matrix(NA_real_, nrow = nrow(nodes), ncol = ncol(nodes))
  for (j in seq_len(ncol(nodes))) v[, j] <- vn[nodes[, j], j]
  v
}

# statistics of the conditional distribution: the quantiles by the function
# behind predict(what = probs), the sd over the trees with a value and the
# number of those trees
qrf_stats <- function(model, x, probs) {
  v <- qrf_values(model, x)
  q <- quantregForest:::rowQuantilesType7(v, unname(probs))
  colnames(q) <- names(probs)
  cbind(q, sd = matrixStats::rowSds(v, na.rm = TRUE), n_trees = rowSums(!is.na(v)))
}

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
# and renamed (a file under the final name is always complete)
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
# read once, each property predicted in chunks of cells and written; one log
# row per property (an error stays in its row, the other tiles go on)
predict_tile <- function(tile) {
  rd <- tryCatch({
    cells <- domain_cells(tile)
    v <- read_window(r_stack, tile)
    # the cleaning of the model table: 4 decimals, NaN and Inf as NA
    x <- round(v[cells, , drop = FALSE], round_digits)
    rm(v)
    x[!is.finite(x)] <- NA
    list(cells = cells, x = x)
  }, error = function(e) e)
  if (inherits(rd, "error")) {
    return(tibble::tibble(tile_id = tile$tile_id, target_var = tile$targets, status = "error",
                          message = paste("read:", conditionMessage(rd))))
  }
  rows <- lapply(tile$targets, function(target) {
    tryCatch({
      p <- pack[[target]]
      xm <- rd$x[, p$predictors, drop = FALSE]
      ok <- which(rowSums(is.na(xm)) == 0)
      st <- matrix(NA_real_, nrow = tile$nrows * tile$ncols, ncol = length(stat_names),
                   dimnames = list(NULL, stat_names))
      min_trees <- NA_real_
      for (s in split(seq_along(ok), ceiling(seq_along(ok) / chunk_rows))) {
        q <- qrf_stats(p$model, xm[ok[s], , drop = FALSE], probs)
        st[rd$cells[ok[s]], ] <- q[, stat_names]
        min_trees <- min(min_trees, q[, "n_trees"], na.rm = TRUE)
      }
      write_tile(st, tile, file_tile(target, tile$tile_id))
      tibble::tibble(
        tile_id = tile$tile_id,
        target_var = target,
        status = "done",
        message = NA_character_,
        n_domain = length(rd$cells),
        n_pred = length(ok),
        n_na_cov = length(rd$cells) - length(ok),
        n_na_median = sum(is.na(st[rd$cells, "median"])),
        n_na_sd = sum(is.na(st[rd$cells, "sd"])),
        min_trees = min_trees
      )
    }, error = function(e) {
      tibble::tibble(tile_id = tile$tile_id, target_var = target, status = "error",
                     message = conditionMessage(e))
    })
  })
  dplyr::bind_rows(rows)
}

# packages, the stack, the domain and the models in each process
init_worker <- function(file_pack, files_layer, layers, file_domain) {
  suppressPackageStartupMessages({
    library(dplyr)
    library(terra)
    library(randomForest)
    library(quantregForest)
    library(matrixStats)
  })
  options(scipen = 999)
  terra::terraOptions(memmax = terra_mem_gb, progress = 0)
  terra::setGDALconfig("GDAL_CACHEMAX", as.character(gdal_cache_mb))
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

# models ---------------------------------------------------------------------

# the stack as one (catalog.csv plus catalog_added.csv): layers and files
catalog <- read_stack_catalog(res)
pack <- list()
for (target in targets) {
  b <- readRDS(file_bundle(target))
  fm <- b$model_fit$finalModel
  vars <- rownames(fm$importance)
  if (!inherits(fm, "quantregForest")) stop(target, ": the final model is not a quantregForest")
  if (!setequal(vars, b$predictors)) stop(target, ": predictors of the forest differ from the bundle")
  miss <- setdiff(vars, catalog$layer)
  if (length(miss) > 0) stop(target, ": predictors not in the stack: ", paste(miss, collapse = ", "))
  pack[[target]] <- list(model = pad_values_nodes(fm), predictors = vars)
  message(target, ": ", length(vars), " predictors, ", fm$ntree, " trees, mtry ", fm$mtry)
  rm(b, fm)
}
gc()

# only the layers used by the three models are read
layers_use <- catalog$layer[catalog$layer %in% unique(unlist(lapply(pack, `[[`, "predictors")))]
files_layer <- catalog$file[match(layers_use, catalog$layer)]
stop_if_missing(files_layer)
message(length(layers_use), " of the ", nrow(catalog), " layers of the stack used by the models")

# the models go to the processes through a file, read once by each
file_pack <- tempfile("qrf_pack_", fileext = ".rds")
saveRDS(pack, file_pack)
rm(pack)
gc()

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

# prediction -----------------------------------------------------------------

log_run <- NULL
mosaics <- NULL
cl <- parallel::makeCluster(n_cores, type = "PSOCK")
tryCatch({
  parallel::clusterExport(cl, c(
    "grid", "res", "nodata_out", "gdal_opt", "terra_mem_gb", "gdal_cache_mb", "round_digits", "chunk_rows",
    "probs", "stat_names", "dir_tiles", "qrf_values", "qrf_stats", "read_window", "domain_cells",
    "count_domain", "file_tile", "write_tile", "predict_tile", "gdal_cache_mosaic_mb", "overwrite_mosaic",
    "cog_opt", "set_vrt_band_names", "mosaic_one"
  ))
  invisible(parallel::clusterCall(cl, init_worker, file_pack, files_layer, layers_use, file_domain))

  # cells of the final domain per tile, counted once (again only when the
  # domain is newer than the index); the tiles of open sea are skipped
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
          format(sum(scope$n_domain), big.mark = ","), " cells (",
          format(round(sum(scope$n_domain) * (res / 1000)^2), big.mark = ","), " km2)")

  # jobs: each tile with the properties whose file is still missing, the
  # largest tiles first (the last ones of each batch are the quick ones)
  done <- lapply(targets, function(target) {
    sub("\\.tif$", "", list.files(file.path(dir_tiles, target), pattern = "^r[0-9]+_c[0-9]+\\.tif$"))
  })
  names(done) <- targets
  jobs <- lapply(seq_len(nrow(scope)), function(k) {
    tg <- targets[!vapply(targets, function(target) scope$tile_id[k] %in% done[[target]], logical(1))]
    if (length(tg) == 0) return(NULL)
    c(as.list(scope[k, c("tile_id", "row0", "col0", "nrows", "ncols", "n_domain")]), list(targets = tg))
  })
  jobs <- jobs[!vapply(jobs, is.null, logical(1))]
  n_job <- vapply(jobs, function(j) as.numeric(j$n_domain), numeric(1))
  jobs <- jobs[order(-n_job)]
  message(format(Sys.time(), "%H:%M:%S"), " ", length(jobs), " tiles to predict with ", n_cores, " processes")

  # batches of 8 tiles per process, with a progress line after each one
  batches <- split(seq_along(jobs), ceiling(seq_along(jobs) / (n_cores * 8)))
  for (bi in seq_along(batches)) {
    out <- dplyr::bind_rows(parallel::parLapplyLB(cl, jobs[batches[[bi]]], predict_tile, chunk.size = 1))
    log_run <- dplyr::bind_rows(log_run, out)
    message(format(Sys.time(), "%H:%M:%S"), " batch ", bi, "/", length(batches),
            "; errors so far: ", sum(log_run$status == "error"))
  }

  # mosaic -------------------------------------------------------------------

  # a property goes to the mosaic when every tile with domain is written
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
# every tile with domain must have a file per property (expected: missing 0);
# in the tiles of this run, cells of the domain and cells predicted are equal
# (a cell of the final domain has every covariate), cells without a median
# (no tree with a value) and without a sd (one tree only) are 0; the mosaics
# with status done (or kept) and six bands

print(tibble::tibble(
  target_var = targets,
  tiles_scope = nrow(scope),
  tiles_written = vapply(targets, function(target) sum(file.exists(file_tile(target, scope$tile_id))), numeric(1))
) %>%
  dplyr::mutate(missing = tiles_scope - tiles_written))
if (!is.null(log_run) && any(log_run$status == "done")) {
  print(log_run %>%
          dplyr::filter(status == "done") %>%
          dplyr::group_by(target_var) %>%
          dplyr::summarise(tiles = dplyr::n(), cells_domain = sum(n_domain), cells_pred = sum(n_pred),
                           na_cov = sum(n_na_cov), na_median = sum(n_na_median), na_sd = sum(n_na_sd),
                           min_trees = min(min_trees, na.rm = TRUE), .groups = "drop"),
        n = Inf, width = Inf)
}
if (!is.null(log_run) && any(log_run$status == "error")) {
  message("tiles with error (run again to retry them):")
  print(log_run %>%
          dplyr::filter(status == "error") %>%
          dplyr::count(message = substr(message, 1, 150), sort = TRUE), n = 20, width = Inf)
}
if (!is.null(mosaics)) print(mosaics, width = Inf)
message("results: ", dir_pred)
message("elapsed: ", format(Sys.time() - t1))
