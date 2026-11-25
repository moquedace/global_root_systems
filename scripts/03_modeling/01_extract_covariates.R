rm(list = ls()); gc()

# covariate values at the locations of the two response tables
#
# Each location takes the values of the 250 m cell of the project grid that
# contains its coordinates, without interpolation, from the same stack the
# maps are predicted on: every covariate of read_stack_catalog() (the 146
# layers of catalog.csv and the 3 of catalog_added.csv: water table depth,
# depth to bedrock, permafrost). A location whose cell is not in the final
# domain takes the nearest cell of the final domain within 1 km (distance
# from the point to the cell centre in shift_m); beyond that, or south of
# 60 S, it gets no values and stays out of the models (the layers that each
# model leaves out are dropped later, in functions/roots_model.R).
# location_status:
#   in_domain        the cell of the point is in the final domain
#   moved            nearest cell of the final domain within 1 km
#   out_no_cell_1km  no cell of the final domain within 1 km
#   out_south_60s    south of 60 S, outside the grid
#   out_of_grid      outside the grid for another reason
# Unique coordinates are processed once; only the locations with a cell are
# written.
#
# usage: source() it, after 03_depth_d95_table.R and 04_root_shoot_ratio.R
#   (scripts/02_responses)
# cost: minutes, one layer per process (n_cores)
#
# inputs: paths$derived/responses_chapter.csv and responses_candidates.csv
#   (sample_id, latitude, longitude); paths$stack (one GeoTIFF per layer,
#   catalog.csv and catalog_added.csv, from scripts/01_covariates);
#   paths$grid/domain_final_250m.tif and domain_land_250m.tif (1 = in the
#   final domain / land)
# outputs (paths$derived/): covariates_chapter_250m.csv and
#   covariates_candidates_250m.csv, one row per location with a cell:
#   sample_id, longitude, latitude, x_8857, y_8857, location_status,
#   cell_250m (cell used), shift_m, then the layers in catalog order
# supports: Methods "Covariates" (values of the 250 m cell, nearest domain
#   cell within 1 km) and "Field measurements" (sites on a land cell of the
#   250 m grid: 1,843 of 1,852 for rooting depth, 202 for D95, 701 of 705
#   for the ratio)

library(dplyr)
library(tibble)
library(readr)
library(terra)
library(sf)

source(file.path(getOption("root_systems.root", "."), "scripts/00_config.R"))

# settings ---------------------------------------------------------------------

options(scipen = 999)

res <- 250
max_shift_m <- 1000           # largest distance from the point to the centre of the cell used
gdal_cache_mb <- 512          # per process
terra_mem_gb <- 2             # per process
tables <- tibble::tribble(
  ~table, ~file_resp, ~file_out,
  "chapter", "responses_chapter.csv", "covariates_chapter_250m.csv",
  "candidates", "responses_candidates.csv", "covariates_candidates_250m.csv"
) %>%
  dplyr::mutate(file_resp = file.path(paths$derived, file_resp), file_out = file.path(paths$derived, file_out))
file_dom_final <- file.path(paths$grid, paste0("domain_final_", res_label(res), ".tif"))
file_dom_land <- file.path(paths$grid, paste0("domain_land_", res_label(res), ".tif"))

stop_if_missing(c(tables$file_resp, file_dom_final, file_dom_land))
catalog <- read_stack_catalog(res)
layers <- catalog$layer
files_layer <- stats::setNames(catalog$file, layers)
stop_if_missing(files_layer)
message("stack ", res_label(res), ": ", length(layers), " covariates (", sum(!catalog$added),
        " of catalog.csv, ", sum(catalog$added), " added)")

t1 <- Sys.time()
cols_id <- c("sample_id", "longitude", "latitude", "x_8857", "y_8857", "location_status", "cell_used", "shift_m")

# locations --------------------------------------------------------------------

locs <- dplyr::bind_rows(lapply(seq_len(nrow(tables)), function(i) {
  readr::read_csv2(tables$file_resp[i], show_col_types = FALSE, guess_max = 100000) %>%
    dplyr::transmute(table = tables$table[i], sample_id = as.character(sample_id), longitude, latitude)
}))
if (anyNA(locs$longitude) || anyNA(locs$latitude)) stop("locations without a coordinate")

# cell and status of each unique coordinate ------------------------------------

coords <- locs %>% dplyr::distinct(longitude, latitude)
r_fin <- terra::rast(file_dom_final)
r_land <- terra::rast(file_dom_land)
# value of a raster at cell numbers (NA cells give NA)
val_cell <- function(r, cells) {
  out <- rep(NA_real_, length(cells))
  ok <- !is.na(cells)
  if (any(ok)) out[ok] <- terra::extract(r, cells[ok])[[1]]
  out
}
# nearest cell of the final domain within max_shift_m of a point: a window
# of +-k cells around the cell of the point, distance to the cell centres
k <- ceiling(max_shift_m / res) + 1
nearest_final <- function(cell, x, y) {
  rc <- terra::rowColFromCell(r_fin, cell)
  g <- expand.grid(dr = -k:k, dc = -k:k)
  cells <- terra::cellFromRowCol(r_fin, rc[1, 1] + g$dr, rc[1, 2] + g$dc)
  cells <- cells[!is.na(cells)]
  v <- terra::extract(r_fin, cells)[[1]]
  cand <- cells[!is.na(v) & v == 1]
  if (length(cand) == 0) return(c(NA_real_, NA_real_))
  cxy <- terra::xyFromCell(r_fin, cand)
  d <- sqrt((cxy[, 1] - x)^2 + (cxy[, 2] - y)^2)
  j <- which.min(d)
  if (d[j] > max_shift_m) return(c(NA_real_, NA_real_))
  c(cand[j], d[j])
}

xy <- sf::sf_project("EPSG:4326", grid$crs, as.matrix(coords[, c("longitude", "latitude")]))
coords <- coords %>%
  dplyr::mutate(x_8857 = xy[, 1], y_8857 = xy[, 2],
                cell_point = terra::cellFromXY(r_fin, xy),
                final_point = val_cell(r_fin, cell_point),
                land_point = val_cell(r_land, cell_point))
in_dom <- !is.na(coords$final_point) & coords$final_point == 1
coords$cell_used <- ifelse(in_dom, coords$cell_point, NA_real_)
coords$shift_m <- ifelse(in_dom, 0, NA_real_)
for (i in which(!in_dom & !is.na(coords$cell_point))) {
  nf <- nearest_final(coords$cell_point[i], coords$x_8857[i], coords$y_8857[i])
  coords$cell_used[i] <- nf[1]
  coords$shift_m[i] <- round(nf[2], 1)
}
coords <- coords %>%
  dplyr::mutate(location_status = dplyr::case_when(
    is.na(cell_point) & latitude < grid$lat_min ~ "out_south_60s",
    is.na(cell_point) ~ "out_of_grid",
    in_dom ~ "in_domain",
    !is.na(cell_used) ~ "moved",
    TRUE ~ "out_no_cell_1km"))

# layers at the cells used -----------------------------------------------------

# one layer per job; each process reads only the blocks of the cells used
cells_used <- sort(unique(coords$cell_used[!is.na(coords$cell_used)]))
message(format(Sys.time(), "%H:%M:%S"), " ", length(cells_used), " cells x ", length(layers), " layers, ",
        min(n_cores, length(layers)), " processes")
extract_layer <- function(ly) {
  terra::terraOptions(memmax = terra_mem_gb)
  terra::setGDALconfig("GDAL_CACHEMAX", as.character(gdal_cache_mb))
  terra::extract(terra::rast(files_layer[[ly]]), cells_used)[[1]]
}
cl <- parallel::makeCluster(min(n_cores, length(layers)), type = "PSOCK")
vals <- tryCatch({
  parallel::clusterExport(cl, c("cells_used", "files_layer", "terra_mem_gb", "gdal_cache_mb"))
  parallel::parLapplyLB(cl, layers, extract_layer, chunk.size = 1)
}, finally = parallel::stopCluster(cl))
vals_tbl <- tibble::as_tibble(stats::setNames(vals, layers)) %>%
  dplyr::mutate(cell_used = cells_used, .before = 1)

# tables -----------------------------------------------------------------------

for (i in seq_len(nrow(tables))) {
  out <- locs %>%
    dplyr::filter(table == tables$table[i]) %>%
    dplyr::select(-table) %>%
    dplyr::left_join(coords, by = c("longitude", "latitude")) %>%
    dplyr::select(dplyr::all_of(cols_id)) %>%
    dplyr::filter(!is.na(cell_used)) %>%
    dplyr::left_join(vals_tbl, by = "cell_used") %>%
    dplyr::rename(cell_250m = cell_used)
  readr::write_excel_csv2(out, tables$file_out[i], na = "")

  # check: every location with a cell has every layer (a cell of the final
  # domain has a value in every layer of the stack)
  # expected (article): chapter 1,843 of the 1,852 rooting-depth locations
  # and the 202 D95 locations with a cell; candidates 701 of 705
  st <- locs %>%
    dplyr::filter(table == tables$table[i]) %>%
    dplyr::left_join(coords %>% dplyr::select(longitude, latitude, location_status), by = c("longitude", "latitude"))
  message(tables$table[i], ": ", nrow(st), " locations, ", nrow(out), " with a cell")
  print(as.data.frame(dplyr::count(st, location_status)))
  na_by_layer <- vapply(layers, function(ly) sum(is.na(out[[ly]])), numeric(1))
  message("  layers with NA among the locations with a cell: ", sum(na_by_layer > 0),
          if (any(na_by_layer > 0)) paste0(" (", paste(names(na_by_layer)[na_by_layer > 0], collapse = ", "), ")") else "")
  moved <- out$shift_m[out$location_status == "moved"]
  if (length(moved) > 0) {
    message("  moved locations: ", length(moved), ", distance to the centre of the cell used ",
            paste(round(range(moved), 1), collapse = " to "), " m")
  }
  message("  table: ", tables$file_out[i])
}
message("elapsed: ", format(Sys.time() - t1))
