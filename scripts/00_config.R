# project configuration ------------------------------------------------------
#
# Sourced by every script, after its packages:
#   source(file.path(getOption("root_systems.root", "."), "scripts/00_config.R"))
# It holds the project root, the folders, the project grid, the three
# responses and the modeling protocol, so that no script carries a
# machine-specific path.
#
# Set the project root before sourcing when not running from it:
#   options(root_systems.root = "path/to/global_root_systems")
# and the number of cores of the parallel steps:
#   options(root_systems.cores = 8)
#
# Needs terra (grid_template), readr, dplyr and tibble installed. This file
# never clears the workspace: it is sourced by other scripts.

# root and folders -----------------------------------------------------------

project_root <- normalizePath(getOption("root_systems.root", getwd()), winslash = "/", mustWork = TRUE)
n_cores <- getOption("root_systems.cores", max(1L, parallel::detectCores() - 1L))

# every location of the workflow is one of these roots plus the subfolder
# and file names of the scripts
paths <- list(
  raw = file.path(project_root, "data", "raw"),                # covariate sources (downloads, manual files)
  gee = file.path(project_root, "data", "gee"),                # exports of scripts/01_covariates/gee
  grid = file.path(project_root, "data", "grid"),              # valid area, domains; vector/: countries
  stack = file.path(project_root, "data", "stack_250m"),       # 146 + 3 covariates, catalog.csv, catalog_added.csv
  roots_raw = file.path(project_root, "data", "roots_raw"),    # field compilations, global products, carbon sources
  derived = file.path(project_root, "derived"),                # responses_*.csv, covariates_*_250m.csv, ...
  outputs = file.path(project_root, "outputs"),                # models, predictions, aoa_maps, ...
  tables = file.path(project_root, "outputs", "tables"),
  figures = file.path(project_root, "outputs", "figures"),
  distribution = file.path(project_root, "outputs", "distribution")
)

# vector layers: the WWF terrestrial ecoregions (Olson et al. 2001; biomes
# of sites, maps and tables), placed by hand in
# paths$raw/wwf_terrestrial_ecoregions, and the Natural Earth countries
# without Antarctica (fields continent, name and name_long; land of the
# maps, continents of the carbon strata, countries), written to
# paths$grid/vector by scripts/01_covariates/02_grid_domain.R from the
# Natural Earth download
file_wwf <- file.path(paths$raw, "wwf_terrestrial_ecoregions", "wwf_terr_ecos.shp")
file_countries <- file.path(paths$grid, "vector", "global_4326.gpkg")

# project grid ---------------------------------------------------------------
#
# Equal Earth (EPSG:8857), extent in multiples of 5000 m so that 250 m, 1 km
# and 5 km nest exactly; north of 60 S (no Antarctica). At 250 m the grid
# has 137,960 x 61,000 cells; at 5 km 6,898 x 3,050.

grid <- list(
  crs = "EPSG:8857",
  xmin = -17245000, xmax = 17245000,
  ymin = -6925000, ymax = 8325000,
  res = 250,
  lat_min = -60
)
# the same values under the names the scripts use
grid_crs <- grid$crs
grid_xmin <- grid$xmin
grid_xmax <- grid$xmax
grid_ymin <- grid$ymin
grid_ymax <- grid$ymax
grid_res_all <- c(250, 1000, 5000)
lat_min <- grid$lat_min

# MODIS sinusoidal as written by Earth Engine (coordinates on the MODIS
# sphere, although the header carries the WGS 84 ellipsoid)
crs_modis_sinu <- "+proj=sinu +lon_0=0 +x_0=0 +y_0=0 +R=6371007.181 +units=m +no_defs"

# rasters: float32, NoData -9999, compressed tiled GeoTIFF
nodata_out <- -9999
gdal_opt <- c("COMPRESS=DEFLATE", "PREDICTOR=3", "TILED=YES", "BIGTIFF=YES")

# responses ------------------------------------------------------------------
#
# The three maps, each on the natural log of its table unit (rooting depth in
# cm, D95 in m, root:shoot ratio as BGB / AGB):
#   rooting_depth      maximum rooting depth, chapter table (responses_chapter.csv)
#   d95_extrapolated   depth above which 95 % of the roots lie, main version
#                      (dug >= 100 cm or complete profile), chapter table
#   root_shoot_ratio   stand BGB / AGB, candidate table (responses_candidates.csv)
# Covariates: the whole stack (catalog.csv plus catalog_added.csv) without
# the two layers made from root data (147 layers); the ratio also without
# aboveground biomass and canopy height (145), because root biomass is later
# computed as AGB x ratio.

root_data_layers <- c("root_npp_0_30cm", "biomass_bgb_carbon_2010")
final_targets <- tibble::tribble(
  ~target_var, ~table, ~drop_extra,
  "rooting_depth", "chapter", "",
  "d95_extrapolated", "chapter", "",
  "root_shoot_ratio", "candidates", "biomass_agb_carbon_2010;canopy_height"
)
# the target variables, in the order of the panels (a character vector)
responses <- final_targets$target_var

# modeling protocol ----------------------------------------------------------
#
# Same protocol for the final (map) model and the spatial hold-out, the
# protocol of the soil fungi maps (functions/model_common.R). Categorical
# sources enter as class fractions; their families are kept out of the
# near-zero-variance and correlation filters and left to the RFE.

protocol <- list(
  seed = 666L,
  id_col = "sample_id",
  block_col = "spatial_block",
  block_size_deg = 2,           # spatial blocks of 2 x 2 degrees
  decluster_cell_deg = 0.5,     # declustering weight = 1 / sites of the response in the cell
  cor_cutoff = 0.90,            # Spearman correlation filter
  protected_patterns = c("^glcluc_", "^wetland_", "^glim_lithology_class_",
                         "^jung_habitat_class_", "^hwsd_wrb_class_"),
  metric = "mae",               # selection and tuning metric (minimized)
  cv_folds = 20L,               # spatial block cross-validation of RFE and mtry
  ntree = 500L,
  holdout_runs = 100L,          # spatial hold-out repetitions per response
  holdout_train = 0.75,         # share of blocks drawn for training
  quantiles = c(0.05, 0.25, 0.50, 0.75, 0.95)
)

# helpers --------------------------------------------------------------------

ensure_dir <- function(path) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  invisible(path)
}

stop_if_missing <- function(path) {
  if (!all(file.exists(path))) {
    stop("missing: ", paste(path[!file.exists(path)], collapse = ", "))
  }
  invisible(path)
}

# empty raster of the project grid at a resolution in metres (250, 1000, 5000)
grid_template <- function(res = grid$res) {
  if (!res %in% grid_res_all) {
    stop("resolution must be one of: ", paste(grid_res_all, collapse = ", "))
  }
  terra::rast(xmin = grid$xmin, xmax = grid$xmax, ymin = grid$ymin, ymax = grid$ymax,
              resolution = res, crs = grid$crs)
}

# label used in file names: 250m, 1km, 5km
res_label <- function(res) {
  if (res >= 1000) paste0(res / 1000, "km") else paste0(res, "m")
}

# folder of the covariate stack of one grid: data/stack_250m (paths$stack)
# and data/stack_5km (used by scripts/01_covariates/06_added_layers.R)
stack_dir <- function(res = grid$res) {
  file.path(project_root, "data", paste0("stack_", res_label(res)))
}

# frees the temporary files of terra
clean_terra_tmp <- function() {
  gc()
  terra::tmpFiles(current = TRUE, orphan = FALSE, old = FALSE, remove = TRUE)
  invisible(NULL)
}

# catalog of the covariate stack of one grid, as one table: the 146 layers
# of catalog.csv (scripts/01_covariates/05_gaps_and_stack.R) and the layers
# added to the same folder afterwards (catalog_added.csv,
# scripts/01_covariates/06_added_layers.R). One row per covariate, those of
# catalog.csv first, with role, added (FALSE/TRUE) and file (full path of the
# COG). The fill layers of catalog_added.csv (auxiliary/, not covariates)
# come only with with_fill = TRUE; with_added = FALSE gives catalog.csv
# alone
read_stack_catalog <- function(res = 250, with_added = TRUE, with_fill = FALSE) {
  d <- stack_dir(res)
  rd <- function(f) {
    readr::read_csv2(f, col_types = readr::cols(.default = "c"), show_col_types = FALSE)
  }
  out <- rd(stop_if_missing(file.path(d, "catalog.csv")))
  out$role <- "covariate"
  out$file <- paste0(out$layer, ".tif")
  out$added <- "FALSE"
  f_add <- file.path(d, "catalog_added.csv")
  if (with_added && file.exists(f_add)) {
    add <- rd(f_add)
    add$added <- "TRUE"
    out <- dplyr::bind_rows(out, add)
  }
  if (!with_fill) out <- out[out$role == "covariate", ]
  if (anyDuplicated(out$layer)) {
    stop("layers in both catalogs of ", d, ": ", paste(unique(out$layer[duplicated(out$layer)]), collapse = ", "))
  }
  out <- readr::type_convert(out, col_types = readr::cols(),
                             locale = readr::locale(decimal_mark = ",", grouping_mark = "."))
  out$file <- file.path(d, out$file)
  out
}

# CSV of the project: semicolon separator, decimal comma, UTF-8 with BOM; na
# is the text of a missing value ("" where empty means "not selected")
write_csv_project <- function(x, file, na = "NA") {
  ensure_dir(dirname(file))
  readr::write_excel_csv2(x, file, na = na)
  invisible(file)
}
