rm(list = ls()); gc()

# interval of the forest root carbon total of this study, for the globe,
# each biome and inside and outside the area of applicability: correlogram
# of the map errors, sums over the 250 m grid, and the variance of the total
#
# Summing the bounds of the cells assumes errors fully correlated over the
# globe, and cells taken as independent would give an interval near zero.
# The variance of a spatial total of a machine-learning map is the double sum
# of the covariances of the cell errors, with the correlation estimated from
# the cross-validation residuals divided by the predicted standard deviation
# (Wadoux and Heuvelink 2023, Methods Ecol Evol 14: 1320-1332).
#
# Part 1, correlogram of the errors of the root:shoot map:
# - errors of the test points of the 100 spatial hold-out runs (places the
#   model did not see, as most of the map), standardized on the log scale,
#   z = (obs - pred) / s, with s = (q95 - q05) / (2 x 1.645) (the hold-out
#   keeps the quantiles, not the sd)
# - pairs of test points of the same run (one model per run), great-circle
#   distance, pooled over the runs; semivariance of z by distance class and
#   the covariance C(h) = var(z) - gamma(h)
# - nested model C(h) = c1 exp(-h / a1) + c2 exp(-h / a2) for h > 0, nugget
#   = var(z) - c1 - c2 (the part that averages out in a total), fitted to
#   the covariance of the classes with the negative values set to 0 (errors
#   of opposite sign in distant continents would cancel in a global total;
#   ignoring them widens the interval), least squares with equal weight per
#   class (main; every class has at least 1,310 pairs, and equal weights let
#   the short and the long scale both count), several starts, c1 + c2 <=
#   var(z), a1 < a2
# - sensitivity: the same fit weighted by the square root of the pairs and
#   by the pairs, and on the classes with the declustering weights of the
#   two points of each pair ("declustered": clustered regions dominate the
#   short distances; it loses the continental component, Supplementary
#   Note 4)
#
# Part 2, sums over the 250 m grid. The error of the total is
# sum_i A_i (R_i - mu_i), with A_i the AGB of the cell (Mg C), mu_i its
# expected ratio and R_i the true one. On the log scale the error of a cell
# is s_i z_i, so for lognormal errors
#   Cov(A_i R_i, A_j R_j) = A_i mu_i A_j mu_j (exp(s_i s_j C(h_ij)) - 1)
#     = sum over k >= 1 of (1 / k!) (A_i mu_i s_i^k) (A_j mu_j s_j^k) C(h_ij)^k
# so the sums of A mu s^k over the cells of an area (k = 0 to 12) are all the
# variance needs from the grid. Forest, AGB and mu as in 04_carbon_sums.R
# (ESA tree classes, Spawn AGB, mu = exp(median + sd^2 / 2)), s as in part
# 1; keys: pixel of the print grid (2,595 x 1,147) x WWF biome x AOA of the
# ratio. k_max = 12 leaves less than 1e-4 of the series (s ~1.5 at most,
# C(0+) ~1.2).
#
# Part 3, the variance and the interval:
# - areas: the print pixels grouped in cells of 0.5 degree, the centre of a
#   cell at the centroid of its w1 on the sphere; great-circle distances
#   between the centres. Inside a cell, C(h)^k is averaged over random pairs
#   of points of a 0.5-degree cell at its latitude (Monte Carlo, 4,000
#   pairs); the nugget enters only the pairs of a 250 m cell with itself,
#   negligible, so it drops out of the total
#   Var(T) = sum over k of (1 / k!) sum_c sum_d W_k,c W_k,d C(h_cd)^k
# - error growing with the distance to the data: each 0.5-degree cell takes
#   the distance from its centre to the nearest ratio site and the factor of
#   its distance class (variance of the standardized test error in the class
#   over that of all test points, var_z_factor of
#   scripts/03_modeling/06_error_with_distance.R; a class without test
#   points from >= 10 blocks takes the factor of the class below it; cells
#   beyond the last class take its factor); its error sd is scaled by the
#   square root of the factor, so W_k is multiplied by factor^(k/2)
# - the total and its variance taken as a lognormal, 5 and 95 % quantiles;
#   the normal ones beside them; the share of the short and long components
#   from the first term of the series (main fit)
# - both error models written: constant (n8_bgb_interval.csv) and growing
#   with distance (n8_bgb_interval_distance.csv, the interval of figure 5a
#   and of the text), each for the four fits of part 1
#
# usage: source() it, after 04_carbon_sums.R (its checks and the N8 layers
#   of 02_carbon_layers.R), the spatial hold-out of the ratio and
#   scripts/03_modeling/06_error_with_distance.R. A block of part 2 already
#   made is kept unless overwrite is TRUE
# cost: part 1 about a minute; part 2 one pass over the grid in 960 blocks
#   (n_workers processes); part 3 a few minutes with 28 processes
#
# inputs:
#   paths$outputs/performance_models_final/qrf/root_shoot_ratio/performance/
#     pred_obs/pred_obs_full.csv
#   paths$tables/holdout_location_biomes.csv, error_by_distance.csv,
#     n8_bgb_global.csv and n8_bgb_by_biome.csv (04_carbon_sums.R, checks)
#   paths$outputs/n8_layers/esa_lc_2010_250m.tif;
#     paths$stack/biomass_agb_carbon_2010.tif; file_cog("root_shoot_ratio");
#     file_aoa("root_shoot_ratio"); paths$figures/data/biome_250m.tif
# outputs:
#   paths$tables/n8_residual_correlogram.csv     distance class, pairs, mean
#     distance, semivariance plain and declustered, covariance, correlation,
#     fitted covariance of the main version
#   paths$tables/n8_residual_variogram_fit.csv   version, c1, a1, c2, a2
#     (km), nugget, variance of z, shares, convergence
#   paths$figures/data/n8_interval_sums.parquet  pid, row, col, biome_code,
#     aoa, x, y (centre of the pixel, EPSG:8857), n, agb, w0 ... w12 (Mg C)
#   paths$tables/n8_bgb_interval.csv             constant error: area,
#     version, cells, total, sd, relative sd, 5 and 95 % (lognormal and
#     normal), Pg C, convergence of the series, short share
#   paths$tables/n8_bgb_interval_distance.csv    the same, error growing
#     with distance (with error_model)
#   paths$tables/n8_bgb_by_distance_class.csv    expected BGB by distance
#     class and the factors
#   and the blocks of part 2 in paths$outputs/n8_layers/blocks_interval_sums/
# supports: Methods "Forest root carbon" (correlogram, two exponentials,
#   declustered version, distance factor, 0.5-degree squares, lognormal
#   total); Results (53.6 to 88.1 Pg C); Fig. 5a (whisker of this study);
#   Supplementary Note 4 (negative covariances set to zero; declustered
#   version 64.9 to 74.3 Pg C; boreal forests)

library(dplyr)
library(tidyr)
library(readr)
library(tibble)
library(terra)
library(arrow)

source(file.path(getOption("root_systems.root", "."), "scripts/00_config.R"))
source(file.path(project_root, "scripts/functions/roots_figure.R"))
source(file.path(project_root, "scripts/functions/carbon.R"))

options(scipen = 999)

# settings ---------------------------------------------------------------------

target <- "root_shoot_ratio"
overwrite <- FALSE
n_workers <- min(n_cores, 28)
z95 <- stats::qnorm(0.95)
earth_km <- 6371.0088
# part 1: distance classes (km), fine near the origin, where the model has
# to find the nugget and the first rise; starts of the fit (km)
breaks_km <- c(0, 10, 25, 50, 100, 200, 300, 500, 750, 1000, 1500, 2000, 3000, 5000, 20100)
start_a1 <- c(10, 30, 60)
start_a2 <- c(500, 1500, 3000)
# part 2
block_rows <- 512
block_cols <- 17408
gdal_cache_mb <- 256
cell_ha <- 6.25
k_max <- 12
print_grid <- c(2595, 1147)
# part 3
dist_breaks <- c(0, 50, 100, 200, 400, 800, 1600, Inf)
dist_labels <- c("< 50", "50-100", "100-200", "200-400", "400-800", "800-1600", ">= 1600")
cell_deg <- 0.5
chunk <- 200
n_mc <- 4000
seed <- 20261118

f_po <- file.path(paths$outputs, "performance_models_final", "qrf", target, "performance", "pred_obs",
                  "pred_obs_full.csv")
f_loc <- file.path(paths$tables, "holdout_location_biomes.csv")
f_err <- file.path(paths$tables, "error_by_distance.csv")
f_glob <- file.path(paths$tables, "n8_bgb_global.csv")
f_biome <- file.path(paths$tables, "n8_bgb_by_biome.csv")
f_fit <- file.path(paths$tables, "n8_residual_variogram_fit.csv")
dir_n8 <- file.path(paths$outputs, "n8_layers")
dir_blocks <- file.path(dir_n8, "blocks_interval_sums")
dir_data <- file.path(paths$figures, "data")
f_in <- c(esa = file.path(dir_n8, "esa_lc_2010_250m.tif"),
          spawn_agb = file.path(paths$stack, "biomass_agb_carbon_2010.tif"),
          aoa_rs = file_aoa(target),
          rs = file_cog(target),
          biome = file.path(dir_data, "biome_250m.tif"))
f_sums <- file.path(dir_data, "n8_interval_sums.parquet")

ensure_dir(dir_blocks)
ensure_dir(dir_data)
stop_if_missing(c(f_po, f_loc, f_err, f_glob, f_biome, f_in))

# great-circle distance (km)
haversine <- function(lat1, lon1, lat2, lon2) {
  r <- pi / 180
  a <- sin((lat2 - lat1) * r / 2)^2 + cos(lat1 * r) * cos(lat2 * r) * sin((lon2 - lon1) * r / 2)^2
  2 * earth_km * asin(pmin(1, sqrt(a)))
}
# great-circle distances (km) between two sets of points, as a matrix (the
# matrix goes first in pmin, which keeps the attributes of its first
# argument)
hav_mat <- function(lat1, lon1, lat2, lon2) {
  r <- pi / 180
  dlat <- outer(lat1 * r, lat2 * r, "-")
  dlon <- outer(lon1 * r, lon2 * r, "-")
  a <- sin(dlat / 2)^2 + outer(cos(lat1 * r), cos(lat2 * r)) * sin(dlon / 2)^2
  2 * earth_km * asin(pmin(sqrt(a), 1))
}
cov_of <- function(f, h) f$c1 * exp(-h / f$a1_km) + f$c2 * exp(-h / f$a2_km)
# nested exponential covariance by weighted least squares, parameters on the
# log scale (all positive), penalties for c1 + c2 > var(z) and a1 > a2, the
# best of several starts
fit_nested <- function(h, cv, w, var_z) {
  loss <- function(p) {
    e <- exp(p)
    pen <- 1e3 * max(0, e[1] + e[3] - var_z)^2 + 1e-3 * max(0, e[2] - e[4])^2
    sum(w * (cv - (e[1] * exp(-h / e[2]) + e[3] * exp(-h / e[4])))^2) + pen
  }
  best <- NULL
  for (a1 in start_a1) {
    for (a2 in start_a2) {
      o <- stats::optim(log(c(1, a1, 0.15, a2)), loss, method = "Nelder-Mead",
                        control = list(maxit = 20000, reltol = 1e-14))
      if (is.null(best) || o$value < best$value) best <- o
    }
  }
  e <- exp(best$par)
  tibble::tibble(c1 = e[1], a1_km = e[2], c2 = e[3], a2_km = e[4], loss = best$value, convergence = best$convergence)
}

# part 1: standardized errors of the test points -------------------------------

loc <- read_csv_pt(f_loc) %>%
  dplyr::filter(target_var == target) %>%
  dplyr::transmute(sample_id = as.character(sample_id), latitude, longitude)
po <- read_csv_pt(f_po) %>%
  dplyr::filter(data == "test") %>%
  dplyr::transmute(run, sample_id = as.character(sample_id), obs, pred, q05, q95, w = w_decluster) %>%
  dplyr::left_join(loc, by = "sample_id") %>%
  dplyr::mutate(s = (q95 - q05) / (2 * z95), z = (obs - pred) / s)
if (anyNA(po$latitude)) stop("test points without coordinates")
if (any(!is.finite(po$z)) || any(po$s <= 0)) stop("test points with a 90 % interval of zero width")
var_z <- stats::var(po$z)

# part 1: pairs of test points of the same run ---------------------------------

pairs <- dplyr::bind_rows(lapply(split(po, po$run), function(d) {
  ij <- which(upper.tri(diag(nrow(d))), arr.ind = TRUE)
  i <- ij[, 1]
  j <- ij[, 2]
  tibble::tibble(h = haversine(d$latitude[i], d$longitude[i], d$latitude[j], d$longitude[j]),
                 sv = 0.5 * (d$z[i] - d$z[j])^2, ww = d$w[i] * d$w[j])
}))
pairs$class <- cut(pairs$h, breaks_km, include.lowest = TRUE, dig.lab = 6)
emp <- pairs %>%
  dplyr::group_by(class) %>%
  dplyr::summarise(pairs = dplyr::n(), h_mean = mean(h), gamma = mean(sv), gamma_w = sum(ww * sv) / sum(ww),
                   .groups = "drop") %>%
  dplyr::filter(pairs > 0) %>%
  dplyr::mutate(cov = var_z - gamma, cov_w = var_z - gamma_w, rho = cov / var_z)

# part 1: fits (main and sensitivities, including the declustered one) ---------

versions <- tibble::tribble(
  ~version,               ~col,     ~weights,
  "main (equal weights)", "cov",    "equal",
  "sqrt of pairs",        "cov",    "sqrt",
  "pairs",                "cov",    "pairs",
  "declustered",          "cov_w",  "equal"
)
fits <- dplyr::bind_rows(lapply(seq_len(nrow(versions)), function(k) {
  w <- switch(versions$weights[k], equal = rep(1, nrow(emp)), sqrt = sqrt(emp$pairs), pairs = emp$pairs)
  fit_nested(emp$h_mean, pmax(emp[[versions$col[k]]], 0), w, var_z) %>%
    dplyr::mutate(version = versions$version[k], .before = 1)
})) %>%
  dplyr::mutate(var_z = var_z, nugget = var_z - c1 - c2, short_share = c1 / var_z, long_share = c2 / var_z,
                practical_range_short_km = 3 * a1_km)
emp <- emp %>% dplyr::mutate(cov_model = cov_of(fits[1, ], h_mean))
write_table(emp %>% dplyr::mutate(class = as.character(class)), "n8_residual_correlogram.csv", digits = 6)
write_table(fits, "n8_residual_variogram_fit.csv", digits = 6)

# part 2: grid and blocks ------------------------------------------------------

ref <- terra::rast(f_in[["esa"]])
nr <- terra::nrow(ref)
nc <- terra::ncol(ref)
for (nm in names(f_in)) {
  if (!terra::compareGeom(ref, terra::rast(f_in[[nm]]), crs = FALSE, stopOnError = FALSE)) {
    stop(nm, " is not on the grid of the N8 layers")
  }
}
biome_codes <- c(NA, biome_info$biome_code)
n_bi <- length(biome_codes)
# bands of the root:shoot COG, ln scale: median, sd, q05, q95
lyr_rs <- match(c("median", "sd", "q05", "q95"), stat_names)
lyr_aoa <- match("AOA", aoa_names)
row0 <- seq(1, nr, by = block_rows)
col0 <- seq(1, nc, by = block_cols)
blocks <- expand.grid(ci = seq_along(col0), ri = seq_along(row0))
blocks <- data.frame(
  block = seq_len(nrow(blocks)),
  row = row0[blocks$ri], nrows = pmin(block_rows, nr - row0[blocks$ri] + 1),
  col = col0[blocks$ci], ncols = pmin(block_cols, nc - col0[blocks$ci] + 1)
)
block_file <- function(b) file.path(dir_blocks, sprintf("block_%04d.rds", b))

# part 2: one block ------------------------------------------------------------

run_block <- function(b) {
  out <- block_file(b$block)
  if (!overwrite && file.exists(out)) return(tibble::tibble(block = b$block, status = "kept"))
  status <- tryCatch({
    terra::setGDALconfig("GDAL_CACHEMAX", as.character(gdal_cache_mb))
    rd <- function(f, lyr = NULL) {
      r <- terra::rast(f)
      if (!is.null(lyr)) r <- r[[lyr]]
      terra::readStart(r)
      on.exit(terra::readStop(r))
      terra::readValues(r, row = b$row, nrows = b$nrows, col = b$col, ncols = b$ncols, mat = length(lyr) > 1)
    }
    # pixel of the print grid of the cells of the block (positions i)
    pid_of <- function(i) {
      r <- b$row + (i - 1L) %/% b$ncols
      cc <- b$col + (i - 1L) %% b$ncols
      pr <- floor((r - 0.5) * print_grid[2] / nr) + 1
      pc <- floor((cc - 0.5) * print_grid[1] / nc) + 1
      (pr - 1) * print_grid[1] + pc
    }
    esa <- rd(f_in[["esa"]])
    agb <- rd(f_in[["spawn_agb"]])
    i <- which(esa %in% n8_esa_tree & !is.na(agb))
    res <- list(block = b$block, n_forest = length(i), n_no_rs = 0L, sums = NULL)
    if (length(i) > 0) {
      q <- rd(f_in[["rs"]], lyr = lyr_rs)[i, , drop = FALSE]
      ok <- stats::complete.cases(q)
      res$n_no_rs <- sum(!ok)
      if (any(ok)) {
        i <- i[ok]
        q <- q[ok, , drop = FALSE]
        biome <- rd(f_in[["biome"]])[i]
        aoa <- rd(f_in[["aoa_rs"]], lyr = lyr_aoa)[i]
        agb_mg <- agb[i] * cell_ha
        mu <- exp(q[, 1] + q[, 2]^2 / 2)
        s <- (q[, 4] - q[, 3]) / (2 * z95)
        base <- agb_mg * mu
        w <- vapply(0:k_max, function(k) base * s^k, numeric(length(base)))
        if (is.null(dim(w))) w <- matrix(w, nrow = 1)
        colnames(w) <- paste0("w", 0:k_max)
        bi <- match(biome, biome_codes)
        bi[is.na(bi)] <- 1L
        aoa_s <- ifelse(is.na(aoa), 2L, as.integer(aoa))
        key <- (pid_of(i) - 1) * (n_bi * 3) + (bi - 1) * 3 + aoa_s + 1
        sm <- rowsum(cbind(n = 1, agb = agb_mg, w), key, reorder = FALSE)
        res$sums <- data.frame(key = as.numeric(rownames(sm)), sm, check.names = FALSE)
      }
    }
    saveRDS(res, paste0(out, "_part"))
    if (file.exists(out)) file.remove(out)
    if (!file.rename(paste0(out, "_part"), out)) stop("could not rename ", out)
    "done"
  }, error = function(e) paste("error:", conditionMessage(e)))
  tibble::tibble(block = b$block, status = status)
}

# part 2: run and sums ---------------------------------------------------------

jobs <- lapply(seq_len(nrow(blocks)), function(k) as.list(blocks[k, ]))
n_proc <- min(n_workers, length(jobs))
message(format(Sys.time(), "%H:%M:%S"), " ", length(jobs), " blocks of ", block_rows, " x ", block_cols, " cells (",
        n_proc, " processes)")
cl <- parallel::makeCluster(n_proc, type = "PSOCK")
log_blocks <- tryCatch({
  parallel::clusterExport(cl, c(
    "overwrite", "gdal_cache_mb", "cell_ha", "k_max", "z95", "print_grid", "nr", "nc", "f_in",
    "dir_blocks", "biome_codes", "n_bi", "lyr_rs", "lyr_aoa", "block_file", "run_block", "n8_esa_tree"
  ))
  dplyr::bind_rows(parallel::parLapplyLB(cl, jobs, run_block, chunk.size = 1))
}, finally = parallel::stopCluster(cl))
if (any(grepl("^error", log_blocks$status))) {
  print(log_blocks %>% dplyr::filter(grepl("^error", status)), n = Inf, width = Inf)
  stop("blocks with error (above); run again to retry them")
}
parts <- lapply(block_file(blocks$block), readRDS)
all_sums <- do.call(rbind, lapply(parts, function(p) p$sums))
S <- rowsum(as.matrix(all_sums[, -1]), all_sums$key)
k0 <- as.numeric(rownames(S)) - 1
aoa_s <- k0 %% 3
k1 <- k0 %/% 3
bi <- k1 %% n_bi + 1
pid <- k1 %/% n_bi + 1
px_h <- nr / print_grid[2]
px_w <- nc / print_grid[1]
isums <- tibble::tibble(pid = pid, row = (pid - 1) %/% print_grid[1] + 1, col = (pid - 1) %% print_grid[1] + 1,
                        biome_code = biome_codes[bi], aoa = c("outside", "inside", "no prediction")[aoa_s + 1]) %>%
  dplyr::mutate(x = grid$xmin + (col - 0.5) * px_w * grid$res, y = grid$ymax - (row - 0.5) * px_h * grid$res) %>%
  dplyr::bind_cols(tibble::as_tibble(S))
n_no_rs <- sum(vapply(parts, function(p) p$n_no_rs, numeric(1)))
arrow::write_parquet(isums, f_sums)

# part 3: areas ----------------------------------------------------------------

d <- arrow::read_parquet(f_sums)
wcols <- paste0("w", 0:k_max)
if (!all(wcols %in% names(d))) stop("n8_interval_sums.parquet without w0 ... w", k_max)
ll <- terra::crds(terra::project(terra::vect(cbind(d$x, d$y), crs = grid$crs), "EPSG:4326"))
d$lon <- ll[, 1]
d$lat <- ll[, 2]
d$cell <- paste(floor(d$lat / cell_deg), floor(d$lon / cell_deg))
# areas of the interval: the globe, inside and outside the AOA, each biome
# with forest
biomes <- sort(unique(stats::na.omit(d$biome_code[d$biome_code <= 14])))
areas <- c("globe", "inside the AOA", "outside the AOA", paste0("biome_", biomes))
in_area <- function(a) {
  if (a == "globe") return(rep(TRUE, nrow(d)))
  if (a == "inside the AOA") return(d$aoa == "inside")
  if (a == "outside the AOA") return(d$aoa == "outside")
  d$biome_code %in% as.numeric(sub("^biome_", "", a))
}
area_label <- function(a) {
  ifelse(grepl("^biome_", a), biome_label_short[as.numeric(sub("^biome_", "", a))], a)
}
cells <- sort(unique(d$cell))
ci <- match(d$cell, cells)
n_cells <- length(cells)
# centre of each cell: centroid of its w1 on the sphere
v3 <- cbind(cos(d$lat * pi / 180) * cos(d$lon * pi / 180), cos(d$lat * pi / 180) * sin(d$lon * pi / 180),
            sin(d$lat * pi / 180)) * d$w1
c3 <- rowsum(v3, ci, reorder = TRUE)
c_lat <- atan2(c3[, 3], sqrt(c3[, 1]^2 + c3[, 2]^2)) * 180 / pi
c_lon <- atan2(c3[, 2], c3[, 1]) * 180 / pi
c_band <- as.integer(sub(" .*$", "", cells))
# W_k by cell and area: a list of k_max + 1 matrices (cells x areas)
W <- lapply(wcols, function(w) {
  vapply(areas, function(a) {
    s <- in_area(a)
    v <- numeric(n_cells)
    x <- rowsum(d[[w]][s], ci[s], reorder = TRUE)
    v[as.integer(rownames(x))] <- x[, 1]
    v
  }, numeric(n_cells))
})
names(W) <- wcols
total <- colSums(W[["w0"]])
# error growing with distance: distance of each cell centre to the nearest
# ratio site, its class and the factor of the error by distance
rs <- read_csv_pt(f_loc) %>% dplyr::filter(target_var == target)
d_near <- numeric(n_cells)
for (ch in split(seq_len(n_cells), ceiling(seq_len(n_cells) / 2000))) {
  d_near[ch] <- apply(hav_mat(c_lat[ch], c_lon[ch], rs$latitude, rs$longitude), 1, min)
}
fe <- read_csv_pt(f_err) %>%
  dplyr::filter(target_var == target, group %in% dist_labels) %>%
  dplyr::arrange(match(group, dist_labels))
if (nrow(fe) != length(dist_labels) || !"var_z_factor" %in% names(fe) || anyNA(fe$var_z_factor)) {
  stop("error_by_distance.csv without var_z_factor for every distance class of the ratio")
}
# a class without test points from >= 10 blocks takes the factor of the class
# below it
f_cls <- fe$var_z_factor
for (j in seq_along(f_cls)) if (!isTRUE(as.logical(fe$enough_blocks[j]))) f_cls[j] <- if (j > 1) f_cls[j - 1] else 1
cell_class <- cut(d_near, dist_breaks, labels = FALSE, right = FALSE)
f_cell <- f_cls[cell_class]
W2 <- lapply(seq_along(W), function(j) W[[j]] * f_cell^((j - 1) / 2))
names(W2) <- wcols
by_class <- tibble::tibble(
  distance_class = dist_labels, var_z_factor = f_cls, sd_factor = sqrt(f_cls),
  cells = tabulate(cell_class, length(dist_labels)),
  bgb_pgc = as.numeric(tapply(W[["w0"]][, "globe"], factor(cell_class, levels = seq_along(dist_labels)), sum)) / 1e9
) %>%
  dplyr::mutate(bgb_pgc = dplyr::coalesce(bgb_pgc, 0), bgb_share_pct = 100 * bgb_pgc / sum(bgb_pgc))

# part 3: covariances inside a cell --------------------------------------------

# the four fits of part 1, as written (6 decimals)
fits <- read_csv_pt(f_fit)
n_v <- nrow(fits)
# average of C(h)^k over random pairs of points of one cell, by latitude band
set.seed(seed)
bands <- sort(unique(c_band))
within <- array(NA_real_, c(n_v, length(bands), k_max), dimnames = list(fits$version, bands, NULL))
# the same for each component of the main fit alone (first term only)
within_short1 <- within_long1 <- numeric(length(bands))
for (bk in seq_along(bands)) {
  lat0 <- bands[bk] * cell_deg
  rl <- function() asin(stats::runif(n_mc, sin(lat0 * pi / 180), sin((lat0 + cell_deg) * pi / 180))) * 180 / pi
  h <- haversine(rl(), stats::runif(n_mc, 0, cell_deg), rl(), stats::runif(n_mc, 0, cell_deg))
  for (v in seq_len(n_v)) {
    cv <- cov_of(fits[v, ], h)
    for (k in seq_len(k_max)) within[v, bk, k] <- mean(cv^k)
  }
  within_short1[bk] <- mean(fits$c1[1] * exp(-h / fits$a1_km[1]))
  within_long1[bk] <- mean(fits$c2[1] * exp(-h / fits$a2_km[1]))
}
band_of_cell <- match(c_band, bands)

# part 3: variance, double sum over the cells in chunks of rows ----------------

n_areas <- length(areas)
fits_df <- as.data.frame(fits)
var_chunk <- function(idx) {
  D <- hav_mat(c_lat[idx], c_lon[idx], c_lat, c_lon)
  diag_pos <- cbind(seq_along(idx), idx)
  vk <- array(0, c(n_v, n_areas, k_max))
  vk2 <- vk
  vs <- vl <- numeric(n_areas)
  for (v in seq_len(n_v)) {
    f <- fits_df[v, ]
    C <- cov_of(f, D)
    Ck <- C
    for (k in seq_len(k_max)) {
      if (k > 1) Ck <- Ck * C
      Ck_k <- Ck
      Ck_k[diag_pos] <- within[v, band_of_cell[idx], k]
      Wk <- W[[k + 1]]
      vk[v, , k] <- colSums((Ck_k %*% Wk) * Wk[idx, , drop = FALSE])
      Wk2 <- W2[[k + 1]]
      vk2[v, , k] <- colSums((Ck_k %*% Wk2) * Wk2[idx, , drop = FALSE])
    }
    if (v == 1) {
      # first term with each component alone (main fit)
      Cs <- f$c1 * exp(-D / f$a1_km)
      Cl <- f$c2 * exp(-D / f$a2_km)
      Cs[diag_pos] <- within_short1[band_of_cell[idx]]
      Cl[diag_pos] <- within_long1[band_of_cell[idx]]
      W1 <- W[["w1"]]
      vs <- colSums((Cs %*% W1) * W1[idx, , drop = FALSE])
      vl <- colSums((Cl %*% W1) * W1[idx, , drop = FALSE])
    }
  }
  list(vk = vk, vk2 = vk2, vs = vs, vl = vl)
}
chunks <- split(seq_len(n_cells), ceiling(seq_len(n_cells) / chunk))
message(format(Sys.time(), "%H:%M:%S"), " variance: ", length(chunks), " chunks of ", chunk, " cells x ", n_cells,
        " cells, ", n_v, " covariances")
cl <- parallel::makeCluster(min(n_workers, length(chunks)), type = "PSOCK")
vparts <- tryCatch({
  parallel::clusterExport(cl, c("hav_mat", "cov_of", "earth_km", "c_lat", "c_lon", "fits_df", "within",
                                "within_short1", "within_long1", "band_of_cell", "W", "W2", "k_max", "n_v",
                                "n_areas"))
  parallel::parLapplyLB(cl, chunks, var_chunk)
}, finally = parallel::stopCluster(cl))
var_k <- Reduce(`+`, lapply(vparts, `[[`, "vk"))
var_k2 <- Reduce(`+`, lapply(vparts, `[[`, "vk2"))
dimnames(var_k) <- dimnames(var_k2) <- list(fits$version, areas, NULL)
var_short1 <- Reduce(`+`, lapply(vparts, `[[`, "vs"))
var_long1 <- Reduce(`+`, lapply(vparts, `[[`, "vl"))
fact <- factorial(seq_len(k_max))

# part 3: intervals ------------------------------------------------------------

# one table per error model; the convergence of the series as the last term
# against the sum
interval_tab <- function(vk_arr, error_model, with_share) {
  var_tot <- apply(vk_arr, c(1, 2), function(x) sum(x / fact))
  last_share <- apply(vk_arr, c(1, 2), function(x) (x[k_max] / fact[k_max]) / sum(x / fact))
  tidyr::expand_grid(v = seq_len(n_v), a = seq_along(areas)) %>%
    dplyr::mutate(error_model = error_model, version = fits$version[v], area = area_label(areas[a]),
                  cells = vapply(a, function(j) sum(W[["w0"]][, j] > 0), numeric(1)),
                  total_pgc = total[a] / 1e9,
                  sd_pgc = sqrt(pmax(var_tot[cbind(v, a)], 0)) / 1e9,
                  rel_sd_pct = 100 * sd_pgc / total_pgc,
                  sl = sqrt(log(1 + (sd_pgc / total_pgc)^2)),
                  p05_pgc = total_pgc * exp(-sl^2 / 2 - z95 * sl),
                  p95_pgc = total_pgc * exp(-sl^2 / 2 + z95 * sl),
                  p05_normal = total_pgc - z95 * sd_pgc,
                  p95_normal = total_pgc + z95 * sd_pgc,
                  series_last_term = last_share[cbind(v, a)],
                  short_share_k1 = if (with_share) {
                    ifelse(v == 1, var_short1[a] / (var_short1[a] + var_long1[a]), NA_real_)
                  } else NA_real_) %>%
    dplyr::select(-v, -a, -sl)
}
# the labels of the error models are those of the published tables (the
# working scripts 28, spatial hold-out, and 68, error with distance)
res <- interval_tab(var_k, "constant (test points of the 28)", TRUE)
res_d <- interval_tab(var_k2, "growing with distance (factors of the 68)", FALSE)
write_table(res %>% dplyr::select(-error_model), "n8_bgb_interval.csv", digits = 4)
write_table(res_d, "n8_bgb_interval_distance.csv", digits = 4)
write_table(by_class, "n8_bgb_by_distance_class.csv", digits = 4)

# sensitivity: the four fits of the correlogram --------------------------------
# the globe under each fit and error model; the declustered fit has no
# continental component and gives the narrow end (Supplementary Note 4)

print(dplyr::bind_rows(res, res_d) %>%
        dplyr::filter(area == "globe") %>%
        dplyr::select(error_model, version, total_pgc, sd_pgc, p05_pgc, p95_pgc),
      n = Inf, width = Inf)

# check ------------------------------------------------------------------------
# expected: 17,097 test predictions (100 runs); variance of z near 1.36 and
# ~10 % of |z| above 1.645; the main fit near c1 1.05, a1 51 km, c2 0.13, a2
# 4,470 km, nugget 0.17, the other versions within ~10-30 %, all converged
# (0); the sums of part 2 equal to the totals of 04_carbon_sums.R (AGB
# covered 232.6 Pg C, expected BGB 69.52 Pg C); the series converged (last
# term ~0); the interval of the main fit wider than that of the declustered
# one; the continental component dominant for the globe (short_share_k1
# small)

message("test predictions: ", nrow(po), "; runs: ", dplyr::n_distinct(po$run), "; pairs: ", nrow(pairs))
message("z: mean ", round(mean(po$z), 3), ", variance ", round(var_z, 3), ", share with |z| > 1.645 ",
        round(100 * mean(abs(po$z) > z95), 1), " %")
print(emp %>% dplyr::select(class, pairs, h_mean, cov, cov_model, cov_w, rho), n = Inf, width = Inf)
print(fits %>% dplyr::select(version, c1, a1_km, c2, a2_km, nugget, long_share, convergence), width = Inf)
glob <- read_csv_pt(f_glob) %>% dplyr::filter(mask == "esa")
ref_bgb <- glob$bgb_pgc[glob$estimate == "ours" & glob$version == "mean (lognormal)"]
message("forest cells with the ratio: ", sum(isums$n), "; without it: ", n_no_rs)
message("AGB covered ", round(sum(isums$agb) / 1e9, 3), " Pg C; expected BGB ", round(sum(isums$w0) / 1e9, 4),
        " Pg C (n8_bgb_global.csv: ", round(ref_bgb, 4), "); mean error sd of the BGB (sum w1 / sum w0) ",
        round(sum(isums$w1) / sum(isums$w0), 3))
message("factor of the error variance by distance class (ratio): ",
        paste(dist_labels, round(f_cls, 2), sep = " = ", collapse = "; "))
print(glob %>% dplyr::select(estimate, version, bgb_pgc, mc_p05_pgc, mc_p95_pgc), n = Inf, width = Inf)
print(dplyr::bind_rows(res, res_d) %>%
        dplyr::select(error_model, area, version, cells, total_pgc, sd_pgc, rel_sd_pct, p05_pgc, p95_pgc,
                      series_last_term, short_share_k1) %>%
        dplyr::arrange(match(area, area_label(areas)), version, error_model),
      n = Inf, width = Inf)
print(by_class, width = Inf)
