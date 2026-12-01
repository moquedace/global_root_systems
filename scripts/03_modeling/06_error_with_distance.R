rm(list = ls()); gc()

# geographic distance of the validation against that of the maps, and the
# error and coverage of the test predictions by distance to the training
# data of their run
#
# A validation by blocks describes a map when its test points are as far
# from the training data as the cells of the map are from the data (Meyer
# and Pebesma 2022; Mila et al. 2022). Distances are great-circle distances.
# distances (CAST::geodist, CAST 1.1.2 arguments):
# - sample-to-sample: each site of the property (holdout_location_biomes.csv)
#   to its nearest site
# - prediction-to-sample: 10,000 cells drawn at random (seed 20261118) from
#   the systematic 5 km sample of the land domain, equal area, the same for
#   the three properties, to the nearest site
# - CV-distances: each test point of each of the 100 hold-out runs to the
#   nearest training site of the same run (the rows "train" of that run),
#   the runs pooled. Computed run by run with the rule of CAST (sf
#   distances with s2): CAST 1.1.2 turns a list of folds into one label per
#   site, so with 100 overlapping runs each site would keep only the last
#   run in which it was tested
# error by distance:
# - classes (km): < 50, 50-100, 100-200, 200-400, 400-800, 800-1600,
#   >= 1600, the same for the three properties
# - per class, pooled over the runs, on the log scale: MAE plain and with
#   the w_decluster of the hold-out normalized in the class (main), MAE of
#   the training mean of the run (null) and the skill, bias, coverage of the
#   50 and 90 % intervals (plain and weighted), median relative width of the
#   90 % interval in the original unit
# - uncertainty: 500 resamples of the 2-degree blocks of the test points (a
#   block keeps all its test rows of the 100 runs), P05-P95 of the weighted
#   MAE and coverage; a class speaks only with test points from >= 10 blocks
# - the maps: share of the 10,000 cells in each class, and the weighted MAE
#   and coverage of the classes averaged with the share of the map in them
#   (map-weighted; classes that speak only, renormalized)
# - variance of the standardized error z = (obs - pred) / s, s = (q95 -
#   q05) / (2 x 1.645), per class, and its factor against all the test
#   points (var_z_factor; read by the interval of the carbon total)
#
# usage: source() it after 03_spatial_holdout.R, 05_holdout_metrics.R
#   (holdout_location_biomes.csv) and scripts/04_prediction/03_map_sample.R
#   (map_sample_5km.parquet)
# cost: a few minutes
#
# inputs: paths$tables/holdout_location_biomes.csv; paths$outputs/
#   performance_models_final/qrf/<property>/performance/pred_obs/
#   pred_obs_full.csv; paths$figures/data/map_sample_5km.parquet
# outputs (paths$tables):
#   distance_diagnostic.csv            property, distribution, n, runs,
#                                      median and quantiles (km), P05 and P95
#                                      of the median of the runs (CV)
#   distance_diagnostic_points.parquet one row per distance: target_var,
#                                      what, run, sample_id of the test
#                                      point, dist_km (read by Extended Data
#                                      Fig. 9 and the gap analyses)
#   error_by_distance.csv              property, group (All, map-weighted or
#                                      class of distance), test points, sites,
#                                      blocks, shares of the test points and
#                                      of the map cells, metrics with P05-P95,
#                                      var_z and var_z_factor
# supports: Methods "Validation" (nearest-neighbour distances of 3, 131 and
#   41 km) and "Error with distance, area of applicability and gaps" (130,
#   241 and 128 km at the test points; 346, 721 and 948 km in the map cells;
#   classes, 500 block resamples, map-weighted error); Results (error flat
#   to 1,600 km, expected map error 5 % above the test points; ratio more
#   than four times beyond 1,600 km); Fig. 3d-i and Extended Data Fig. 9
#   (through 07_figures_tables)

library(dplyr)
library(tidyr)
library(readr)
library(tibble)
library(sf)
library(CAST)
library(arrow)

source(file.path(getOption("root_systems.root", "."), "scripts/00_config.R"))
source(file.path(project_root, "scripts/functions/roots_figure.R"))

# settings -------------------------------------------------------------------

targets <- resp_info$target_var
n_pred <- 10000
seed <- 20261118
dir_holdout <- file.path(paths$outputs, "performance_models_final", "qrf")
f_po <- function(t) file.path(dir_holdout, t, "performance", "pred_obs", "pred_obs_full.csv")
f_loc <- file.path(paths$tables, "holdout_location_biomes.csv")
f_sample <- file.path(paths$figures, "data", "map_sample_5km.parquet")
f_points <- file.path(paths$tables, "distance_diagnostic_points.parquet")
dist_levels <- c("sample-to-sample", "prediction-to-sample", "CV-distances")
# classes of distance (km); the labels are matched by the figure scripts
dist_breaks <- c(0, 50, 100, 200, 400, 800, 1600, Inf)
dist_labels <- c("< 50", "50-100", "100-200", "200-400", "400-800", "800-1600", ">= 1600")
min_blocks <- 10
n_boot <- 500

stop_if_missing(c(vapply(targets, f_po, character(1)), f_loc, f_sample))
t1 <- Sys.time()
message("CAST ", as.character(utils::packageVersion("CAST")))

# prediction locations -------------------------------------------------------

smp <- arrow::read_parquet(f_sample, col_select = c("x", "y"))
set.seed(seed)
smp <- smp[sample.int(nrow(smp), n_pred), ]
pred_sf <- sf::st_transform(sf::st_as_sf(smp, coords = c("x", "y"), crs = grid$crs), 4326)
loc <- read_csv_pt(f_loc) %>% dplyr::transmute(target_var, sample_id = as.character(sample_id), latitude, longitude)
# CAST 1.1.2: lon/lat need dist_fun = "great_circle", computed with
# sf::st_distance; s2 on for it (spherical distances)
if (!all(c("dist_space", "dist_fun") %in% names(formals(CAST::geodist)))) {
  stop("this script follows the arguments of CAST 1.1.2 (dist_space, dist_fun)")
}
sf::sf_use_s2(TRUE)

# distances ------------------------------------------------------------------

gd_all <- dplyr::bind_rows(lapply(targets, function(t) {
  lt <- loc %>% dplyr::filter(target_var == t)
  x_sf <- sf::st_as_sf(lt, coords = c("longitude", "latitude"), crs = 4326)
  po <- read_csv_pt(f_po(t)) %>%
    dplyr::filter(data %in% c("train", "test")) %>%
    dplyr::transmute(run, data, idx = match(as.character(sample_id), lt$sample_id))
  if (anyNA(po$idx)) stop(t, ": points of the hold-out not among the sites")
  gd <- CAST::geodist(x = x_sf, preddata = pred_sf, dist_space = "geographical", dist_fun = "great_circle")
  dm <- sf::st_distance(x_sf)
  units(dm) <- NULL
  cv <- dplyr::bind_rows(lapply(split(po, po$run), function(p) {
    te <- unique(p$idx[p$data == "test"])
    tr <- unique(p$idx[p$data == "train"])
    if (length(te) == 0 || length(tr) == 0) stop(t, ", run ", p$run[1], ": no test or no training sites")
    if (length(intersect(te, tr)) > 0) stop(t, ", run ", p$run[1], ": test and training share sites")
    tibble::tibble(run = p$run[1], sample_id = lt$sample_id[te], n_used = length(te) + length(tr),
                   dist = apply(dm[te, tr, drop = FALSE], 1, min))
  }))
  message(format(Sys.time(), "%H:%M:%S"), " ", t, ": ", nrow(gd), " distances of geodist, ", nrow(cv),
          " test points in ", dplyr::n_distinct(cv$run), " runs (sites per run: ",
          paste(range(cv$n_used), collapse = "-"), " of ", nrow(lt), ")")
  dplyr::bind_rows(
    tibble::tibble(target_var = t, what = as.character(gd$what), run = NA_integer_, sample_id = NA_character_,
                   dist_km = as.numeric(gd$dist) / 1000),
    tibble::tibble(target_var = t, what = "CV-distances", run = as.integer(cv$run), sample_id = cv$sample_id,
                   dist_km = cv$dist / 1000)
  )
}))
ensure_dir(dirname(f_points))
arrow::write_parquet(gd_all, f_points)
q <- function(x, p) stats::quantile(x, p, names = FALSE, na.rm = TRUE)
run_med <- gd_all %>%
  dplyr::filter(!is.na(run)) %>%
  dplyr::group_by(target_var, what, run) %>%
  dplyr::summarise(median_run = stats::median(dist_km), .groups = "drop") %>%
  dplyr::group_by(target_var, what) %>%
  dplyr::summarise(runs = dplyr::n(), median_run_p05_km = q(median_run, 0.05),
                   median_run_p95_km = q(median_run, 0.95), .groups = "drop")
summ_dist <- gd_all %>%
  dplyr::group_by(target_var, what) %>%
  dplyr::summarise(n = dplyr::n(), p05_km = q(dist_km, 0.05), p25_km = q(dist_km, 0.25),
                   median_km = stats::median(dist_km, na.rm = TRUE), p75_km = q(dist_km, 0.75),
                   p95_km = q(dist_km, 0.95), .groups = "drop") %>%
  dplyr::left_join(run_med, by = c("target_var", "what")) %>%
  dplyr::relocate(runs, .after = n) %>%
  dplyr::mutate(response = resp_info$abbrev[match(target_var, resp_info$target_var)], .before = 1) %>%
  dplyr::arrange(match(target_var, targets), match(what, dist_levels))
write_table(summ_dist, "distance_diagnostic.csv", digits = 3)

# test points with their distance --------------------------------------------

class_of <- function(d) cut(d, dist_breaks, labels = dist_labels, right = FALSE)
cvd <- gd_all %>%
  dplyr::filter(what == "CV-distances") %>%
  dplyr::transmute(target_var, run = as.integer(run), sample_id = as.character(sample_id), dist_km)
if (anyDuplicated(cvd[, c("target_var", "run", "sample_id")]) > 0) stop("repeated test points in the distances")
pts <- dplyr::bind_rows(lapply(targets, function(t) {
  po <- read_csv_pt(f_po(t)) %>%
    dplyr::mutate(run = as.integer(run), sample_id = as.character(sample_id))
  null_run <- po %>%
    dplyr::filter(data == "train") %>%
    dplyr::group_by(run) %>%
    dplyr::summarise(null = mean(obs), .groups = "drop")
  po %>%
    dplyr::filter(data == "test") %>%
    dplyr::transmute(target_var = t, run, sample_id, block = spatial_block, obs, pred, q05, q25, q75, q95,
                     w = w_decluster) %>%
    dplyr::left_join(null_run, by = "run")
}))
n0 <- nrow(pts)
pts <- pts %>% dplyr::left_join(cvd, by = c("target_var", "run", "sample_id"))
if (nrow(pts) != n0 || anyNA(pts$dist_km)) stop("test points of the hold-out without a distance")
pts <- pts %>%
  dplyr::mutate(group = class_of(dist_km), err = abs(pred - obs), err_null = abs(null - obs),
                hit50 = obs >= q25 & obs <= q75, hit90 = obs >= q05 & obs <= q95,
                relw90 = relative_width90(pred, q05, q95),
                z = (obs - pred) / ((q95 - q05) / (2 * stats::qnorm(0.95))))
message("test points: ", paste(names(table(pts$target_var)), table(pts$target_var), collapse = ", "))

# shares of the test points and of the map cells -----------------------------

share_in <- function(d) {
  d %>%
    dplyr::count(target_var, group) %>%
    tidyr::complete(target_var, group, fill = list(n = 0L)) %>%
    dplyr::group_by(target_var) %>%
    dplyr::mutate(share = 100 * n / sum(n)) %>%
    dplyr::ungroup() %>%
    dplyr::select(-n)
}
share_test <- share_in(pts) %>% dplyr::rename(share_test = share)
share_map <- gd_all %>%
  dplyr::filter(what == "prediction-to-sample") %>%
  dplyr::mutate(group = class_of(dist_km)) %>%
  share_in() %>%
  dplyr::rename(share_map = share)

# metrics by class -----------------------------------------------------------

metrics_of <- function(d) {
  d %>%
    dplyr::summarise(test_points = dplyr::n(), locations = dplyr::n_distinct(sample_id),
                     blocks = dplyr::n_distinct(block),
                     mae = mean(err), mae_w = sum(w * err) / sum(w), mae_null_w = sum(w * err_null) / sum(w),
                     mae_skill_w = 100 * (1 - mae_w / mae_null_w), bias_w = sum(w * (pred - obs)) / sum(w),
                     cov50 = 100 * mean(hit50), cov90 = 100 * mean(hit90),
                     cov90_w = 100 * sum(w * hit90) / sum(w), relw90_median = stats::median(relw90),
                     var_z = stats::var(z[is.finite(z)]), .groups = "drop")
}
by_class <- metrics_of(pts %>% dplyr::group_by(target_var, group))
all_test <- metrics_of(pts %>% dplyr::group_by(target_var)) %>%
  dplyr::mutate(group = "All", share_test = 100, share_map = 100)

# block bootstrap and map-weighted values ------------------------------------
# sums of weights, weighted errors and weighted hits per block and class; a
# resample of the blocks is a vector of counts, so its class sums are one
# matrix product

set.seed(seed)
boot_one <- function(t) {
  d <- pts %>% dplyr::filter(target_var == t)
  blocks <- sort(unique(d$block))
  nb <- length(blocks)
  nc <- length(dist_labels)
  key <- (match(d$block, blocks) - 1L) * nc + as.integer(d$group)
  agg <- function(v) {
    out <- numeric(nb * nc)
    s <- rowsum(v, key)
    out[as.integer(rownames(s))] <- s[, 1]
    matrix(out, nb, nc, byrow = TRUE)
  }
  sw <- agg(d$w)
  swe <- agg(d$w * d$err)
  swh <- agg(d$w * d$hit90)
  ok <- colSums(sw > 0) >= min_blocks
  sm <- share_map %>%
    dplyr::filter(target_var == t) %>%
    dplyr::arrange(group) %>%
    dplyr::pull(share_map)
  wmap <- sm[ok] / sum(sm[ok])
  mae_cls <- colSums(swe) / colSums(sw)
  cov_cls <- 100 * colSums(swh) / colSums(sw)
  cnt <- vapply(seq_len(n_boot), function(i) tabulate(sample.int(nb, nb, replace = TRUE), nb), integer(nb))
  w_rep <- crossprod(cnt, sw)
  e_rep <- crossprod(cnt, swe)
  h_rep <- crossprod(cnt, swh)
  mae_rep <- e_rep / w_rep
  cov_rep <- 100 * h_rep / w_rep
  mae_all <- cbind(mae_rep, rowSums(e_rep) / rowSums(w_rep), mae_rep[, ok, drop = FALSE] %*% wmap)
  cov_all <- cbind(cov_rep, 100 * rowSums(h_rep) / rowSums(w_rep), cov_rep[, ok, drop = FALSE] %*% wmap)
  qs <- function(m, p) apply(m, 2, stats::quantile, probs = p, na.rm = TRUE, names = FALSE)
  list(
    iv = tibble::tibble(target_var = t, group = c(dist_labels, "All", "map-weighted"),
                        enough_blocks = c(ok, TRUE, NA),
                        mae_w_p05 = qs(mae_all, 0.05), mae_w_p95 = qs(mae_all, 0.95),
                        cov90_w_p05 = qs(cov_all, 0.05), cov90_w_p95 = qs(cov_all, 0.95)),
    map = tibble::tibble(target_var = t, group = "map-weighted", mae_w = sum(wmap * mae_cls[ok]),
                         cov90_w = sum(wmap * cov_cls[ok]), share_map = sum(sm[ok]),
                         note = paste0("classes with test points from >= ", min_blocks, " blocks, weighted by ",
                                       "their share of the map cells; ", round(100 - sum(sm[ok]), 1),
                                       " % of the map in classes without them"))
  )
}
bt <- lapply(targets, boot_one)
iv <- dplyr::bind_rows(lapply(bt, `[[`, "iv"))
map_w <- dplyr::bind_rows(lapply(bt, `[[`, "map"))

# table ----------------------------------------------------------------------

cls <- share_test %>%
  dplyr::full_join(share_map, by = c("target_var", "group")) %>%
  dplyr::left_join(by_class, by = c("target_var", "group")) %>%
  dplyr::mutate(group = as.character(group))
tab <- dplyr::bind_rows(all_test, map_w, cls) %>%
  dplyr::left_join(iv, by = c("target_var", "group")) %>%
  dplyr::mutate(response = resp_info$abbrev[match(target_var, resp_info$target_var)]) %>%
  dplyr::group_by(target_var) %>%
  dplyr::mutate(var_z_factor = var_z / var_z[group == "All"]) %>%
  dplyr::ungroup() %>%
  dplyr::arrange(match(target_var, targets), match(group, c("All", "map-weighted", dist_labels))) %>%
  dplyr::select(response, target_var, group, test_points, locations, blocks, enough_blocks, share_test, share_map,
                mae, mae_w, mae_w_p05, mae_w_p95, mae_null_w, mae_skill_w, bias_w, cov50, cov90, cov90_w,
                cov90_w_p05, cov90_w_p95, relw90_median, var_z, var_z_factor, note)
write_table(tab, "error_by_distance.csv", na = "", digits = 4)

# check ----------------------------------------------------------------------
# expected: CV test points 46,721, 4,659 and 17,097 (100 runs, every site
# used in each run); median distances: site to site 3, 131 and 41 km, test
# point to training 130, 241 and 128 km, map cell to site 346, 721 and 948
# km; the All rows with the pooled coverage of the 90 % interval (91.3, 86.6
# and 90.0 %); most cells of the ratio map beyond 800 km, where the test
# points are few

print(summ_dist %>% dplyr::select(response, what, n, runs, p05_km, p25_km, median_km, p75_km, p95_km,
                                  median_run_p05_km, median_run_p95_km), n = Inf, width = Inf)
print(tab %>% dplyr::select(response, group, test_points, blocks, enough_blocks, share_test, share_map, mae_w,
                            mae_w_p05, mae_w_p95, mae_skill_w, cov90, cov90_w, cov90_w_p05, cov90_w_p95, var_z,
                            var_z_factor),
      n = Inf, width = Inf)
print(tab %>% dplyr::filter(group == "map-weighted") %>% dplyr::select(response, note), width = Inf)
message("tables: ", paths$tables)
message("elapsed: ", format(Sys.time() - t1))
