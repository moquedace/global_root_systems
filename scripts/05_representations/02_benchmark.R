rm(list = ls()); gc()

# global representations of roots against the field measurements, at the
# same test points as the spatial hold-out of the models
#
# Part 1, the products, at the test points of each of the 100 runs of
# 03_modeling/03_spatial_holdout.R:
#   rooting depth (our scale: log cm)
#     - Lusk et al. 2026, X6 rooting depth (m, 1 km, EPSG:6933; community
#       mean of TRY species values; band 3 its own AOA mask, read with scale
#       1 and offset 0: 1 = outside, 0 = inside)
#     - Stocker et al. 2023, zroot_cwd80 (mm, 0.05 degree; apparent rooting
#       depth from the cumulative water deficit)
#     - Han et al. 2025, 2015 maps of 13 plant functional types (m, 0.05
#       degree): the value of a cell is the maximum among the types present
#       in it (in the 2015 maps each cell holds a single type, so it is the
#       value of that type; the check counts the types at the points)
#     - Fan et al. 2017, 95 % root uptake depth, annual mean (m, 30 arc
#       seconds, five continental NetCDF; ROOT int16 with scale 0.0152590 and
#       offset -499.992 stored as a negative elevation, depth = -value; the
#       fill 32767, decoded ~0, and cells with mask other than 1 as NA).
#       Another quantity than the deepest root, as Stocker
#   D95 (log m): ISLSCP II Ecosystem Rooting Depths (Schenk and Jackson 2009,
#     m, 1 degree), the member of the bundle zip whose sha256 matches the
#     published one; -99 (water) and -88 (land without data) as NA
#   root:shoot ratio (log BGB / AGB): Huang et al. 2021 (forests, 1 km) and
#     Spawn et al. 2020 (250 m), the values at the sites written by
#     01_products_at_sites.R
#   rules (fixed before the first run):
#   - each product in the unit and scale of our model (log of the table
#     unit) before any metric; the definitions differ, so Spearman is the
#     main measure, and MAE, NSE and the bias factor show how far the level
#     is from the field values
#   - per run, two point sets: "common", the test points where every main
#     product of the property has a value (one ranking on the same points),
#     and "pairwise_<product>", the test points where that product has a
#     value; a run enters a set with at least 10 points
#   - Fan joins the common set of the rooting depth only if it has a value
#     at >= 99 % of the sites where Han, Lusk and Stocker have one. It
#     covered 95.1 % (1,598 of the 1,843 sites with a value; cells the model
#     of Fan leaves without value inside its domain, as cities and lakes), so
#     it is scored on its own block (role own_block), on its pairwise set
#   - metrics as the hold-out: MAE on the log scale, NSE plain (test mean)
#     and weighted (w_decluster of the run, normalized inside the set), plus
#     Spearman, Pearson on the log scale and the bias factor exp(mean(pred -
#     obs))
#   - paired per run: ours minus product (Spearman, weighted NSE) and product
#     minus ours (MAE), positive = ours better; summary = median, P05-P95 and
#     share of runs with ours better
# Part 2, Ma et al. 2021: the first-round maps of 2020-05-17 at the ratio
#   sites (gee/ma2021_sample_points.js), ratio = RMF / (100 - RMF) (their
#   code), the forest map where it has a value, else the shrub map (no grass
#   map is readable), on the log scale. On the test points of each run with
#   a Ma value (>= 10 points): Ma, this study and the field table by biome
#   (median and mean of the training observations of the run, from
#   03_modeling/04_simple_alternatives.R), with the metrics of part 1. Two
#   sets: all the Ma points and the points outside the Ma training data
#   (in_ma2021 FALSE: 49 sites), because 453 of the 502 sites with a Ma
#   value are within 0.01 degree of a row of their table
#
# usage: source("scripts/05_representations/02_benchmark.R") from the
#   project root. Order: part 1 needs 03_modeling/03_spatial_holdout.R and
#   01_products_at_sites.R; 03_modeling/04_simple_alternatives.R reads the
#   tables of part 1; part 2 needs the table of that script, so it is skipped
#   (with a message) until it exists: run this script, then
#   04_simple_alternatives.R, then this script again
# cost: minutes (the products are read at the points only); always rebuilt
#
# inputs:  paths$outputs/performance_models_final/qrf/<target_var>/
#            performance/pred_obs/pred_obs_full.csv and
#            csv/<target_var>_performance.csv (03_modeling/03_spatial_holdout.R)
#          paths$derived/responses_chapter.csv, responses_candidates.csv
#          paths$roots_raw/lusk_2026, stocker_2023, han_2025/History
#            (01_products_at_sites.R)
#          paths$roots_raw/fan_2017_rooting_depth/
#            fan_2017_rooting_depth_annualmean.zip and
#            islscp2_rooting_depth/ecosystem_roots_1deg_929.zip (manual)
#          paths$derived/rmf_benchmark/benchmark_points.csv
#            (01_products_at_sites.R)
#          paths$roots_raw/ma2021/ma2021_rmf_points.csv (Earth Engine export)
#          paths$tables/biome_baseline_points.csv
#            (03_modeling/04_simple_alternatives.R; part 2)
# outputs (paths$tables):
#   benchmark_points.csv   response, sample_id, latitude, longitude, obs
#                          (log), each product in its unit and on our log
#                          scale, lusk_in_own_aoa, han_pft, han_n_pft, fan_file
#   benchmark_by_run.csv   response, run, set, estimate, n, spearman,
#                          pearson_log, mae_log, bias_factor, nse, nse_w
#   benchmark_summary.csv  medians and P05-P95 over the runs
#   benchmark_paired.csv   ours against each product, run by run
#   ma2021_points.csv      sample_id, latitude, longitude, map used, RMF (%),
#                          ratio
#   ma2021_by_run.csv      run, set, estimate (ma2021, ours, biome_median,
#                          biome_mean), n and metrics
#   ma2021_summary.csv     medians and P05-P95 over the runs
# supports: Methods "Global representations" (unit and scale, common and
#   pairwise sets, the 99 % rule, Fan 95.1 % and 1,598 sites, the overlap
#   with Ma et al., 453 of 502 and the 49 sites); Fig. 1 (benchmark_by_run.csv
#   and ma2021_by_run.csv, through 07_figures_tables); Results "Global
#   representations tested against field measurements" (eight of nine no
#   better than the mean, the levels of Lusk, Han and Spawn, Ma at its own
#   training sites); the biome table and the checks that read
#   benchmark_points.csv (03_modeling/04_simple_alternatives.R,
#   09_checks/01_reported_checks.R)

library(dplyr)
library(tidyr)
library(readr)
library(tibble)
library(terra)

source(file.path(getOption("root_systems.root", "."), "scripts/00_config.R"))
source(file.path(project_root, "scripts/functions/figure_common.R"))
source(file.path(project_root, "scripts/functions/roots_figure.R"))

options(scipen = 999)

# settings -------------------------------------------------------------------

dir_perf <- file.path(paths$outputs, "performance_models_final", "qrf")
dir_han <- file.path(paths$roots_raw, "han_2025", "History")
file_rmf_points <- file.path(paths$derived, "rmf_benchmark", "benchmark_points.csv")
file_resp <- c(rooting_depth = "responses_chapter.csv", d95_extrapolated = "responses_chapter.csv",
               root_shoot_ratio = "responses_candidates.csv")
targets <- resp_info$target_var
min_points <- 10
han_na <- -32768

# products: property, column, label, role (main enters the common set;
# own_block only its pairwise set), factor to the table unit of the property
# (rooting depth in cm, D95 in m, ratio as is)
products <- tibble::tribble(
  ~target_var,         ~product,          ~label,                                 ~role,         ~to_table_unit,
  "rooting_depth",     "lusk",            "Lusk 2026 (TRY community mean)",       "main",        100,
  "rooting_depth",     "stocker",         "Stocker 2023 (zroot_cwd80)",           "main",        0.1,
  "rooting_depth",     "han",             "Han 2025 (2015, max of PFTs)",         "main",        100,
  "rooting_depth",     "fan",             "Fan 2017 (95 % root uptake depth)",    "own_block",   100,
  "d95_extrapolated",  "islscp",          "ISLSCP II (Schenk and Jackson 2009)",  "main",        1,
  "root_shoot_ratio",  "huang",           "Huang 2021 (forests)",                 "main",        1,
  "root_shoot_ratio",  "spawn",           "Spawn 2020",                           "main",        1
)

f_po <- function(t) file.path(dir_perf, t, "performance", "pred_obs", "pred_obs_full.csv")
f_perf <- function(t) file.path(dir_perf, t, "performance", "csv", paste0(t, "_performance.csv"))
han_files <- list.files(dir_han, pattern = "_RD_EST_.*_2015[.]nc$", recursive = TRUE, full.names = TRUE)
f_lusk <- file.path(paths$roots_raw, "lusk_2026", "X6_mean_Shrub_Tree_Grass_1km.tif")
f_stocker <- c(stocker = file.path(paths$roots_raw, "stocker_2023", "zroot_cwd80.nc"))
dir_islscp <- file.path(paths$roots_raw, "islscp2_rooting_depth")
f_islscp_zip <- file.path(dir_islscp, "ecosystem_roots_1deg_929.zip")
islscp_member <- "ecosystem_roots_1deg_929/data/95ecosys_rootdepth_1d.asc"
# md5 of the member whose sha256 matches the published one
islscp_md5 <- "baef0c2ae74ca85d00bb15a4e8bdeb6b"
islscp_na <- c(-99, -88)
dir_fan <- file.path(paths$roots_raw, "fan_2017_rooting_depth")
f_fan_zip <- file.path(dir_fan, "fan_2017_rooting_depth_annualmean.zip")
fan_members <- paste0(c("AFRICA", "EURASIA", "NAMERICA", "OCEANIA", "SAMERICA"), "_ROOTINGDEPTH_annualmean.nc")
# depths below one step of the int16 coding (0.0153 m) are the fill 32767
fan_min_m <- 0.01
# rule fixed before the first run: Fan joins the common set of the rooting
# depth only if it has a value at >= 99 % of the sites where the other three
# have one (it had 95.1 %: own block, role own_block above). Discarded: Fan
# in the common set (54 sites out, every number of the block changes) and a
# fill from the nearest vegetated cell (changes the product in its favour)
fan_min_cover <- 0.99
# Ma et al. 2021 (part 2)
f_ma <- file.path(paths$roots_raw, "ma2021", "ma2021_rmf_points.csv")
f_base <- file.path(paths$tables, "biome_baseline_points.csv")

stop_if_missing(c(vapply(targets, f_po, character(1)), vapply(targets, f_perf, character(1)),
                  file.path(paths$derived, unique(file_resp)), file_rmf_points, f_lusk, f_stocker, f_islscp_zip,
                  f_fan_zip))
if (length(han_files) != 13) stop("Han 2025: expected 13 estimate maps of 2015, found ", length(han_files))
t1 <- Sys.time()

abbrev_of <- function(t) resp_info$abbrev[match(t, resp_info$target_var)]
# a table of paths$tables, doubles rounded to 4 decimals
publish_table <- function(x, name) {
  x <- x %>% dplyr::mutate(dplyr::across(tidyselect::where(is.double), ~ round(.x, 4)))
  write_csv_project(x, file.path(paths$tables, name))
  message(format(Sys.time(), "%H:%M:%S"), " ", name, " (", nrow(x), " rows)")
}

# metrics ----------------------------------------------------------------------

# the definitions of the hold-out: MAE on the log scale; NSE around the test
# mean; weighted NSE around the weighted mean, weights normalized inside the
# set
metrics_of <- function(obs, pred, w) {
  w <- w / sum(w)
  m_w <- sum(w * obs)
  tibble::tibble(
    n = length(obs),
    spearman = stats::cor(obs, pred, method = "spearman"),
    pearson_log = stats::cor(obs, pred),
    mae_log = mean(abs(pred - obs)),
    bias_factor = exp(mean(pred - obs)),
    nse = 1 - sum((pred - obs)^2) / sum((obs - mean(obs))^2),
    nse_w = 1 - sum(w * (pred - obs)^2) / sum(w * (obs - m_w)^2)
  )
}
q <- function(x, p) stats::quantile(x, p, names = FALSE, na.rm = TRUE)

# part 1: test predictions of the hold-out ---------------------------------------

po <- dplyr::bind_rows(lapply(targets, function(t) {
  read_csv_pt(f_po(t)) %>%
    dplyr::filter(data == "test") %>%
    dplyr::transmute(target_var = t, run, sample_id = as.character(sample_id), obs, pred, w_decluster)
}))
coords <- dplyr::bind_rows(lapply(targets, function(t) {
  read_csv_pt(file.path(paths$derived, file_resp[[t]])) %>%
    dplyr::transmute(target_var = t, sample_id = as.character(sample_id), latitude, longitude)
})) %>%
  dplyr::semi_join(po %>% dplyr::distinct(target_var, sample_id), by = c("target_var", "sample_id")) %>%
  dplyr::distinct(target_var, sample_id, .keep_all = TRUE)
pts <- coords %>%
  dplyr::left_join(po %>%
                     dplyr::group_by(target_var, sample_id) %>%
                     dplyr::summarise(obs = dplyr::first(obs), .groups = "drop"),
                   by = c("target_var", "sample_id"))

# part 1: rooting depth products at the sites ------------------------------------

rd <- pts %>% dplyr::filter(target_var == "rooting_depth")
xy <- cbind(rd$longitude, rd$latitude)
set_crs <- function(r) {
  if (terra::crs(r) == "") terra::crs(r) <- "EPSG:4326"
  r
}

# Lusk: band 1 the mean (the scale and offset of the band are applied by
# terra, values in m), band 3 its own AOA mask, read with scale 1 and offset
# 0 (terra applies the scale of band 1 to it otherwise)
r_lusk <- terra::rast(f_lusk, lyrs = 1)
v_lusk <- terra::project(terra::vect(xy, crs = "EPSG:4326"), terra::crs(r_lusk))
rd$lusk <- terra::extract(r_lusk, v_lusk, ID = FALSE)[[1]]
r_lusk_aoa <- terra::rast(f_lusk, lyrs = 3)
terra::scoff(r_lusk_aoa) <- cbind(1, 0)
lusk_mask <- terra::extract(r_lusk_aoa, v_lusk, ID = FALSE)[[1]]
if (!all(lusk_mask[!is.na(lusk_mask)] %in% c(0, 1))) {
  print(table(lusk_mask, useNA = "ifany"))
  stop("Lusk band 3 is not 0/1 after resetting its scale and offset")
}
rd$lusk_in_own_aoa <- lusk_mask == 0
message(format(Sys.time(), "%H:%M:%S"), " Lusk read")

# Stocker: mm, no CRS in the files
for (s in names(f_stocker)) {
  rd[[s]] <- terra::extract(set_crs(terra::rast(f_stocker[[s]])[[1]]), xy)[, 1]
}
message(format(Sys.time(), "%H:%M:%S"), " Stocker read")

# Han: one map per plant functional type; missing value -32768 = type absent
han_pft_names <- sub("^Global_RD_EST_(.*)_2015[.]nc$", "\\1", basename(han_files))
han_m <- sapply(han_files, function(f) {
  v <- terra::extract(set_crs(terra::rast(f)[[1]]), xy)[, 1]
  v[!is.finite(v) | v == han_na | v <= 0] <- NA
  v
})
colnames(han_m) <- han_pft_names
rd$han_n_pft <- rowSums(!is.na(han_m))
rd$han <- ifelse(rd$han_n_pft > 0, suppressWarnings(apply(han_m, 1, max, na.rm = TRUE)), NA_real_)
rd$han_pft <- ifelse(rd$han_n_pft > 0, han_pft_names[apply(ifelse(is.na(han_m), -Inf, han_m), 1, which.max)],
                     NA_character_)
rm(han_m)
message(format(Sys.time(), "%H:%M:%S"), " Han read")

# Fan: the five continental files, extracted once from the zip (the zip CRC
# checks the extraction); depth = -value; NA where the mask is not 1 or the
# value is the fill. The scale and offset of ROOT must be applied by terra:
# without them the depths would be raw counts, so the script stops
f_fan <- file.path(dir_fan, fan_members)
if (!all(file.exists(f_fan))) utils::unzip(f_fan_zip, files = fan_members[!file.exists(f_fan)], exdir = dir_fan)
fan_m <- sapply(f_fan, function(f) {
  r <- set_crs(terra::rast(f, subds = "ROOT"))
  sc <- terra::scoff(r)
  if (abs(sc[1, 1] - 0.0152590) > 1e-5) stop("Fan ", basename(f), ": scale of ROOT not applied (", toString(sc), ")")
  m <- terra::extract(set_crs(terra::rast(f, subds = "mask")), xy)[, 1]
  d <- -terra::extract(r, xy)[, 1]
  d[is.na(m) | m != 1 | !is.finite(d) | d < fan_min_m] <- NA
  d
})
colnames(fan_m) <- sub("_ROOTINGDEPTH_annualmean[.]nc$", "", fan_members)
fan_n <- rowSums(!is.na(fan_m))
fan_spread <- apply(fan_m, 1, function(v) if (sum(!is.na(v)) > 1) diff(range(v, na.rm = TRUE)) else 0)
message("Fan: sites by number of files with a value: ", paste(names(table(fan_n)), table(fan_n), collapse = "; "))
if (any(fan_spread > 1e-6)) stop("Fan: ", sum(fan_spread > 1e-6), " sites with different values in two files")
rd$fan <- ifelse(fan_n > 0, suppressWarnings(apply(fan_m, 1, max, na.rm = TRUE)), NA_real_)
rd$fan_file <- ifelse(fan_n > 0, colnames(fan_m)[apply(ifelse(is.na(fan_m), -Inf, fan_m), 1, which.max)], NA_character_)
rm(fan_m)
message(format(Sys.time(), "%H:%M:%S"), " Fan read: ", sum(!is.na(rd$fan)), " of ", nrow(rd),
        " sites; depth median ", round(stats::median(rd$fan, na.rm = TRUE), 2), " m, P95 ",
        round(stats::quantile(rd$fan, 0.95, na.rm = TRUE), 1), " m")

# part 1: root:shoot ratio products (01_products_at_sites.R) -----------------------

rs <- pts %>%
  dplyr::filter(target_var == "root_shoot_ratio") %>%
  dplyr::left_join(read_csv_pt(file_rmf_points) %>%
                     dplyr::transmute(sample_id = as.character(sample_id), huang = huang_ratio, spawn = spawn_ratio),
                   by = "sample_id")

# part 1: D95 product (ISLSCP II) at the sites -------------------------------------

f_islscp <- file.path(dir_islscp, islscp_member)
if (!file.exists(f_islscp)) utils::unzip(f_islscp_zip, files = islscp_member, exdir = dir_islscp)
if (!identical(unname(tools::md5sum(f_islscp)), islscp_md5)) {
  stop("ISLSCP II D95 grid: md5 differs from the checked one")
}
d9 <- pts %>% dplyr::filter(target_var == "d95_extrapolated")
r_islscp <- terra::rast(f_islscp)
terra::crs(r_islscp) <- "EPSG:4326"
v <- terra::extract(r_islscp, cbind(d9$longitude, d9$latitude))[, 1]
v[!is.finite(v) | v %in% islscp_na | v <= 0] <- NA
d9$islscp <- v
message(format(Sys.time(), "%H:%M:%S"), " ISLSCP II read")

# part 1: all products on our scale ------------------------------------------------

pts_all <- dplyr::bind_rows(rd, d9, rs)
for (i in seq_len(nrow(products))) {
  p <- products$product[i]
  k <- pts_all$target_var == products$target_var[i]
  x <- pts_all[[p]]
  pts_all[[paste0(p, "_log")]] <- NA_real_
  pts_all[[paste0(p, "_log")]][k] <- ifelse(is.finite(x[k]) & x[k] > 0, log(x[k] * products$to_table_unit[i]),
                                            NA_real_)
}
publish_table(pts_all %>% dplyr::mutate(response = abbrev_of(target_var), .before = 1), "benchmark_points.csv")

# the rule of Fan in the common set (settings)
k_three <- pts_all$target_var == "rooting_depth" &
  stats::complete.cases(pts_all[, c("lusk_log", "stocker_log", "han_log")])
fan_cover <- mean(!is.na(pts_all$fan_log[k_three]))
message("Fan at the sites with Han, Lusk and Stocker: ", sum(!is.na(pts_all$fan_log[k_three])), " of ",
        sum(k_three), " (", round(100 * fan_cover, 2), " %)")
fan_role <- products$role[products$product == "fan"]
if (fan_cover < fan_min_cover && fan_role == "main") {
  print(pts_all[k_three & is.na(pts_all$fan_log), c("sample_id", "latitude", "longitude")], n = 50)
  stop("Fan below ", 100 * fan_min_cover, " % of the common sites of the rooting depth: decide before going on")
}
if (fan_cover >= fan_min_cover && fan_role != "main") {
  message("Fan now covers >= ", 100 * fan_min_cover, " % of the common sites: its own block could join the common one")
}

# part 1: comparison per run -----------------------------------------------------

long <- po %>%
  dplyr::inner_join(pts_all %>% dplyr::select(target_var, sample_id, dplyr::ends_with("_log")),
                    by = c("target_var", "sample_id"))
by_run <- list()
for (t in unique(products$target_var)) {
  pr <- products %>% dplyr::filter(target_var == t)
  d <- long %>% dplyr::filter(target_var == t)
  main_cols <- paste0(pr$product[pr$role == "main"], "_log")
  sets <- c(list(common = list(rows = stats::complete.cases(d[, main_cols]), products = pr$product[pr$role == "main"])),
            stats::setNames(lapply(pr$product, function(p) {
              list(rows = !is.na(d[[paste0(p, "_log")]]), products = p)
            }), paste0("pairwise_", pr$product)))
  for (s in names(sets)) {
    ds <- d[sets[[s]]$rows, ]
    for (r in unique(ds$run)) {
      dr <- ds[ds$run == r, ]
      if (nrow(dr) < min_points) next
      est <- c(ours = "pred", stats::setNames(paste0(sets[[s]]$products, "_log"), sets[[s]]$products))
      for (e in names(est)) {
        by_run[[length(by_run) + 1]] <- metrics_of(dr$obs, dr[[est[[e]]]], dr$w_decluster) %>%
          dplyr::mutate(target_var = t, run = r, set = s, estimate = e, .before = 1)
      }
    }
  }
}
by_run <- dplyr::bind_rows(by_run) %>%
  dplyr::left_join(products %>% dplyr::select(product, label), by = c("estimate" = "product")) %>%
  dplyr::mutate(label = dplyr::if_else(estimate == "ours", "ours (28, blocks of 2 degrees)", label),
                response = abbrev_of(target_var), .before = 1)
publish_table(by_run, "benchmark_by_run.csv")

summ <- by_run %>%
  dplyr::group_by(response, target_var, set, estimate, label) %>%
  dplyr::summarise(runs = dplyr::n(), n_median = stats::median(n),
                   dplyr::across(c(spearman, pearson_log, mae_log, bias_factor, nse, nse_w),
                                 list(median = ~ stats::median(.x, na.rm = TRUE), p05 = ~ q(.x, 0.05),
                                      p95 = ~ q(.x, 0.95))),
                   .groups = "drop") %>%
  dplyr::arrange(match(target_var, targets), set != "common", set, estimate != "ours", estimate)
publish_table(summ, "benchmark_summary.csv")

# ours against each product, run by run (same points of the set)
ours_run <- by_run %>%
  dplyr::filter(estimate == "ours") %>%
  dplyr::select(target_var, run, set, ours_spearman = spearman, ours_mae = mae_log, ours_nse_w = nse_w)
paired <- by_run %>%
  dplyr::filter(estimate != "ours") %>%
  dplyr::inner_join(ours_run, by = c("target_var", "run", "set")) %>%
  dplyr::mutate(d_spearman = ours_spearman - spearman, d_mae = mae_log - ours_mae, d_nse_w = ours_nse_w - nse_w) %>%
  dplyr::group_by(response, target_var, set, product = estimate, label) %>%
  dplyr::summarise(runs = dplyr::n(), n_median = stats::median(n),
                   dplyr::across(c(d_spearman, d_mae, d_nse_w),
                                 list(median = ~ stats::median(.x, na.rm = TRUE), p05 = ~ q(.x, 0.05),
                                      p95 = ~ q(.x, 0.95), share_ours_better = ~ mean(.x > 0, na.rm = TRUE))),
                   .groups = "drop") %>%
  dplyr::arrange(match(target_var, targets), set != "common", set, product)
publish_table(paired, "benchmark_paired.csv")

# part 2: Ma et al. 2021 ---------------------------------------------------------------

summ_ma <- NULL
if (!file.exists(f_base)) {
  message("part 2 (Ma 2021) skipped: run 03_modeling/04_simple_alternatives.R, then this script again")
} else if (!file.exists(f_ma)) {
  message("part 2 (Ma 2021) skipped: no export of gee/ma2021_sample_points.js in ", dirname(f_ma))
} else {
  ma <- readr::read_csv(f_ma, show_col_types = FALSE, col_types = readr::cols(sample_id = "c", .default = "d")) %>%
    dplyr::mutate(map = dplyr::case_when(is.finite(forest_rmf) ~ "forest", is.finite(shrub_rmf) ~ "shrub",
                                         TRUE ~ NA_character_),
                  rmf_pct = dplyr::coalesce(forest_rmf, shrub_rmf),
                  ratio = rmf_pct / (100 - rmf_pct),
                  ln_ma = log(ratio))
  if (nrow(ma) != 701 || anyDuplicated(ma$sample_id) > 0) stop("the export should have the 701 ratio sites, once")
  if (any(ma$rmf_pct <= 0 | ma$rmf_pct >= 100, na.rm = TRUE)) stop("RMF outside 0-100 %: not in percent?")
  message("Ma values: ", sum(!is.na(ma$map)), " of 701 (forest ", sum(ma$map %in% "forest"), ", shrub ",
          sum(ma$map %in% "shrub"), "); ratio P5, median, P95: ",
          paste(round(stats::quantile(ma$ratio, c(0.05, 0.5, 0.95), na.rm = TRUE), 3), collapse = ", "))
  publish_table(ma %>% dplyr::select(sample_id, latitude, longitude, map, rmf_pct, ratio), "ma2021_points.csv")

  # the test points of the ratio with a Ma value, the field table of each run
  # and the flag of the training data of Ma
  po_rs <- read_csv_pt(f_po("root_shoot_ratio")) %>%
    dplyr::filter(data == "test") %>%
    dplyr::transmute(run = as.integer(run), sample_id = as.character(sample_id), obs, ours = pred, w = w_decluster)
  base <- read_csv_pt(f_base) %>%
    dplyr::filter(target_var == "root_shoot_ratio") %>%
    dplyr::transmute(run = as.integer(run), sample_id = as.character(sample_id), biome_median = base_med,
                     biome_mean = base_avg)
  d_ma <- po_rs %>%
    dplyr::inner_join(ma %>% dplyr::filter(!is.na(ln_ma)) %>% dplyr::select(sample_id, ma2021 = ln_ma),
                      by = "sample_id") %>%
    dplyr::left_join(base, by = c("run", "sample_id"))
  if (anyNA(d_ma$biome_median)) stop("test points without the field table by biome")
  flag <- read_csv_pt(file_rmf_points) %>%
    dplyr::transmute(sample_id = as.character(sample_id), in_ma2021 = as.logical(in_ma2021))
  d_ma <- d_ma %>% dplyr::left_join(flag, by = "sample_id")
  if (anyNA(d_ma$in_ma2021)) stop("test points without the overlap flag")
  message("Ma sites in its training data: ", dplyr::n_distinct(d_ma$sample_id[d_ma$in_ma2021]), " of ",
          dplyr::n_distinct(d_ma$sample_id))
  sets_ma <- list(pairwise_ma2021 = d_ma, pairwise_ma2021_outside_training = d_ma %>% dplyr::filter(!in_ma2021))
  by_run_ma <- dplyr::bind_rows(lapply(names(sets_ma), function(s) {
    sets_ma[[s]] %>%
      tidyr::pivot_longer(c(ma2021, ours, biome_median, biome_mean), names_to = "estimate", values_to = "pred") %>%
      dplyr::group_by(run, estimate) %>%
      dplyr::filter(dplyr::n() >= min_points) %>%
      dplyr::group_modify(~ metrics_of(.x$obs, .x$pred, .x$w)) %>%
      dplyr::ungroup() %>%
      dplyr::mutate(response = "R:S", target_var = "root_shoot_ratio", set = s, .before = 1)
  }))
  publish_table(by_run_ma, "ma2021_by_run.csv")
  summ_ma <- by_run_ma %>%
    tidyr::pivot_longer(c(spearman, pearson_log, mae_log, bias_factor, nse, nse_w), names_to = "metric") %>%
    dplyr::group_by(set, estimate, metric) %>%
    dplyr::summarise(runs = dplyr::n(), n_median = stats::median(n), median = stats::median(value),
                     p05 = q(value, 0.05), p95 = q(value, 0.95), .groups = "drop")
  for (s in names(sets_ma)) {
    better <- by_run_ma %>%
      dplyr::filter(set == s) %>%
      dplyr::select(run, estimate, nse_w) %>%
      tidyr::pivot_wider(names_from = estimate, values_from = nse_w)
    message(s, ": runs with this study better than Ma (weighted NSE): ", sum(better$ours > better$ma2021, na.rm = TRUE),
            " of ", sum(!is.na(better$ours) & !is.na(better$ma2021)))
  }
  publish_table(summ_ma, "ma2021_summary.csv")
}

# check ----------------------------------------------------------------------
# expected: ours on all the test points of a run = the hold-out (MAE and
# weighted NSE, largest differences ~1e-15); products at the points in a
# plausible range in their unit (Lusk and Han ~1 to 5 m, Stocker hundreds to
# thousands of mm; never negative: a negative Lusk would mean the band scale
# was not applied); Han with at most 1 type per point; ratios near those of
# 01_products_at_sites.R (observed median ~0.26; Huang ~0.2 to 0.3 in
# forests); ISLSCP II D95 in m, steps of 0.1 m, roughly 0.3 to 3 m, at most
# of the 202 D95 sites (1 degree cells on the coast may be water). Ma 2021:
# 502 sites with a value; ~120 test points per run on the set of all the Ma
# points, ~12 outside its training data

chk <- po %>%
  dplyr::group_by(target_var, run) %>%
  dplyr::group_modify(~ metrics_of(.x$obs, .x$pred, .x$w_decluster)) %>%
  dplyr::ungroup() %>%
  dplyr::inner_join(dplyr::bind_rows(lapply(targets, function(t) {
    read_csv_pt(f_perf(t)) %>% dplyr::transmute(target_var = t, run, mae_test, nse_test_w)
  })), by = c("target_var", "run"))
message("runs compared with the hold-out: ", nrow(chk), "; largest difference of the MAE: ",
        signif(max(abs(chk$mae_log - chk$mae_test)), 3), "; of the weighted NSE: ",
        signif(max(abs(chk$nse_w - chk$nse_test_w)), 3))
message("products at the sites (unit of the product):")
print(pts_all %>%
        dplyr::filter(target_var %in% products$target_var) %>%
        dplyr::group_by(target_var) %>%
        dplyr::summarise(locations = dplyr::n(),
                         obs_median_unit = stats::median(to_unit(obs, dplyr::first(target_var))),
                         dplyr::across(dplyr::any_of(products$product),
                                       list(n = ~ sum(!is.na(.x)), median = ~ stats::median(.x, na.rm = TRUE),
                                            min = ~ suppressWarnings(min(.x, na.rm = TRUE)))),
                         .groups = "drop") %>%
        tidyr::pivot_longer(-c(target_var, locations, obs_median_unit), names_to = c("product", ".value"),
                            names_pattern = "^(.*)_(n|median|min)$") %>%
        dplyr::filter(n > 0),
      n = Inf, width = Inf)
message("Han: plant functional types per point")
print(table(rd$han_n_pft))
print(sort(table(rd$han_pft), decreasing = TRUE))
message("Lusk inside its own AOA: ", sum(rd$lusk_in_own_aoa & !is.na(rd$lusk), na.rm = TRUE), " of ",
        sum(!is.na(rd$lusk)))
message("ours against the products (medians over the runs; positive d = ours better):")
print(paired %>%
        dplyr::select(response, set, product, runs, n_median, d_spearman_median, d_spearman_share_ours_better,
                      d_mae_median, d_mae_share_ours_better, d_nse_w_median, d_nse_w_share_ours_better),
      n = Inf, width = Inf)
message("common set, each estimate (medians over the runs):")
print(summ %>%
        dplyr::filter(set == "common") %>%
        dplyr::select(response, estimate, runs, n_median, spearman_median, mae_log_median, bias_factor_median,
                      nse_w_median),
      n = Inf, width = Inf)
if (!is.null(summ_ma)) {
  print(summ_ma %>%
          dplyr::filter(metric %in% c("nse_w", "bias_factor", "spearman", "mae_log")) %>%
          dplyr::arrange(set, metric, estimate),
        n = Inf, width = Inf)
}
message("results: ", paths$tables)
message("elapsed: ", format(Sys.time() - t1))
