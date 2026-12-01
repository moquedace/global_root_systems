rm(list = ls()); gc()

# forest root carbon of this study as the sum of the cell medians of the
# root:shoot map, the total of the article: its 5-95 % interval, inside and
# outside the area of applicability, the belowground fraction, its
# differences from the IPCC Tier 1 (expanded and strict), Spawn et al. 2020
# and Huang et al. 2021 by region and country, the named regions of the text
# (Russia, DR Congo, Canada, the boreal forest, the African tropical
# rainforest zone) and one long table of the key numbers; no figure
#
# Why: in round 1 of the co-authors (2026-12-01) the total moved from the
# sum of the lognormal means of the cells (69.5 Pg C) to the sum of the cell
# medians (52.0 Pg C). The stock test of 05_carbon_at_sites.R, a ratio of
# sums, sum(ratio x measured AGB) / sum(measured BGB) over the forest test
# points of the 100 runs, gives 1.01 (0.94 to 1.12) for the median and 1.15
# (1.05 to 1.36) for the mean, about the 1.17 of the expanded Tier 1. Every
# carbon number of the text is therefore made again by the median, with the
# machinery of the mean, which is kept beside it (sensitivity). Each rule is
# the rule of the script it copies:
# - pass over the 250 m grid: that of 06_carbon_interval.R (ESA tree
#   classes, Spawn AGB, the COG of the ratio, blocks of 512 x 17,408 cells,
#   the keys pixel of the print grid x WWF biome x AOA of the ratio), with a
#   second set of sums beside w_k = A exp(median + sd^2 / 2) s^k:
#   m_k = A exp(median) s^k, s = (q95 - q05) / (2 x 1.645). The w_k are
#   made again only to check the pass against n8_interval_sums.parquet of
#   06_carbon_interval.R pixel by pixel (same cells, same inputs: equal sums)
# - interval: that of 06_carbon_interval.R unchanged (the four covariance
#   fits; cells of 0.5 degree centred on the centroid of w1, the same
#   geometry for both estimators; C(h)^k averaged inside a cell by Monte
#   Carlo with its seed; the error growing with the distance to the nearest
#   ratio site by the factors of 03_modeling/06_error_with_distance.R;
#   lognormal 5 and 95 %), run on the median and the mean sums together (the
#   mean rows must equal n8_bgb_interval.csv and
#   n8_bgb_interval_distance.csv). Error model of the median: the error of a
#   cell is a mean-one lognormal factor on its median BGB,
#   Cov(A_i R_i, A_j R_j) = A_i m_i A_j m_j (exp(s_i s_j C(h)) - 1), the
#   formula of the mean with the median in its place; so the sum of the
#   medians is the centre (expected value) of its interval, which is what the
#   stock test supports (ratio of sums 1.01). As for the mean, the total is
#   the mean of the lognormal of the interval
# - areas of the interval: those of 06_carbon_interval.R (globe, inside and
#   outside the AOA of the ratio, WWF biomes 1-14) and Russia, DR Congo and
#   Canada (pixels of the print grid by the country of their centre, as the
#   countries of 07_carbon_regions.R; border pixels whole to one country)
# - differences: those of 07_carbon_regions.R (strata sums of
#   04_carbon_sums.R, ESA forest, JRC origin; each comparison on the domain
#   of the other estimate; IPCC Monte Carlo of 10,000 draws with the seed of
#   04_carbon_sums.R; the sd of this study by biome from the interval, error
#   growing with distance, main fit, scaled to the domain, drawn independent
#   with the seed of 07_carbon_regions.R; countries on the print grid), for
#   the median and for the mean (the mean rows must equal
#   carbon_regional_summary.csv and carbon_regional_countries_summary.csv).
#   Added: the combined uncertainty of the global difference (sd of the
#   globe), drawn as the biomes. Judged with both uncertainties only where
#   the interval has the area (the globe and the 14 biomes: 98 Lakes, 99
#   Rock and Ice and no biome are not judged, beyond_both NA), as in
#   07_carbon_regions.R
# - named regions: Russia, DR Congo and Canada (countries of
#   07_carbon_regions.R, with the interval of this study over the country
#   and "beyond ours" = the other estimate outside it; the print grid keeps
#   no strata, so no IPCC Monte Carlo there), the boreal biome (WWF 6; IPCC
#   Monte Carlo and combined uncertainty), the tropical rainforest zone of
#   Africa as a continent x FAO zone region (all biomes; IPCC Monte Carlo)
#   and as in figure 5d (biome 1, IPCC zone "Tropical Rainforest", the region
#   of n8_tropics_by_continent.csv)
# - belowground fraction: BGB / (AGB + BGB) with the AGB each estimate
#   covers; the bounds of this study from its interval (error growing with
#   distance, main fit), those of the IPCC from its Monte Carlo
# - stock test: read from ratio_inventory_summary.csv
#   (05_carbon_at_sites.R) into the table of key numbers, not computed again
# The labels inside the tables keep the numbers of the working scripts of
# the article's run, so the tables are those of the article: 28 = the
# spatial hold-out (03_modeling/03_spatial_holdout.R), 53 =
# 04_carbon_sums.R, 57 and 60 = 06_carbon_interval.R, 62 =
# 07_carbon_regions.R, 68 = 03_modeling/06_error_with_distance.R, 85 =
# 05_carbon_at_sites.R.
#
# usage: source() it, after 04_carbon_sums.R, 05_carbon_at_sites.R,
#   06_carbon_interval.R and 07_carbon_regions.R. A block of the pass
#   already made is kept unless overwrite is TRUE; with reuse_interval TRUE,
#   an n8_bgb_interval_median.csv written by a former run is read instead of
#   computed again (the interval does not depend on the differences)
# cost: the pass as that of 06_carbon_interval.R (5-10 min with 28
#   processes; the reading of the grid dominates), the interval with twice
#   its areas (the double sum, ~45 min with 28 processes), the differences
#   twice those of 07_carbon_regions.R (~5 min); ~20-25 GB of RAM at the peak
#   of the interval (the W matrices of 40 columns in each process)
#
# inputs:
#   paths$outputs/n8_layers/esa_lc_2010_250m.tif (02_carbon_layers.R);
#     paths$stack/biomass_agb_carbon_2010.tif; file_cog("root_shoot_ratio");
#     file_aoa("root_shoot_ratio"); paths$figures/data/biome_250m.tif
#     (scripts/04_prediction/03_map_sample.R)
#   paths$figures/data/n8_interval_sums.parquet (06_carbon_interval.R, check
#     of the pass), n8_print_sums.parquet (04_carbon_sums.R)
#   paths$tables/n8_residual_variogram_fit.csv, n8_bgb_interval.csv,
#     n8_bgb_interval_distance.csv (06_carbon_interval.R);
#     error_by_distance.csv (03_modeling/06_error_with_distance.R);
#     holdout_location_biomes.csv (03_modeling/05_holdout_metrics.R);
#     n8_strata_sums.csv, n8_bgb_global.csv (04_carbon_sums.R);
#     n8_ipcc_table44.csv, n8_ipcc_lookup_rows.csv (03_ipcc_lookup.R);
#     carbon_regional_summary.csv, carbon_regional_countries_summary.csv
#     (07_carbon_regions.R); ratio_inventory_summary.csv
#     (05_carbon_at_sites.R)
#   file_countries (00_config.R; Natural Earth countries, fields name and
#     continent)
# outputs (paths$tables; sep ";", decimal ",", UTF-8 BOM; Pg C):
#   paths$figures/data/n8_interval_sums_median.parquet  pid, row, col,
#     biome_code, aoa, x, y, n, agb, w0 ... w12 (mean), m0 ... m12 (median),
#     Mg C
#   n8_bgb_interval_median.csv          estimator x error model x covariance
#                                       fit x area: cells, total, sd, 5-95 %
#                                       (lognormal and normal), convergence
#   carbon_median_regional_summary.csv  estimator x comparison x grouping, as
#                                       carbon_regional_summary.csv
#   carbon_median_regional_by_region.csv  every region (global rows kept)
#   carbon_median_countries.csv         countries, both estimators
#   carbon_median_countries_summary.csv  sums over the countries
#   carbon_median_named_regions.csv     Russia, DR Congo, Canada, boreal and
#                                       the African rainforest zone
#   carbon_median_totals.csv            the key numbers in one long table
#                                       (totals and intervals, inside and
#                                       outside the AOA, fraction, global
#                                       differences, sums of the absolute
#                                       differences, biomes told apart, stock
#                                       test)
#   and the blocks of the pass in paths$outputs/n8_layers/blocks_carbon_median/
# supports: Abstract and Results (52 Pg C, 41 to 65, 18 % of forest biomass;
#   a quarter below the expanded IPCC with both uncertainties, a quarter
#   below the strict IPCC on its domain, 31 % below Spawn, not told apart
#   from Huang; 79 % of the total inside the AOA; 12 of the 19 Pg C in the
#   tropical moist forests and 3 in the tropical savannas, the boreal forests
#   less than one-tenth; seven biomes with almost two-thirds of the AGB told
#   apart, almost none of the difference cancelling; the African tropical
#   rainforest zone, three times our carbon in the IPCC, 7 Pg C); Discussion
#   (18 % of forest biomass, against 23 % of the default values); Fig. 5a
#   (whisker of this study) and 5d (this study); Methods "Forest root carbon"
#   (the median as the estimate; differences with both uncertainties);
#   Supplementary Note 4 (52.0 Pg C, 40.7 to 65.1, 41.0 inside and 11.0
#   outside the AOA; declustered 48.8 to 55.4; against the expanded IPCC
#   -19.0, -37.0 to -2.2, sums of the absolute differences 21.6 by biome and
#   22.1 by continent and zone; strict -14.2, -29.7 to -0.05, -27 % and
#   -25 %; Spawn -23.0, -35.5 to -10.7; Huang -7.4, -19.6 to 4.6; seven
#   biomes with 64 % of the AGB; tropical moist forests 22.3 against 34.3,
#   -12.0, -24.1 to -1.4; boreal 10.8 and 9.9, 15.7 by the mean; Russia 9.5
#   and Canada 4.7 against 8.9 and 5.1, DR Congo 2.7 against 7.7; by the
#   mean, -1.5 Pg C, -23.3 to 19.3, and four small biomes told apart)

library(terra)
library(dplyr)
library(tidyr)
library(readr)
library(tibble)
library(arrow)

source(file.path(getOption("root_systems.root", "."), "scripts/00_config.R"))
source(file.path(project_root, "scripts/functions/roots_figure.R"))
source(file.path(project_root, "scripts/functions/carbon.R"))

options(scipen = 999)

# settings ---------------------------------------------------------------------

overwrite <- FALSE
# TRUE: read the interval written by a former run of this script; FALSE, or
# no such table: compute it
reuse_interval <- TRUE
n_workers <- min(n_cores, 28)
block_rows <- 512
block_cols <- 17408
gdal_cache_mb <- 256
cell_ha <- 6.25
k_max <- 12
z95 <- stats::qnorm(0.95)
target <- "root_shoot_ratio"
print_grid <- c(2595, 1147)
# interval (06_carbon_interval.R)
dist_breaks <- c(0, 50, 100, 200, 400, 800, 1600, Inf)
dist_labels <- c("< 50", "50-100", "100-200", "200-400", "400-800", "800-1600", ">= 1600")
cell_deg <- 0.5
chunk <- 200
n_mc <- 4000
seed_iv <- 20261118
earth_km <- 6371.0088
# the labels of the error models of the published interval tables
err_const <- "constant (test points of the 28)"
err_dist <- "growing with distance (factors of the 68)"
# differences (07_carbon_regions.R)
mask_main <- "esa"
n_sim <- 10000
seed_mc <- 20261118
seed_ours <- 20261123
interval_version <- "main (equal weights)"
declustered_version <- "declustered"
named_countries <- c("Russia", "Dem. Rep. Congo", "Canada")
# the two estimators of this study: column of the strata sums of
# 04_carbon_sums.R and prefix of the sums of the pass (in the print grid of
# 04_carbon_sums.R the median is bgb_ours and the mean bgb_ours_mean)
est_info <- tibble::tribble(
  ~estimator, ~strata_col,     ~sum_prefix,
  "median",   "bgb_ours_med",  "m",
  "mean",     "bgb_ours_mean", "w"
)
dir_n8 <- file.path(paths$outputs, "n8_layers")
dir_blocks <- file.path(dir_n8, "blocks_carbon_median")
dir_data <- file.path(paths$figures, "data")
f_in <- c(esa = file.path(dir_n8, "esa_lc_2010_250m.tif"),
          spawn_agb = file.path(paths$stack, "biomass_agb_carbon_2010.tif"),
          aoa_rs = file_aoa(target),
          rs = file_cog(target),
          biome = file.path(dir_data, "biome_250m.tif"))
f_sums_mean <- file.path(dir_data, "n8_interval_sums.parquet")
f_out <- file.path(dir_data, "n8_interval_sums_median.parquet")
f_fit <- file.path(paths$tables, "n8_residual_variogram_fit.csv")
f_err <- file.path(paths$tables, "error_by_distance.csv")
f_loc <- file.path(paths$tables, "holdout_location_biomes.csv")
f_iv_const <- file.path(paths$tables, "n8_bgb_interval.csv")
f_iv_dist <- file.path(paths$tables, "n8_bgb_interval_distance.csv")
f_iv_out <- file.path(paths$tables, "n8_bgb_interval_median.csv")
f_strata <- file.path(paths$tables, "n8_strata_sums.csv")
f_t44 <- file.path(paths$tables, "n8_ipcc_table44.csv")
f_rows <- file.path(paths$tables, "n8_ipcc_lookup_rows.csv")
f_global <- file.path(paths$tables, "n8_bgb_global.csv")
f_reg_mean <- file.path(paths$tables, "carbon_regional_summary.csv")
f_ctry_mean <- file.path(paths$tables, "carbon_regional_countries_summary.csv")
f_inv <- file.path(paths$tables, "ratio_inventory_summary.csv")
f_print <- file.path(dir_data, "n8_print_sums.parquet")
f_countries <- file_countries

ensure_dir(dir_blocks)
stop_if_missing(c(f_in, f_sums_mean, f_fit, f_err, f_loc, f_iv_const, f_iv_dist, f_strata, f_t44, f_rows, f_global,
                  f_reg_mean, f_ctry_mean, f_inv, f_print, f_countries))

pg <- function(x) x / 1e9
q <- function(x, p) stats::quantile(x, p, names = FALSE, na.rm = TRUE)
# a table rounded to 4 decimals and written; the rounded table is returned,
# so the differences read the interval as 07_carbon_regions.R reads that of
# 06_carbon_interval.R (from the written table)
write_table_rounded <- function(x, name) {
  x <- x %>% dplyr::mutate(dplyr::across(tidyselect::where(is.double), ~ round(.x, 4)))
  write_table(x, name, na = "")
  invisible(x)
}
# great-circle distances (km), as 06_carbon_interval.R (the matrix first in
# pmin, which keeps the attributes of its first argument)
hav_mat <- function(lat1, lon1, lat2, lon2) {
  r <- pi / 180
  dlat <- outer(lat1 * r, lat2 * r, "-")
  dlon <- outer(lon1 * r, lon2 * r, "-")
  a <- sin(dlat / 2)^2 + outer(cos(lat1 * r), cos(lat2 * r)) * sin(dlon / 2)^2
  2 * earth_km * asin(pmin(sqrt(a), 1))
}
hav <- function(lat1, lon1, lat2, lon2) {
  r <- pi / 180
  a <- sin((lat2 - lat1) * r / 2)^2 + cos(lat1 * r) * cos(lat2 * r) * sin((lon2 - lon1) * r / 2)^2
  2 * earth_km * asin(pmin(1, sqrt(a)))
}
cov_of <- function(f, h) f$c1 * exp(-h / f$a1_km) + f$c2 * exp(-h / f$a2_km)

# pass over the 250 m grid (06_carbon_interval.R, with the medians) ------------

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
    # pixel of the print grid of the cells of the block (positions i), as
    # 04_carbon_sums.R and 06_carbon_interval.R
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
      q4 <- rd(f_in[["rs"]], lyr = lyr_rs)[i, , drop = FALSE]
      ok <- stats::complete.cases(q4)
      res$n_no_rs <- sum(!ok)
      if (any(ok)) {
        i <- i[ok]
        q4 <- q4[ok, , drop = FALSE]
        biome <- rd(f_in[["biome"]])[i]
        aoa <- rd(f_in[["aoa_rs"]], lyr = lyr_aoa)[i]
        agb_mg <- agb[i] * cell_ha
        bi <- match(biome, biome_codes)
        bi[is.na(bi)] <- 1L
        aoa_s <- ifelse(is.na(aoa), 2L, as.integer(aoa))
        key <- (pid_of(i) - 1) * (n_bi * 3) + (bi - 1) * 3 + aoa_s + 1
        s <- (q4[, 4] - q4[, 3]) / (2 * z95)
        # the sums of the mean of the cell (as 06_carbon_interval.R) and of
        # its median, one set at a time (the same key and order of rows in
        # each rowsum, so the columns line up; the two matrices together
        # would double the memory of a forest block)
        sum_k <- function(base, prefix) {
          x <- vapply(0:k_max, function(k) base * s^k, numeric(length(base)))
          if (is.null(dim(x))) x <- matrix(x, nrow = 1)
          colnames(x) <- paste0(prefix, 0:k_max)
          rowsum(x, key, reorder = FALSE)
        }
        sm <- rowsum(cbind(n = 1, agb = agb_mg), key, reorder = FALSE)
        sw <- sum_k(agb_mg * exp(q4[, 1] + q4[, 2]^2 / 2), "w")
        smm <- sum_k(agb_mg * exp(q4[, 1]), "m")
        if (!identical(rownames(sm), rownames(sw)) || !identical(rownames(sm), rownames(smm))) {
          stop("keys of the sums out of line")
        }
        res$sums <- data.frame(key = as.numeric(rownames(sm)), sm, sw, smm, check.names = FALSE)
      }
    }
    saveRDS(res, paste0(out, "_part"))
    if (file.exists(out)) file.remove(out)
    if (!file.rename(paste0(out, "_part"), out)) stop("could not rename ", out)
    "done"
  }, error = function(e) paste("error:", conditionMessage(e)))
  tibble::tibble(block = b$block, status = status)
}

jobs <- lapply(seq_len(nrow(blocks)), function(k) as.list(blocks[k, ]))
n_proc <- min(n_workers, length(jobs))
message(format(Sys.time(), "%H:%M:%S"), " pass: ", length(jobs), " blocks of ", block_rows, " x ", block_cols,
        " cells (", n_proc, " processes)")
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
aoa_k <- k0 %% 3
k1 <- k0 %/% 3
bi_k <- k1 %% n_bi + 1
pid_k <- k1 %/% n_bi + 1
px_h <- nr / print_grid[2]
px_w <- nc / print_grid[1]
d <- tibble::tibble(pid = pid_k, row = (pid_k - 1) %/% print_grid[1] + 1, col = (pid_k - 1) %% print_grid[1] + 1,
                    biome_code = biome_codes[bi_k], aoa = c("outside", "inside", "no prediction")[aoa_k + 1]) %>%
  dplyr::mutate(x = grid$xmin + (col - 0.5) * px_w * grid$res, y = grid$ymax - (row - 0.5) * px_h * grid$res) %>%
  dplyr::bind_cols(tibble::as_tibble(S))
rm(all_sums, S, parts)
gc(verbose = FALSE)
arrow::write_parquet(d, f_out)
wcols <- paste0("w", 0:k_max)

# the pass against 06_carbon_interval.R, pixel by pixel: the mean sums must be
# equal
s_mean <- arrow::read_parquet(f_sums_mean,
                              col_select = dplyr::all_of(c("pid", "biome_code", "aoa", "n", "agb", wcols)))
cmp_mean <- d %>%
  dplyr::select(pid, biome_code, aoa, n, agb, dplyr::all_of(wcols)) %>%
  dplyr::full_join(s_mean, by = c("pid", "biome_code", "aoa"), suffix = c("", "_mean"))
rel_pass <- vapply(c("n", "agb", wcols), function(cn) {
  a <- cmp_mean[[cn]]
  b <- cmp_mean[[paste0(cn, "_mean")]]
  if (anyNA(a) || anyNA(b)) return(Inf)
  max(abs(a - b) / pmax(abs(b), 1))
}, numeric(1))
pass_rows <- c(here = nrow(d), interval_sums = nrow(s_mean), joined = nrow(cmp_mean))
rm(s_mean, cmp_mean)
gc(verbose = FALSE)
if (max(rel_pass) > 1e-6) {
  print(rel_pass)
  stop("the pass does not reproduce the sums of 06_carbon_interval.R (above; rows ",
       paste(names(pass_rows), pass_rows, collapse = ", "), "): did the inputs change?")
}

# countries of the pixels of the print grid (07_carbon_regions.R) --------------

pgd <- arrow::read_parquet(f_print, col_select = c("pid", "x", "y", "agb", "bgb_ours", "bgb_ours_mean", "agb_strict",
                                                   "bgb_strict", "agb_exp", "bgb_exp", "bgb_spawn", "agb_huang",
                                                   "bgb_huang", "agbh_huang")) %>%
  dplyr::filter(agb > 0)
ctry <- terra::makeValid(terra::vect(f_countries))
pv <- terra::project(terra::vect(as.data.frame(pgd[, c("x", "y")]), geom = c("x", "y"), crs = grid$crs),
                     "EPSG:4326")
ex <- terra::extract(ctry[, c("name", "continent")], pv)
id_col <- names(ex)[1]
ex <- ex[!duplicated(ex[[id_col]]), ]
ex <- ex[order(ex[[id_col]]), ]
if (nrow(ex) != nrow(pgd)) stop("country extraction: one row per pixel expected")
pgd$country <- ex$name
pgd$continent_ne <- ex$continent
pgd$by_nearest <- is.na(pgd$country)
if (any(pgd$by_nearest)) {
  kk <- which(pgd$by_nearest)
  nrst <- terra::nearest(pv[kk], ctry)
  pgd$country[kk] <- ctry$name[nrst$to_id]
  pgd$continent_ne[kk] <- ctry$continent[nrst$to_id]
}
miss_ctry <- setdiff(named_countries, pgd$country)
if (length(miss_ctry) > 0) stop("countries not found in the Natural Earth layer: ", paste(miss_ctry, collapse = ", "))
d$country <- pgd$country[match(d$pid, pgd$pid)]

# interval (06_carbon_interval.R, on the median and the mean sums) -------------

if (reuse_interval && file.exists(f_iv_out)) {
  iv_pub <- read_csv_pt(f_iv_out)
  message(basename(f_iv_out), " of a former run read (reuse_interval TRUE; ", nrow(iv_pub), " rows)")
} else {
  ll <- terra::crds(terra::project(terra::vect(cbind(d$x, d$y), crs = grid$crs), "EPSG:4326"))
  d$lon <- ll[, 1]
  d$lat <- ll[, 2]
  d$cell <- paste(floor(d$lat / cell_deg), floor(d$lon / cell_deg))
  biomes <- sort(unique(stats::na.omit(d$biome_code[d$biome_code <= 14])))
  area_tab <- tibble::tibble(
    area = c("globe", "inside the AOA", "outside the AOA", biome_label_short[biomes], paste0("country: ", named_countries)),
    kind = c("globe", "aoa", "aoa", rep("biome", length(biomes)), rep("country", length(named_countries))),
    key = c("", "inside", "outside", as.character(biomes), named_countries)
  )
  in_area <- function(k) {
    switch(area_tab$kind[k],
           globe = rep(TRUE, nrow(d)),
           aoa = d$aoa %in% area_tab$key[k],
           biome = d$biome_code %in% as.numeric(area_tab$key[k]),
           country = d$country %in% area_tab$key[k])
  }
  sel <- lapply(seq_len(nrow(area_tab)), in_area)
  # one column of W per estimator x area
  col_tab <- tidyr::expand_grid(estimator = est_info$estimator, a = seq_len(nrow(area_tab))) %>%
    dplyr::mutate(area = area_tab$area[a],
                  prefix = est_info$sum_prefix[match(estimator, est_info$estimator)])
  n_areas <- nrow(col_tab)
  cells <- sort(unique(d$cell))
  ci <- match(d$cell, cells)
  n_cells <- length(cells)
  # centre of each cell: centroid of the mean w1 on the sphere (as
  # 06_carbon_interval.R), the same for both estimators
  v3 <- cbind(cos(d$lat * pi / 180) * cos(d$lon * pi / 180), cos(d$lat * pi / 180) * sin(d$lon * pi / 180),
              sin(d$lat * pi / 180)) * d$w1
  c3 <- rowsum(v3, ci, reorder = TRUE)
  c_lat <- atan2(c3[, 3], sqrt(c3[, 1]^2 + c3[, 2]^2)) * 180 / pi
  c_lon <- atan2(c3[, 2], c3[, 1]) * 180 / pi
  c_band <- as.integer(sub(" .*$", "", cells))
  # W_k by cell and column: a list of k_max + 1 matrices (cells x columns)
  W <- lapply(0:k_max, function(k) {
    vapply(seq_len(n_areas), function(j) {
      s <- sel[[col_tab$a[j]]]
      v <- numeric(n_cells)
      if (!any(s)) return(v)
      x <- rowsum(d[[paste0(col_tab$prefix[j], k)]][s], ci[s], reorder = TRUE)
      v[as.integer(rownames(x))] <- x[, 1]
      v
    }, numeric(n_cells))
  })
  rm(sel, v3)
  total_col <- colSums(W[[1]])
  cells_col <- colSums(W[[1]] > 0)
  # error growing with distance: distance of each cell centre to the nearest
  # ratio site, its class and the factor of the error by distance
  rs_loc <- read_csv_pt(f_loc) %>% dplyr::filter(target_var == target)
  d_near <- numeric(n_cells)
  for (ch in split(seq_len(n_cells), ceiling(seq_len(n_cells) / 2000))) {
    d_near[ch] <- apply(hav_mat(c_lat[ch], c_lon[ch], rs_loc$latitude, rs_loc$longitude), 1, min)
  }
  fe <- read_csv_pt(f_err) %>%
    dplyr::filter(target_var == target, group %in% dist_labels) %>%
    dplyr::arrange(match(group, dist_labels))
  if (nrow(fe) != length(dist_labels) || !"var_z_factor" %in% names(fe) || anyNA(fe$var_z_factor)) {
    stop("error_by_distance.csv without var_z_factor for every distance class of the ratio")
  }
  # a class without test points from >= 10 blocks takes the factor of the
  # class below it
  f_cls <- fe$var_z_factor
  for (j in seq_along(f_cls)) if (!isTRUE(as.logical(fe$enough_blocks[j]))) f_cls[j] <- if (j > 1) f_cls[j - 1] else 1
  cell_class <- cut(d_near, dist_breaks, labels = FALSE, right = FALSE)
  f_cell <- f_cls[cell_class]
  W2 <- lapply(seq_along(W), function(j) W[[j]] * f_cell^((j - 1) / 2))
  message(format(Sys.time(), "%H:%M:%S"), " ", nrow(d), " rows in ", n_cells, " cells of ", cell_deg, " degree; ",
          n_areas, " columns (estimator x area)")

  # the four fits of the correlogram, as written (06_carbon_interval.R)
  fits <- read_csv_pt(f_fit)
  n_v <- nrow(fits)
  # average of C(h)^k over random pairs of points of one cell, by latitude
  # band (the seed of 06_carbon_interval.R)
  set.seed(seed_iv)
  bands <- sort(unique(c_band))
  within <- array(NA_real_, c(n_v, length(bands), k_max), dimnames = list(fits$version, bands, NULL))
  within_short1 <- within_long1 <- numeric(length(bands))
  for (bk in seq_along(bands)) {
    lat0 <- bands[bk] * cell_deg
    rl <- function() asin(stats::runif(n_mc, sin(lat0 * pi / 180), sin((lat0 + cell_deg) * pi / 180))) * 180 / pi
    h <- hav(rl(), stats::runif(n_mc, 0, cell_deg), rl(), stats::runif(n_mc, 0, cell_deg))
    for (v in seq_len(n_v)) {
      cv <- cov_of(fits[v, ], h)
      for (k in seq_len(k_max)) within[v, bk, k] <- mean(cv^k)
    }
    within_short1[bk] <- mean(fits$c1[1] * exp(-h / fits$a1_km[1]))
    within_long1[bk] <- mean(fits$c2[1] * exp(-h / fits$a2_km[1]))
  }
  band_of_cell <- match(c_band, bands)

  # double sum over the cells, in chunks of rows, in parallel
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
        W1 <- W[[2]]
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
  var_short1 <- Reduce(`+`, lapply(vparts, `[[`, "vs"))
  var_long1 <- Reduce(`+`, lapply(vparts, `[[`, "vl"))
  rm(vparts)
  fact <- factorial(seq_len(k_max))

  # one table per error model, as 06_carbon_interval.R (the lognormal with
  # the total as its mean; the normal beside it; the convergence of the
  # series)
  interval_tab <- function(vk_arr, error_model, with_share) {
    var_tot <- apply(vk_arr, c(1, 2), function(x) sum(x / fact))
    last_share <- apply(vk_arr, c(1, 2), function(x) (x[k_max] / fact[k_max]) / sum(x / fact))
    tidyr::expand_grid(v = seq_len(n_v), j = seq_len(n_areas)) %>%
      dplyr::mutate(estimator = col_tab$estimator[j], error_model = error_model, version = fits$version[v],
                    area = col_tab$area[j], cells = cells_col[j],
                    total_pgc = total_col[j] / 1e9,
                    sd_pgc = sqrt(pmax(var_tot[cbind(v, j)], 0)) / 1e9,
                    rel_sd_pct = 100 * sd_pgc / total_pgc,
                    sl = sqrt(log(1 + (sd_pgc / total_pgc)^2)),
                    p05_pgc = total_pgc * exp(-sl^2 / 2 - z95 * sl),
                    p95_pgc = total_pgc * exp(-sl^2 / 2 + z95 * sl),
                    p05_normal = total_pgc - z95 * sd_pgc,
                    p95_normal = total_pgc + z95 * sd_pgc,
                    series_last_term = last_share[cbind(v, j)],
                    short_share_k1 = if (with_share) {
                      ifelse(v == 1, var_short1[j] / (var_short1[j] + var_long1[j]), NA_real_)
                    } else NA_real_) %>%
      dplyr::select(-v, -j, -sl)
  }
  iv_tab <- dplyr::bind_rows(interval_tab(var_k, err_const, TRUE), interval_tab(var_k2, err_dist, FALSE))
  iv_pub <- write_table_rounded(iv_tab, "n8_bgb_interval_median.csv")
  rm(W, W2)
}
# the mean rows against 06_carbon_interval.R (written tables, 4 decimals)
iv_mean <- dplyr::bind_rows(read_csv_pt(f_iv_const) %>% dplyr::mutate(error_model = err_const),
                            read_csv_pt(f_iv_dist)) %>%
  dplyr::select(error_model, version, area, cells, total_pgc, sd_pgc, p05_pgc, p95_pgc)
cmp_iv <- iv_pub %>%
  dplyr::filter(estimator == "mean") %>%
  dplyr::select(error_model, version, area, cells, total_pgc, sd_pgc, p05_pgc, p95_pgc) %>%
  dplyr::inner_join(iv_mean, by = c("error_model", "version", "area"), suffix = c("", "_mean"))
dev_iv <- max(abs(c(cmp_iv$cells - cmp_iv$cells_mean, cmp_iv$total_pgc - cmp_iv$total_pgc_mean,
                    cmp_iv$sd_pgc - cmp_iv$sd_pgc_mean, cmp_iv$p05_pgc - cmp_iv$p05_pgc_mean,
                    cmp_iv$p95_pgc - cmp_iv$p95_pgc_mean)))
gc(verbose = FALSE)

# differences (07_carbon_regions.R, for the median and the mean) --------------

st <- readr::read_csv2(f_strata, col_types = readr::cols(
  .default = "d", mask = "c", gez_name = "c", zone_ipcc = "c", continent = "c", origin_name = "c", leaf_name = "c",
  agb_class = "c", strict_rows = "c", expanded_rows = "c", biome = "c", aoa = "c",
  combo_id = "i", gez = "i", cont = "i", biome_code = "i")) %>%
  dplyr::filter(mask == mask_main) %>%
  dplyr::mutate(huang_on_spawn = ifelse(agbh_huang > 0, agb_huang * bgb_huang / agbh_huang, 0),
                agb_huang_cov = ifelse(agbh_huang > 0, agb_huang, 0))
t44 <- readr::read_csv2(f_t44, col_types = readr::cols(
  .default = "c", row = "i", r = "d", unc = "d", unc_lo = "d", unc_hi = "d"))
rw <- readr::read_csv2(f_rows, col_types = readr::cols(combo_id = "i", version = "c", row = "i", weight = "d"))
if (anyNA(st$agb) || anyNA(st$bgb_ours_mean) || anyNA(st$bgb_ours_med)) stop("strata sums with NA")

# monte carlo of the IPCC (the code and seed of 04_carbon_sums.R and
# 07_carbon_regions.R)
set.seed(seed_mc)
t44$grp <- as.integer(factor(paste(round(t44$r, 3), t44$unc, t44$unc_type, t44$unc_lo, t44$unc_hi, t44$refs)))
grp <- t44[!duplicated(t44$grp), ]
grp <- grp[order(grp$grp), ]
cv <- ifelse(grp$unc_type == "default90", 0.9 / 1.96, grp$unc / grp$r)
sdlog <- ifelse(grp$unc_type == "range", (log(grp$unc_hi) - log(grp$unc_lo)) / (2 * 1.96), sqrt(log(1 + cv^2)))
if (anyNA(sdlog)) stop("an estimate of Table 4.4 without uncertainty")
F_draw <- sapply(sdlog, function(s) exp(stats::rnorm(n_sim, -s^2 / 2, s)))
R_draw <- F_draw[, t44$grp, drop = FALSE] * matrix(t44$r, nrow = n_sim, ncol = nrow(t44), byrow = TRUE)
strat_w <- function(version) {
  w <- rw[rw$version == version, ]
  M <- matrix(0, nrow = n8_n_combos, ncol = nrow(t44))
  M[cbind(w$combo_id, match(w$row, t44$row))] <- w$weight
  M
}
M_of <- list(strict = strat_w("strict"), expanded = strat_w("expanded"))

# per row: the AGB of the domain, this study by each estimator and the other
# estimate (Mg C); the domains of 07_carbon_regions.R
comparisons <- list(
  expanded = st %>% dplyr::filter(!is.na(expanded_r)) %>%
    dplyr::mutate(agb_dom = agb, ours_median = bgb_ours_med, ours_mean = bgb_ours_mean, other = agb * expanded_r),
  strict = st %>% dplyr::filter(!is.na(strict_r)) %>%
    dplyr::mutate(agb_dom = agb, ours_median = bgb_ours_med, ours_mean = bgb_ours_mean, other = agb * strict_r),
  spawn = st %>%
    dplyr::mutate(agb_dom = agb, ours_median = bgb_ours_med, ours_mean = bgb_ours_mean, other = bgb_spawn),
  huang = st %>% dplyr::filter(agb_huang_cov > 0) %>%
    dplyr::mutate(agb_dom = agb_huang_cov, ours_median = bgb_ours_med * agb_huang_cov / agb,
                  ours_mean = bgb_ours_mean * agb_huang_cov / agb, other = huang_on_spawn)
)
comp_label <- c(expanded = "IPCC Tier 1, expanded", strict = "IPCC Tier 1, strict (its domain)",
                spawn = "Spawn et al. 2020", huang = "Huang et al. 2021 (own ratio on the Spawn AGB)")
groupings <- list(
  global = function(x) rep("globe", nrow(x)),
  biome = function(x) ifelse(is.na(x$biome_code), "none", paste0(x$biome_code, " ", x$biome)),
  continent_zone = function(x) paste0(x$continent, " | ", x$gez_name),
  stratum_biome = function(x) paste0(x$combo_id, " | ", dplyr::coalesce(as.character(x$biome_code), "none"))
)

# sd of this study for the globe and by biome (interval above, error growing
# with distance, main fit, as written), scaled to the domain of a region
iv_main <- iv_pub %>% dplyr::filter(error_model == err_dist, version == interval_version)
# biomes with an interval of this study: only these are judged with both
# uncertainties (98 Lakes, 99 Rock and Ice and no biome would take an sd of 0
# and be judged on the other estimate alone)
iv_biomes <- match(intersect(iv_main$area, biome_label_short), biome_label_short)
ours_sd_of <- function(gn, e, reg) {
  col <- est_info$strata_col[est_info$estimator == e]
  ive <- iv_main %>% dplyr::filter(estimator == e)
  if (gn == "global") {
    return(ive$sd_pgc[ive$area == "globe"] * 1e9 * reg$ours / sum(st[[col]]))
  }
  sd_b <- ive %>%
    dplyr::filter(area %in% biome_label_short) %>%
    dplyr::transmute(biome_code = match(area, biome_label_short), sd_iv = sd_pgc * 1e9)
  full_b <- st %>%
    dplyr::group_by(biome_code) %>%
    dplyr::summarise(ours_full = sum(.data[[col]]), .groups = "drop")
  x <- reg %>%
    dplyr::select(biome_code, ours) %>%
    dplyr::left_join(sd_b, by = "biome_code") %>%
    dplyr::left_join(full_b, by = "biome_code")
  dplyr::coalesce(x$sd_iv * x$ours / x$ours_full, 0)
}
# the interval of each estimator by biome against the strata (expected ~0)
chk_biome <- vapply(est_info$estimator, function(e) {
  col <- est_info$strata_col[est_info$estimator == e]
  a <- iv_main %>%
    dplyr::filter(estimator == e, area %in% biome_label_short) %>%
    dplyr::transmute(biome_code = match(area, biome_label_short), total_iv = total_pgc * 1e9) %>%
    dplyr::inner_join(st %>% dplyr::group_by(biome_code) %>% dplyr::summarise(full = sum(.data[[col]]), .groups = "drop"),
                      by = "biome_code")
  max(abs(a$total_iv / a$full - 1))
}, numeric(1))

by_region <- list()
summary_rows <- list()
for (cn in names(comparisons)) {
  dc <- comparisons[[cn]]
  is_ipcc <- cn %in% names(M_of)
  for (gn in names(groupings)) {
    dc$region <- groupings[[gn]](dc)
    reg0 <- dc %>%
      dplyr::group_by(region) %>%
      dplyr::summarise(agb_dom = sum(agb_dom), ours_median = sum(ours_median), ours_mean = sum(ours_mean),
                       other = sum(other), biome_code = dplyr::first(biome_code), .groups = "drop")
    K <- nrow(reg0)
    # the IPCC per region and draw, once for both estimators
    ipcc_draw <- NULL
    if (is_ipcc) {
      A <- matrix(0, nrow = n8_n_combos, ncol = K)
      a <- dc %>% dplyr::group_by(combo_id, region) %>% dplyr::summarise(agb = sum(agb), .groups = "drop")
      A[cbind(a$combo_id, match(a$region, reg0$region))] <- a$agb
      ipcc_draw <- R_draw %*% (t(M_of[[cn]]) %*% A)
      reg0$other_mc_mean <- colMeans(ipcc_draw)
      reg0$other_p05 <- apply(ipcc_draw, 2, q, 0.05)
      reg0$other_p95 <- apply(ipcc_draw, 2, q, 0.95)
      rm(A, a)
    }
    for (e in est_info$estimator) {
      reg <- reg0 %>%
        dplyr::mutate(ours = .data[[paste0("ours_", e)]]) %>%
        dplyr::select(-ours_median, -ours_mean) %>%
        dplyr::mutate(diff = ours - other)
      diff_draw <- NULL
      if (is_ipcc) {
        reg$beyond_ipcc <- reg$ours < reg$other_p05 | reg$ours > reg$other_p95
        diff_draw <- -sweep(ipcc_draw, 2, reg$ours, "-")
      }
      # this study and the other with their uncertainty: the globe and the
      # biomes (07_carbon_regions.R: the biomes only)
      comb_draw <- NULL
      if (gn %in% c("global", "biome")) {
        reg$ours_sd <- ours_sd_of(gn, e, reg)
        set.seed(seed_ours)
        ours_sim <- matrix(stats::rnorm(n_sim * K, rep(reg$ours, each = n_sim), rep(reg$ours_sd, each = n_sim)),
                           nrow = n_sim)
        comb_draw <- if (is_ipcc) ours_sim - (matrix(rep(reg$ours, each = n_sim), nrow = n_sim) - diff_draw) else
          sweep(ours_sim, 2, reg$other, "-")
        reg$diff_comb_p05 <- apply(comb_draw, 2, q, 0.05)
        reg$diff_comb_p95 <- apply(comb_draw, 2, q, 0.95)
        reg$beyond_both <- ifelse(gn == "global" | reg$biome_code %in% iv_biomes,
                                  reg$diff_comb_p05 > 0 | reg$diff_comb_p95 < 0, NA)
        rm(ours_sim)
      }
      by_region[[length(by_region) + 1]] <- reg %>%
        dplyr::mutate(estimator = e, comparison = cn, grouping = gn, .before = 1)
      s <- tibble::tibble(
        estimator = e, comparison = cn, comparison_label = unname(comp_label[cn]), grouping = gn, regions = K,
        agb_dom_pgc = pg(sum(reg$agb_dom)), agb_dom_share_pct = 100 * sum(reg$agb_dom) / sum(st$agb),
        ours_pgc = pg(sum(reg$ours)), other_pgc = pg(sum(reg$other)), diff_pgc = pg(sum(reg$diff)),
        diff_pct_of_other = 100 * sum(reg$diff) / sum(reg$other),
        sum_abs_diff_pgc = pg(sum(abs(reg$diff))), cancelled_pgc = pg(sum(abs(reg$diff)) - abs(sum(reg$diff))),
        sum_abs_share_of_ours_pct = 100 * sum(abs(reg$diff)) / sum(reg$ours),
        positive_pgc = pg(sum(reg$diff[reg$diff > 0])), negative_pgc = pg(sum(reg$diff[reg$diff < 0])))
      if (is_ipcc) {
        sa <- rowSums(abs(diff_draw))
        gd <- rowSums(diff_draw)
        s <- s %>% dplyr::mutate(
          mc_diff_p05_pgc = pg(q(gd, 0.05)), mc_diff_p95_pgc = pg(q(gd, 0.95)),
          mc_sum_abs_mean_pgc = pg(mean(sa)), mc_sum_abs_p05_pgc = pg(q(sa, 0.05)), mc_sum_abs_p95_pgc = pg(q(sa, 0.95)),
          regions_beyond_ipcc = sum(reg$beyond_ipcc),
          agb_beyond_ipcc_pct = 100 * sum(reg$agb_dom[reg$beyond_ipcc]) / sum(reg$agb_dom),
          sum_abs_diff_beyond_ipcc_pgc = pg(sum(abs(reg$diff[reg$beyond_ipcc]))))
      }
      if (!is.null(comb_draw)) {
        sc <- rowSums(abs(comb_draw))
        s <- s %>% dplyr::mutate(
          both_sum_abs_p05_pgc = pg(q(sc, 0.05)), both_sum_abs_p95_pgc = pg(q(sc, 0.95)),
          regions_beyond_both = sum(reg$beyond_both, na.rm = TRUE),
          agb_beyond_both_pct = 100 * sum(reg$agb_dom[which(reg$beyond_both)]) / sum(reg$agb_dom),
          sum_abs_diff_beyond_both_pgc = pg(sum(abs(reg$diff[which(reg$beyond_both)]))),
          regions_beyond_both_list = paste(reg$region[which(reg$beyond_both)], collapse = "; "))
      }
      summary_rows[[length(summary_rows) + 1]] <- s
      rm(diff_draw, comb_draw)
    }
    rm(ipcc_draw)
    gc(verbose = FALSE)
  }
  message(format(Sys.time(), "%H:%M:%S"), " ", cn, ": done")
}
summ <- dplyr::bind_rows(summary_rows)
write_table_rounded(summ, "carbon_median_regional_summary.csv")
reg_all <- dplyr::bind_rows(by_region)
regions_out <- reg_all %>%
  dplyr::mutate(dplyr::across(c(agb_dom, ours, other, diff, dplyr::any_of(c("other_mc_mean", "other_p05", "other_p95",
                                                                             "ours_sd", "diff_comb_p05",
                                                                             "diff_comb_p95"))), pg)) %>%
  dplyr::rename_with(~ paste0(.x, "_pgc"), dplyr::any_of(c("agb_dom", "ours", "other", "diff", "other_mc_mean",
                                                          "other_p05", "other_p95", "ours_sd", "diff_comb_p05",
                                                          "diff_comb_p95"))) %>%
  dplyr::select(-biome_code)
write_table_rounded(regions_out, "carbon_median_regional_by_region.csv")
# the mean rows against 07_carbon_regions.R
r_mean <- read_csv_pt(f_reg_mean)
cmp_cols <- c("diff_pgc", "sum_abs_diff_pgc", "mc_sum_abs_p05_pgc", "mc_sum_abs_p95_pgc", "regions_beyond_ipcc",
              "both_sum_abs_p05_pgc", "both_sum_abs_p95_pgc", "regions_beyond_both")
cmp_reg <- summ %>%
  dplyr::filter(estimator == "mean") %>%
  dplyr::select(comparison, grouping, dplyr::all_of(cmp_cols)) %>%
  dplyr::inner_join(r_mean %>% dplyr::select(comparison, grouping, dplyr::all_of(cmp_cols)),
                    by = c("comparison", "grouping"), suffix = c("", "_mean"))
dev_reg <- max(vapply(cmp_cols, function(cc) {
  x <- abs(cmp_reg[[cc]] - cmp_reg[[paste0(cc, "_mean")]])
  if (all(is.na(cmp_reg[[paste0(cc, "_mean")]]))) 0 else max(x[!is.na(cmp_reg[[paste0(cc, "_mean")]])])
}, numeric(1)))

# countries (print grid of 04_carbon_sums.R, as 07_carbon_regions.R) -----------

ctab <- pgd %>%
  dplyr::mutate(huang_own = ifelse(agbh_huang > 0, agb_huang * bgb_huang / agbh_huang, 0),
                agb_huang_cov = ifelse(agbh_huang > 0, agb_huang, 0),
                ratio_median = bgb_ours / agb, ratio_mean = bgb_ours_mean / agb) %>%
  dplyr::group_by(country, continent_ne) %>%
  # every new name differs from the inputs used after it: inside summarise a
  # new column is seen by the next arguments
  dplyr::summarise(pixels = dplyr::n(), pixels_by_nearest = sum(by_nearest),
                   median_all = sum(bgb_ours), median_on_expanded = sum(ratio_median * agb_exp),
                   median_on_strict = sum(ratio_median * agb_strict), median_on_huang = sum(ratio_median * agb_huang_cov),
                   mean_all = sum(bgb_ours_mean), mean_on_expanded = sum(ratio_mean * agb_exp),
                   mean_on_strict = sum(ratio_mean * agb_strict), mean_on_huang = sum(ratio_mean * agb_huang_cov),
                   expanded = sum(bgb_exp), strict = sum(bgb_strict), spawn = sum(bgb_spawn), huang = sum(huang_own),
                   agb_exp_dom = sum(agb_exp), agb_strict_dom = sum(agb_strict), agb_huang_dom = sum(agb_huang_cov),
                   agb_all = sum(agb), .groups = "drop") %>%
  dplyr::mutate(median_diff_expanded = median_on_expanded - expanded, median_diff_strict = median_on_strict - strict,
                median_diff_spawn = median_all - spawn, median_diff_huang = median_on_huang - huang,
                mean_diff_expanded = mean_on_expanded - expanded, mean_diff_strict = mean_on_strict - strict,
                mean_diff_spawn = mean_all - spawn, mean_diff_huang = mean_on_huang - huang,
                strict_share_pct = 100 * agb_strict_dom / agb_all) %>%
  dplyr::arrange(dplyr::desc(abs(median_diff_expanded)))
pgc_cols <- setdiff(names(ctab)[vapply(ctab, is.double, logical(1))],
                    c("pixels", "pixels_by_nearest", "strict_share_pct"))
ctab_pub <- ctab %>%
  dplyr::mutate(dplyr::across(dplyr::all_of(pgc_cols), pg)) %>%
  dplyr::rename_with(~ paste0(.x, "_pgc"), dplyr::all_of(pgc_cols))
write_table_rounded(ctab_pub, "carbon_median_countries.csv")
csum <- tidyr::expand_grid(estimator = est_info$estimator, comparison = names(comparisons)) %>%
  dplyr::mutate(countries = nrow(ctab),
                diff_pgc = vapply(seq_along(estimator), function(k) {
                  pg(sum(ctab[[paste0(estimator[k], "_diff_", comparison[k])]]))
                }, numeric(1)),
                sum_abs_diff_pgc = vapply(seq_along(estimator), function(k) {
                  pg(sum(abs(ctab[[paste0(estimator[k], "_diff_", comparison[k])]])))
                }, numeric(1)),
                pixels = nrow(pgd), pixels_by_nearest = sum(pgd$by_nearest),
                agb_by_nearest_pct = 100 * sum(pgd$agb[pgd$by_nearest]) / sum(pgd$agb))
write_table_rounded(csum, "carbon_median_countries_summary.csv")
c_mean <- read_csv_pt(f_ctry_mean)
cmp_ctry <- csum %>%
  dplyr::filter(estimator == "mean") %>%
  dplyr::inner_join(c_mean %>% dplyr::select(comparison, diff_regions = diff_pgc, sum_abs_regions = sum_abs_diff_pgc),
                    by = "comparison")
dev_ctry <- max(abs(c(cmp_ctry$diff_pgc - cmp_ctry$diff_regions, cmp_ctry$sum_abs_diff_pgc - cmp_ctry$sum_abs_regions)))

# named regions ----------------------------------------------------------------

# countries: this study with its interval over the country (scaled to the
# domain of each comparison), the others as mapped; no IPCC Monte Carlo
named_c <- dplyr::bind_rows(lapply(named_countries, function(cname) {
  x <- ctab %>% dplyr::filter(country == cname)
  dplyr::bind_rows(lapply(est_info$estimator, function(e) {
    ivc <- iv_main %>% dplyr::filter(estimator == e, area == paste0("country: ", cname))
    tibble::tibble(
      region = cname, source = "country (print grid)", estimator = e, comparison = names(comparisons),
      agb_dom = c(x$agb_exp_dom, x$agb_strict_dom, x$agb_all, x$agb_huang_dom),
      ours = c(x[[paste0(e, "_on_expanded")]], x[[paste0(e, "_on_strict")]], x[[paste0(e, "_all")]],
               x[[paste0(e, "_on_huang")]]),
      other = c(x$expanded, x$strict, x$spawn, x$huang),
      ours_region_pgc = ivc$total_pgc, ours_region_p05_pgc = ivc$p05_pgc, ours_region_p95_pgc = ivc$p95_pgc)
  }))
})) %>%
  dplyr::mutate(ours_dom_p05 = ours * ours_region_p05_pgc / ours_region_pgc,
                ours_dom_p95 = ours * ours_region_p95_pgc / ours_region_pgc,
                beyond_ours = other < ours_dom_p05 | other > ours_dom_p95)
# boreal biome and the African rainforest zone (continent x zone): the rows
# of the differences above
named_r <- reg_all %>%
  dplyr::filter((grouping == "biome" & region == "6 Boreal Forests/Taiga") |
                  (grouping == "continent_zone" & region == "Africa | Tropical rainforest")) %>%
  dplyr::mutate(source = ifelse(grouping == "biome", "biome (strata)", "continent x FAO zone, all biomes (strata)"),
                region = ifelse(grouping == "biome", "Boreal forest (WWF 6)", "Africa, Tropical rainforest zone"))
boreal_iv <- iv_main %>%
  dplyr::filter(area == "Boreal forest") %>%
  dplyr::select(estimator, ours_region_pgc = total_pgc, ours_region_p05_pgc = p05_pgc, ours_region_p95_pgc = p95_pgc)
named_r <- named_r %>%
  dplyr::left_join(boreal_iv %>% dplyr::mutate(region = "Boreal forest (WWF 6)"), by = c("estimator", "region"))
# figure 5d: Africa, IPCC zone Tropical Rainforest, biome 1 (the region of
# n8_tropics_by_continent.csv), with the domains of the comparisons and the
# IPCC Monte Carlo
fig5d <- function(x) x %>% dplyr::filter(biome_code %in% 1, continent %in% "Africa", zone_ipcc %in% "Tropical Rainforest")
named_5d <- dplyr::bind_rows(lapply(names(comparisons), function(cn) {
  dc <- fig5d(comparisons[[cn]])
  mc <- c(NA_real_, NA_real_, NA_real_)
  if (cn %in% names(M_of)) {
    av <- numeric(n8_n_combos)
    a <- tapply(dc$agb, dc$combo_id, sum)
    av[as.integer(names(a))] <- a
    tot <- as.vector(R_draw %*% (t(M_of[[cn]]) %*% av))
    mc <- c(mean(tot), q(tot, 0.05), q(tot, 0.95))
  }
  dplyr::bind_rows(lapply(est_info$estimator, function(e) {
    tibble::tibble(region = "Africa, Tropical Rainforest zone, biome 1 (figure 5d)", source = "strata (the 62)",
                   estimator = e, comparison = cn, agb_dom = sum(dc$agb_dom), ours = sum(dc[[paste0("ours_", e)]]),
                   other = sum(dc$other), other_mc_mean = mc[1], other_p05 = mc[2], other_p95 = mc[3])
  }))
})) %>%
  dplyr::mutate(beyond_ipcc = ours < other_p05 | ours > other_p95)
named <- dplyr::bind_rows(
  named_c,
  named_r %>% dplyr::select(-grouping),
  named_5d
) %>%
  dplyr::mutate(diff = ours - other, diff_pct_of_other = 100 * diff / other) %>%
  dplyr::mutate(dplyr::across(c(agb_dom, ours, other, diff, dplyr::any_of(c("other_mc_mean", "other_p05", "other_p95",
                                                                             "ours_sd", "diff_comb_p05", "diff_comb_p95",
                                                                             "ours_dom_p05", "ours_dom_p95"))), pg)) %>%
  dplyr::rename_with(~ paste0(.x, "_pgc"), dplyr::any_of(c("agb_dom", "ours", "other", "diff", "other_mc_mean",
                                                          "other_p05", "other_p95", "ours_sd", "diff_comb_p05",
                                                          "diff_comb_p95", "ours_dom_p05", "ours_dom_p95"))) %>%
  dplyr::select(-dplyr::any_of("biome_code")) %>%
  dplyr::relocate(region, source, estimator, comparison, agb_dom_pgc, ours_pgc, other_pgc, diff_pgc, diff_pct_of_other)
write_table_rounded(named, "carbon_median_named_regions.csv")

# key numbers ------------------------------------------------------------------

glob <- read_csv_pt(f_global) %>% dplyr::filter(mask == mask_main)
inv <- read_csv_pt(f_inv)
agb_all <- sum(st$agb)
iv_row <- function(e, err, ver, ar) {
  iv_pub %>% dplyr::filter(estimator == e, error_model == err, version == ver, area == ar)
}
tot_rows <- dplyr::bind_rows(lapply(est_info$estimator, function(e) {
  dplyr::bind_rows(lapply(c("globe", "inside the AOA", "outside the AOA"), function(ar) {
    dplyr::bind_rows(lapply(c(err_dist, err_const), function(err) {
      dplyr::bind_rows(lapply(c(interval_version, declustered_version), function(ver) {
        r <- iv_row(e, err, ver, ar)
        tibble::tibble(section = "total", item = paste0("forest BGB, ", ar), estimator = e,
                       comparison = paste0(err, "; ", ver), value = r$total_pgc, p05 = r$p05_pgc, p95 = r$p95_pgc,
                       unit = "Pg C", note = "interval: the 60 machinery (57 covariance fit, 68 distance factors)")
      }))
    }))
  }))
}))
quad <- glob %>% dplyr::filter(estimate == "ours", version == "mean (quantiles)")
tot_rows <- dplyr::bind_rows(
  tot_rows,
  tibble::tibble(section = "total", item = "forest BGB, globe", estimator = "integral over the quantiles",
                 comparison = "no interval", value = quad$bgb_pgc, unit = "Pg C", note = "n8_bgb_global.csv (53)"),
  tibble::tibble(section = "total", item = "sum of the medians / sum of the means", estimator = "median",
                 value = sum(st$bgb_ours_med) / sum(st$bgb_ours_mean), unit = "ratio")
)
# belowground fraction BGB / (AGB + BGB), AGB covered by each estimate
frac <- function(b, a) b / (a + b)
ivm <- iv_row("median", err_dist, interval_version, "globe")
ivn <- iv_row("mean", err_dist, interval_version, "globe")
ipc <- function(est) glob %>% dplyr::filter(estimate == est, version == "JRC origin")
a_exp <- sum(st$agb[!is.na(st$expanded_r)])
a_str <- sum(st$agb[!is.na(st$strict_r)])
b_exp <- sum(st$agb * st$expanded_r, na.rm = TRUE)
b_str <- sum(st$agb * st$strict_r, na.rm = TRUE)
frac_rows <- tibble::tibble(
  section = "belowground fraction", item = "BGB / (AGB + BGB), forest",
  estimator = c("median", "mean", "IPCC expanded", "IPCC strict (its domain)", "Spawn et al. 2020",
                "Huang et al. 2021 (own ratio, its cells)"),
  value = 100 * c(frac(sum(st$bgb_ours_med), agb_all), frac(sum(st$bgb_ours_mean), agb_all), frac(b_exp, a_exp),
                  frac(b_str, a_str), frac(sum(st$bgb_spawn), sum(st$agb)),
                  frac(sum(st$huang_on_spawn), sum(st$agb_huang_cov))),
  p05 = 100 * c(frac(ivm$p05_pgc * 1e9, agb_all), frac(ivn$p05_pgc * 1e9, agb_all),
                frac(ipc("IPCC expanded")$mc_p05_pgc * 1e9, a_exp), frac(ipc("IPCC strict")$mc_p05_pgc * 1e9, a_str),
                NA, NA),
  p95 = 100 * c(frac(ivm$p95_pgc * 1e9, agb_all), frac(ivn$p95_pgc * 1e9, agb_all),
                frac(ipc("IPCC expanded")$mc_p95_pgc * 1e9, a_exp), frac(ipc("IPCC strict")$mc_p95_pgc * 1e9, a_str),
                NA, NA),
  unit = "%", note = "bounds: this study, its interval (distance, main fit); IPCC, its Monte Carlo (53)"
)
glob_rows <- reg_all %>%
  dplyr::filter(grouping == "global") %>%
  dplyr::transmute(section = "global difference", item = "this study minus the other, on the domain of the other",
                   estimator, comparison, value = pg(diff), p05 = pg(diff_comb_p05), p95 = pg(diff_comb_p95),
                   unit = "Pg C",
                   note = paste0("this study ", round(pg(ours), 2), ", other ", round(pg(other), 2), " (",
                                 round(100 * diff / other, 1), " %); bounds: both uncertainties",
                                 ifelse(is.na(other_p05), "", paste0("; IPCC alone ", round(pg(other_p05), 2), " to ",
                                                                     round(pg(other_p95), 2))),
                                 ifelse(beyond_both, "; told apart", "; not told apart")))
abs_rows <- dplyr::bind_rows(
  summ %>%
    dplyr::filter(grouping != "global") %>%
    dplyr::transmute(section = "sum of the absolute differences", item = grouping, estimator, comparison,
                     value = sum_abs_diff_pgc, p05 = mc_sum_abs_p05_pgc, p95 = mc_sum_abs_p95_pgc, unit = "Pg C",
                     note = paste0(regions, " regions; global difference ", round(diff_pgc, 2),
                                   "; bounds: IPCC Monte Carlo alone (noise makes the sum grow)")),
  csum %>%
    dplyr::transmute(section = "sum of the absolute differences", item = "country", estimator, comparison,
                     value = sum_abs_diff_pgc, unit = "Pg C",
                     note = paste0(countries, " countries (print grid); global difference ", round(diff_pgc, 2)))
)
apart_rows <- summ %>%
  dplyr::filter(grouping == "biome") %>%
  dplyr::transmute(section = "biomes told apart with both uncertainties", item = "biome", estimator, comparison,
                   value = regions_beyond_both, unit = "regions",
                   note = paste0(round(agb_beyond_both_pct, 1), " % of the AGB of the domain, ",
                                 round(sum_abs_diff_beyond_both_pgc, 2), " Pg C of absolute differences: ",
                                 regions_beyond_both_list))
stock_rows <- inv %>%
  dplyr::filter(subset %in% c("forest", "tropical_moist_forest"),
                estimate %in% c("field", "ours_median", "ours_mean", "ipcc_expanded", "ipcc_strict")) %>%
  dplyr::transmute(section = "stock test (85)", item = paste0("set ", set, ", ", subset), estimator = estimate,
                   comparison = paste0(runs, " runs, median ", n_median, " test points"),
                   value = stock_bias_median, p05 = stock_bias_p05, p95 = stock_bias_p95,
                   unit = "sum(ratio x AGB) / sum(BGB), median and P5-P95 of the runs",
                   note = paste0("declustered ", round(stock_bias_w_median, 3), "; bias factor of the ratio ",
                                 round(ratio_bias_median, 3)))
totals <- dplyr::bind_rows(tot_rows, frac_rows, glob_rows, abs_rows, apart_rows, stock_rows) %>%
  dplyr::relocate(section, item, estimator, comparison, value, p05, p95, unit, note)
write_table_rounded(totals, "carbon_median_totals.csv")

# check ------------------------------------------------------------------------
# expected: the mean sums of the pass equal to those of 06_carbon_interval.R
# (relative difference ~0) and the mean rows of the tables equal to those of
# 06_carbon_interval.R and 07_carbon_regions.R (<= 1e-4, the rounding of the
# tables); median 52.0 Pg C (40.7 to 65.1), 41.0 inside the AOA; fraction
# 18.3 % (14.9 to 21.9); against the expanded IPCC -19.0 (-37.0 to -2.2)

show <- function(x) print(as.data.frame(x), row.names = FALSE, digits = 4)
message("pass: ", nrow(log_blocks), " blocks; ", nrow(d), " rows; forest cells with the ratio: ",
        format(sum(d$n), big.mark = ","), "; AGB ", round(sum(d$agb) / 1e9, 3), " Pg C; BGB mean ",
        round(sum(d$w0) / 1e9, 4), " (n8_bgb_global: ",
        round(glob$bgb_pgc[glob$estimate == "ours" & glob$version == "mean (lognormal)"], 4), "), median ",
        round(sum(d$m0) / 1e9, 4), " (n8_bgb_global: ",
        round(glob$bgb_pgc[glob$estimate == "ours" & glob$version == "median"], 4), ")")
message("pass against 06_carbon_interval.R (mean sums, pixel x biome x AOA): largest relative difference ",
        signif(max(rel_pass), 3))
message("interval, mean rows against 06_carbon_interval.R: ", nrow(cmp_iv), " rows, largest difference ",
        signif(dev_iv, 3), "; totals by biome against the strata (largest relative difference): ",
        paste(names(chk_biome), signif(chk_biome, 3), collapse = ", "))
show(iv_pub %>%
       dplyr::filter(area %in% c("globe", "inside the AOA", "outside the AOA"),
                     version %in% c(interval_version, declustered_version)) %>%
       dplyr::arrange(dplyr::desc(estimator), area, error_model, version) %>%
       dplyr::select(estimator, area, error_model, version, total_pgc, sd_pgc, rel_sd_pct, p05_pgc, p95_pgc,
                     series_last_term))
show(iv_main %>% dplyr::filter(estimator == "median", !area %in% c("globe", "inside the AOA", "outside the AOA")) %>%
       dplyr::select(area, total_pgc, sd_pgc, rel_sd_pct, p05_pgc, p95_pgc))
show(frac_rows %>% dplyr::select(estimator, value, p05, p95))
message("differences, mean rows against 07_carbon_regions.R: ", nrow(cmp_reg), " rows, largest difference ",
        signif(dev_reg, 3), "; countries: ", signif(dev_ctry, 3))
show(glob_rows %>% dplyr::select(estimator, comparison, value, p05, p95, note))
show(summ %>%
       dplyr::filter(grouping != "global") %>%
       dplyr::select(estimator, comparison, grouping, regions, diff_pgc, sum_abs_diff_pgc, cancelled_pgc,
                     mc_sum_abs_p05_pgc, mc_sum_abs_p95_pgc))
show(summ %>%
       dplyr::filter(grouping == "biome") %>%
       dplyr::select(estimator, comparison, regions_beyond_both, agb_beyond_both_pct, regions_beyond_both_list))
show(regions_out %>%
       dplyr::filter(estimator == "median", comparison == "expanded", grouping == "biome") %>%
       dplyr::select(region, ours_pgc, other_pgc, diff_pgc, diff_comb_p05_pgc, diff_comb_p95_pgc, beyond_both))
show(named %>%
       dplyr::arrange(region, comparison, dplyr::desc(estimator)) %>%
       dplyr::select(region, estimator, comparison, ours_pgc, other_pgc, diff_pgc, diff_pct_of_other))
show(stock_rows %>% dplyr::select(item, estimator, comparison, value, p05, p95))
