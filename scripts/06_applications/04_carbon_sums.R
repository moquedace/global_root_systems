rm(list = ls()); gc()

# forest root carbon: sums over the 250 m grid by stratum of Table 4.4,
# biome and area of applicability, and the belowground biomass carbon of
# this study, the IPCC Tier 1 (with its Monte Carlo), Spawn et al. (2020)
# and Huang et al. (2021), globally and by biome
#
# Part 1, one pass over the 8.4 billion cells with every layer, in blocks:
# - forest: the ESA CCI 2010 tree classes (main); sensitivity with the
#   Hansen 2000 tree cover >= 10 % and >= 30 % (stack layer); a cell of a
#   Hansen mask that ESA does not call tree gets the mixed leaf type
# - stratum of each cell (functions/carbon.R): FAO zone, continent, origin
#   (planted when the JRC planted share of the forest is >= 50 %; no JRC
#   forest in the cell: natural, counted as origin unknown), leaf type of
#   ESA, class of the Spawn AGB in dry matter (C / 0.47)
# - key of a cell: mask x stratum x biome (WWF, biome_250m.tif) x AOA of the
#   root:shoot map (inside, outside, no prediction); per key the cells, the
#   AGB carbon and, per estimate, the AGB carbon of the cells it covers and
#   its BGB carbon. Ours = AGB x a ratio of the root:shoot map (modelled on
#   ln), four sums: the cell median exp(median), whose sum is the total of
#   the article (round 1 of the co-authors, 2026-12-01: at the forest test
#   points the median reproduces the measured root biomass, and the
#   lognormal mean overestimates it about as much as the Tier 1;
#   05_carbon_at_sites.R); the lognormal mean exp(median + sd^2 / 2) (the
#   main estimate before round 1, now a sensitivity; the IPCC values and the
#   other maps are means); the integral of exp over the quantile function
#   through the five predicted quantiles (flat beyond 5 and 95 %, a lower
#   bound of the tails); exp(q05) and exp(q95) (they bound the cell-wise
#   interval, not an interval of the total); Spawn BGB (stack); Huang BGB x
#   0.47 and Huang AGB x 0.47
# - the IPCC BGB is not summed here: AGB by stratum times R (part 2); only
#   the print grid takes the IPCC R cell by cell
# - print grid: the 2,595 x 1,147 pixels of the printed maps, each 250 m cell
#   in the pixel holding its centre; sums of the ESA forest only, plus the
#   land cells (ESA not 0 nor 210 water)
# - blocks of 512 rows x 17,408 columns (960 in all), aligned to the 512 and
#   256 cell tiles of the inputs, so no tile is decompressed by two
#   processes; each block keeps the md5 of the lookup table, so blocks made
#   with another table are refused
#
# Part 2, the estimates (the tables of figure 5a and Extended Data Fig. 10):
# - IPCC BGB = AGB of each stratum x R of 03_ipcc_lookup.R (strict and
#   expanded)
# - Huang: its maps are per area of their 1 km cell, diluted where the
#   forest is fragmented, so its BGB on our cells is its own ratio (BGB / AGB
#   of Huang, per stratum, biome and AOA) times the Spawn AGB of the cells it
#   covers (main), with its BGB as mapped as a reference
# - Monte Carlo of the IPCC (10,000 draws): one multiplicative factor of
#   mean 1 per distinct published estimate per draw (rows of Table 4.4 that
#   repeat one value, uncertainty and reference share it), the same for
#   every cell of those rows; lognormal factors keep the mean of the table:
#   "+-90 % default" as a coefficient of variation of 0.9 / 1.96, "SD" as
#   SD / R, the boreal "Range" as a log-sd equal to the log width of the
#   range over 2 x 1.96. Mean and 5-95 % of the totals
# - sensitivities (Supplementary Note 4), rows of the same table: the
#   lognormal mean and the integral over the quantiles (ours), the Hansen
#   masks, every forest natural (each planted stratum takes its natural
#   stratum)
# The interval of our total is made by 08_carbon_median_total.R (sum of the
# cell medians, the interval of the article), with the machinery of
# 06_carbon_interval.R (lognormal mean).
#
# usage: source() it, after 02_carbon_layers.R and 03_ipcc_lookup.R, the
#   prediction and AOA COGs of the root:shoot ratio (scripts/04_prediction)
#   and biome_250m.tif (scripts/04_prediction/03_map_sample.R). A block
#   already made is kept unless overwrite is TRUE
# cost: one pass over the grid in 960 blocks (n_workers processes, each
#   with a cap on the GDAL cache): the long step; part 2 runs in seconds
#
# inputs:
#   paths$outputs/n8_layers/esa_lc_2010_250m.tif, jrc_counts_250m.tif,
#     gez_250m.tif, continent_250m.tif, huang_agb_250m.tif,
#     huang_bgb_250m.tif (02_carbon_layers.R)
#   paths$stack/biomass_agb_carbon_2010.tif, biomass_bgb_carbon_2010.tif
#     (Spawn et al. 2020, Mg C/ha), forest_treecover_2000.tif (Hansen)
#   file_cog("root_shoot_ratio") (bands median, sd, q05, q25, q75, q95, ln)
#   file_aoa("root_shoot_ratio") (bands DI, AOA, LPD)
#   paths$figures/data/biome_250m.tif
#   paths$tables/n8_ipcc_lookup.csv, n8_ipcc_table44.csv,
#     n8_ipcc_lookup_rows.csv (03_ipcc_lookup.R)
# outputs:
#   paths$tables/n8_strata_sums.csv   one row per key with cells: mask,
#     stratum (codes and names), strict and expanded R, biome, aoa, n,
#     area_km2 and the sums in Mg C (agb; n_ours, agb_ours, bgb_ours_mean,
#     bgb_ours_quad, bgb_ours_med, bgb_ours_q05, bgb_ours_q95; n_spawn,
#     agb_spawn, bgb_spawn; n_huang, agb_huang, bgb_huang, agbh_huang;
#     n_origin_unknown)
#   paths$figures/data/n8_print_sums.parquet   pixel of the print grid (pid,
#     row, col, x, y), n_land and the sums of the ESA forest (n_forest, agb,
#     agb_ours, bgb_ours_mean, bgb_ours, agb_strict, bgb_strict, agb_exp,
#     bgb_exp, agb_spawn, bgb_spawn, agb_huang, bgb_huang, agbh_huang), Mg C
#   paths$tables/n8_bgb_global.csv    mask x estimate x version: BGB (Pg C),
#     share of the AGB covered, bounds, Monte Carlo mean and 5-95 %
#   paths$tables/n8_bgb_by_biome.csv  biome x AOA: area and the BGB and AGB
#     of every estimate (Pg C)
#   and the blocks in paths$outputs/n8_layers/blocks_carbon_sums/
# supports: Abstract and Results (52 Pg C, the sum of the cell medians, and
#   the other estimates of Fig. 5a: expanded IPCC 71 Pg C, strict IPCC on
#   81 % of the AGB, Spawn, Huang; 79 % of our total inside the AOA);
#   Methods "Forest root carbon" (43.8 million km2 of forest, 233 Pg C of
#   AGB; strict 81 % of the AGB; Monte Carlo of 10,000 draws); Fig. 5a,c
#   (through 07_figures_tables/05_figure5_ed10_carbon.R);
#   Extended Data Fig. 10; Supplementary Note 12 (coverage 81 % and 99.8 %);
#   Supplementary Note 4 (69.5 Pg C by the lognormal mean, 66.8 by the
#   quantiles; with the Hansen masks 58.5 and 52.7 Pg C by the medians and
#   77.5 and 69.6 by the mean, the difference from the expanded IPCC
#   between -19 and -23 Pg C; all natural < 1 Pg C)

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
n_workers <- min(n_cores, 28)
block_rows <- 512
block_cols <- 17408
gdal_cache_mb <- 256
cell_ha <- 6.25
target_rs <- "root_shoot_ratio"
print_grid <- c(2595, 1147)
n_sim <- 10000
seed_mc <- 20261118
# places whose blocks are summarized in the check
test_points <- tibble::tribble(
  ~place,            ~lon,   ~lat,
  "central Germany",  10.0,   50.0,
  "Finland",          25.0,   62.0,
  "Amazon",          -60.0,   -5.0,
  "Congo",            20.0,    0.0,
  "Borneo",          114.0,    1.0,
  "southern Brazil", -50.0,  -25.0
)
dir_n8 <- file.path(paths$outputs, "n8_layers")
dir_blocks <- file.path(dir_n8, "blocks_carbon_sums")
dir_data <- file.path(paths$figures, "data")
f_lookup <- file.path(paths$tables, "n8_ipcc_lookup.csv")
f_t44 <- file.path(paths$tables, "n8_ipcc_table44.csv")
f_rows <- file.path(paths$tables, "n8_ipcc_lookup_rows.csv")
f_n8 <- c(esa = "esa_lc_2010_250m.tif", jrc = "jrc_counts_250m.tif", gez = "gez_250m.tif",
          cont = "continent_250m.tif", huang_agb = "huang_agb_250m.tif", huang_bgb = "huang_bgb_250m.tif")
f_n8 <- stats::setNames(file.path(dir_n8, f_n8), names(f_n8))
f_in <- c(f_n8,
          spawn_agb = file.path(paths$stack, "biomass_agb_carbon_2010.tif"),
          spawn_bgb = file.path(paths$stack, "biomass_bgb_carbon_2010.tif"),
          hansen = file.path(paths$stack, "forest_treecover_2000.tif"),
          aoa_rs = file_aoa(target_rs),
          rs = file_cog(target_rs),
          biome = file.path(dir_data, "biome_250m.tif"))
f_strata <- file.path(paths$tables, "n8_strata_sums.csv")
f_print <- file.path(dir_data, "n8_print_sums.parquet")

ensure_dir(dir_blocks)
ensure_dir(dir_data)
stop_if_missing(c(f_in, f_lookup, f_t44, f_rows))

# part 1: grid, lookup and blocks ----------------------------------------------

ref <- terra::rast(f_in[["esa"]])
nr <- terra::nrow(ref)
nc <- terra::ncol(ref)
for (nm in names(f_in)) {
  r <- terra::rast(f_in[[nm]])
  if (!terra::compareGeom(ref, r, crs = FALSE, stopOnError = FALSE)) stop(nm, " is not on the grid of the N8 layers")
}
lk <- readr::read_csv2(f_lookup, col_types = readr::cols(
  .default = "c", combo_id = "i", gez = "i", cont = "i", origin = "i", leaf = "i", agbc = "i",
  strict_r = "d", expanded_r = "d"))
if (nrow(lk) != n8_n_combos || any(lk$combo_id != seq_len(n8_n_combos))) stop("lookup table out of order")
r_strict <- lk$strict_r
r_exp <- lk$expanded_r
lookup_md5 <- unname(tools::md5sum(f_lookup))
biome_codes <- c(NA, biome_info$biome_code)
n_bi <- length(biome_codes)
# bands of the root:shoot COG, ln scale
lyr_rs <- match(c("median", "sd", "q05", "q25", "q75", "q95"), stat_names)
# mean of exp(Y) from the quantiles 5, 25, 50, 75 and 95 % of Y (columns in
# that order): the quantile function linear between them and flat beyond 5
# and 95 % (a lower bound of the tails), exp integrated exactly on each piece
quad_mean <- function(qq) {
  p <- c(0, 0.05, 0.25, 0.5, 0.75, 0.95, 1)
  Q <- cbind(qq[, 1], qq, qq[, 5])
  out <- 0
  for (k in 1:6) {
    d <- Q[, k + 1] - Q[, k]
    out <- out + (p[k + 1] - p[k]) * ifelse(abs(d) > 1e-12, (exp(Q[, k + 1]) - exp(Q[, k])) / d, exp(Q[, k]))
  }
  out
}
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
xy <- terra::crds(terra::project(terra::vect(as.matrix(test_points[, c("lon", "lat")]), crs = "EPSG:4326"), grid$crs))
rr <- floor((grid$ymax - xy[, 2]) / grid$res) + 1
cc <- floor((xy[, 1] - grid$xmin) / grid$res) + 1
test_points$block <- vapply(seq_along(rr), function(k) {
  which(blocks$row <= rr[k] & rr[k] < blocks$row + blocks$nrows & blocks$col <= cc[k] & cc[k] < blocks$col + blocks$ncols)
}, integer(1))

# part 1: one block ------------------------------------------------------------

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
    # pixel of the print grid of cells of the block (positions i)
    pid_of <- function(i) {
      r <- b$row + (i - 1L) %/% b$ncols
      cc <- b$col + (i - 1L) %% b$ncols
      pr <- floor((r - 0.5) * print_grid[2] / nr) + 1
      pc <- floor((cc - 0.5) * print_grid[1] / nc) + 1
      (pr - 1) * print_grid[1] + pc
    }
    esa <- rd(f_in[["esa"]])
    land <- which(!is.na(esa) & esa != 0 & esa != 210)
    p_land <- if (length(land) > 0) rowsum(rep(1, length(land)), pid_of(land), reorder = FALSE) else NULL
    hans <- rd(f_in[["hansen"]])
    agb <- rd(f_in[["spawn_agb"]])
    m_esa <- esa %in% n8_esa_tree
    m_h10 <- !is.na(hans) & hans >= 10
    m_h30 <- !is.na(hans) & hans >= 30
    n_noagb <- c(esa = sum(m_esa & is.na(agb)), hansen10 = sum(m_h10 & is.na(agb)), hansen30 = sum(m_h30 & is.na(agb)))
    i <- which((m_esa | m_h10) & !is.na(agb))
    res <- list(block = b$block, lookup_md5 = lookup_md5, n_cells = length(esa), n_land = length(land),
                n_noagb = n_noagb,
                land = if (is.null(p_land)) NULL else data.frame(pid = as.integer(rownames(p_land)), n_land = p_land[, 1]),
                strata = NULL, print = NULL)
    if (length(i) > 0) {
      esa <- esa[i]
      agb <- agb[i]
      m_esa <- m_esa[i]
      m_h10 <- m_h10[i]
      m_h30 <- m_h30[i]
      rm(hans)
      gez <- rd(f_in[["gez"]])[i]
      cont <- rd(f_in[["cont"]])[i]
      jrc <- rd(f_in[["jrc"]], lyr = 1:2)[i, , drop = FALSE]
      biome <- rd(f_in[["biome"]])[i]
      aoa <- rd(f_in[["aoa_rs"]], lyr = lyr_aoa)[i]
      # root:shoot map, ln scale: median, sd, q05, q25, q75, q95
      q <- rd(f_in[["rs"]], lyr = lyr_rs)[i, , drop = FALSE]
      sbgb <- rd(f_in[["spawn_bgb"]])[i]
      hagb <- rd(f_in[["huang_agb"]])[i]
      hbgb <- rd(f_in[["huang_bgb"]])[i]
      gez[is.na(gez)] <- 0
      cont[is.na(cont)] <- 0
      unknown <- is.na(jrc[, 1]) | jrc[, 1] <= 0
      origin <- ifelse(!unknown & jrc[, 2] / jrc[, 1] >= n8_planted_share_min, 2L, 1L)
      combo <- n8_combo_id(as.integer(gez), as.integer(cont), origin, n8_leaf_of_esa(as.integer(esa)),
                           n8_agb_class(agb / n8_carbon_fraction))
      bi <- match(biome, biome_codes)
      bi[is.na(bi)] <- 1L
      aoa_s <- ifelse(is.na(aoa), 2L, as.integer(aoa))
      agb_mg <- agb * cell_ha
      has_rs <- !is.na(q[, 1]) & !is.na(q[, 2])
      rs_med <- exp(q[, 1])
      rs_mean <- exp(q[, 1] + q[, 2]^2 / 2)
      rs_quad <- quad_mean(q[, c(3, 4, 1, 5, 6), drop = FALSE])
      has_s <- !is.na(sbgb)
      has_h <- !is.na(hbgb)
      vals <- cbind(
        n = 1,
        agb = agb_mg,
        n_ours = has_rs,
        agb_ours = ifelse(has_rs, agb_mg, 0),
        bgb_ours_mean = ifelse(has_rs, agb_mg * rs_mean, 0),
        bgb_ours_quad = ifelse(has_rs, agb_mg * rs_quad, 0),
        bgb_ours_med = ifelse(has_rs, agb_mg * rs_med, 0),
        bgb_ours_q05 = ifelse(has_rs, agb_mg * exp(q[, 3]), 0),
        bgb_ours_q95 = ifelse(has_rs, agb_mg * exp(q[, 6]), 0),
        n_spawn = has_s,
        agb_spawn = ifelse(has_s, agb_mg, 0),
        bgb_spawn = ifelse(has_s, sbgb * cell_ha, 0),
        n_huang = has_h,
        agb_huang = ifelse(has_h, agb_mg, 0),
        bgb_huang = ifelse(has_h, hbgb * n8_carbon_fraction * cell_ha, 0),
        agbh_huang = ifelse(has_h & !is.na(hagb), hagb * n8_carbon_fraction * cell_ha, 0),
        n_origin_unknown = unknown
      )
      # key: mask x stratum x biome x aoa (0 outside, 1 inside, 2 no prediction)
      base_key <- ((combo - 1L) * n_bi + (bi - 1L)) * 3L + aoa_s
      span <- n8_n_combos * n_bi * 3L
      masks <- list(m_esa, m_h10, m_h30)
      st <- list()
      for (mi in seq_along(masks)) {
        s <- masks[[mi]]
        if (!any(s)) next
        sm <- rowsum(vals[s, , drop = FALSE], (mi - 1L) * span + base_key[s] + 1L, reorder = FALSE)
        st[[mi]] <- data.frame(key = as.integer(rownames(sm)), sm, check.names = FALSE)
      }
      res$strata <- do.call(rbind, st)
      # print grid, ESA forest, with the IPCC R cell by cell
      if (any(m_esa)) {
        rsx <- r_strict[combo]
        rex <- r_exp[combo]
        pv <- cbind(
          n_forest = 1,
          agb = agb_mg,
          agb_ours = vals[, "agb_ours"],
          bgb_ours_mean = vals[, "bgb_ours_mean"],
          bgb_ours = vals[, "bgb_ours_med"],
          agb_strict = ifelse(is.na(rsx), 0, agb_mg),
          bgb_strict = ifelse(is.na(rsx), 0, agb_mg * rsx),
          agb_exp = ifelse(is.na(rex), 0, agb_mg),
          bgb_exp = ifelse(is.na(rex), 0, agb_mg * rex),
          agb_spawn = vals[, "agb_spawn"],
          bgb_spawn = vals[, "bgb_spawn"],
          agb_huang = vals[, "agb_huang"],
          bgb_huang = vals[, "bgb_huang"],
          agbh_huang = vals[, "agbh_huang"]
        )[m_esa, , drop = FALSE]
        ps <- rowsum(pv, pid_of(i[m_esa]), reorder = FALSE)
        res$print <- data.frame(pid = as.integer(rownames(ps)), ps, check.names = FALSE)
      }
    }
    saveRDS(res, paste0(out, "_part"))
    if (file.exists(out)) file.remove(out)
    if (!file.rename(paste0(out, "_part"), out)) stop("could not rename ", out)
    "done"
  }, error = function(e) paste("error:", conditionMessage(e)))
  tibble::tibble(block = b$block, status = status)
}

# part 1: run ------------------------------------------------------------------

jobs <- lapply(seq_len(nrow(blocks)), function(k) as.list(blocks[k, ]))
n_proc <- min(n_workers, length(jobs))
message(format(Sys.time(), "%H:%M:%S"), " ", length(jobs), " blocks of ", block_rows, " x ", block_cols, " cells (",
        n_proc, " processes)")
cl <- parallel::makeCluster(n_proc, type = "PSOCK")
log_blocks <- tryCatch({
  parallel::clusterExport(cl, c(
    "overwrite", "gdal_cache_mb", "cell_ha", "print_grid", "nr", "nc", "f_in", "r_strict", "r_exp",
    "dir_blocks", "lookup_md5", "quad_mean",
    "biome_codes", "n_bi", "lyr_rs", "lyr_aoa", "block_file", "run_block", "n8_esa_tree", "n8_planted_share_min",
    "n8_carbon_fraction", "n8_n_combos", "n8_combo_id", "n8_leaf_of_esa", "n8_agb_class", "n8_gez_codes",
    "n8_esa_conifer", "n8_esa_broadleaf", "n8_esa_mixed"
  ))
  dplyr::bind_rows(parallel::parLapplyLB(cl, jobs, run_block, chunk.size = 1))
}, finally = parallel::stopCluster(cl))
if (any(grepl("^error", log_blocks$status))) {
  print(log_blocks %>% dplyr::filter(grepl("^error", status)), n = Inf, width = Inf)
  stop("blocks with error (above); run again to retry them")
}

# part 1: sums -----------------------------------------------------------------

parts <- lapply(block_file(blocks$block), readRDS)
# every block made with the lookup table on disk now (its R is in the print
# grid of the block)
md5_blocks <- vapply(parts, function(p) if (is.null(p$lookup_md5)) "none" else p$lookup_md5, character(1))
if (any(md5_blocks != lookup_md5)) {
  stop(sum(md5_blocks != lookup_md5), " blocks made with another lookup table: set overwrite <- TRUE")
}
strata_all <- do.call(rbind, lapply(parts, function(p) p$strata))
S <- rowsum(as.matrix(strata_all[, -1]), strata_all$key)
k0 <- as.integer(rownames(S)) - 1L
aoa_s <- k0 %% 3L
k1 <- k0 %/% 3L
bi <- k1 %% n_bi + 1L
k2 <- k1 %/% n_bi
combo <- k2 %% n8_n_combos + 1L
mi <- k2 %/% n8_n_combos + 1L
strata <- tibble::tibble(
  mask = c("esa", "hansen10", "hansen30")[mi], combo_id = combo,
  biome_code = biome_codes[bi], aoa = c("outside", "inside", "no prediction")[aoa_s + 1L]
) %>%
  dplyr::bind_cols(tibble::as_tibble(S)) %>%
  dplyr::left_join(lk %>% dplyr::select(combo_id, gez, gez_name, zone_ipcc, cont, continent, origin_name, leaf_name,
                                        agb_class, strict_r, strict_rows, expanded_r, expanded_rows), by = "combo_id") %>%
  dplyr::left_join(biome_info %>% dplyr::select(biome_code, biome), by = "biome_code") %>%
  dplyr::mutate(area_km2 = n * cell_ha / 100) %>%
  dplyr::relocate(mask, combo_id, gez, gez_name, zone_ipcc, cont, continent, origin_name, leaf_name, agb_class,
                  strict_r, strict_rows, expanded_r, expanded_rows, biome_code, biome, aoa, n, area_km2)
prt <- do.call(rbind, lapply(parts, function(p) p$print))
P <- rowsum(as.matrix(prt[, -1]), prt$pid)
lnd <- do.call(rbind, lapply(parts, function(p) p$land))
L <- rowsum(lnd$n_land, lnd$pid)
pids <- sort(unique(c(as.integer(rownames(P)), as.integer(rownames(L)))))
print_sums <- tibble::tibble(pid = pids) %>%
  dplyr::mutate(row = (pid - 1L) %/% print_grid[1] + 1L, col = (pid - 1L) %% print_grid[1] + 1L,
                x = grid$xmin + (col - 0.5) * (grid$xmax - grid$xmin) / print_grid[1],
                y = grid$ymax - (row - 0.5) * (grid$ymax - grid$ymin) / print_grid[2],
                n_land = as.numeric(L[match(pid, as.integer(rownames(L))), 1])) %>%
  dplyr::bind_cols(tibble::as_tibble(P[match(pids, as.integer(rownames(P))), , drop = FALSE]))
print_sums[is.na(print_sums)] <- 0
n_noagb <- Reduce(`+`, lapply(parts, function(p) p$n_noagb))

# every column of the print grid against the ESA strata, before writing
es <- strata %>% dplyr::filter(mask == "esa")
cmp <- tibble::tibble(
  column = c("n_forest", "agb", "agb_ours", "bgb_ours_mean", "bgb_ours", "agb_strict", "bgb_strict", "agb_exp", "bgb_exp",
             "agb_spawn", "bgb_spawn", "agb_huang", "bgb_huang", "agbh_huang"),
  print = vapply(column, function(cn) sum(print_sums[[cn]]), numeric(1)),
  strata = c(sum(es$n), sum(es$agb), sum(es$agb_ours), sum(es$bgb_ours_mean), sum(es$bgb_ours_med),
             sum(es$agb[!is.na(es$strict_r)]), sum(es$agb * es$strict_r, na.rm = TRUE),
             sum(es$agb[!is.na(es$expanded_r)]), sum(es$agb * es$expanded_r, na.rm = TRUE),
             sum(es$agb_spawn), sum(es$bgb_spawn), sum(es$agb_huang), sum(es$bgb_huang), sum(es$agbh_huang))
) %>%
  dplyr::mutate(rel_diff = abs(print - strata) / pmax(abs(strata), 1))
if (any(cmp$rel_diff > 1e-9)) {
  print(cmp, n = Inf)
  stop("the print grid does not add up to the strata (above)")
}
write_csv_project(strata, f_strata)
arrow::write_parquet(print_sums, f_print)

# part 2: estimates from the strata sums ---------------------------------------

st <- readr::read_csv2(f_strata, col_types = readr::cols(
  .default = "d", mask = "c", gez_name = "c", zone_ipcc = "c", continent = "c", origin_name = "c", leaf_name = "c",
  agb_class = "c", strict_rows = "c", expanded_rows = "c", biome = "c", aoa = "c",
  combo_id = "i", gez = "i", cont = "i", biome_code = "i"))
t44 <- readr::read_csv2(f_t44, col_types = readr::cols(
  .default = "c", row = "i", r = "d", unc = "d", unc_lo = "d", unc_hi = "d"))
rw <- readr::read_csv2(f_rows, col_types = readr::cols(
  combo_id = "i", version = "c", row = "i", weight = "d"))
if (anyNA(st$agb) || anyNA(st$bgb_ours_mean)) stop("strata sums with NA")
pg <- function(x) x / 1e9

# all natural: a planted stratum takes the stratum with origin natural (the
# origin term of n8_combo_id is 9 ids wide); Huang on the Spawn AGB with its
# own ratio
st <- st %>%
  dplyr::mutate(combo_nat = ifelse(lk$origin[combo_id] == 2L, combo_id - 9L, combo_id),
                huang_on_spawn = ifelse(agbh_huang > 0, agb_huang * bgb_huang / agbh_huang, 0),
                agb_huang_cov = ifelse(agbh_huang > 0, agb_huang, 0))

# part 2: monte carlo of the IPCC ----------------------------------------------

set.seed(seed_mc)
# groups of rows that repeat one published estimate (value to the third
# decimal, uncertainty, references)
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
M_s <- strat_w("strict")
M_e <- strat_w("expanded")
mc_total <- function(agb_by_combo, M) as.vector(R_draw %*% (t(M) %*% agb_by_combo))
agb_combo <- function(d, combo_col = "combo_id") {
  v <- numeric(n8_n_combos)
  a <- tapply(d$agb, d[[combo_col]], sum)
  v[as.integer(names(a))] <- a
  v
}

# part 2: global totals, main and sensitivities --------------------------------
# main: mask "esa", ours "median" (the sum of the cell medians, the total of
# the article since round 1 of the co-authors, 2026-12-01; the rows of the
# table did not change), IPCC "JRC origin", Huang "own ratio on the Spawn
# AGB"; sensitivities: the masks "hansen10" and "hansen30", ours "mean
# (lognormal)" and "mean (quantiles)", IPCC "all natural", Huang "as mapped"

glob <- list()
for (m in c("esa", "hansen10", "hansen30")) {
  d <- st %>% dplyr::filter(mask == m)
  A <- sum(d$agb)
  add <- function(est, version, val, agb_cov, lo = NA, hi = NA, mc = c(NA, NA, NA)) {
    glob[[length(glob) + 1]] <<- tibble::tibble(
      mask = m, estimate = est, version = version, bgb_pgc = pg(val), agb_cover_pct = 100 * agb_cov / A,
      bound_lo_pgc = pg(lo), bound_hi_pgc = pg(hi), mc_mean_pgc = pg(mc[1]), mc_p05_pgc = pg(mc[2]),
      mc_p95_pgc = pg(mc[3]))
  }
  add("ours", "mean (lognormal)", sum(d$bgb_ours_mean), sum(d$agb_ours))
  add("ours", "mean (quantiles)", sum(d$bgb_ours_quad), sum(d$agb_ours))
  add("ours", "median", sum(d$bgb_ours_med), sum(d$agb_ours), sum(d$bgb_ours_q05), sum(d$bgb_ours_q95))
  add("Spawn", "-", sum(d$bgb_spawn), sum(d$agb_spawn))
  add("Huang", "own ratio on the Spawn AGB", sum(d$huang_on_spawn), sum(d$agb_huang_cov))
  add("Huang", "as mapped", sum(d$bgb_huang), sum(d$agb_huang))
  for (v in c("strict", "expanded")) {
    for (o in c("JRC origin", "all natural")) {
      col <- if (o == "JRC origin") "combo_id" else "combo_nat"
      rr <- if (v == "strict") lk$strict_r else lk$expanded_r
      ok <- !is.na(rr[d[[col]]])
      tot <- mc_total(agb_combo(d[ok, ], col), if (v == "strict") M_s else M_e)
      add(paste0("IPCC ", v), o, sum(d$agb[ok] * rr[d[[col]][ok]]), sum(d$agb[ok]),
          mc = c(mean(tot), stats::quantile(tot, c(0.05, 0.95), names = FALSE)))
    }
  }
}
glob <- dplyr::bind_rows(glob)
write_csv_project(glob, file.path(paths$tables, "n8_bgb_global.csv"))

# part 2: by biome and aoa (esa forest) ----------------------------------------

e <- st %>% dplyr::filter(mask == "esa")
by_b <- e %>%
  dplyr::group_by(biome_code, biome, aoa) %>%
  dplyr::summarise(area_km2 = sum(area_km2),
                   ours_mean = sum(bgb_ours_mean), ours_quad = sum(bgb_ours_quad), ours_median = sum(bgb_ours_med),
                   ours_agb = sum(agb_ours),
                   spawn = sum(bgb_spawn), spawn_agb = sum(agb_spawn),
                   huang = sum(huang_on_spawn), huang_agb = sum(agb_huang_cov),
                   huang_mapped = sum(bgb_huang), huang_own_agb = sum(agbh_huang),
                   strict = sum(agb * strict_r, na.rm = TRUE), strict_agb = sum(agb[!is.na(strict_r)]),
                   expanded = sum(agb * expanded_r, na.rm = TRUE), expanded_agb = sum(agb[!is.na(expanded_r)]),
                   agb = sum(agb), .groups = "drop")
write_csv_project(by_b %>% dplyr::mutate(dplyr::across(-c(biome_code, biome, aoa, area_km2), pg)),
                  file.path(paths$tables, "n8_bgb_by_biome.csv"))

# sensitivities of supplementary note 9 ----------------------------------------
# the lognormal mean and the integral over the quantiles against the sum of
# the cell medians; the Hansen masks against the ESA forest (every row of
# glob, printed in the check); every forest natural against the JRC origin
# (IPCC)

g_pick <- function(m, est, ver) glob$bgb_pgc[glob$mask == m & glob$estimate == est & glob$version == ver]
message("ours, ESA forest (Pg C): mean (lognormal) ", round(g_pick("esa", "ours", "mean (lognormal)"), 2),
        ", mean (quantiles) ", round(g_pick("esa", "ours", "mean (quantiles)"), 2),
        ", sum of the medians ", round(g_pick("esa", "ours", "median"), 2))
message("ours by forest mask (Pg C): ESA ", round(g_pick("esa", "ours", "mean (lognormal)"), 2),
        ", Hansen >= 10 % ", round(g_pick("hansen10", "ours", "mean (lognormal)"), 2),
        ", Hansen >= 30 % ", round(g_pick("hansen30", "ours", "mean (lognormal)"), 2))
print(glob %>%
        dplyr::filter(grepl("IPCC", estimate)) %>%
        dplyr::select(mask, estimate, version, bgb_pgc) %>%
        tidyr::pivot_wider(names_from = version, values_from = bgb_pgc) %>%
        dplyr::mutate(all_natural_minus_jrc = `all natural` - `JRC origin`),
      width = Inf)

# check ------------------------------------------------------------------------
# expected: 960 blocks, 8,415,560,000 cells (137,960 x 61,000); ESA forest
# about 43.8 million km2 with 232.6 Pg C of Spawn AGB; our map covers almost
# all of it, Huang only forests (97.7 %), the strict IPCC 81 % of the AGB
# and the expanded 99.8 %; ours 52.0 Pg C (medians), 69.5 (mean), 66.8
# (quantiles), 78 % of the AGB inside the AOA; the print grid with the same
# totals as the ESA strata; the Monte Carlo mean equal to the IPCC totals
# within ~0.5 % (factors of mean 1); the biome table adding up to the
# global totals

pg2 <- function(x) round(x / 1e9, 2)
message(length(parts), " blocks, ",
        format(sum(vapply(parts, function(p) as.numeric(p$n_cells), numeric(1))), big.mark = ","), " cells, ",
        format(sum(vapply(parts, function(p) as.numeric(p$n_land), numeric(1))), big.mark = ","), " land cells")
message("forest cells without Spawn AGB (inside the valid area of the grid): ",
        paste(names(n_noagb), format(n_noagb, big.mark = ","), collapse = ", "))
message("print grid against the ESA strata, largest relative difference over ", nrow(cmp), " columns: ",
        signif(max(cmp$rel_diff), 3))
print(strata %>%
        dplyr::group_by(mask) %>%
        dplyr::summarise(
          area_mkm2 = round(sum(area_km2) / 1e6, 2), agb_pgc = pg2(sum(agb)),
          ours_agb_pct = round(100 * sum(agb_ours) / sum(agb), 1),
          ours_mean_pgc = pg2(sum(bgb_ours_mean)), ours_quad_pgc = pg2(sum(bgb_ours_quad)),
          ours_median_pgc = pg2(sum(bgb_ours_med)),
          spawn_agb_pct = round(100 * sum(agb_spawn) / sum(agb), 1), spawn_bgb_pgc = pg2(sum(bgb_spawn)),
          huang_agb_pct = round(100 * sum(agb_huang) / sum(agb), 1), huang_bgb_pgc = pg2(sum(bgb_huang)),
          strict_agb_pct = round(100 * sum(agb[!is.na(strict_r)]) / sum(agb), 1),
          exp_agb_pct = round(100 * sum(agb[!is.na(expanded_r)]) / sum(agb), 1),
          origin_unknown_pct = round(100 * sum(n_origin_unknown) / sum(n), 1),
          .groups = "drop"),
      width = Inf)
print(strata %>% dplyr::filter(mask == "esa") %>% dplyr::group_by(aoa) %>%
        dplyr::summarise(area_mkm2 = round(sum(area_km2) / 1e6, 2), agb_pgc = pg2(sum(agb)),
                         agb_pct = round(100 * sum(agb) / sum(es$agb), 1),
                         ours_mean_pgc = pg2(sum(bgb_ours_mean)), .groups = "drop"))
# one line per test place (its block)
for (k in seq_len(nrow(test_points))) {
  p <- parts[[match(test_points$block[k], blocks$block)]]
  s <- p$strata[p$strata$key <= n8_n_combos * n_bi * 3L, , drop = FALSE]
  if (is.null(s) || nrow(s) == 0) {
    message(test_points$place[k], " (block ", test_points$block[k], "): no ESA forest")
    next
  }
  combo_k <- ((s$key - 1L) %/% 3L) %/% n_bi %% n8_n_combos + 1L
  message(test_points$place[k], " (block ", test_points$block[k], "): ESA forest ", format(sum(s$n), big.mark = ","),
          " cells, AGB ", round(sum(s$agb) / sum(s$n) / cell_ha, 1), " Mg C/ha; R:S ours mean ",
          round(sum(s$bgb_ours_mean) / sum(s$agb_ours), 3), " (median ", round(sum(s$bgb_ours_med) / sum(s$agb_ours), 3),
          "), IPCC strict ",
          round(sum(s$agb * r_strict[combo_k], na.rm = TRUE) / sum(s$agb[!is.na(r_strict[combo_k])]), 3),
          ", expanded ", round(sum(s$agb * r_exp[combo_k], na.rm = TRUE) / sum(s$agb[!is.na(r_exp[combo_k])]), 3),
          ", Spawn ", round(sum(s$bgb_spawn) / sum(s$agb_spawn), 3),
          ", Huang ", round(sum(s$bgb_huang) / sum(s$agbh_huang), 3))
}
ge <- glob %>% dplyr::filter(mask == "esa")
ip <- ge %>% dplyr::filter(grepl("IPCC", estimate), version == "JRC origin")
message("Monte Carlo mean against the IPCC totals: ",
        paste(ip$estimate, round(ip$mc_mean_pgc, 2), "vs", round(ip$bgb_pgc, 2), collapse = "; "))
gap <- abs(c(pg(sum(by_b$ours_mean)) - ge$bgb_pgc[ge$estimate == "ours" & ge$version == "mean (lognormal)"],
             pg(sum(by_b$expanded)) - ge$bgb_pgc[ge$estimate == "IPCC expanded" & ge$version == "JRC origin"],
             pg(sum(by_b$spawn)) - ge$bgb_pgc[ge$estimate == "Spawn"],
             pg(sum(by_b$huang)) - ge$bgb_pgc[ge$estimate == "Huang" & ge$version == "own ratio on the Spawn AGB"]))
if (max(gap) > 1e-8) stop("the biome table does not add up to the global totals: ", paste(signif(gap, 3), collapse = " "))
print(glob %>% dplyr::mutate(dplyr::across(dplyr::where(is.numeric), ~ round(.x, 2))), n = Inf, width = Inf)
