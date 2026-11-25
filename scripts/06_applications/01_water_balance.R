rm(list = ls()); gc()

# measured rooting depth against the water-balance depth of Stocker et al.
# (2023): site statistics, biome percentiles and the tables of figure 4 and
# Extended Data Fig. 9 (the figures are drawn by
# scripts/07_figures_tables/04_figure4_ed9_water.R)
#
# The water-balance (apparent) rooting depth z_CWDX80 of Stocker et al. is
# the rooting-zone water storage capacity S_CWDX80 divided by the soil water
# capacity per unit depth (both maps in mm, 0.05 degree). A shallow pit
# records its bottom as the deepest root, and the map and the storage both
# follow aridity, so the comparison uses the observations, not our map, and
# its main set keeps only depths known to be complete.
#
# Part 1, the sites (rules fixed before the first run):
# - sites: the 1,843 rooting-depth sites of the models with a value in the
#   two maps of Stocker et al. No record gives the depth of its pit as a
#   number: FRED marks the records "sampled to the maximum depth" (F00962);
#   the depths of Mailloux et al. at a water table, hardpan or bedrock
#   (within 25 %) are marked as reached and those of tracers or isotopes as
#   indirect (scripts/02_responses); the audit of the responses gives the
#   share of reached records per site. Main set: sites with every record reached
#   ("complete"). The others are lower bounds (right-censored), used only in
#   a censored sensitivity (survival::survreg, gaussian). Left out: sites
#   with an indirect record and the new sources (no flag)
# - value of a site: the median of its plants (the chapter table) and the
#   deepest record (max_cm of the audit). The water balance is the access of
#   the community, set by its deepest roots, so the deepest record is the
#   main value; the median is kept beside it on the same sites and resamples
# - variable: ln(observed / z_CWDX80); "z above 2 m" = storage above the
#   capacity of 2 m of soil
# - statistics, with 90 % intervals from 1,000 resamples of the 2-degree
#   blocks (the unit the spatial hold-out leaves out): calibration slope of
#   ln(obs) on ln(z); median log ratio overall and for z <= 2 m and > 2 m;
#   agreement above 2 m (percentage, chance agreement, Cohen's kappa);
#   Spearman of the log ratio with precipitation seasonality (CHELSA bio15)
#   and annual precipitation (bio12) of the stack, overall and within each
#   biome group with >= 20 complete sites, and its median in the quintiles
#   of bio15 and bio12; the log ratio against the number of records of the
#   site (Spearman and classes 1, 2, 3-5, 6-20, > 20); median log ratio and
#   median z / obs per biome (biomes with >= 20 complete sites; also with
#   >= 3 records per site)
# - gate of the exploratory test, kept in the table: systematic only if, for
#   bio15 or bio12, the Spearman excludes 0 with |rho| >= 0.2, the same sign
#   holds with the interval off 0 within >= 2 biome groups, and the censored
#   sensitivity has the same sign. Described, not deciding: the slope
#   against 1 (pulled below 1 by the error in z) and the biome pairs whose
#   intervals are apart
# - reading fixed before the deepest-record run, for the tropical savannas
#   and the tropical moist forests: the gap is "gone" if the median z / obs
#   is <= 1.5 with the upper bound below 2, "stays" if it is >= 2 with the
#   lower bound above 1.5, else grey zone; the reverse (z / obs below 1) is
#   reported for the boreal forests and the deserts
#
# Part 2, the biome percentiles (the comparison Stocker et al. made, at the
# level of the biome, because a plant and a 0.05-degree cell are different
# scales): on the complete sites with a Stocker value in the biomes with >=
# 20 of them, the deepest record of each site as the measured value:
# - per biome, the 10th and 90th percentiles of the water-balance depth and
#   of the deepest records, and the ratio water balance / measured at each
#   percentile; the median water-balance depth over the 90th percentile of
#   the measured, described
# - across the biomes, Pearson r of the 90th percentiles (values and logs)
# - number of plants: slope of ln(water balance / deepest record) on ln(number
#   of records of the site), pooled and with the biome as a fixed effect
# - 90 % intervals from 1,000 resamples of the 2-degree blocks
# - reading of each biome on the ratio at the 90th percentile: "deeper" if
#   the lower bound is above 1, "shallower" if the upper bound is below 1,
#   else "matches the deep tail"; the number of plants changes the gap
#   within the biomes only if the within-biome slope has its upper bound
#   below 0
# Part 2 reads back the site table written by part 1 (values rounded to 4
# decimals), as the analysis did, so its table is reproduced to the last
# digit.
#
# Note on signs: the tables keep ln(observed / water balance), the sense in
# which the gate and the reading were fixed; figure 4 and Extended Data
# Fig. 9 show ln(water balance / observed).
#
# usage: source() it, after scripts/03_modeling/05_holdout_metrics.R (site
#   biomes) and the downloads of scripts/05_representations/01 (Stocker maps)
# cost: about a minute
#
# inputs:
#   paths$tables/holdout_location_biomes.csv          sites, biome, biome group
#   paths$outputs/audit/rooting_depth_locations.csv   records per site, median
#                                                     and deepest record, share
#                                                     of reached and indirect
#                                                     records
#   paths$derived/responses_chapter.csv               ln(cm) of each site
#   paths$derived/covariates_chapter_250m.csv         chelsa_bio12, chelsa_bio15
#   paths$roots_raw/stocker_2023/cwdx80.nc, zroot_cwd80.nc  (Zenodo 10885724)
# outputs (paths$tables; sep ";", decimal ",", UTF-8 BOM, empty = NA):
#   stocker_depth_points.csv     one row per site: median and deepest observed
#                                depth, records, Stocker depth, storage, soil
#                                capacity, flags, bio12, bio15, biome
#   stocker_depth_stage1.csv     value (median or max) x set x statistic:
#                                estimate and 90 % interval; counts, gate,
#                                reading
#   stocker_biome_quantiles.csv  statistic x biome: estimate, 90 % interval,
#                                reading
# supports: Methods "Measured rooting depth and water balance" (1,008
#   complete sites, 987 with a Stocker value in 283 blocks; kappa; Spearman
#   within biome groups; plants per site); Abstract (3.3 to 5.5 times the
#   deepest measured root in the tropics); Results (twice, more than three
#   and five times; five of the eight biomes; about fourfold in tropical
#   savannas and twofold in temperate forests); Fig. 4a-c; Extended Data
#   Fig. 9; Supplementary Note 11 (the reference values of the barrier
#   check)

library(dplyr)
library(tidyr)
library(readr)
library(tibble)
library(terra)
library(survival)

source(file.path(getOption("root_systems.root", "."), "scripts/00_config.R"))
source(file.path(project_root, "scripts/functions/roots_figure.R"))

options(scipen = 999)

# settings ---------------------------------------------------------------------

f_loc <- file.path(paths$tables, "holdout_location_biomes.csv")
f_audit <- file.path(paths$outputs, "audit", "rooting_depth_locations.csv")
f_resp <- file.path(paths$derived, "responses_chapter.csv")
f_cov <- file.path(paths$derived, "covariates_chapter_250m.csv")
f_s <- file.path(paths$roots_raw, "stocker_2023", "cwdx80.nc")
f_z <- file.path(paths$roots_raw, "stocker_2023", "zroot_cwd80.nc")
n_boot <- 1000
# part 1; the same seed for both versions, so the two see the same resamples
seed <- 20261119
# part 2
seed_q <- 20261122
block_deg <- 2
min_biome <- 20
min_group <- 20
min_rho <- 0.2
min_groups_same <- 2
values <- c(median = "median of the plants of the site (chapter table)",
            max = "deepest record of the site (max_cm of the audit)")
focal <- c("Tropical grassland", "Tropical moist broadleaf")
reverse <- c("Boreal forest", "Desert and xeric shrubland")
ratio_gone <- 1.5
ratio_stays <- 2
min_records <- 3
nrows_breaks <- c(0, 1, 2, 5, 20, Inf)
nrows_labels <- c("1", "2", "3-5", "6-20", "> 20")
probs <- c(p10 = 0.10, p90 = 0.90)

stop_if_missing(c(f_loc, f_audit, f_resp, f_cov, f_s, f_z))
q05 <- function(x) stats::quantile(x, 0.05, na.rm = TRUE, names = FALSE)
q95 <- function(x) stats::quantile(x, 0.95, na.rm = TRUE, names = FALSE)

# resamples of the 2-degree blocks: rows of whole blocks drawn with
# replacement, the statistic on each resample
boot_blocks <- function(d, fun) {
  idx <- split(seq_len(nrow(d)), d$block)
  t(vapply(seq_len(n_boot), function(i) {
    rows <- unlist(idx[sample.int(length(idx), length(idx), replace = TRUE)], use.names = FALSE)
    fun(d[rows, ])
  }, numeric(length(fun(d)))))
}

# part 1: sites, observed depth, flags of the pits, covariates -----------------

loc <- read_csv_pt(f_loc) %>%
  dplyr::filter(target_var == "rooting_depth") %>%
  dplyr::transmute(sample_id = as.character(sample_id), latitude, longitude, biome_code = as.integer(biome_code),
                   biome, biome_group)
aud <- read_csv_pt(f_audit) %>%
  dplyr::transmute(sample_id = as.character(loc), n_rows, median_cm, max_cm, share_confirmed, share_indirect, origin)
# the response of the chapter table is ln(cm) (as modelled)
resp <- read_csv_pt(f_resp) %>%
  dplyr::filter(!is.na(rooting_depth)) %>%
  dplyr::transmute(sample_id = as.character(sample_id), ln_obs_med = rooting_depth)
cov <- readr::read_delim(f_cov, delim = ";", locale = readr::locale(decimal_mark = ",", grouping_mark = "."),
                         col_select = c(sample_id, chelsa_bio12, chelsa_bio15), show_col_types = FALSE,
                         progress = FALSE) %>%
  dplyr::transmute(sample_id = as.character(sample_id), bio12 = chelsa_bio12, bio15 = chelsa_bio15)
pts <- loc %>%
  dplyr::inner_join(resp, by = "sample_id") %>%
  dplyr::left_join(aud, by = "sample_id") %>%
  dplyr::left_join(cov, by = "sample_id")
if (nrow(pts) != nrow(loc)) stop("depth sites of the models missing in the chapter table")

# Stocker et al. at the sites (cell holding the site; no crs in the files)
read_nc <- function(f) {
  r <- terra::rast(f)[[1]]
  if (terra::crs(r) == "") terra::crs(r) <- "EPSG:4326"
  r
}
v <- terra::vect(as.data.frame(pts), geom = c("longitude", "latitude"), crs = "EPSG:4326")
pts$s_mm <- terra::extract(read_nc(f_s), v, ID = FALSE)[[1]]
pts$z_mm <- terra::extract(read_nc(f_z), v, ID = FALSE)[[1]]
pts <- pts %>%
  dplyr::mutate(s_mm = ifelse(is.finite(s_mm) & s_mm > 0, s_mm, NA_real_),
                z_mm = ifelse(is.finite(z_mm) & z_mm > 0, z_mm, NA_real_),
                ln_obs_max = ifelse(is.finite(max_cm) & max_cm > 0, log(max_cm), NA_real_),
                z_m = z_mm / 1000, ln_z = log(z_mm / 10),
                soil_capacity = s_mm / z_mm, capacity_2m_mm = 2000 * soil_capacity, z_above_2m = z_m > 2,
                pit = dplyr::case_when(is.na(share_confirmed) ~ "no flag (new sources)",
                                       share_indirect > 0 ~ "indirect record",
                                       share_confirmed == 1 ~ "complete",
                                       share_confirmed > 0 ~ "partly complete (censored)",
                                       TRUE ~ "lower bound (censored)"),
                complete = pit == "complete",
                flagged = pit %in% c("complete", "partly complete (censored)", "lower bound (censored)"),
                block = paste0(floor(latitude / block_deg), "_", floor(longitude / block_deg)),
                biome_short = ifelse(biome_code %in% seq_along(biome_label_short),
                                     biome_label_short[pmin(pmax(biome_code, 1L), length(biome_label_short))],
                                     NA_character_),
                nrows_class = as.character(cut(n_rows, nrows_breaks, labels = nrows_labels)))

use <- pts %>% dplyr::filter(is.finite(ln_z), is.finite(ln_obs_med))
cmp <- use %>% dplyr::filter(complete)
cen <- use %>%
  dplyr::filter(flagged) %>%
  dplyr::mutate(bio15_sd = as.numeric(scale(bio15)), bio12_sd = as.numeric(scale(bio12)))
if (any(!is.finite(cen$ln_obs_max))) stop("flagged sites without the deepest record of the audit")
biomes_ok <- cmp %>%
  dplyr::count(biome_short) %>%
  dplyr::filter(!is.na(biome_short), n >= min_biome) %>%
  dplyr::pull(biome_short)
groups_ok <- cmp %>%
  dplyr::count(biome_group) %>%
  dplyr::filter(!is.na(biome_group), n >= min_group) %>%
  dplyr::pull(biome_group)
if (!all(c(focal, reverse) %in% biomes_ok)) stop("a biome of the reading has < ", min_biome, " complete sites")
br15 <- stats::quantile(cmp$bio15, seq(0, 1, 0.2), na.rm = TRUE, names = FALSE)
br12 <- stats::quantile(cmp$bio12, seq(0, 1, 0.2), na.rm = TRUE, names = FALSE)
quint <- function(x, br) cut(x, unique(br), include.lowest = TRUE, labels = FALSE)
cmp <- cmp %>% dplyr::mutate(q15 = quint(bio15, br15), q12 = quint(bio12, br12))
# the observed value of each version
set_value <- function(d, v) {
  col <- if (v == "median") "ln_obs_med" else "ln_obs_max"
  d %>% dplyr::mutate(ln_obs = .data[[col]], ln_ratio = ln_obs - ln_z, obs_m = exp(ln_obs) / 100,
                      obs_above_2m = obs_m > 2)
}

# part 1: statistics -----------------------------------------------------------

rho_in <- function(d, v, grp = NULL) {
  if (!is.null(grp)) d <- d[d$biome_group %in% grp, ]
  ok <- is.finite(d$ln_ratio) & is.finite(d[[v]])
  if (sum(ok) < 3) return(NA_real_)
  suppressWarnings(stats::cor(d$ln_ratio[ok], d[[v]][ok], method = "spearman"))
}
med_in <- function(x, n_min = 1) if (sum(is.finite(x)) >= n_min) stats::median(x, na.rm = TRUE) else NA_real_
per_biome <- function(d, prefix, fun, n_min = 1) {
  stats::setNames(vapply(biomes_ok, function(b) med_in(fun(d$ln_ratio[d$biome_short %in% b]), n_min), numeric(1)),
                  paste0(prefix, biomes_ok))
}
stats_complete <- function(d) {
  b <- unname(stats::coef(stats::lm(ln_obs ~ ln_z, data = d))[2])
  po <- mean(d$z_above_2m == d$obs_above_2m)
  pz <- mean(d$z_above_2m)
  pob <- mean(d$obs_above_2m)
  pe <- pz * pob + (1 - pz) * (1 - pob)
  d3 <- d[d$n_rows >= min_records, ]
  c(slope = b,
    median_ratio = stats::median(d$ln_ratio),
    median_ratio_z_le_2m = med_in(d$ln_ratio[!d$z_above_2m]),
    median_ratio_z_gt_2m = med_in(d$ln_ratio[d$z_above_2m]),
    share_z_above_2m = 100 * pz, share_obs_above_2m = 100 * pob,
    agree_2m_pct = 100 * po, agree_2m_chance_pct = 100 * pe, kappa_2m = (po - pe) / (1 - pe),
    rho_bio15 = rho_in(d, "bio15"),
    rho_bio12 = rho_in(d, "bio12"),
    rho_nrows = rho_in(d, "n_rows"),
    stats::setNames(vapply(groups_ok, function(gr) rho_in(d, "bio15", gr), numeric(1)),
                    paste0("rho_bio15|group:", groups_ok)),
    stats::setNames(vapply(groups_ok, function(gr) rho_in(d, "bio12", gr), numeric(1)),
                    paste0("rho_bio12|group:", groups_ok)),
    stats::setNames(vapply(1:5, function(k) med_in(d$ln_ratio[d$q15 %in% k]), numeric(1)),
                    paste0("bio15_quintile_", 1:5)),
    stats::setNames(vapply(1:5, function(k) med_in(d$ln_ratio[d$q12 %in% k]), numeric(1)),
                    paste0("bio12_quintile_", 1:5)),
    stats::setNames(vapply(nrows_labels, function(k) med_in(d$ln_ratio[d$nrows_class %in% k]), numeric(1)),
                    paste0("nrows_class:", nrows_labels)),
    per_biome(d, "biome:", identity),
    per_biome(d, "zobs:", function(x) exp(-x)),
    per_biome(d3, "biome_n3:", identity, 5),
    per_biome(d3, "zobs_n3:", function(x) exp(-x), 5))
}
stats_censored <- function(d) {
  tryCatch({
    f1 <- survival::survreg(survival::Surv(ln_obs, complete) ~ ln_z, data = d, dist = "gaussian")
    f2 <- survival::survreg(survival::Surv(ln_ratio, complete) ~ bio15_sd + bio12_sd, data = d, dist = "gaussian")
    c(slope = unname(stats::coef(f1)[["ln_z"]]), coef_bio15_sd = unname(stats::coef(f2)[["bio15_sd"]]),
      coef_bio12_sd = unname(stats::coef(f2)[["bio12_sd"]]))
  }, error = function(e) c(slope = NA_real_, coef_bio15_sd = NA_real_, coef_bio12_sd = NA_real_))
}
sc <- "complete"
ss <- "complete exact + lower bounds censored"
tab_of <- function(est, bt, set, d) {
  tibble::tibble(set = set, n_locations = nrow(d), n_blocks = dplyr::n_distinct(d$block), statistic = names(est),
                 estimate = unname(est), p05 = apply(bt, 2, q05), p95 = apply(bt, 2, q95))
}
run_value <- function(v) {
  dc <- set_value(cmp, v)
  ds <- set_value(cen, v)
  set.seed(seed)
  bt_c <- boot_blocks(dc, stats_complete)
  set.seed(seed + 1)
  bt_s <- boot_blocks(ds, stats_censored)
  dplyr::bind_rows(tab_of(stats_complete(dc), bt_c, sc, dc), tab_of(stats_censored(ds), bt_s, ss, ds)) %>%
    dplyr::mutate(value = v, .before = 1)
}
st <- dplyr::bind_rows(lapply(names(values), run_value))
# counts in the complete set
cnt <- dplyr::bind_rows(lapply(names(values), function(v) {
  set_value(cmp, v) %>%
    dplyr::count(z_above_2m, obs_above_2m) %>%
    dplyr::transmute(value = v, set = sc, n_locations = nrow(cmp),
                     statistic = paste0("count: z ", ifelse(z_above_2m, "> 2 m", "<= 2 m"), ", observed ",
                                        ifelse(obs_above_2m, "> 2 m", "<= 2 m")),
                     estimate = n)
}))
n3 <- cmp %>%
  dplyr::filter(n_rows >= min_records, biome_short %in% biomes_ok) %>%
  dplyr::count(biome_short) %>%
  dplyr::transmute(value = "both", set = sc, statistic = paste0("count n_rows >= ", min_records, ": ", biome_short),
                   estimate = n)

# part 1: gate and the first gate, described -----------------------------------
# within-group rule: a biome group counts only with its interval off 0

gate_of <- function(v, var) {
  stv <- st %>% dplyr::filter(value == v)
  r <- stv %>% dplyr::filter(set == sc, statistic == paste0("rho_", var))
  wg <- stv %>% dplyr::filter(set == sc, startsWith(statistic, paste0("rho_", var, "|group:")))
  n_sig_same <- sum(sign(wg$estimate) == sign(r$estimate) & (wg$p95 < 0 | wg$p05 > 0), na.rm = TRUE)
  cen_coef <- stv$estimate[stv$set == ss & stv$statistic == paste0("coef_", var, "_sd")]
  ok_rho <- isTRUE((r$p95 < 0 | r$p05 > 0) & abs(r$estimate) >= min_rho)
  ok_groups <- n_sig_same >= min_groups_same
  ok_cens <- isTRUE(sign(r$estimate) == sign(cen_coef))
  tibble::tibble(value = v, set = "gate (main; within-group rule corrected)",
                 statistic = paste0(var, ": ", c(paste0("Spearman excludes 0 and |rho| >= ", min_rho),
                                                paste0("same sign with the interval off 0 within biome groups (",
                                                       n_sig_same, " of ", nrow(wg), ", >= ", min_groups_same,
                                                       " needed)"),
                                                "same sign in the censored sensitivity", "all three")),
                 estimate = as.numeric(c(ok_rho, ok_groups, ok_cens, ok_rho & ok_groups & ok_cens)))
}
gate <- dplyr::bind_rows(lapply(names(values), function(v) {
  gv <- dplyr::bind_rows(gate_of(v, "bio15"), gate_of(v, "bio12"))
  dplyr::bind_rows(gv, tibble::tibble(value = v, set = "gate (main; within-group rule corrected)",
                                      statistic = "systematic (bio15 or bio12 passes all three)",
                                      estimate = as.numeric(any(gv$estimate[grepl("all three$", gv$statistic)] == 1))))
}))
desc <- dplyr::bind_rows(lapply(names(values), function(v) {
  stv <- st %>% dplyr::filter(value == v)
  sl <- stv %>% dplyr::filter(set == sc, statistic == "slope")
  sl_s <- stv %>% dplyr::filter(set == ss, statistic == "slope")
  bi <- stv %>% dplyr::filter(set == sc, startsWith(statistic, "biome:"))
  apart <- if (nrow(bi) >= 2) outer(bi$p95, bi$p05, "<") else matrix(FALSE, 0, 0)
  pr <- which(apart, arr.ind = TRUE)
  txt <- if (nrow(pr) > 0) {
    paste(sub("^biome:", "", bi$statistic[pr[, 1]]), "below", sub("^biome:", "", bi$statistic[pr[, 2]]),
          collapse = "; ")
  } else ""
  tibble::tibble(value = v, set = "described (first gate, not deciding)",
                 statistic = c("slope excludes 1 (same sign censored)", "biome pairs with intervals apart"),
                 estimate = c(as.numeric(isTRUE((sl$p95 < 1 | sl$p05 > 1) &
                                                  sign(sl$estimate - 1) == sign(sl_s$estimate - 1))), nrow(pr)),
                 note = c("", txt))
}))

# part 1: reading fixed before the deepest-record run --------------------------

verdict_of <- function(m, lo, hi) {
  if (!is.finite(m)) return("not enough locations")
  if (m >= ratio_stays && is.finite(lo) && lo > ratio_gone) return("stays")
  if (m <= ratio_gone && is.finite(hi) && hi < ratio_stays) return("gone")
  "grey zone"
}
reading <- st %>%
  dplyr::filter(set == sc, statistic %in% paste0("zobs:", c(focal, reverse))) %>%
  dplyr::mutate(biome = sub("^zobs:", "", statistic),
                verdict = ifelse(biome %in% focal, mapply(verdict_of, estimate, p05, p95),
                                 ifelse(is.finite(p95) & p95 < 1, "reversed: observed deeper than Stocker",
                                        ifelse(is.finite(p05) & p05 > 1, "not reversed", "unclear"))))
rd_max <- reading %>% dplyr::filter(value == "max", biome %in% focal)
overall <- if (all(rd_max$verdict == "gone")) {
  "GONE: with the deepest roots the gap of the tropics is within 1.5 (definitional)"
} else if (all(rd_max$verdict == "stays")) {
  "STAYS: with the deepest roots Stocker is still >= 2 times deeper in the tropics"
} else {
  "GREY ZONE: left to the authors"
}

# part 1: tables ---------------------------------------------------------------

tab <- dplyr::bind_rows(
  st, cnt, n3, gate, desc,
  reading %>% dplyr::transmute(value, set = "reading (fixed before the max run)",
                               statistic = paste0(biome, ": median of z / obs"), estimate, p05, p95, note = verdict),
  tibble::tibble(value = "max", set = "reading (fixed before the max run)",
                 statistic = "overall (tropical savannas and tropical moist forests)", note = overall)
) %>%
  dplyr::select(value, set, n_locations, n_blocks, statistic, estimate, p05, p95, note)
write_table(tab, "stocker_depth_stage1.csv", na = "", digits = 4)
pts_out <- pts %>%
  dplyr::mutate(obs_med_m = exp(ln_obs_med) / 100, obs_max_m = exp(ln_obs_max) / 100,
                ln_ratio_med = ln_obs_med - ln_z, ln_ratio_max = ln_obs_max - ln_z) %>%
  dplyr::select(sample_id, latitude, longitude, biome_code, biome_short, biome_group, pit, n_rows, share_confirmed,
                share_indirect, origin, obs_med_m, obs_max_m, z_m, s_mm, soil_capacity, capacity_2m_mm,
                ln_ratio_med, ln_ratio_max, z_above_2m, bio12, bio15)
write_table(pts_out, "stocker_depth_points.csv", na = "", digits = 4)

# part 2: complete sites, deepest record, from the table of part 1 -------------

qpts <- read_csv_pt(file.path(paths$tables, "stocker_depth_points.csv"))
qcmp <- qpts %>%
  dplyr::filter(pit == "complete", is.finite(z_m), is.finite(obs_max_m), z_m > 0, obs_max_m > 0) %>%
  dplyr::mutate(block = paste0(floor(latitude / block_deg), "_", floor(longitude / block_deg)),
                ln_ratio = log(z_m / obs_max_m), ln_n = log(n_rows))
q_biomes <- qcmp %>%
  dplyr::count(biome_short) %>%
  dplyr::filter(!is.na(biome_short), n >= min_biome) %>%
  dplyr::arrange(dplyr::desc(n)) %>%
  dplyr::pull(biome_short)
qcmp <- qcmp %>% dplyr::filter(biome_short %in% q_biomes)

# part 2: statistics -----------------------------------------------------------

cols_biome <- c("z_p10", "z_p90", "obs_p10", "obs_p90", "ratio_p10", "ratio_p90", "ratio_median_z_to_obs_p90")
stats_q <- function(d) {
  m <- t(vapply(q_biomes, function(b) {
    x <- d[d$biome_short == b, ]
    if (nrow(x) < 2) return(rep(NA_real_, length(cols_biome)))
    qz <- stats::quantile(x$z_m, probs, names = FALSE)
    qo <- stats::quantile(x$obs_max_m, probs, names = FALSE)
    c(qz, qo, qz / qo, stats::median(x$z_m) / qo[2])
  }, numeric(length(cols_biome))))
  colnames(m) <- cols_biome
  ok <- stats::complete.cases(m[, c("z_p90", "obs_p90")])
  by_biome <- stats::setNames(as.vector(m), as.vector(outer(q_biomes, cols_biome, function(b, s) paste0(s, "|", b))))
  b_pool <- unname(stats::coef(stats::lm(ln_ratio ~ ln_n, data = d))[["ln_n"]])
  b_within <- unname(stats::coef(stats::lm(ln_ratio ~ ln_n + factor(biome_short), data = d))[["ln_n"]])
  c(by_biome,
    r_p90_values = if (sum(ok) >= 3) stats::cor(m[ok, "z_p90"], m[ok, "obs_p90"]) else NA_real_,
    r_p90_logs = if (sum(ok) >= 3) stats::cor(log(m[ok, "z_p90"]), log(m[ok, "obs_p90"])) else NA_real_,
    slope_plants_pooled = b_pool,
    slope_plants_within_biomes = b_within)
}
est_q <- stats_q(qcmp)
set.seed(seed_q)
bt_q <- boot_blocks(qcmp, stats_q)
tab_q <- tibble::tibble(key = names(est_q), estimate = unname(est_q), p05 = apply(bt_q, 2, q05),
                        p95 = apply(bt_q, 2, q95)) %>%
  dplyr::mutate(statistic = sub("[|].*$", "", key),
                biome = ifelse(grepl("[|]", key), sub("^.*[|]", "", key), "all biomes"))
n_by <- qcmp %>%
  dplyr::group_by(biome_short) %>%
  dplyr::summarise(n_locations = dplyr::n(), n_blocks = dplyr::n_distinct(block), .groups = "drop")

# part 2: reading fixed before the run -----------------------------------------

read90 <- tab_q %>%
  dplyr::filter(statistic == "ratio_p90") %>%
  dplyr::mutate(reading = dplyr::case_when(is.finite(p05) & p05 > 1 ~ "deeper: beyond the deep tail of the measurements",
                                           is.finite(p95) & p95 < 1 ~ "shallower than the deep tail",
                                           TRUE ~ "matches the deep tail"))
sw <- tab_q %>% dplyr::filter(statistic == "slope_plants_within_biomes")
read_plants <- if (isTRUE(sw$estimate < 0 & sw$p95 < 0)) {
  "the gap falls with more plants within the biomes"
} else {
  "no fall of the gap with more plants within the biomes"
}
tab_q_out <- tab_q %>%
  dplyr::left_join(read90 %>% dplyr::select(key, reading), by = "key") %>%
  dplyr::left_join(n_by, by = c("biome" = "biome_short")) %>%
  dplyr::mutate(reading = dplyr::case_when(statistic == "slope_plants_within_biomes" ~ read_plants,
                                           TRUE ~ dplyr::coalesce(reading, ""))) %>%
  dplyr::select(statistic, biome, n_locations, n_blocks, estimate, p05, p95, reading)
write_table(tab_q_out, "stocker_biome_quantiles.csv", na = "", digits = 4)

# check ------------------------------------------------------------------------
# expected: 1,843 sites; the chapter value equal to the median of the audit
# and the deepest record never below it; soil capacity S/z 0.035 to 0.29
# (median 0.058); 1,008 complete sites, 987 with a Stocker value in 283
# blocks; the median version: slope 0.146, median log ratio -0.82, rho -0.25
# with bio15 and bio12, savannas -1.70; the reverse (z / obs below 1) in the
# boreal forests; part 2: 987 sites in 8 biomes, the median water-balance
# depth over the 90th percentile of the deepest records at or below about 1
# in most biomes (tropical moist forests about 0.6) and near 2.8 in the
# tropical savannas, the pooled slope on the number of plants near -0.17 and
# the within-biome one near 0

chk_obs <- pts %>% dplyr::filter(!is.na(median_cm))
message("sites: ", nrow(pts), "; with Stocker: ", sum(is.finite(pts$ln_z)), "; chapter depth equal to the median ",
        "of the audit (1 %): ", sum(abs(exp(chk_obs$ln_obs_med) / chk_obs$median_cm - 1) < 0.01), " of ", nrow(chk_obs),
        "; deepest record >= median: ", sum(chk_obs$max_cm >= chk_obs$median_cm * 0.999), " of ", nrow(chk_obs))
message("soil capacity S/z (P1, median, P99): ",
        paste(round(stats::quantile(pts$soil_capacity, c(0.01, 0.5, 0.99), na.rm = TRUE), 3), collapse = ", "))
print(table(pit = pts$pit, stocker = is.finite(pts$ln_z)))
message("complete sites with Stocker: ", nrow(cmp), " in ", dplyr::n_distinct(cmp$block), " blocks; biome groups ",
        "with >= ", min_group, ": ", paste(groups_ok, collapse = ", "))
key <- c("slope", "median_ratio", "share_z_above_2m", "share_obs_above_2m", "agree_2m_pct", "agree_2m_chance_pct",
         "kappa_2m", "rho_bio15", "rho_bio12", "rho_nrows", "coef_bio15_sd", "coef_bio12_sd",
         paste0("zobs:", c(focal, reverse)), paste0("zobs_n3:", c(focal, reverse)))
print(tab %>%
        dplyr::filter(statistic %in% key | grepl("\\|group:|^nrows_class:|^count", statistic) |
                        !set %in% c(sc, ss)) %>%
        dplyr::select(value, set, statistic, estimate, p05, p95, note),
      n = Inf, width = Inf)
message("reading (max, fixed before): ", overall)
message("part 2: ", nrow(qcmp), " complete sites with Stocker in ", length(q_biomes), " biomes with >= ", min_biome)
print(tab_q_out %>% dplyr::filter(statistic %in% c("ratio_p90", "ratio_p10", "ratio_median_z_to_obs_p90")) %>%
        dplyr::arrange(statistic, dplyr::desc(estimate)), n = Inf, width = Inf)
print(tab_q_out %>% dplyr::filter(biome == "all biomes"), n = Inf, width = Inf)
message("number of plants: ", read_plants)
