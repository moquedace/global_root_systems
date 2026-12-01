rm(list = ls()); gc()

# the six checks whose numbers the article reports
#
# (a) D95 truncation by minimum excavation depth: measured root profiles
#     dug to a fixed depth (NEON megapits; three tropical sets) are cut at
#     shallower depths and the D95 refitted with the fit of the chapter
#     (functions/d95_fit.R), paired on the same profile; the rules of a cut
#     and the decision were fixed before the run. Sets the rule of the D95
#     table (dug to 100 cm or more, or a complete profile).
# (b) transfer to the compilation of Mailloux et al. (2025): a quantile
#     random forest (ranger, 500 trees, no predictor selection) trained on
#     the FRED rooting-depth sites only, with the 146 layers that the stack
#     held at the time (catalog.csv: without the three subsurface layers,
#     with the two layers derived from root data), predicts the Mailloux
#     sites whose references are absent from FRED (first author and year)
#     and that do not coincide with a FRED site; NSE weighted by 1 / sites
#     in the 0.5-degree cell, MAE ratio to the training mean, Spearman with
#     a 95 % interval from 1,000 resamples of the studies.
# (c) complete test points and MAE in units: the rooting-depth metrics of
#     the representations and of the simple alternatives on the test points
#     of the 100 hold-out runs where every record reached the end of the
#     roots (the flag of the water-balance comparison), with and without the
#     Mailloux sites at a barrier; MAE of the three maps in m, m and ratio.
# (d) water balance without the barrier sites, and kappas at 1 and 3 m: the
#     statistics of the water-balance comparison (Fig. 4a-c) recomputed with
#     their seeds and blocks, with every complete site (reproduces the
#     published tables) and without the 17 Mailloux sites at a barrier;
#     Cohen's kappa of "deeper than 1 m" and "deeper than 3 m" beside 2 m.
# (e) IPCC Tier 1 with the biomass class of the measured AGB: an inventory
#     takes the biomass class of a stratum from its own plots, not from a
#     global map, so the root biomass test of the forest test stands
#     (06_applications/05_carbon_at_sites.R) is repeated with the class of
#     each stand taken from its measured AGB; the strata otherwise as the
#     article (zone, continent, origin and leaf type of the 250 m cell).
# (f) lower bounds of the rooting depth, refit on the complete sites: 710 of
#     the 1,843 rooting-depth sites are lower bounds (the excavation stopped
#     before the end of the roots) used as measured values; the final model
#     is refitted with its predictors and mtry on the complete sites only
#     (and, as a control, on every site with other seeds), 10 seeds each,
#     and its median compared with that of the final model on 10,000 random
#     land cells.
#
# usage: source() it (the six checks), or
#   Rscript scripts/09_checks/01_reported_checks.R a c
# (a) and (b) need only the field data and the stack; (c) and (d) run after
#   scripts/06_applications/01_water_balance.R and the benchmark; (e) after
#   scripts/06_applications/03_ipcc_lookup.R and 05_carbon_at_sites.R; (f)
#   after the final model, the hold-out runs and
#   scripts/04_prediction/03_map_sample.R
# cost: (a) about a minute; (b) a few minutes; (c) a minute; (d) a few
#   minutes (four sets of 1,000 resamples); (e) about a minute; (f) the
#   first run reads the 66 predictors at the 10,000 cells from the stack
#   (about 5,700 COG tiles of 512 x 512 cells per layer, about 100 GB read;
#   tens of minutes with n_cores processes, kept in a cache for the next
#   runs), then 20 forests of 500 trees in parallel (about a minute)
#
# inputs:
#   (a) paths$roots_raw/neon_dp1_10066 (mpr_perdepthincrement.csv,
#       mpr_perrootsample.csv), cordeiro_2024_panama, giacom_2026_cerrado,
#       le_stradic_2025_cerrado (scripts/02_responses); paths$derived/
#       new_sources_units.csv (check of the fit)
#   (b) paths$outputs/test4/rooting_depth_rows.csv (FRED and Mailloux rows,
#       scripts/02_responses); paths$derived/covariates_chapter_250m.csv
#       (scripts/03_modeling/01_extract_covariates.R); paths$stack/
#       catalog.csv (the 146 layers); paths$roots_raw/mailloux_2025/
#       README.md (reference list, downloaded by hand with the Mailloux data)
#   (c) paths$outputs/performance_models_final/qrf/<property>/performance/
#       pred_obs/pred_obs_full.csv; paths$tables/stocker_depth_points.csv,
#       benchmark_points.csv, benchmark_by_run.csv, biome_baseline_points.csv,
#       biome_baseline_by_run.csv, spatial_null_points.csv,
#       spatial_null_by_run.csv
#   (d) paths$tables/stocker_depth_points.csv, stocker_depth_stage1.csv,
#       stocker_biome_quantiles.csv; paths$outputs/audit/
#       rooting_depth_locations.csv; paths$derived/responses_chapter.csv
#   (e) paths$tables/ipcc_points.csv, ratio_measured_locations.csv and
#       ratio_inventory_summary.csv (06_applications/05_carbon_at_sites.R),
#       n8_ipcc_lookup.csv (06_applications/03_ipcc_lookup.R);
#       paths$outputs/performance_models_final/qrf/root_shoot_ratio/
#       performance/pred_obs/pred_obs_full.csv
#   (f) paths$tables/stocker_depth_points.csv; paths$outputs/
#       spatial_models_final/qrf/rooting_depth/model/
#       rooting_depth_model_bundle.rds (03_modeling/02_fit_final_model.R);
#       the model table of read_model_data_final() (paths$derived/
#       responses_chapter.csv, covariates_chapter_250m.csv);
#       paths$figures/data/map_sample_5km.parquet
#       (04_prediction/03_map_sample.R); the 250 m stack
#       (read_stack_catalog())
# outputs:
#   (a) paths$outputs/d95_truncation/profiles.csv (one row per profile,
#       reference and cut), units.csv (per pit or site), summary.csv (per
#       reference, cut, definition and group, with each rule), decision.csv
#   (b) paths$outputs/test4/mailloux_reference_audit.csv,
#       robust_external.csv
#   (c) paths$tables/depth_complete_by_run.csv, depth_complete_summary.csv,
#       depth_complete_paired.csv, depth_complete_counts.csv,
#       mae_natural_units.csv
#   (d) paths$tables/water_barrier_counts.csv, water_barrier_sensitivity.csv
#   (e) paths$tables/ipcc_points_measured_class.csv (one row per ratio site:
#       stratum, AGB of the map in dry matter and measured, the two classes,
#       strict and expanded R by each class and their rows of Table 4.4),
#       ipcc_measured_class_by_run.csv (version, domain, subset, run,
#       estimate, n, stock bias plain and declustered, bias factor, weighted
#       NSE), ipcc_measured_class_summary.csv (median and P5-P95 over the
#       runs)
#   (f) paths$tables/complete_refit_by_seed.csv (training set, seed, biome
#       group, cells, medians in m, ratios refit / final, share of cells
#       shallower), complete_refit_summary.csv (over the seeds, with the
#       sites of each training set); the covariates at the cells in
#       paths$figures/data/complete_refit_cells_rooting_depth.rds (cache)
# supports:
#   (a) Methods "Field measurements" (100 profiles from 34 NEON pits reaching
#       150 cm; median D95 7 % below with the cut at 100 cm), Supplementary
#       Note 2
#   (b) Results (186 sites from 106 studies, weighted NSE 0.28), Methods
#       "Transfer between compilations", Supplementary Note 7
#   (c) Results ("96 of 100 runs"), Supplementary Note 11 (complete test
#       points; MAE of 1.84 m, 0.53 m and 0.158)
#   (d) Methods "Measured rooting depth and water balance" (the 17 sites),
#       Supplementary Note 11 (kappa 0.066 to 0.065; kappas at 1 and 3 m)
#   (e) Results "Allocation and forest root carbon" (the excess remained
#       with the biomass class of each stand), Methods "Forest root carbon"
#       (the second version with the measured class), Supplementary Note 9
#       (the class of the map equal to the measured one at 134 of the 323
#       forest sites, the IPCC ratio changed at 130; 1.14 (1.05 to 1.33) in
#       all forests, 1.29 (1.00 to 2.09) in tropical moist forest, strict
#       1.10)
#   (f) Methods "Field measurements" (the final model refitted with the
#       complete sites only), Supplementary Note 11 (the median at 10,000
#       land cells +3.8 % to +6.8 % over 10 seeds against -1.5 % to +3.8 %
#       for the control; zero change per cell; -5 % in the tropics to +9 %
#       in boreal forests)

library(dplyr)
library(tidyr)
library(readr)
library(tibble)
library(ranger)
library(terra)
library(arrow)

source(file.path(getOption("root_systems.root", "."), "scripts/00_config.R"))
# the model protocol (model_common.R through roots_model.R, which also
# attaches quantregForest and caret): read_model_data_final(),
# prepare_target(), pad_values_nodes() and the seed of the protocol, for (f)
source(file.path(project_root, "scripts/functions/roots_model.R"))
source(file.path(project_root, "scripts/functions/roots_figure.R"))
# the codes of the IPCC strata (n8_agb_class(), n8_combo_id()), for (e)
source(file.path(project_root, "scripts/functions/carbon.R"))
# the D95 fit of the chapter: fewest increments of a profile and largest
# extrapolated / interpolated D95, as in the D95 table (set before sourcing)
min_increments <- 3
ext_max_ratio <- 2
source(file.path(project_root, "scripts/functions/d95_fit.R"))

# settings -------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
checks_all <- c("a", "b", "c", "d", "e", "f")
checks_run <- if (length(args) > 0) args else checks_all
if (length(setdiff(checks_run, checks_all)) > 0) stop("the checks are a, b, c, d, e and f")
dir_holdout <- file.path(paths$outputs, "performance_models_final", "qrf")

# (a) d95 truncation by minimum excavation depth -----------------------------
#
# material, measured increments only:
# - NEON megapit (DP1.10066.001), live roots of all sizes; 10-cm increments
#   to 1 m and mostly 20-cm below; 3 profiles per pit, one pit per site, dug
#   to 2 m or to an impeding layer (a fixed protocol, not until the roots end)
# - Cordeiro et al. 2024 (Panama), Giacom et al. 2026 and Le Stradic et al.
#   2025 (Cerrado): profiles to 100-120 cm, used only against the 100-cm
#   reference (cuts 30 and 60)
# - not used: the layer fractions of the Schenk and Jackson profiles (they
#   come from the fitted curve of each profile, so a cut gives the curve back)
# rules fixed before the run:
# - references: the profile cut at 150 cm (decides); 200 cm as a
#   sensitivity; 100 cm, with the tropical sources, for the cuts 30 and 60
# - cut at d: the increments that end at d or above (bottom <= d); only
#   profiles that reach the reference enter
# - per profile and cut, for the extrapolated D95 (95 % of the fitted total,
#   the D95 of the chapter) and the interpolated one (95 % of the sampled
#   total): signed relative error (cut - reference) / reference on the
#   profiles valid at both; excluded share = profiles left out by the rules
#   among those that reach the reference (the 2 x rule protects the
#   extrapolation only, so it does not exclude from the interpolated)
# - unit: the pit (NEON) or the site; per unit the median over its profiles
#   (errors) or the share (excluded), then each unit with the same weight
# - a cut passes, for one definition, when the median signed error is within
#   +-20 %, the P90 of the absolute error is below 50 % and the excluded
#   share is at most 10 percentage points above the one at the reference
# - decision (150-cm reference): the minimum dug depth is the shallowest cut
#   that passes together with every deeper cut up to 100 cm; the extrapolated
#   definition if it passes, else the interpolated; if neither passes at
#   100 cm: plan B, D95 within 0-100 cm

check_a <- function() {
  dir_out <- file.path(paths$outputs, "d95_truncation")
  dir_raw <- paths$roots_raw
  ref_spec <- tibble::tribble(
    ~ref_cm, ~role, ~sources, ~cuts,
    150, "main", "neon", "30;60;100",
    200, "sensitivity", "neon", "30;60;100;150",
    100, "tropical", "neon;cordeiro;giacom;le_stradic", "30;60"
  )
  max_median_error <- 0.20      # |median signed relative error|
  max_p90_abs_error <- 0.50     # P90 of the absolute relative error
  max_extra_excluded <- 0.10    # excluded share at the cut minus at the reference
  decision_cuts <- c(30, 60, 100)
  rule_2x <- "extrapolated D95 > 2 x interpolated (Schenk and Jackson rule)"

  num <- function(x) suppressWarnings(as.numeric(gsub(",", ".", as.character(x))))
  rd2 <- function(file) {
    readr::read_csv2(file, col_types = readr::cols(.default = "c"), show_col_types = FALSE, progress = FALSE)
  }
  rdl <- function(f) {
    x <- utils::read.delim(f, check.names = FALSE, stringsAsFactors = FALSE, strip.white = TRUE)
    names(x) <- trimws(gsub('"', "", names(x)))
    x[] <- lapply(x, function(v) trimws(gsub('"', "", as.character(v))))
    x
  }
  p90 <- function(x) {
    x <- x[!is.na(x)]
    if (length(x) == 0) NA_real_ else unname(stats::quantile(x, 0.9))
  }
  med <- function(x) {
    x <- x[!is.na(x)]
    if (length(x) == 0) NA_real_ else stats::median(x)
  }

  # profiles: one row per increment (source, unit, id_raw, bottom_cm, mass)
  # NEON megapit: live roots of every size per increment; an increment
  # without live roots counts 0
  dir_n66 <- file.path(dir_raw, "neon_dp1_10066")
  neon_inc <- rd2(file.path(dir_n66, "mpr_perdepthincrement.csv")) %>%
    dplyr::transmute(siteID, pitProfileID, depthIncrementID, bottom = num(bottomDepth)) %>%
    dplyr::distinct(depthIncrementID, .keep_all = TRUE)
  neon_live <- rd2(file.path(dir_n66, "mpr_perrootsample.csv")) %>%
    dplyr::filter(rootStatus %in% "live") %>%
    dplyr::group_by(depthIncrementID) %>%
    dplyr::summarise(mass = sum(num(incrementRootBiomass), na.rm = TRUE), .groups = "drop")
  prof_neon <- neon_inc %>%
    dplyr::left_join(neon_live, by = "depthIncrementID") %>%
    dplyr::transmute(source = "neon", unit = siteID, id_raw = pitProfileID, bottom_cm = bottom,
                     mass = dplyr::coalesce(mass, 0))
  # Cordeiro et al. 2024 (Panama): live fine and coarse roots per 10-cm
  # increment and plot
  sites_cor <- readr::read_csv(file.path(dir_raw, "cordeiro_2024_panama", "4__Sites_information.csv"), skip = 1,
                               col_types = readr::cols(.default = "c"), show_col_types = FALSE) %>%
    dplyr::filter(!is.na(Site), Site != "")
  prof_cordeiro <- readr::read_csv(file.path(dir_raw, "cordeiro_2024_panama", "1__Dataset.csv"), skip = 1,
                                   col_types = readr::cols(.default = "c"), show_col_types = FALSE) %>%
    dplyr::filter(!is.na(Site), Site %in% sites_cor$Site) %>%
    dplyr::transmute(source = "cordeiro", unit = Site, id_raw = paste(Site, Plot),
                     bottom_cm = num(sub("^\\s*[0-9.]+\\s*-\\s*([0-9.]+).*$", "\\1", `Depth interval`)),
                     mass = dplyr::coalesce(num(`Live fine root biomass (g)`), 0) +
                       dplyr::coalesce(num(`Coarse root biomass (g)`), 0)) %>%
    dplyr::group_by(source, unit, id_raw, bottom_cm) %>%
    dplyr::summarise(mass = sum(mass), .groups = "drop")
  # Le Stradic et al. 2025 (Cerrado): non-invaded open savanna, absorptive
  # and transport roots in 10-cm layers
  prof_lestradic <- rdl(file.path(dir_raw, "le_stradic_2025_cerrado", "root_along_depth.txt")) %>%
    dplyr::filter(vegetation == "campo_sujo") %>%
    dplyr::transmute(source = "le_stradic", unit = tolower(site), id_raw = paste(tolower(site), gsub("_", "", plot)),
                     bottom_cm = num(depth),
                     mass = rowSums(cbind(num(DW_abs_total_g_m3), num(DW_trans_total_g_m3)), na.rm = TRUE) * 0.1)
  # Giacom et al. 2026 (Cerrado, Itirapina): native savanna, all roots per
  # layer
  zf <- file.path(dir_raw, "giacom_2026_cerrado", "eidc_fe698eec.zip")
  prof_giacom <- readr::read_csv(unz(zf, "data/root_biomass.csv"), col_types = readr::cols(.default = "c"),
                                 show_col_types = FALSE) %>%
    dplyr::filter(vegetation == "NAT") %>%
    dplyr::group_by(id_raw = paste(patch, plot), bottom_cm = num(sub("^.*-", "", depth))) %>%
    dplyr::summarise(mass = sum(num(biomass), na.rm = TRUE), .groups = "drop") %>%
    dplyr::mutate(source = "giacom", unit = "Itirapina")

  prof <- dplyr::bind_rows(prof_neon, prof_cordeiro, prof_lestradic, prof_giacom) %>%
    dplyr::filter(!is.na(bottom_cm), !is.na(mass)) %>%
    dplyr::mutate(id = paste(source, id_raw))
  reach <- prof %>%
    dplyr::group_by(source, unit, id, id_raw) %>%
    dplyr::summarise(max_bottom = max(bottom_cm), .groups = "drop")
  message("(a) profiles read, by source (profiles; units; reaching 100, 150 and 200 cm):")
  print(as.data.frame(reach %>%
                        dplyr::group_by(source) %>%
                        dplyr::summarise(profiles = dplyr::n(), units = dplyr::n_distinct(unit),
                                         ge100 = sum(max_bottom >= 100), ge150 = sum(max_bottom >= 150),
                                         ge200 = sum(max_bottom >= 200), .groups = "drop")))

  # check of the fit: the whole NEON profiles give back the D95 of the D95
  # table (same data, same fit)
  u_new <- rd2(file.path(paths$derived, "new_sources_units.csv")) %>%
    dplyr::filter(source %in% "neon_dp1_10066", variable %in% "d95_extrapolated") %>%
    dplyr::transmute(id_raw = unit_id, d95_ext_table = num(value), d95_int_table = num(d95_int))
  chk <- prof %>%
    dplyr::filter(source == "neon") %>%
    dplyr::transmute(id = id_raw, bottom_cm, mass) %>%
    fit_profiles() %>%
    dplyr::inner_join(u_new, by = c("id" = "id_raw"))
  message("(a) check of the fit against the D95 table (", nrow(chk), " NEON profiles): largest difference ",
          signif(max(abs(chk$d95_ext - chk$d95_ext_table), na.rm = TRUE), 3), " m (extrapolated) and ",
          signif(max(abs(chk$d95_int - chk$d95_int_table), na.rm = TRUE), 3), " m (interpolated); expected 0")

  # fits at each reference and cut: the profiles cut at d (increments that
  # end at d or above)
  fit_at <- function(p, d) {
    p %>%
      dplyr::filter(bottom_cm <= d) %>%
      dplyr::select(id, bottom_cm, mass) %>%
      fit_profiles()
  }
  res <- list()
  for (k in seq_len(nrow(ref_spec))) {
    r <- ref_spec[k, ]
    srcs <- strsplit(r$sources, ";", fixed = TRUE)[[1]]
    cuts <- as.numeric(strsplit(r$cuts, ";", fixed = TRUE)[[1]])
    ids <- reach %>% dplyr::filter(source %in% srcs, max_bottom >= r$ref_cm)
    p <- prof %>% dplyr::filter(id %in% ids$id)
    f_ref <- fit_at(p, r$ref_cm) %>%
      dplyr::select(id, n_inc_ref = n_inc, depth_ref = depth_cm, d95_ext_ref = d95_ext, d95_int_ref = d95_int,
                    d50_ext_ref = d50_ext, reason_ref = reason)
    for (cc in cuts) {
      f_cut <- fit_at(p, cc) %>%
        dplyr::select(id, n_inc, depth_cut = depth_cm, d95_ext, d95_int, d50_ext, rmax, reason)
      res[[paste(r$ref_cm, cc)]] <- ids %>%
        dplyr::left_join(f_ref, by = "id") %>%
        dplyr::left_join(f_cut, by = "id") %>%
        dplyr::mutate(ref_cm = r$ref_cm, role = r$role, cut_cm = cc,
                      reason = dplyr::if_else(is.na(n_inc), "no increment above the cut", reason))
    }
    message("(a) reference ", r$ref_cm, " cm (", r$role, "): ", nrow(ids), " profiles in ",
            dplyr::n_distinct(ids$unit), " units; valid at the reference (extrapolated) ",
            sum(is.na(f_ref$reason_ref)))
  }

  # errors and exclusions
  pr <- dplyr::bind_rows(res) %>%
    dplyr::mutate(
      excl_ext_ref = !is.na(reason_ref),
      excl_int_ref = !is.na(reason_ref) & reason_ref != rule_2x,
      excl_ext = !is.na(reason),
      excl_int = !is.na(reason) & reason != rule_2x,
      err_ext = dplyr::if_else(!excl_ext_ref & !excl_ext, (d95_ext - d95_ext_ref) / d95_ext_ref, NA_real_),
      err_int = dplyr::if_else(!excl_int_ref & !excl_int, (d95_int - d95_int_ref) / d95_int_ref, NA_real_)) %>%
    dplyr::select(ref_cm, role, cut_cm, source, unit, id, max_bottom, n_inc_ref, depth_ref, d95_ext_ref, d95_int_ref,
                  d50_ext_ref, reason_ref, n_inc, depth_cut, d95_ext, d95_int, d50_ext, rmax, reason,
                  excl_ext_ref, excl_int_ref, excl_ext, excl_int, err_ext, err_int)
  long <- dplyr::bind_rows(
    pr %>% dplyr::transmute(ref_cm, role, cut_cm, source, unit, id, definition = "extrapolated", err = err_ext,
                            excl_ref = excl_ext_ref, excl = excl_ext),
    pr %>% dplyr::transmute(ref_cm, role, cut_cm, source, unit, id, definition = "interpolated", err = err_int,
                            excl_ref = excl_int_ref, excl = excl_int)
  )
  # per unit (pit or site): median of its profiles and excluded shares
  units <- long %>%
    dplyr::group_by(ref_cm, role, cut_cm, definition, source, unit) %>%
    dplyr::summarise(profiles = dplyr::n(), valid_both = sum(!is.na(err)), med_err = med(err),
                     med_abs_err = med(abs(err)), excl_ref = mean(excl_ref), excl_cut = mean(excl), .groups = "drop")
  # per reference, cut and definition, each unit with the same weight; the
  # 100-cm reference also split into NEON and the tropical sources
  summ_of <- function(u, grp) {
    u %>%
      dplyr::group_by(ref_cm, role, cut_cm, definition) %>%
      dplyr::summarise(group = grp, units = dplyr::n(), units_with_error = sum(!is.na(med_err)),
                       profiles = sum(profiles), median_error = med(med_err), p90_abs_error = p90(med_abs_err),
                       excluded_ref = mean(excl_ref), excluded_cut = mean(excl_cut), .groups = "drop")
  }
  summary_tab <- dplyr::bind_rows(
    summ_of(units, "all"),
    summ_of(units %>% dplyr::filter(role == "tropical", source == "neon"), "neon"),
    summ_of(units %>% dplyr::filter(role == "tropical", source != "neon"), "tropical")
  ) %>%
    dplyr::mutate(extra_excluded = excluded_cut - excluded_ref,
                  pass_median = abs(median_error) <= max_median_error,
                  pass_p90 = p90_abs_error < max_p90_abs_error,
                  pass_excluded = extra_excluded <= max_extra_excluded,
                  pass = dplyr::coalesce(pass_median & pass_p90 & pass_excluded, FALSE)) %>%
    dplyr::arrange(factor(role, c("main", "sensitivity", "tropical")), factor(group, c("all", "neon", "tropical")),
                   definition, cut_cm)

  # decision (150-cm reference): shallowest cut that passes together with
  # every deeper cut up to 100 cm
  min_depth_of <- function(def) {
    s <- summary_tab %>%
      dplyr::filter(role == "main", group == "all", definition == def, cut_cm %in% decision_cuts) %>%
      dplyr::arrange(cut_cm)
    for (i in seq_len(nrow(s))) if (all(s$pass[i:nrow(s)])) return(s$cut_cm[i])
    NA_real_
  }
  md_ext <- min_depth_of("extrapolated")
  md_int <- min_depth_of("interpolated")
  decision <- if (!is.na(md_ext)) {
    tibble::tibble(definition = "extrapolated (chapter)", min_dug_depth_cm = md_ext, plan_b = FALSE,
                   note = "the chapter definition passes from this cut on")
  } else if (!is.na(md_int)) {
    tibble::tibble(definition = "interpolated", min_dug_depth_cm = md_int, plan_b = FALSE,
                   note = "the extrapolated fails at 100 cm; the interpolated passes from this cut on")
  } else {
    tibble::tibble(definition = "D95 within 0-100 cm (plan B)", min_dug_depth_cm = 100, plan_b = TRUE,
                   note = "no definition passes at 100 cm")
  }

  ensure_dir(dir_out)
  readr::write_excel_csv2(pr, file.path(dir_out, "profiles.csv"), na = "")
  readr::write_excel_csv2(units, file.path(dir_out, "units.csv"), na = "")
  readr::write_excel_csv2(summary_tab, file.path(dir_out, "summary.csv"), na = "")
  readr::write_excel_csv2(decision, file.path(dir_out, "decision.csv"), na = "")

  # expected: 100 profiles from 34 NEON pits at the 150-cm reference; cut at
  # 100 cm 7 % below and passing; the decision 100 cm (extrapolated)
  message("(a) summary (errors as fractions; each unit with the same weight):")
  print(as.data.frame(summary_tab %>%
                        dplyr::select(ref_cm, role, group, definition, cut_cm, units, units_with_error, median_error,
                                      p90_abs_error, excluded_ref, excluded_cut, pass) %>%
                        dplyr::mutate(dplyr::across(c(median_error, p90_abs_error, excluded_ref, excluded_cut),
                                                    ~ round(.x, 3)))))
  message("(a) decision (rules fixed before the run):")
  print(as.data.frame(decision))
  message("(a) written to ", dir_out)
  invisible(NULL)
}

# (b) transfer to the mailloux et al. compilation ----------------------------
#
# - reference audit: key = first author surname + year; the Mailloux
#   "Reference" may be a citation or a number of the reference list of its
#   README; a Mailloux row is "in FRED" when its key is among the keys of
#   the FRED rooting-depth rows (the 0.01-degree filter of the rooting-depth
#   table misses a study with other coordinates)
# - one value per site (loc): the median of its rows; the training set is
#   every FRED site with covariates (log of the depth), the test set the
#   Mailloux sites of references not in FRED that are not FRED sites
# - covariates: the 146 layers of catalog.csv (not those added later to the
#   stack) at the sites, from the extraction of the chapter table
#   (covariates_chapter_250m.csv, key sample_id = loc, the same "lat lon"
#   key), which holds every FRED and Mailloux rooting-depth site; sites
#   without a cell of the domain within 1 km have no values and stay out
# - ranger: the quantile forest draws one training value per terminal node
#   and tree with the random generator of R, so the predictions depend on
#   its state; it is set with set.seed(seed) right before the fits (in the
#   working run the state came from the screening runs that preceded this
#   test)

check_b <- function() {
  dir_t4 <- file.path(paths$outputs, "test4")
  file_rows <- file.path(dir_t4, "rooting_depth_rows.csv")
  file_cov <- file.path(paths$derived, "covariates_chapter_250m.csv")
  file_readme <- file.path(paths$roots_raw, "mailloux_2025", "README.md")
  file_catalog <- file.path(paths$stack, "catalog.csv")
  weight_deg <- 0.5
  num_trees <- 500
  # ranger seeds every tree from seed, so the forest does not depend on the
  # number of threads
  n_threads <- n_cores
  n_boot <- 1000
  seed <- 20261105
  stop_if_missing(c(file_rows, file_cov, file_readme, file_catalog))

  mode1 <- function(x) {
    x <- x[!is.na(x)]
    if (length(x) == 0) NA_character_ else names(sort(table(x), decreasing = TRUE))[1]
  }
  rows <- readr::read_csv2(file_rows, show_col_types = FALSE)
  # the 146 layers of catalog.csv, in its order
  layers <- readr::read_csv2(file_catalog, show_col_types = FALSE)$layer
  message("(b) ", length(layers), " layers of catalog.csv (expected 146)")

  # covariates at the sites with a cell, the 146 layers in catalog order
  cov <- readr::read_csv2(file_cov, show_col_types = FALSE)
  miss <- setdiff(layers, names(cov))
  if (length(miss) > 0) stop(basename(file_cov), " without the layers ", paste(miss, collapse = ", "))
  covx <- cov %>%
    dplyr::filter(!is.na(cell_250m)) %>%
    dplyr::transmute(loc = as.character(sample_id), dplyr::across(dplyr::all_of(layers)))
  # expected: 9 of the 1,810 sites without a cell of the domain within 1 km
  message("(b) rooting-depth sites without covariates: ", sum(!unique(rows$loc) %in% covx$loc), " of ",
          dplyr::n_distinct(rows$loc), " (expected 9, outside the domain)")

  # reference audit
  ref_key <- function(x) {
    au <- tolower(sub("^[^[:alpha:]]*([[:alpha:]'-]+).*$", "\\1", x))
    yr <- sub("^.*?\\b((19|20)[0-9]{2})\\b.*$", "\\1", x, perl = TRUE)
    ok <- grepl("^(19|20)[0-9]{2}$", yr) & grepl("[[:alpha:]]{2,}", au)
    ifelse(ok, paste(au, yr), NA_character_)
  }
  readme <- readLines(file_readme, warn = FALSE, encoding = "UTF-8")
  rl <- regmatches(readme, regexec("^\\s*([0-9]+)\\\\?\\.\\s+(.+)$", readme))
  rl <- rl[lengths(rl) == 3]
  ref_list <- tibble::tibble(num = vapply(rl, `[`, "", 2), text = vapply(rl, `[`, "", 3))
  fred_keys <- unique(stats::na.omit(ref_key(rows$ref[rows$origin == "FRED"])))
  ml <- rows %>% dplyr::filter(origin == "Mailloux")
  ml_text <- ifelse(grepl("[[:alpha:]]", ml$ref), ml$ref, ref_list$text[match(trimws(ml$ref), ref_list$num)])
  audit <- tibble::tibble(obs_id = ml$obs_id, loc = ml$loc, ref = ml$ref, ref_text = ml_text,
                          key = ref_key(ml_text)) %>%
    dplyr::mutate(in_fred = !is.na(key) & key %in% fred_keys)
  ensure_dir(dir_t4)
  readr::write_excel_csv2(audit, file.path(dir_t4, "mailloux_reference_audit.csv"), na = "")
  message("(b) Mailloux rows: ", nrow(audit), " | with author-year key: ", sum(!is.na(audit$key)),
          " | reference also in FRED: ", sum(audit$in_fred), " | references: ", dplyr::n_distinct(audit$key),
          ", of which in FRED: ", dplyr::n_distinct(audit$key[audit$in_fred]))
  rows <- rows %>%
    dplyr::mutate(in_fred = ifelse(origin == "Mailloux", audit$in_fred[match(obs_id, audit$obs_id)], NA))

  # helpers
  to_loc <- function(r) {
    r %>%
      dplyr::group_by(loc) %>%
      dplyr::summarise(lat = mean(lat), lon = mean(lon), value = stats::median(value), study = mode1(ref),
                       origin = paste(sort(unique(origin)), collapse = "+"), .groups = "drop")
  }
  cell_w <- function(lon, lat) {
    1 / stats::ave(rep(1, length(lon)), paste(floor(lon / weight_deg), floor(lat / weight_deg)), FUN = sum)
  }
  wmet <- function(obs, pred, null, w) {
    w <- w / sum(w)
    c(nse = 1 - sum(w * (obs - pred)^2) / sum(w * (obs - sum(w * obs))^2),
      mae_ratio = sum(w * abs(obs - pred)) / sum(w * abs(obs - null)))
  }
  fit_med <- function(Xtr, ytr, Xte, s) {
    f <- ranger::ranger(x = Xtr, y = ytr, num.trees = num_trees, quantreg = TRUE, num.threads = n_threads, seed = s)
    as.numeric(stats::predict(f, Xte, type = "quantiles", quantiles = 0.5)$predictions)
  }
  boot_by_study <- function(study, stat) {
    us <- unique(study)
    set.seed(seed)
    replicate(n_boot, {
      i <- unlist(lapply(sample(us, replace = TRUE), function(k) which(study == k)))
      stat(i)
    })
  }

  # external validation by reference
  fred_loc <- to_loc(rows %>% dplyr::filter(origin == "FRED")) %>% dplyr::inner_join(covx, by = "loc")
  ext_eval <- function(test_rows, label) {
    te <- to_loc(test_rows) %>%
      dplyr::filter(!loc %in% fred_loc$loc) %>%
      dplyr::inner_join(covx, by = "loc")
    if (nrow(te) < 10) return(tibble::tibble(test = label, n = nrow(te)))
    p <- fit_med(fred_loc[, layers], log(fred_loc$value), te[, layers], seed + 999)
    y <- log(te$value)
    m <- wmet(y, p, rep(mean(log(fred_loc$value)), nrow(te)), cell_w(te$lon, te$lat))
    st <- dplyr::coalesce(te$study, "unknown")
    bs <- boot_by_study(st, function(i) suppressWarnings(stats::cor(y[i], p[i], method = "spearman")))
    tibble::tibble(test = label, n = nrow(te), studies = length(unique(st)), wnse = m["nse"],
                   wmae_ratio = m["mae_ratio"], spearman = stats::cor(y, p, method = "spearman"),
                   spearman_lo = stats::quantile(bs, 0.025, na.rm = TRUE),
                   spearman_hi = stats::quantile(bs, 0.975, na.rm = TRUE))
  }
  set.seed(seed)
  ext <- dplyr::bind_rows(
    ext_eval(rows %>% dplyr::filter(origin == "Mailloux", !in_fred), "Mailloux, references not in FRED"),
    ext_eval(rows %>% dplyr::filter(origin == "Mailloux", in_fred), "Mailloux, references also in FRED")
  )
  readr::write_excel_csv2(ext, file.path(dir_t4, "robust_external.csv"))

  # expected: references not in FRED, 186 sites from 106 studies, weighted
  # NSE about 0.28 and Spearman about 0.45 (the strict test); the references
  # also in FRED as the contrast
  message("(b) training sites (FRED with covariates): ", nrow(fred_loc))
  print(as.data.frame(ext), digits = 3)
  message("(b) written to ", dir_t4)
  invisible(NULL)
}

# (c) complete test points and mae in units ----------------------------------
#
# - complete = the flag of the water-balance comparison
#   (stocker_depth_points.csv, column pit): every record of the site reached
#   the end of the roots (FRED F00962 "sampled to the maximum depth", or
#   Mailloux et al. at a water table, hardpan or bedrock within 25 %); not
#   complete: lower bounds, partly complete, indirect records and the new
#   sources without the flag
# - versions: "all" (as published, the check), "complete", and "complete
#   without Mailloux at a barrier"
# - sets of each run, as the benchmark and the simple alternatives: Fig. 1
#   "common" (test points where Han, Lusk and Stocker all have a value: this
#   study, the two biome tables, Han, Lusk, Stocker); Fig. 1 "Fan points";
#   Fig. 3a "all" (this study, the tables, the coordinates-only model); a
#   run enters a set with >= 10 points
# - metrics: weighted NSE (w_decluster of the run, normalized in the set),
#   Spearman, MAE on the log scale, bias factor, MAE factor exp(weighted
#   MAE), weighted coverage of the 90 % interval (this study, the
#   coordinates-only model, the tables); paired per run, positive = this
#   study better
# - MAE in units: mean |exp(pred) - exp(obs)| in m (rooting depth, D95) and
#   ratio, plain and weighted, on all the test points of each run; for the
#   rooting depth also on the complete ones

check_c <- function() {
  targets <- resp_info$target_var
  f_po <- function(t) file.path(dir_holdout, t, "performance", "pred_obs", "pred_obs_full.csv")
  f_flag <- file.path(paths$tables, "stocker_depth_points.csv")
  f_bench_pts <- file.path(paths$tables, "benchmark_points.csv")
  f_bench_run <- file.path(paths$tables, "benchmark_by_run.csv")
  f_biome_pts <- file.path(paths$tables, "biome_baseline_points.csv")
  f_biome_run <- file.path(paths$tables, "biome_baseline_by_run.csv")
  f_null_pts <- file.path(paths$tables, "spatial_null_points.csv")
  f_null_run <- file.path(paths$tables, "spatial_null_by_run.csv")
  min_points <- 10
  main_products <- c("han", "lusk", "stocker")
  versions <- c(all = "all test points (as published)", complete = "complete only",
                complete_no_barrier = "complete, without Mailloux at a barrier")
  set_labels <- c(fig1_common = "Fig. 1, maximum rooting depth (common points of Han, Lusk and Stocker)",
                  fig1_fan = "Fig. 1, maximum rooting depth, Fan 2017 points",
                  fig3_all = "Fig. 3a, maximum rooting depth (all test points)")
  q <- function(x, p) stats::quantile(x, p, names = FALSE, na.rm = TRUE)
  stop_if_missing(c(vapply(targets, f_po, character(1)), f_flag, f_bench_pts, f_bench_run, f_biome_pts,
                    f_biome_run, f_null_pts, f_null_run))

  metrics_of <- function(obs, pred, w, lo = NULL, up = NULL) {
    w <- w / sum(w)
    e <- pred - obs
    m_w <- sum(w * obs)
    hit <- if (is.null(lo)) rep(NA, length(obs)) else obs >= lo & obs <= up
    tibble::tibble(
      n = length(obs),
      nse_w = 1 - sum(w * e^2) / sum(w * (obs - m_w)^2),
      nse = 1 - sum(e^2) / sum((obs - mean(obs))^2),
      spearman = suppressWarnings(stats::cor(obs, pred, method = "spearman")),
      mae_log = mean(abs(e)),
      mae_w = sum(w * abs(e)),
      mae_factor_w = exp(sum(w * abs(e))),
      bias_factor = exp(mean(e)),
      bias_factor_w = exp(sum(w * e)),
      cov90 = if (is.null(lo)) NA_real_ else 100 * mean(hit),
      cov90_w = if (is.null(lo)) NA_real_ else 100 * sum(w * hit)
    )
  }

  flag <- read_csv_pt(f_flag) %>%
    dplyr::transmute(sample_id = as.character(sample_id), pit, origin, biome_group)
  if (nrow(flag) != 1843 || anyDuplicated(flag$sample_id)) stop("stocker_depth_points.csv: expected 1,843 sites")
  flag <- flag %>%
    dplyr::mutate(complete = pit == "complete",
                  barrier = complete & origin %in% "Mailloux")
  po_all <- dplyr::bind_rows(lapply(targets, function(t) {
    read_csv_pt(f_po(t)) %>%
      dplyr::filter(data == "test") %>%
      dplyr::transmute(target_var = t, run, sample_id = as.character(sample_id), obs, pred, q05, q95, w_decluster)
  }))
  po <- po_all %>%
    dplyr::filter(target_var == "rooting_depth") %>%
    dplyr::left_join(flag %>% dplyr::select(sample_id, complete, barrier), by = "sample_id")
  if (anyNA(po$complete)) stop("test points of the rooting depth without the flag")
  bench <- read_csv_pt(f_bench_pts) %>%
    dplyr::filter(target_var == "rooting_depth") %>%
    dplyr::transmute(sample_id = as.character(sample_id), han = han_log, lusk = lusk_log, stocker = stocker_log,
                     fan = fan_log)
  biome <- read_csv_pt(f_biome_pts) %>%
    dplyr::filter(target_var == "rooting_depth") %>%
    dplyr::transmute(run, sample_id = as.character(sample_id), biome_median = base_med, biome_mean = base_avg,
                     biome_lo = base_lo, biome_up = base_up)
  null <- read_csv_pt(f_null_pts) %>%
    dplyr::filter(target_var == "rooting_depth") %>%
    dplyr::transmute(run, sample_id = as.character(sample_id), coordinates = q50, coord_lo = q05, coord_up = q95)
  d <- po %>%
    dplyr::left_join(bench, by = "sample_id") %>%
    dplyr::left_join(biome, by = c("run", "sample_id")) %>%
    dplyr::left_join(null, by = c("run", "sample_id"))
  if (anyNA(d$biome_median) || anyNA(d$coordinates)) stop("test points without the biome table or the null")

  # scores per version, set and run
  sets <- list(
    fig1_common = list(rows = function(x) stats::complete.cases(x[, main_products]),
                       est = c("ours", "biome_median", "biome_mean", main_products)),
    fig1_fan = list(rows = function(x) !is.na(x$fan), est = c("ours", "biome_median", "biome_mean", "fan")),
    fig3_all = list(rows = function(x) rep(TRUE, nrow(x)), est = c("ours", "biome_median", "biome_mean", "coordinates"))
  )
  in_version <- function(x, v) {
    switch(v, all = rep(TRUE, nrow(x)), complete = x$complete, complete_no_barrier = x$complete & !x$barrier)
  }
  score <- function(dr, e) {
    switch(e,
           ours = metrics_of(dr$obs, dr$pred, dr$w_decluster, dr$q05, dr$q95),
           biome_median = metrics_of(dr$obs, dr$biome_median, dr$w_decluster, dr$biome_lo, dr$biome_up),
           biome_mean = metrics_of(dr$obs, dr$biome_mean, dr$w_decluster, dr$biome_lo, dr$biome_up),
           coordinates = metrics_of(dr$obs, dr$coordinates, dr$w_decluster, dr$coord_lo, dr$coord_up),
           metrics_of(dr$obs, dr[[e]], dr$w_decluster))
  }
  by_run <- list()
  for (v in names(versions)) {
    dv <- d[in_version(d, v), ]
    for (s in names(sets)) {
      ds <- dv[sets[[s]]$rows(dv), ]
      for (r in sort(unique(ds$run))) {
        dr <- ds[ds$run == r, ]
        if (nrow(dr) < min_points) next
        for (e in sets[[s]]$est) {
          by_run[[length(by_run) + 1]] <- score(dr, e) %>%
            dplyr::mutate(version = v, set = s, run = r, estimate = e, .before = 1)
        }
      }
    }
  }
  by_run <- dplyr::bind_rows(by_run)
  write_table(by_run, "depth_complete_by_run.csv", na = "", digits = 4)

  metric_cols <- c("nse_w", "mae_factor_w", "bias_factor", "bias_factor_w", "cov90_w", "spearman", "mae_log", "nse")
  summ <- by_run %>%
    dplyr::group_by(version, set, estimate) %>%
    dplyr::summarise(runs = dplyr::n(), n_median = stats::median(n),
                     dplyr::across(dplyr::all_of(metric_cols),
                                   list(median = ~ stats::median(.x, na.rm = TRUE), p05 = ~ q(.x, 0.05),
                                        p95 = ~ q(.x, 0.95))),
                     .groups = "drop") %>%
    dplyr::mutate(version_label = unname(versions[version]), set_label = unname(set_labels[set]), .after = set) %>%
    dplyr::arrange(match(set, names(sets)), match(version, names(versions)),
                   match(estimate, c("ours", "biome_median", "biome_mean", "coordinates", main_products, "fan")))
  write_table(summ, "depth_complete_summary.csv", na = "", digits = 4)

  paired <- by_run %>%
    dplyr::select(version, set, run, estimate, nse_w, mae_factor_w) %>%
    dplyr::left_join(by_run %>% dplyr::filter(estimate == "ours") %>%
                       dplyr::select(version, set, run, nse_w_ours = nse_w, mae_factor_w_ours = mae_factor_w),
                     by = c("version", "set", "run")) %>%
    dplyr::filter(estimate != "ours") %>%
    dplyr::mutate(d_nse_w = nse_w_ours - nse_w, d_mae_factor_w = mae_factor_w - mae_factor_w_ours) %>%
    dplyr::group_by(version, set, estimate) %>%
    dplyr::summarise(runs = dplyr::n(),
                     d_nse_w_median = stats::median(d_nse_w), d_nse_w_p05 = q(d_nse_w, 0.05),
                     d_nse_w_p95 = q(d_nse_w, 0.95), runs_ours_better_nse_w = sum(d_nse_w > 0),
                     d_mae_factor_w_median = stats::median(d_mae_factor_w),
                     runs_ours_better_mae = sum(d_mae_factor_w > 0), .groups = "drop") %>%
    dplyr::arrange(match(set, names(sets)), match(version, names(versions)), estimate)
  write_table(paired, "depth_complete_paired.csv", na = "", digits = 4)

  counts <- dplyr::bind_rows(
    flag %>% dplyr::count(pit, origin = dplyr::coalesce(origin, "new sources (no flag)")) %>%
      dplyr::transmute(what = "locations of the depth (1,843) by flag and origin",
                       class = paste(pit, origin, sep = " | "), value = n),
    dplyr::bind_rows(lapply(names(versions), function(v) {
      d[in_version(d, v), ] %>% dplyr::count(run) %>%
        dplyr::summarise(what = "test points per run, median (min to max)", class = unname(versions[v]),
                         value = stats::median(n), min = min(n), max = max(n))
    }))
  )
  write_table(counts, "depth_complete_counts.csv", na = "", digits = 4)

  # MAE in the units of the article
  unit_fac <- stats::setNames(resp_info$to_unit, resp_info$target_var)
  mae_runs <- po_all %>%
    dplyr::left_join(flag %>% dplyr::select(sample_id, complete, barrier), by = "sample_id") %>%
    dplyr::mutate(err = abs(exp(pred) - exp(obs)) * unit_fac[target_var])
  mae_one <- function(x, v) {
    x %>%
      dplyr::group_by(target_var, run) %>%
      dplyr::summarise(n = dplyr::n(), mae = mean(err), mae_w = sum(w_decluster * err) / sum(w_decluster),
                       median_ae = stats::median(err), .groups = "drop") %>%
      dplyr::mutate(version = v)
  }
  mae_by_run <- dplyr::bind_rows(
    mae_one(mae_runs, "all"),
    mae_one(mae_runs %>% dplyr::filter(target_var == "rooting_depth", complete), "complete"),
    mae_one(mae_runs %>% dplyr::filter(target_var == "rooting_depth", complete, !barrier), "complete_no_barrier")
  )
  mae_summ <- mae_by_run %>%
    dplyr::group_by(target_var, version) %>%
    dplyr::summarise(unit = resp_info$unit[match(dplyr::first(target_var), resp_info$target_var)], runs = dplyr::n(),
                     n_median = stats::median(n),
                     dplyr::across(c(mae, mae_w, median_ae),
                                   list(median = stats::median, p05 = ~ q(.x, 0.05), p95 = ~ q(.x, 0.95))),
                     .groups = "drop") %>%
    dplyr::arrange(match(target_var, targets), match(version, names(versions)))
  write_table(mae_summ, "mae_natural_units.csv", na = "", digits = 4)

  # expected: the version "all" equal to the published tables (weighted NSE
  # and bias factor of the benchmark and of the biome table on the same sets,
  # the null and ours of the coordinates-only model on all the test points);
  # differences only from the 4-decimal rounding of those CSVs (< 1e-4)
  set_b <- c(fig1_common = "common", fig1_fan = "pairwise_fan")
  pub <- dplyr::bind_rows(
    read_csv_pt(f_bench_run) %>%
      dplyr::filter(target_var == "rooting_depth", set %in% set_b) %>%
      dplyr::transmute(set = names(set_b)[match(set, set_b)], run, estimate, n_pub = n, nse_w_pub = nse_w,
                       bias_pub = bias_factor),
    read_csv_pt(f_biome_run) %>%
      dplyr::filter(target_var == "rooting_depth", estimate != "ours", set %in% c(set_b, "all")) %>%
      dplyr::transmute(set = ifelse(set == "all", "fig3_all", names(set_b)[match(set, set_b)]), run, estimate,
                       n_pub = n, nse_w_pub = nse_w, bias_pub = bias_factor),
    read_csv_pt(f_null_run) %>%
      dplyr::filter(target_var == "rooting_depth") %>%
      dplyr::transmute(set = "fig3_all", run, estimate = model, n_pub = n, nse_w_pub = nse_w, bias_pub = NA_real_)
  )
  chk_d <- by_run %>%
    dplyr::filter(version == "all") %>%
    dplyr::inner_join(pub, by = c("set", "run", "estimate")) %>%
    dplyr::group_by(set, estimate) %>%
    dplyr::summarise(runs = dplyr::n(), n_diff = sum(n != n_pub), max_d_nse_w = max(abs(nse_w - nse_w_pub)),
                     max_d_bias = suppressWarnings(max(abs(bias_factor - bias_pub), na.rm = TRUE)), .groups = "drop")
  message("(c) the version 'all' against the published tables (expected n_diff 0, differences < 1e-4):")
  print(as.data.frame(chk_d), row.names = FALSE)
  message("(c) sites of the rooting depth by flag and origin:")
  print(as.data.frame(counts), row.names = FALSE)
  message("(c) main numbers (median and P05-P95 over the runs: weighted NSE, weighted MAE factor, bias factor, ",
          "weighted coverage of the 90 % interval):")
  show <- summ %>%
    dplyr::transmute(set, version, estimate, runs, n = n_median,
                     nse_w = sprintf("%.3f (%.3f to %.3f)", nse_w_median, nse_w_p05, nse_w_p95),
                     mae_factor_w = sprintf("%.2f (%.2f to %.2f)", mae_factor_w_median, mae_factor_w_p05,
                                            mae_factor_w_p95),
                     bias = sprintf("%.2f (%.2f to %.2f)", bias_factor_median, bias_factor_p05, bias_factor_p95),
                     cov90_w = ifelse(is.na(cov90_w_median), "",
                                      sprintf("%.1f (%.1f to %.1f)", cov90_w_median, cov90_w_p05, cov90_w_p95)))
  print(as.data.frame(show), row.names = FALSE, right = FALSE)
  message("(c) this study against the others (weighted NSE, ours minus other; runs with ours better):")
  print(as.data.frame(paired %>% dplyr::select(set, version, estimate, runs, d_nse_w_median, d_nse_w_p05,
                                              d_nse_w_p95, runs_ours_better_nse_w)), row.names = FALSE)
  message("(c) MAE in the units of the article (median and P05-P95 over the runs):")
  print(as.data.frame(mae_summ %>% dplyr::select(target_var, version, unit, runs, n_median, mae_median, mae_p05,
                                                 mae_p95, mae_w_median, mae_w_p05, mae_w_p95)), row.names = FALSE)
  invisible(NULL)
}

# (d) water balance without the barrier sites, kappas at 1 and 3 m -----------
#
# - the statistics of the water-balance comparison as the scripts that made
#   them (scripts/06_applications/01_water_balance.R), with their seeds and
#   blocks, so the version with every complete site reproduces the published
#   numbers: Fig. 4a and 4c, median of the log of measured / water-balance
#   depth over the complete sites and per biome with >= 20 of them, with the
#   deepest record (main) and the median of the plants, and Cohen's kappa of
#   "deeper than 2 m" (seed 20261119); Fig. 4b, the 10th and 90th
#   percentiles per biome and their ratios (seed 20261122); 90 % intervals
#   from 1,000 resamples of the 2-degree blocks
# - the observed depth read as the water-balance comparison reads it (the
#   deepest record from the audit of the D95 table, the median of the plants
#   from the chapter table); the water-balance depth and the flags from
#   stocker_depth_points.csv
# - without the barrier: the complete sites of origin Mailloux out (a
#   Mailloux depth is complete only at a barrier); the biomes of the
#   published version kept, their counts written beside
# - kappa at 1 and 3 m: "deeper" = water-balance depth above the threshold
#   and measured depth above it, the formula of the 2 m

check_d <- function() {
  f_pts <- file.path(paths$tables, "stocker_depth_points.csv")
  f_audit <- file.path(paths$outputs, "audit", "rooting_depth_locations.csv")
  f_resp <- file.path(paths$derived, "responses_chapter.csv")
  f_st69 <- file.path(paths$tables, "stocker_depth_stage1.csv")
  f_q79 <- file.path(paths$tables, "stocker_biome_quantiles.csv")
  n_boot <- 1000
  seed_fig4ac <- 20261119
  seed_fig4b <- 20261122
  block_deg <- 2
  min_biome <- 20
  thresholds_m <- c(1, 2, 3)
  probs <- c(p10 = 0.10, p90 = 0.90)
  versions <- c(all = "every complete location (as published)",
                no_barrier = "complete, without Mailloux at a barrier")
  q05 <- function(x) stats::quantile(x, 0.05, na.rm = TRUE, names = FALSE)
  q95 <- function(x) stats::quantile(x, 0.95, na.rm = TRUE, names = FALSE)
  stop_if_missing(c(f_pts, f_audit, f_resp, f_st69, f_q79))

  # resamples of the 2-degree blocks, as in the water-balance comparison
  boot_blocks <- function(d, fun) {
    idx <- split(seq_len(nrow(d)), d$block)
    t(vapply(seq_len(n_boot), function(i) {
      rows <- unlist(idx[sample.int(length(idx), length(idx), replace = TRUE)], use.names = FALSE)
      fun(d[rows, ])
    }, numeric(length(fun(d)))))
  }
  tab_of <- function(est, bt, d) {
    tibble::tibble(n_locations = nrow(d), n_blocks = dplyr::n_distinct(d$block), key = names(est),
                   estimate = unname(est), p05 = apply(bt, 2, q05), p95 = apply(bt, 2, q95))
  }

  pts <- read_csv_pt(f_pts) %>%
    dplyr::mutate(sample_id = as.character(sample_id),
                  block = paste0(floor(latitude / block_deg), "_", floor(longitude / block_deg)),
                  barrier = pit == "complete" & origin %in% "Mailloux")
  aud <- read_csv_pt(f_audit) %>% dplyr::transmute(sample_id = as.character(loc), max_cm)
  resp <- read_csv_pt(f_resp) %>%
    dplyr::filter(!is.na(rooting_depth)) %>%
    dplyr::transmute(sample_id = as.character(sample_id), ln_obs_med = rooting_depth)

  # Fig. 4a and 4c: complete sites with a water-balance value and an
  # observed depth
  d4ac <- pts %>%
    dplyr::select(sample_id, latitude, longitude, block, biome_short, pit, origin, barrier, z_m, z_above_2m) %>%
    dplyr::left_join(resp, by = "sample_id") %>%
    dplyr::left_join(aud, by = "sample_id") %>%
    dplyr::mutate(ln_z = log(z_m * 100), ln_obs_max = ifelse(is.finite(max_cm) & max_cm > 0, log(max_cm), NA_real_)) %>%
    dplyr::filter(is.finite(ln_z), is.finite(ln_obs_med), pit == "complete")
  biomes4ac <- d4ac %>%
    dplyr::count(biome_short) %>%
    dplyr::filter(!is.na(biome_short), n >= min_biome) %>%
    dplyr::pull(biome_short)
  # Fig. 4b: complete sites with a water-balance value and the deepest
  # record, in the biomes with >= 20 of them
  d4b <- pts %>%
    dplyr::filter(pit == "complete", is.finite(z_m), is.finite(obs_max_m), z_m > 0, obs_max_m > 0)
  biomes4b <- d4b %>%
    dplyr::count(biome_short) %>%
    dplyr::filter(!is.na(biome_short), n >= min_biome) %>%
    dplyr::arrange(dplyr::desc(n)) %>%
    dplyr::pull(biome_short)
  d4b <- d4b %>% dplyr::filter(biome_short %in% biomes4b)

  counts <- dplyr::bind_rows(
    d4ac %>% dplyr::count(origin) %>%
      dplyr::transmute(what = "complete locations with a Stocker value (fig. 4a, 4c)", class = origin, n),
    d4ac %>% dplyr::filter(barrier) %>% dplyr::count(biome_short) %>%
      dplyr::transmute(what = "of them Mailloux at a barrier, by biome", class = dplyr::coalesce(biome_short, "none"),
                       n),
    d4b %>% dplyr::count(barrier) %>%
      dplyr::transmute(what = "complete locations in the biomes of fig. 4b",
                       class = ifelse(barrier, "Mailloux at a barrier", "other"), n)
  )
  write_table(counts, "water_barrier_counts.csv", na = "", digits = 4)

  # statistics of Fig. 4a and 4c (kappa also at 1 and 3 m)
  set_value <- function(d, v) {
    col <- if (v == "median") "ln_obs_med" else "ln_obs_max"
    d %>% dplyr::mutate(ln_obs = .data[[col]], ln_ratio = ln_obs - ln_z, obs_m = exp(ln_obs) / 100)
  }
  kappa_at <- function(d, thr) {
    z_ab <- if (thr == 2) d$z_above_2m else d$z_m > thr
    o_ab <- d$obs_m > thr
    po <- mean(z_ab == o_ab)
    pz <- mean(z_ab)
    pob <- mean(o_ab)
    pe <- pz * pob + (1 - pz) * (1 - pob)
    stats::setNames(c((po - pe) / (1 - pe), 100 * po, 100 * pe, 100 * pz, 100 * pob),
                    paste0(c("kappa_", "agree_", "agree_chance_", "share_z_above_", "share_obs_above_"),
                           thr, c("m", "m_pct", "m_pct", "m_pct", "m_pct")))
  }
  stats4ac <- function(d) {
    zobs <- vapply(biomes4ac, function(b) {
      x <- d$ln_ratio[d$biome_short %in% b]
      if (length(x) >= 1) stats::median(exp(-x)) else NA_real_
    }, numeric(1))
    c(median_ratio = stats::median(d$ln_ratio),
      stats::setNames(zobs, paste0("zobs:", biomes4ac)),
      unlist(lapply(thresholds_m, function(thr) kappa_at(d, thr))))
  }
  res4ac <- list()
  for (ver in names(versions)) {
    dv <- if (ver == "all") d4ac else d4ac %>% dplyr::filter(!barrier)
    for (v in c("max", "median")) {
      dd <- set_value(dv, v)
      if (v == "max" && any(!is.finite(dd$ln_obs))) stop("complete sites without the deepest record of the audit")
      set.seed(seed_fig4ac)
      bt <- boot_blocks(dd, stats4ac)
      res4ac[[length(res4ac) + 1]] <- tab_of(stats4ac(dd), bt, dd) %>%
        dplyr::mutate(part = "fig4a_c", value = v, version = ver, .before = 1)
      message(format(Sys.time(), "%H:%M:%S"), " (d) fig. 4a and 4c, ", v, ", ", ver, ": resamples done")
    }
  }
  res4ac <- dplyr::bind_rows(res4ac) %>%
    dplyr::mutate(statistic = sub(":.*$", "", key), biome = ifelse(grepl(":", key), sub("^[^:]*:", "", key), "all"))
  # sites per biome in each version
  n4ac <- dplyr::bind_rows(lapply(names(versions), function(ver) {
    (if (ver == "all") d4ac else d4ac %>% dplyr::filter(!barrier)) %>%
      dplyr::filter(biome_short %in% biomes4ac) %>%
      dplyr::count(biome = biome_short, name = "n_biome") %>%
      dplyr::mutate(version = ver)
  }))
  res4ac <- res4ac %>% dplyr::left_join(n4ac, by = c("version", "biome"))

  # statistics of Fig. 4b
  cols_biome <- c("z_p10", "z_p90", "obs_p10", "obs_p90", "ratio_p10", "ratio_p90", "ratio_median_z_to_obs_p90")
  stats4b <- function(d) {
    m <- t(vapply(biomes4b, function(b) {
      x <- d[d$biome_short == b, ]
      if (nrow(x) < 2) return(rep(NA_real_, length(cols_biome)))
      qz <- stats::quantile(x$z_m, probs, names = FALSE)
      qo <- stats::quantile(x$obs_max_m, probs, names = FALSE)
      c(qz, qo, qz / qo, stats::median(x$z_m) / qo[2])
    }, numeric(length(cols_biome))))
    colnames(m) <- cols_biome
    stats::setNames(as.vector(m), as.vector(outer(biomes4b, cols_biome, function(b, s) paste0(s, ":", b))))
  }
  res4b <- list()
  for (ver in names(versions)) {
    dv <- if (ver == "all") d4b else d4b %>% dplyr::filter(!barrier)
    set.seed(seed_fig4b)
    bt <- boot_blocks(dv, stats4b)
    res4b[[length(res4b) + 1]] <- tab_of(stats4b(dv), bt, dv) %>%
      dplyr::mutate(part = "fig4b", value = "max", version = ver, .before = 1)
    message(format(Sys.time(), "%H:%M:%S"), " (d) fig. 4b, ", ver, ": resamples done")
  }
  n4b <- dplyr::bind_rows(lapply(names(versions), function(ver) {
    (if (ver == "all") d4b else d4b %>% dplyr::filter(!barrier)) %>%
      dplyr::count(biome = biome_short, name = "n_biome") %>%
      dplyr::mutate(version = ver)
  }))
  res4b <- dplyr::bind_rows(res4b) %>%
    dplyr::mutate(statistic = sub(":.*$", "", key), biome = sub("^[^:]*:", "", key)) %>%
    dplyr::left_join(n4b, by = c("version", "biome"))

  out <- dplyr::bind_rows(res4ac, res4b) %>%
    dplyr::mutate(version_label = unname(versions[version])) %>%
    dplyr::select(part, value, version, version_label, statistic, biome, n_locations, n_blocks, n_biome, estimate,
                  p05, p95)
  write_table(out, "water_barrier_sensitivity.csv", na = "", digits = 4)

  # expected: the version "all" equal to stocker_depth_stage1.csv (complete
  # set) and stocker_biome_quantiles.csv: same estimates and intervals (same
  # seeds, same blocks); differences only from the 4-decimal rounding of the
  # water-balance depth in stocker_depth_points.csv (~1e-4); 987 complete
  # sites, 17 of them Mailloux at a barrier
  st4ac <- read_csv_pt(f_st69) %>%
    dplyr::filter(set == "complete") %>%
    dplyr::transmute(value, key = statistic, est_pub = estimate, p05_pub = p05, p95_pub = p95, n_pub = n_locations)
  # the published table names the 2 m statistics agree_2m_chance_pct,
  # share_z_above_2m and share_obs_above_2m; here they follow the pattern of
  # the three thresholds
  c4ac <- res4ac %>%
    dplyr::filter(version == "all") %>%
    dplyr::inner_join(st4ac %>% dplyr::mutate(key = dplyr::recode(key, agree_2m_pct = "agree_2m_pct",
                                                                  agree_2m_chance_pct = "agree_chance_2m_pct",
                                                                  share_z_above_2m = "share_z_above_2m_pct",
                                                                  share_obs_above_2m = "share_obs_above_2m_pct")),
                      by = c("value", "key"))
  q4b <- read_csv_pt(f_q79) %>%
    dplyr::filter(biome != "all biomes") %>%
    dplyr::transmute(key = paste0(statistic, ":", biome), est_pub = estimate, p05_pub = p05, p95_pub = p95)
  c4b <- res4b %>% dplyr::filter(version == "all") %>% dplyr::inner_join(q4b, by = "key")
  chk <- dplyr::bind_rows(c4ac %>% dplyr::mutate(part = "fig4a_c"), c4b %>% dplyr::mutate(part = "fig4b")) %>%
    dplyr::group_by(part) %>%
    dplyr::summarise(statistics = dplyr::n(), max_d_estimate = max(abs(estimate - est_pub)),
                     max_d_p05 = max(abs(p05 - p05_pub)), max_d_p95 = max(abs(p95 - p95_pub)), .groups = "drop")
  message("(d) the version 'all' against the published tables (expected differences ~1e-4 or less; statistics ",
          "matched: fig. 4a-c ~", 2 * (length(biomes4ac) + 6), ", fig. 4b ", length(biomes4b) * length(cols_biome),
          "):")
  print(as.data.frame(chk), row.names = FALSE)
  message("(d) n of the published comparison: ", paste(unique(st4ac$n_pub), collapse = ", "), "; here: ", nrow(d4ac))
  message("(d) complete sites with a Stocker value, by origin, and the Mailloux ones at a barrier by biome:")
  print(as.data.frame(counts), row.names = FALSE)
  fmt <- function(x) {
    x %>% dplyr::transmute(part, value, version, statistic, biome, n_biome,
                           est = sprintf("%.3f (%.3f to %.3f)", estimate, p05, p95))
  }
  message("(d) fig. 4a (water-balance / measured depth per biome) and 4c (kappa), both versions:")
  print(as.data.frame(fmt(res4ac %>% dplyr::filter(statistic %in% c("median_ratio", "zobs", "kappa_2m",
                                                                    "agree_2m_pct", "agree_chance_2m_pct"))) %>%
                        dplyr::arrange(value, statistic, biome, version)), row.names = FALSE, right = FALSE)
  message("(d) fig. 4b (ratios at the 10th and 90th percentiles per biome), both versions:")
  print(as.data.frame(fmt(res4b %>% dplyr::filter(statistic %in% c("ratio_p10", "ratio_p90"))) %>%
                        dplyr::arrange(statistic, biome, version)), row.names = FALSE, right = FALSE)
  message("(d) kappa at 1, 2 and 3 m (every complete site):")
  print(as.data.frame(fmt(res4ac %>% dplyr::filter(version == "all", grepl("^kappa_|^agree_[0-9]", statistic))) %>%
                        dplyr::arrange(value, statistic)), row.names = FALSE, right = FALSE)
  invisible(NULL)
}

# (e) ipcc tier 1 with the biomass class of the measured agb -----------------
#
# - stratum of a site: FAO zone, continent, origin and leaf type of its
#   250 m cell as in ipcc_points.csv (gez, cont, origin, leaf); the class of
#   biomass by n8_agb_class() of the measured AGB (agb_meas of
#   ratio_measured_locations.csv, Mg dry matter / ha), with the thresholds of
#   the carbon sums (<= 75, 75 to 125, > 125); the strict and expanded R of
#   that stratum from n8_ipcc_lookup.csv (one row per stratum, in the order
#   of n8_combo_id())
# - test points: the 100 hold-out runs of the ratio, the forest flag (ESA CCI
#   tree class of the cell) and the measured AGB and BGB; points without
#   measured masses (FRED) out, as in the root biomass test of
#   ratio_inventory_summary.csv
# - metrics per run (>= 10 points): stock bias sum(R x measured AGB) /
#   sum(measured BGB), plain and declustered (w_decluster of the run); bias
#   factor of the ratio exp(mean(ln R - ln observed)); weighted NSE on the
#   log scale
# - estimates: the IPCC with the class of the map and with the measured
#   class; this study (median exp(pred) and lognormal mean, the sd from the
#   90 % interval of the point) and the field ratio as references
# - domains, per version (expanded, strict): "map class" (points with the R
#   of the map class: the sets of ratio_inventory_summary.csv, so these rows
#   reproduce it), "measured class" (points with the R of the measured
#   class) and "both"; subsets: forest and its tropical moist broadleaf part
#   (WWF biome 1)
# - not done: the measured class in the carbon sums (the map has no plots;
#   the analogy with an inventory is about the test, not the sums)

check_e <- function() {
  target <- "root_shoot_ratio"
  f_pts <- file.path(paths$tables, "ipcc_points.csv")
  f_meas <- file.path(paths$tables, "ratio_measured_locations.csv")
  f_inv <- file.path(paths$tables, "ratio_inventory_summary.csv")
  f_lookup <- file.path(paths$tables, "n8_ipcc_lookup.csv")
  f_po <- file.path(dir_holdout, target, "performance", "pred_obs", "pred_obs_full.csv")
  min_points <- 10
  z90 <- stats::qnorm(0.95)
  versions <- c("expanded", "strict")
  domains <- c("map class", "measured class", "both")
  subsets <- list(forest = function(x) x$forest %in% TRUE,
                  tropical_moist_forest = function(x) x$forest %in% TRUE & x$biome_code %in% 1)
  q <- function(x, p) stats::quantile(x, p, names = FALSE, na.rm = TRUE)
  stop_if_missing(c(f_pts, f_meas, f_inv, f_lookup, f_po))

  # metrics of one estimate on the points of one run
  metrics_of <- function(dr, e) {
    est <- dr[[e]]
    w <- dr$w / sum(dr$w)
    lo <- log(est)
    m_w <- sum(w * dr$obs)
    tibble::tibble(
      n = nrow(dr),
      stock_bias = sum(est * dr$agb_meas) / sum(dr$bgb_meas),
      stock_bias_w = sum(dr$w * est * dr$agb_meas) / sum(dr$w * dr$bgb_meas),
      ratio_bias = exp(mean(lo - dr$obs)),
      nse_w = 1 - sum(w * (lo - dr$obs)^2) / sum(w * (dr$obs - m_w)^2)
    )
  }

  # stratum of each site with the measured class
  pts <- read_csv_pt(f_pts) %>% dplyr::mutate(sample_id = as.character(sample_id))
  meas <- read_csv_pt(f_meas) %>% dplyr::transmute(sample_id = as.character(sample_id), agb_meas, bgb_meas)
  lk <- readr::read_csv2(f_lookup, col_types = readr::cols(.default = "c", combo_id = "i", origin = "i",
                                                           strict_r = "d", expanded_r = "d"),
                         show_col_types = FALSE)
  if (nrow(lk) != n8_n_combos || any(lk$combo_id != seq_len(n8_n_combos))) {
    stop("n8_ipcc_lookup.csv: not one row per stratum in the order of n8_combo_id()")
  }
  if (anyDuplicated(pts$sample_id) > 0 || anyDuplicated(meas$sample_id) > 0) stop("sites repeated")
  loc <- pts %>%
    dplyr::left_join(meas, by = "sample_id") %>%
    dplyr::mutate(gez0 = as.integer(dplyr::coalesce(gez, 0)), cont0 = as.integer(dplyr::coalesce(cont, 0)),
                  # the stratum of ipcc_points.csv rebuilt from its codes (check
                  # of the codes read)
                  combo_rebuilt = n8_combo_id(gez0, cont0, as.integer(origin), as.integer(leaf), as.integer(agbc)),
                  agbc_meas = n8_agb_class(agb_meas),
                  combo_meas = n8_combo_id(gez0, cont0, as.integer(origin), as.integer(leaf), agbc_meas),
                  agb_class_meas = lk$agb_class[combo_meas],
                  strict_r_meas = lk$strict_r[combo_meas], strict_rows_meas = lk$strict_rows[combo_meas],
                  expanded_r_meas = lk$expanded_r[combo_meas], expanded_rows_meas = lk$expanded_rows[combo_meas])
  n_rebuilt <- c(equal = sum(loc$combo_rebuilt == loc$combo_id, na.rm = TRUE),
                 with_stratum = sum(!is.na(loc$combo_id)))
  if (n_rebuilt[["equal"]] != n_rebuilt[["with_stratum"]]) {
    stop("strata of ipcc_points.csv not rebuilt from their codes")
  }
  loc_out <- loc %>%
    dplyr::transmute(sample_id, latitude, longitude, biome_code, forest, zone_ipcc, continent, origin_name, leaf_name,
                     agb_map_dm = agb / n8_carbon_fraction, agb_meas, bgb_meas, agb_class_map = agb_class,
                     agb_class_meas, class_changed = agb_class_map != agb_class_meas,
                     strict_r_map = strict_r, strict_r_meas, expanded_r_map = expanded_r, expanded_r_meas,
                     strict_rows_map = strict_rows, strict_rows_meas, expanded_rows_map = expanded_rows,
                     expanded_rows_meas)
  write_table(loc_out, "ipcc_points_measured_class.csv", na = "", digits = 4)

  # the estimates on the test points of each run
  po <- read_csv_pt(f_po) %>%
    dplyr::filter(data == "test") %>%
    dplyr::transmute(run, sample_id = as.character(sample_id), obs, pred, q05, q95, w = w_decluster)
  d <- po %>%
    dplyr::left_join(loc_out %>% dplyr::select(sample_id, forest, biome_code, agb_meas, bgb_meas, strict_r_map,
                                               strict_r_meas, expanded_r_map, expanded_r_meas),
                     by = "sample_id") %>%
    dplyr::filter(is.finite(agb_meas), is.finite(bgb_meas)) %>%
    dplyr::mutate(field = exp(obs),
                  ours_median = exp(pred),
                  ours_mean = exp(pred + ((q95 - q05) / (2 * z90))^2 / 2),
                  ipcc_expanded_map = expanded_r_map, ipcc_expanded_measured = expanded_r_meas,
                  ipcc_strict_map = strict_r_map, ipcc_strict_measured = strict_r_meas)
  in_domain <- function(x, ver, dom) {
    r_map <- x[[paste0("ipcc_", ver, "_map")]]
    r_meas <- x[[paste0("ipcc_", ver, "_measured")]]
    switch(dom, "map class" = !is.na(r_map), "measured class" = !is.na(r_meas),
           both = !is.na(r_map) & !is.na(r_meas))
  }
  estimates_of <- function(ver, dom) {
    c("field", "ours_median", "ours_mean",
      switch(dom, "map class" = paste0("ipcc_", ver, "_map"), "measured class" = paste0("ipcc_", ver, "_measured"),
             both = paste0("ipcc_", ver, c("_map", "_measured"))))
  }
  by_run <- list()
  for (ver in versions) {
    for (dom in domains) {
      for (u in names(subsets)) {
        ds <- d[in_domain(d, ver, dom) & subsets[[u]](d), ]
        for (r in sort(unique(ds$run))) {
          dr <- ds[ds$run == r, ]
          if (nrow(dr) < min_points) next
          for (e in estimates_of(ver, dom)) {
            by_run[[length(by_run) + 1]] <- metrics_of(dr, e) %>%
              dplyr::mutate(version = ver, domain = dom, subset = u, run = r, estimate = e, .before = 1)
          }
        }
      }
    }
  }
  by_run <- dplyr::bind_rows(by_run)
  write_table(by_run, "ipcc_measured_class_by_run.csv", na = "", digits = 4)
  summ <- by_run %>%
    dplyr::group_by(version, domain, subset, estimate) %>%
    dplyr::summarise(runs = dplyr::n(), n_median = stats::median(n),
                     dplyr::across(c(stock_bias, stock_bias_w, ratio_bias, nse_w),
                                   list(median = stats::median, p05 = ~ q(.x, 0.05), p95 = ~ q(.x, 0.95))),
                     .groups = "drop") %>%
    dplyr::arrange(match(version, versions), match(domain, domains), match(subset, names(subsets)), estimate)
  write_table(summ, "ipcc_measured_class_summary.csv", na = "", digits = 4)

  # the "map class" rows against the root biomass test of
  # 06_applications/05_carbon_at_sites.R (same points, same estimates)
  inv <- read_csv_pt(f_inv) %>%
    dplyr::filter(subset %in% names(subsets)) %>%
    dplyr::mutate(estimate = dplyr::case_when(estimate == "ipcc_expanded" & set == "expanded" ~ "ipcc_expanded_map",
                                              estimate == "ipcc_strict" & set == "strict" ~ "ipcc_strict_map",
                                              TRUE ~ estimate)) %>%
    dplyr::select(version = set, subset, estimate, runs_inv = runs, sb_inv = stock_bias_median,
                  p05_inv = stock_bias_p05, p95_inv = stock_bias_p95, sbw_inv = stock_bias_w_median,
                  rb_inv = ratio_bias_median)
  cmp <- summ %>%
    dplyr::filter(domain == "map class") %>%
    dplyr::inner_join(inv, by = c("version", "subset", "estimate"))
  dev_inv <- max(abs(c(cmp$runs - cmp$runs_inv, cmp$stock_bias_median - cmp$sb_inv, cmp$stock_bias_p05 - cmp$p05_inv,
                       cmp$stock_bias_p95 - cmp$p95_inv, cmp$stock_bias_w_median - cmp$sbw_inv,
                       cmp$ratio_bias_median - cmp$rb_inv)))

  fl <- loc_out %>% dplyr::filter(forest %in% TRUE, is.finite(agb_meas))
  message("(e) sites: ", nrow(loc), "; strata rebuilt from their codes: ", n_rebuilt[["equal"]], " of ",
          n_rebuilt[["with_stratum"]], "; forest sites with measured masses: ", nrow(fl))
  message("(e) class of biomass, map (rows) against measured (columns), forest sites with measured masses:")
  print(table(map = fl$agb_class_map, measured = fl$agb_class_meas, useNA = "ifany"))
  message("(e) R changed by the measured class: expanded ", sum(fl$expanded_r_map != fl$expanded_r_meas, na.rm = TRUE),
          " of ", sum(!is.na(fl$expanded_r_map) & !is.na(fl$expanded_r_meas)), "; strict ",
          sum(fl$strict_r_map != fl$strict_r_meas, na.rm = TRUE), " of ",
          sum(!is.na(fl$strict_r_map) & !is.na(fl$strict_r_meas)))
  message("(e) stock bias sum(R x measured AGB) / sum(measured BGB) and bias factor of the ratio, median (P5 to P95) ",
          "of the runs:")
  print(as.data.frame(summ %>%
                        dplyr::transmute(version, domain, subset, estimate, runs, n = n_median,
                                         stock_bias = sprintf("%.3f (%.3f to %.3f)", stock_bias_median,
                                                              stock_bias_p05, stock_bias_p95),
                                         declustered = sprintf("%.3f", stock_bias_w_median),
                                         bias_factor = sprintf("%.3f (%.3f to %.3f)", ratio_bias_median,
                                                               ratio_bias_p05, ratio_bias_p95),
                                         nse_w = sprintf("%.2f", nse_w_median))),
        row.names = FALSE, right = FALSE)
  message("(e) the \"map class\" rows against ratio_inventory_summary.csv: ", nrow(cmp), " rows, largest absolute ",
          "difference ", signif(dev_inv, 3), " (expected 1e-4 or less, the rounding of that table)")
  invisible(NULL)
}

# (f) lower bounds of the rooting depth: refit on the complete sites ---------
#
# - status of a site: the flag of the water-balance comparison
#   (stocker_depth_points.csv, column pit), as in (c): complete; censored =
#   lower bound or partly complete (the 710); other = indirect record or new
#   source without the flag
# - training sets: "complete" (the complete sites only) and "all" (every
#   site, the table of the final model: the control, the same data fitted
#   without the cross-validation and the tuning of caret, so it measures what
#   a refit alone changes); each with 10 seeds (the seed of the protocol
#   plus 1 to 10), the same seeds in both sets
# - model: quantregForest 1.4-0 (the version of the final model), the
#   predictors and the mtry of the final model, 500 trees, the other
#   arguments at the defaults of the qrf method of caret (as the final
#   model); the model table of read_model_data_final() and prepare_target()
#   (covariates rounded to 4 decimals)
# - cells: the 10,000 cells of the distance analysis (seed 20261118 on the
#   rows of map_sample_5km.parquet, 03_modeling/06_error_with_distance.R),
#   their covariates read from the 250 m stack and cleaned as in the
#   prediction (4 decimals, non-finite as NA); the final model predicted on
#   them must give back the map (rooting_depth_median of the sample)
# - comparison on the log scale of the model (natural log of cm): per seed,
#   the ratio of the medians over the cells (refit / final; the median
#   passes through exp), the median of the ratio cell by cell and the share
#   of cells where the refit is shallower; overall and by biome group of the
#   cell; over the 10 seeds, the median and the range
# - not done: a censored model (survival forest or censored QRF); the refit
#   with the predictor selection and tuning of the protocol (the selected
#   predictors fixed isolate the effect of the data); all the cells of the
#   domain (10,000 equal-area cells give the median by group)

check_f <- function() {
  target <- "rooting_depth"
  n_tree <- 500
  n_seeds <- 10
  # seed k of a training set is the seed of the protocol (nseed) + k, the
  # same k in both sets
  seed_fit <- nseed
  variants <- c(complete = "complete locations only",
                all = "every location (control: the table of the final model)")
  # the rounding of the model table (prepare_target) and of the prediction
  round_digits <- 4
  # the 10,000 cells of the distance analysis
  n_pred <- 10000
  seed_cells <- 20261118
  # tiles of the COGs of the stack (512 x 512): the cells are read in tile
  # order, so each tile is read once
  block_px <- 512
  gdal_cache_mb <- 512
  status_censored <- c("lower bound (censored)", "partly complete (censored)")
  status_order <- c("complete", "censored", "other")
  group_order <- c("All", biome_group_order, "none")
  f_flag <- file.path(paths$tables, "stocker_depth_points.csv")
  f_bundle <- file.path(paths$outputs, "spatial_models_final", "qrf", target, "model",
                        paste0(target, "_model_bundle.rds"))
  f_sample <- file.path(paths$figures, "data", "map_sample_5km.parquet")
  f_cache <- file.path(paths$figures, "data", paste0("complete_refit_cells_", target, ".rds"))
  # the forests of the final model came from quantregForest 1.4-0
  if (as.character(utils::packageVersion("quantregForest")) != "1.4.0") {
    stop("quantregForest 1.4.0 expected (the version of the final model), found ",
         utils::packageVersion("quantregForest"))
  }
  stop_if_missing(c(f_flag, f_bundle, f_sample))

  # status of the sites
  flag <- read_csv_pt(f_flag) %>%
    dplyr::transmute(sample_id = as.character(sample_id), pit) %>%
    dplyr::mutate(status = dplyr::case_when(pit == "complete" ~ "complete", pit %in% status_censored ~ "censored",
                                            TRUE ~ "other"))
  if (anyDuplicated(flag$sample_id)) stop("stocker_depth_points.csv: repeated sites")

  # the final model and its table
  bundle <- readRDS(f_bundle)
  preds <- bundle$predictors
  mtry_final <- bundle$model_fit$bestTune$mtry
  fm <- bundle$model_fit$finalModel
  md <- read_model_data_final(target)
  dyx <- prepare_target(md$data, target, md$covariates)
  if (nrow(dyx) != length(bundle$samples) || !setequal(dyx[[col_row_id]], bundle$samples)) {
    stop("the model table is not that of the final model (", nrow(dyx), " rows here, ", length(bundle$samples),
         " in the bundle)")
  }
  miss <- setdiff(preds, names(dyx))
  if (length(miss) > 0) stop("predictors of the final model not in the table: ", paste(miss, collapse = ", "))
  train_all <- dyx %>%
    dplyr::select(dplyr::all_of(c(col_row_id, target, preds))) %>%
    dplyr::left_join(flag %>% dplyr::select(sample_id, status), by = "sample_id")
  if (anyNA(train_all$status)) stop("sites of the model without the flag of stocker_depth_points.csv")
  in_variant <- list(complete = train_all$status == "complete", all = rep(TRUE, nrow(train_all)))
  rm(md, dyx)

  # the 10,000 cells and their covariates
  col_map <- paste0(target, "_median")
  smp <- arrow::read_parquet(f_sample, col_select = dplyr::all_of(c("x", "y", "cell_250m", "biome_group", col_map)))
  # the draw of the distance analysis (same seed, same rows of the same file)
  set.seed(seed_cells)
  smp <- smp[sample.int(nrow(smp), n_pred), ]
  g250 <- grid_template(250)
  cells <- tibble::tibble(cell = terra::cellFromXY(g250, cbind(smp$x, smp$y)), cell_250m = smp$cell_250m,
                          biome_group = dplyr::coalesce(smp$biome_group, "none"), map_median = smp[[col_map]])
  rm(smp)
  row_c <- terra::rowFromCell(g250, cells$cell)
  col_c <- terra::colFromCell(g250, cells$cell)
  tile_c <- ((row_c - 1) %/% block_px) * ceiling(terra::ncol(g250) / block_px) + (col_c - 1) %/% block_px
  ord <- order(tile_c, cells$cell)
  catalog <- read_stack_catalog(250)
  files_layer <- catalog$file[match(preds, catalog$layer)]
  if (anyNA(files_layer)) stop("predictors not in the stack: ", paste(preds[is.na(files_layer)], collapse = ", "))
  stop_if_missing(files_layer)
  # from the cache of an earlier run when it holds the same cells and layers;
  # else read in groups of layers, one process per group
  xv <- NULL
  if (file.exists(f_cache)) {
    cache <- readRDS(f_cache)
    if (identical(cache$cell, cells$cell) && all(preds %in% colnames(cache$values))) {
      xv <- cache$values[, preds, drop = FALSE]
    }
    rm(cache)
  }
  if (is.null(xv)) {
    read_layers <- function(job) {
      terra::setGDALconfig("GDAL_CACHEMAX", as.character(job$cache_mb))
      r <- terra::rast(job$files)
      names(r) <- job$layers
      v <- terra::extract(r, job$cells)
      as.matrix(v[, job$layers, drop = FALSE])
    }
    # the workers get the jobs, not the environment of this function
    environment(read_layers) <- globalenv()
    groups <- split(seq_along(preds), cut(seq_along(preds), min(n_cores, length(preds)), labels = FALSE))
    jobs_read <- lapply(groups, function(i) {
      list(layers = preds[i], files = files_layer[i], cells = cells$cell[ord], cache_mb = gdal_cache_mb)
    })
    message(format(Sys.time(), "%H:%M:%S"), " (f) reading ", length(preds), " layers at ", n_pred, " cells (",
            length(jobs_read), " processes)")
    cl <- parallel::makeCluster(length(jobs_read), type = "PSOCK")
    v_list <- tryCatch({
      parallel::clusterEvalQ(cl, {
        library(terra)
        NULL
      })
      parallel::parLapplyLB(cl, jobs_read, read_layers)
    }, finally = parallel::stopCluster(cl))
    v_sorted <- do.call(cbind, v_list)
    xv <- matrix(NA_real_, nrow = n_pred, ncol = length(preds), dimnames = list(NULL, preds))
    xv[ord, colnames(v_sorted)] <- v_sorted
    # the cleaning of the model table and of the prediction
    xv <- round(xv, round_digits)
    xv[!is.finite(xv)] <- NA
    ensure_dir(dirname(f_cache))
    saveRDS(list(cell = cells$cell, values = xv, files = files_layer), f_cache)
  }
  ok_cell <- stats::complete.cases(xv)
  x_cells <- as.data.frame(xv[ok_cell, preds, drop = FALSE])
  grp_cell <- cells$biome_group[ok_cell]

  # the final model at the cells must give back the map
  pred_final <- stats::predict(pad_values_nodes(fm), newdata = x_cells, what = 0.5)
  if (is.matrix(pred_final)) pred_final <- pred_final[, 1]
  pred_final <- as.numeric(pred_final)
  d_map <- abs(pred_final - cells$map_median[ok_cell])
  n_trees_final <- fm$ntree
  rm(bundle, fm)

  # the refits, one process per training set and seed
  fit_job <- function(job) {
    d <- train_all[in_variant[[job$variant]], ]
    t0 <- Sys.time()
    set.seed(seed_fit + job$seed)
    fit <- quantregForest::quantregForest(x = as.data.frame(d[, preds]), y = d[[target]], mtry = mtry_final,
                                          ntree = n_tree)
    p <- stats::predict(pad_values_nodes(fit), newdata = x_cells, what = 0.5)
    if (is.matrix(p)) p <- p[, 1]
    list(variant = job$variant, seed = job$seed, n_train = nrow(d), oob_mse = utils::tail(fit$mse, 1),
         seconds = round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), pred = as.numeric(p))
  }
  # the workers get the objects below, not the environment of this function
  environment(fit_job) <- globalenv()
  grid_fit <- tidyr::expand_grid(variant = names(variants), seed = seq_len(n_seeds))
  jobs_fit <- lapply(seq_len(nrow(grid_fit)), function(k) list(variant = grid_fit$variant[k], seed = grid_fit$seed[k]))
  message(format(Sys.time(), "%H:%M:%S"), " (f) ", length(jobs_fit), " forests (", length(variants),
          " training sets x ", n_seeds, " seeds)")
  cl <- parallel::makeCluster(min(n_cores, length(jobs_fit)), type = "PSOCK")
  res_fit <- tryCatch({
    parallel::clusterExport(cl, c("train_all", "in_variant", "preds", "target", "mtry_final", "n_tree", "seed_fit",
                                  "x_cells", "pad_values_nodes"), envir = environment())
    parallel::clusterEvalQ(cl, {
      library(quantregForest)
      NULL
    })
    parallel::parLapplyLB(cl, jobs_fit, fit_job)
  }, finally = parallel::stopCluster(cl))
  pr <- do.call(cbind, lapply(res_fit, `[[`, "pred"))
  meta <- dplyr::bind_rows(lapply(res_fit, function(r) {
    tibble::tibble(variant = r$variant, seed = r$seed, n_train = r$n_train, oob_mse = r$oob_mse, seconds = r$seconds)
  }))

  # comparison with the final model
  groups_b <- c("All", intersect(c(biome_group_order, "none"), unique(grp_cell)))
  by_seed <- dplyr::bind_rows(lapply(seq_len(ncol(pr)), function(j) {
    dplyr::bind_rows(lapply(groups_b, function(g) {
      i <- if (g == "All") rep(TRUE, length(grp_cell)) else grp_cell == g
      dlog <- pr[i, j] - pred_final[i]
      tibble::tibble(variant = meta$variant[j], seed = meta$seed[j], biome_group = g, n_cells = sum(i),
                     median_final_m = to_unit(stats::median(pred_final[i]), target),
                     median_refit_m = to_unit(stats::median(pr[i, j]), target),
                     ratio_of_medians = exp(stats::median(pr[i, j]) - stats::median(pred_final[i])),
                     median_cell_ratio = exp(stats::median(dlog)),
                     share_cells_shallower = 100 * mean(dlog < 0))
    }))
  })) %>%
    dplyr::left_join(meta, by = c("variant", "seed")) %>%
    dplyr::arrange(match(variant, names(variants)), seed, match(biome_group, group_order))
  train_info <- dplyr::bind_rows(lapply(names(variants), function(v) {
    d <- train_all[in_variant[[v]], ]
    tibble::tibble(variant = v, locations = nrow(d), complete_locations = sum(d$status == "complete"),
                   censored_locations = sum(d$status == "censored"), other_locations = sum(d$status == "other"),
                   obs_median_m = to_unit(stats::median(d[[target]]), target))
  }))
  # names of the summary differ from those of by_seed (a new column would
  # hide the input of the same name for the next arguments)
  summ_b <- by_seed %>%
    dplyr::group_by(variant, biome_group) %>%
    dplyr::summarise(seeds = dplyr::n(), cells_n = dplyr::first(n_cells), final_m = dplyr::first(median_final_m),
                     refit_m_median = stats::median(median_refit_m), refit_m_min = min(median_refit_m),
                     refit_m_max = max(median_refit_m),
                     ratio_medians_median = stats::median(ratio_of_medians), ratio_medians_min = min(ratio_of_medians),
                     ratio_medians_max = max(ratio_of_medians),
                     cell_ratio_median = stats::median(median_cell_ratio), cell_ratio_min = min(median_cell_ratio),
                     cell_ratio_max = max(median_cell_ratio),
                     shallower_pct_median = stats::median(share_cells_shallower),
                     seconds_median = stats::median(seconds),
                     .groups = "drop") %>%
    dplyr::left_join(train_info, by = "variant") %>%
    dplyr::mutate(variant_label = unname(variants[variant]), .after = variant) %>%
    dplyr::arrange(match(variant, names(variants)), match(biome_group, group_order))
  write_table(by_seed, "complete_refit_by_seed.csv", na = "", digits = 4)
  write_table(summ_b, "complete_refit_summary.csv", na = "", digits = 4)

  n_status <- table(factor(flag$status, levels = status_order))
  message("(f) status of the rooting-depth sites: ", paste(names(n_status), n_status, collapse = ", "))
  message("(f) final model: ", length(preds), " predictors, mtry ", mtry_final, ", ", n_trees_final, " trees; sites ",
          nrow(train_all))
  message("(f) cells: ", nrow(cells), "; cell of x and y different from cell_250m of the sample: ",
          sum(cells$cell != cells$cell_250m), "; without covariates: ", sum(!ok_cell),
          "; final model against the map, largest |difference| (log): ", signif(max(d_map), 3),
          " (expected below 1e-4, the float32 of the COG)")
  message("(f) training sets:")
  print(as.data.frame(train_info %>% dplyr::mutate(obs_median_m = round(obs_median_m, 3))), row.names = FALSE)
  message("(f) refit against the final model over the ", n_seeds, " seeds (median and range; ratios refit / final):")
  print(as.data.frame(summ_b %>%
                        dplyr::transmute(variant, biome_group, cells = cells_n, final_m = round(final_m, 3),
                                         refit_m = round(refit_m_median, 3),
                                         ratio_of_medians = sprintf("%.3f (%.3f to %.3f)", ratio_medians_median,
                                                                    ratio_medians_min, ratio_medians_max),
                                         cell_ratio = sprintf("%.3f (%.3f to %.3f)", cell_ratio_median,
                                                              cell_ratio_min, cell_ratio_max),
                                         shallower_pct = round(shallower_pct_median, 1))),
        row.names = FALSE, right = FALSE)
  invisible(NULL)
}

# run ------------------------------------------------------------------------

t1 <- Sys.time()
checks <- list(a = check_a, b = check_b, c = check_c, d = check_d, e = check_e, f = check_f)
for (k in checks_run) {
  message(format(Sys.time(), "%H:%M:%S"), " check (", k, ")")
  checks[[k]]()
}
message("tables: ", paths$tables, "; ", file.path(paths$outputs, "d95_truncation"), "; ",
        file.path(paths$outputs, "test4"))
message("elapsed: ", format(Sys.time() - t1))
