rm(list = ls()); gc()

# the four checks whose numbers the article reports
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
#
# usage: source() it (the four checks), or
#   Rscript scripts/09_checks/01_reported_checks.R a c
# (a) and (b) need only the field data and the stack; (c) and (d) run after
#   scripts/06_applications/01_water_balance.R and the benchmark
# cost: (a) about a minute; (b) a few minutes; (c) a minute; (d) a few
#   minutes (four sets of 1,000 resamples)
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

library(dplyr)
library(tidyr)
library(readr)
library(tibble)
library(ranger)

source(file.path(getOption("root_systems.root", "."), "scripts/00_config.R"))
source(file.path(project_root, "scripts/functions/roots_figure.R"))
# the D95 fit of the chapter: fewest increments of a profile and largest
# extrapolated / interpolated D95, as in the D95 table (set before sourcing)
min_increments <- 3
ext_max_ratio <- 2
source(file.path(project_root, "scripts/functions/d95_fit.R"))

# settings -------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
checks_run <- if (length(args) > 0) args else c("a", "b", "c", "d")
if (length(setdiff(checks_run, c("a", "b", "c", "d"))) > 0) stop("the checks are a, b, c and d")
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

# run ------------------------------------------------------------------------

t1 <- Sys.time()
checks <- list(a = check_a, b = check_b, c = check_c, d = check_d)
for (k in checks_run) {
  message(format(Sys.time(), "%H:%M:%S"), " check (", k, ")")
  checks[[k]]()
}
message("tables: ", paths$tables, "; ", file.path(paths$outputs, "d95_truncation"), "; ",
        file.path(paths$outputs, "test4"))
message("elapsed: ", format(Sys.time() - t1))
