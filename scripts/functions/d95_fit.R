# D95 fit of the root profiles -------------------------------------------------
#
# The logistic dose-response curve of Schenk and Jackson with the total
# amount free (as FRED trait F00960), the rules of a profile and the share of
# the roots above a depth. One copy for the compilation of the new sources
# (scripts/02_responses/02_new_sources.R), the chapter table
# (03_depth_d95_table.R, fraction 0-30 cm) and the check of the minimum
# excavation depth (scripts/09_checks/01_reported_checks.R), so that the
# check uses exactly the fit of the maps.
#
# Two rules of the article, set here unless the caller set them before
# sourcing this file: min_increments, the increments needed to fit a
# profile (3), and ext_max_ratio, the largest extrapolated / interpolated
# D95 (2, the rule of Schenk and Jackson). Needs dplyr.
# Supports: Methods "Field measurements"; Supplementary Note 2.
# This file never clears the workspace (it is sourced by other scripts).

if (!exists("min_increments")) min_increments <- 3
if (!exists("ext_max_ratio")) ext_max_ratio <- 2

# logistic dose-response fit with the total amount free (Schenk and Jackson);
# bottom in m, mass per increment (any unit, the same within the profile).
# Returns the extrapolated D50 and D95, the interpolated D95 (NA when the
# fitted total Rmax is not above 0.95), Rmax and the sum of squared errors
fit_sj <- function(bottom_m, mass) {
  out <- c(d50_ext = NA_real_, d95_ext = NA_real_, d95_int = NA_real_, rmax = NA_real_, sse = NA_real_)
  ok <- is.finite(bottom_m) & is.finite(mass) & bottom_m > 0 & mass >= 0
  bottom_m <- bottom_m[ok]
  mass <- mass[ok]
  if (length(bottom_m) < min_increments || sum(mass) <= 0) return(out)
  o <- order(bottom_m)
  d <- bottom_m[o]
  y <- cumsum(mass[o]) / sum(mass)
  sse_of <- function(p) {
    pred <- exp(p[1]) / (1 + (d / exp(p[2]))^(-exp(p[3])))
    sum((y - pred)^2)
  }
  d50_0 <- d[which(y >= 0.5)[1]]
  best <- NULL
  for (c0 in c(0.7, 1.5, 3)) {
    for (r0 in c(1.02, 1.3)) {
      f <- tryCatch(stats::optim(c(log(r0), log(d50_0), log(c0)), sse_of, method = "Nelder-Mead",
                                 control = list(maxit = 4000, reltol = 1e-12)),
                    error = function(e) NULL)
      if (!is.null(f) && is.finite(f$value) && (is.null(best) || f$value < best$value)) best <- f
    }
  }
  if (is.null(best)) return(out)
  rmax <- exp(best$par[1])
  d50 <- exp(best$par[2])
  cc <- -exp(best$par[3])
  d95_int <- if (rmax > 0.95) d50 * (rmax / 0.95 - 1)^(1 / cc) else NA_real_
  c(d50_ext = d50, d95_ext = d50 * 19^(-1 / cc), d95_int = d95_int, rmax = rmax, sse = best$value)
}

# one row per profile (df: id, bottom_cm, mass) with the fit and the rule;
# last_empty: the deepest increment has no roots (the profile was sampled
# beyond the last root, which exempts it from the minimum dug depth)
fit_profiles <- function(df) {
  df %>%
    dplyr::filter(!is.na(bottom_cm), !is.na(mass)) %>%
    dplyr::arrange(id, bottom_cm) %>%
    dplyr::group_by(id) %>%
    dplyr::summarise(n_inc = dplyr::n(), depth_cm = max(bottom_cm), total = sum(mass),
                     last_empty = dplyr::last(mass) == 0,
                     fit = list(fit_sj(bottom_cm / 100, mass)), .groups = "drop") %>%
    dplyr::mutate(d50_ext = vapply(fit, function(f) f[["d50_ext"]], numeric(1)),
                  d95_ext = vapply(fit, function(f) f[["d95_ext"]], numeric(1)),
                  d95_int = vapply(fit, function(f) f[["d95_int"]], numeric(1)),
                  rmax = vapply(fit, function(f) f[["rmax"]], numeric(1))) %>%
    dplyr::select(-fit) %>%
    dplyr::mutate(reason = dplyr::case_when(
      n_inc < min_increments ~ "fewer than 3 increments",
      total <= 0 ~ "no roots",
      is.na(d95_ext) | is.na(d95_int) ~ "fit failed",
      d95_ext > ext_max_ratio * d95_int ~ "extrapolated D95 > 2 x interpolated (Schenk and Jackson rule)",
      TRUE ~ NA_character_))
}

# fraction of the fitted total above top_m (m) on the curve of a unit, from
# its extrapolated D50 and D95 (m). The curve of fit_sj is
# R(d) = Rmax / (1 + (d / D50)^c) with c < 0 and D95 = D50 * 19^(-1/c), so
# c = ln(19) / ln(D50 / D95) and the fraction is 1 / (1 + (top_m / D50)^c).
# NA when D50 is missing or D95 <= D50
frac_top <- function(d50, d95, top_m) {
  cc <- log(19) / log(d50 / d95)
  ok <- !is.na(d50) & !is.na(d95) & d50 > 0 & d95 > d50 & is.finite(cc)
  out <- rep(NA_real_, length(d50))
  out[ok] <- 1 / (1 + (top_m / d50[ok])^cc[ok])
  out
}
