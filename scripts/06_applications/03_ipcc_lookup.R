rm(list = ls()); gc()

# correspondence between the strata of the forest cells and the rows of
# Table 4.4 of the IPCC 2019 Refinement (ratio R of belowground to
# aboveground biomass), in a strict and an expanded version
#
# Every stratum of a forest cell (FAO zone x continent x origin x leaf type x
# class of aboveground biomass, 2,376 in all, coded by n8_combo_id() of
# functions/carbon.R) gets here its R in both versions, with the rows of
# Table 4.4 and the weights used, which the Monte Carlo of the uncertainty
# needs (04_carbon_sums.R). The sums over the 250 m grid then only read R by
# stratum. Each stratum keeps the rows used and the rule applied.
#
# source: IPCC 2019 Refinement, Vol. 4, Ch. 4, Table 4.4 (Updated), pp. 4.18
# to 4.21, with the fourth corrigendum (19R_V4_Ch04_Forest_Land.pdf, the
# corrected version of July 2023, downloaded by 02_carbon_layers.R),
# transcribed below: 74 rows, checked row by row against the text of the PDF.
#
# strict version:
# - zone: GEZ 11 Tropical Rainforest, 12 Tropical Moist, 13 Tropical Dry, 16
#   Tropical Mountain, 21, 22, 23 Sub-tropical Humid, Dry, Steppe, 31, 32
#   Temperate Oceanic, Continental (in Asia 31, 32 and 35 take the Asian rows
#   "Oceanic Continental Mountain"), 41, 42, 43 Boreal; the other zones have
#   no row (14, 15, 24, 25, 33, 34, 35 outside Asia, 50) and water none
# - continent and origin of the row ("Natural/Planted" serves both; the
#   boreal rows give neither and serve every continent and origin)
# - leaf type only in the temperate rows, from the ESA CCI land cover:
#   broadleaf takes the "Other Broadleaf" rows. The land cover does not tell
#   oak or eucalyptus, so the Quercus and Eucalyptus rows are never reached.
#   Mixed leaf type in a temperate zone: no value
# - class of biomass by the threshold of each row (125 t/ha, 75 in the
#   boreal rows, or all size classes)
# - when more rows match, the most specific wins: continent, origin, class
#   and leaf given beat "-", "Natural/Planted" and "all size classes" (Europe
#   oceanic planted conifer > 125 t/ha takes 0.206, not 0.359 of all classes);
#   rows equally specific: tie, no value (flagged)
# expanded version (our gap rules, fixed before the calculation, in this
# order):
# - zones without rows take the most similar zone: 14 and 15 as 13, 24 as 23,
#   25 as 16, 33 and 34 as 23, 35 outside Asia as 32, 50 as boreal
# - mixed leaf type (temperate): mean of the conifer and broadleaf values
# - no row for the continent: mean of the other continents with a row (each
#   continent counts once; in the temperate oceanic and continental zones
#   Asia counts with its Oceanic Continental Mountain rows)
# - no row for the origin: the other origin, on the own continent and then
#   on the other continents
# - ties averaged; water and cells without a zone: no value
# The sensitivity with every forest natural needs no table: the sums take
# the natural stratum of each planted cell.
#
# usage: source() it (no input but functions/carbon.R)
# cost: seconds
#
# outputs (paths$tables; sep ";", decimal ",", UTF-8 BOM):
#   n8_ipcc_table44.csv       the 74 rows as transcribed (R, uncertainty and
#                             its type, references, page)
#   n8_ipcc_lookup.csv        one row per stratum: codes and names, strict R,
#                             rows and rule, expanded R, rows, weights, rule
#   n8_ipcc_lookup_rows.csv   rows of Table 4.4 and weights of each stratum
#                             and version (for the Monte Carlo)
# supports: Methods "Global representations" (strict and expanded versions)
#   and "Forest root carbon"; Supplementary Note 12; Supplementary Table 10;
#   Fig. 1 (IPCC rows), Fig. 5, Extended Data Fig. 10

library(dplyr)
library(readr)
library(tibble)

source(file.path(getOption("root_systems.root", "."), "scripts/00_config.R"))
source(file.path(project_root, "scripts/functions/carbon.R"))

# table 4.4 of the 2019 refinement (vol. 4, ch. 4, pp. 4.18-4.21) --------------
# continent "-" and origin "-": the boreal rows; origin "both":
# "Natural/Planted"; leaf only in the temperate rows ("broadleaf" = Other
# Broadleaf); agb: le125 "<= 125", gt125 "> 125", le75 "<= 75", gt75 "> 75",
# all "all size classes"; unc: relative half width of the 95 % interval for
# "+-90 % default" (default90), the standard deviation for "SD" (sd), the
# range in unc_lo and unc_hi for "Range" (range)

z_tr <- "Tropical Rainforest"
z_tm <- "Tropical Moist"
z_td <- "Tropical Dry"
z_tmo <- "Tropical Mountain"
z_sh <- "Sub-tropical Humid"
z_sd <- "Sub-tropical Dry"
z_ss <- "Sub-tropical Steppe"
z_to <- "Temperate Oceanic"
z_tc <- "Temperate Continental"
z_ocm <- "Temperate Oceanic Continental Mountain"
z_b <- "Boreal"
a_af <- "Africa"
a_am <- "N&S America"
a_as <- "Asia"
a_eu <- "Europe"
a_oc <- "Oceania"

t44 <- tibble::tribble(
  ~row, ~zone, ~continent, ~origin, ~leaf, ~agb, ~r, ~unc, ~unc_type, ~unc_lo, ~unc_hi, ~refs, ~page,
  1L,  z_tr,  a_af, "natural", "-",          "le125", 0.825,  0.90,  "default90", NA, NA, "1, 2", "4.18",
  2L,  z_tr,  a_af, "natural", "-",          "gt125", 0.532,  0.90,  "default90", NA, NA, "2, 3", "4.18",
  3L,  z_tr,  a_am, "natural", "-",          "le125", 0.221,  0.036, "sd",        NA, NA, "4", "4.18",
  4L,  z_tr,  a_am, "planted", "-",          "le125", 0.170,  0.11,  "sd",        NA, NA, "5", "4.18",
  5L,  z_tr,  a_am, "natural", "-",          "gt125", 0.221,  0.036, "sd",        NA, NA, "4", "4.18",
  6L,  z_tr,  a_am, "planted", "-",          "gt125", 0.170,  0.11,  "sd",        NA, NA, "5", "4.18",
  7L,  z_tr,  a_as, "natural", "-",          "le125", 0.207,  0.072, "sd",        NA, NA, "6, 7, 8", "4.18",
  8L,  z_tr,  a_as, "planted", "-",          "le125", 0.325,  0.025, "sd",        NA, NA, "8", "4.18",
  9L,  z_tr,  a_as, "natural", "-",          "gt125", 0.212,  0.077, "sd",        NA, NA, "7, 8, 9, 10, 11", "4.18",
  10L, z_tm,  a_af, "natural", "-",          "le125", 0.232,  0.90,  "default90", NA, NA, "12", "4.18",
  11L, z_tm,  a_af, "natural", "-",          "gt125", 0.232,  0.90,  "default90", NA, NA, "12", "4.18",
  12L, z_tm,  a_am, "natural", "-",          "le125", 0.2845, 0.061, "sd",        NA, NA, "12", "4.18",
  13L, z_tm,  a_am, "natural", "-",          "gt125", 0.284,  0.061, "sd",        NA, NA, "12", "4.18",
  14L, z_tm,  a_as, "natural", "-",          "le125", 0.323,  0.073, "sd",        NA, NA, "1, 13, 14, 5", "4.18",
  15L, z_tm,  a_as, "natural", "-",          "gt125", 0.246,  0.036, "sd",        NA, NA, "12, 16", "4.18",
  16L, z_td,  a_af, "natural", "-",          "le125", 0.332,  0.247, "sd",        NA, NA, "1, 12, 17, 18, 19", "4.18",
  17L, z_td,  a_af, "natural", "-",          "gt125", 0.379,  0.040, "sd",        NA, NA, "12", "4.18",
  18L, z_td,  a_am, "natural", "-",          "le125", 0.334,  0.040, "sd",        NA, NA, "4, 12, 20", "4.18",
  19L, z_td,  a_am, "natural", "-",          "gt125", 0.379,  0.040, "sd",        NA, NA, "12", "4.18",
  20L, z_td,  a_as, "natural", "-",          "le125", 0.440,  0.90,  "default90", NA, NA, "12", "4.18",
  21L, z_td,  a_as, "natural", "-",          "gt125", 0.379,  0.040, "sd",        NA, NA, "12", "4.18",
  22L, z_tmo, a_am, "natural", "-",          "le125", 0.348,  0.90,  "default90", NA, NA, "4", "4.18",
  23L, z_tmo, a_am, "planted", "-",          "le125", 0.205,  0.90,  "default90", NA, NA, "12", "4.18",
  24L, z_tmo, a_am, "natural", "-",          "gt125", 0.283,  0.16,  "sd",        NA, NA, "21", "4.18",
  25L, z_tmo, a_as, "natural", "-",          "le125", 0.322,  0.084, "sd",        NA, NA, "22, 23", "4.18",
  26L, z_tmo, a_as, "natural", "-",          "gt125", 0.345,  0.280, "sd",        NA, NA, "22, 23", "4.18",
  27L, z_sh,  a_af, "natural", "-",          "le125", 0.232,  0.90,  "default90", NA, NA, "12", "4.19",
  28L, z_sh,  a_af, "natural", "-",          "gt125", 0.232,  0.90,  "default90", NA, NA, "12", "4.19",
  29L, z_sh,  a_am, "natural", "-",          "le125", 0.175,  0.90,  "default90", NA, NA, "12", "4.19",
  30L, z_sh,  a_am, "natural", "-",          "gt125", 0.284,  0.90,  "default90", NA, NA, "12", "4.19",
  31L, z_sh,  a_as, "natural", "-",          "le125", 0.230,  0.90,  "default90", NA, NA, "12", "4.19",
  32L, z_sh,  a_as, "natural", "-",          "gt125", 0.246,  0.90,  "default90", NA, NA, "12", "4.19",
  33L, z_sd,  a_am, "natural", "-",          "le125", 0.336,  0.90,  "default90", NA, NA, "12", "4.19",
  34L, z_sd,  a_am, "natural", "-",          "gt125", 0.352,  0.047, "sd",        NA, NA, "12", "4.19",
  35L, z_sd,  a_as, "natural", "-",          "le125", 0.440,  0.184, "sd",        NA, NA, "12", "4.19",
  36L, z_sd,  a_as, "natural", "-",          "gt125", 0.440,  0.184, "sd",        NA, NA, "12", "4.19",
  37L, z_ss,  a_am, "natural", "-",          "le125", 1.338,  0.90,  "default90", NA, NA, "12", "4.19",
  38L, z_ss,  a_as, "natural", "-",          "gt125", 1.338,  0.90,  "default90", NA, NA, "12", "4.19",
  39L, z_ss,  a_as, "planted", "-",          "le125", 2.158,  0.90,  "default90", NA, NA, "12", "4.19",
  40L, z_to,  a_eu, "both",    "broadleaf",  "all",   0.192,  0.90,  "default90", NA, NA, "24", "4.19",
  41L, z_to,  a_eu, "natural", "conifer",    "le125", 0.359,  0.90,  "default90", NA, NA, "12", "4.19",
  42L, z_to,  a_eu, "natural", "broadleaf",  "gt125", 0.172,  0.90,  "default90", NA, NA, "12", "4.19",
  43L, z_to,  a_eu, "planted", "conifer",    "gt125", 0.206,  0.90,  "default90", NA, NA, "12, 25, 26, 27", "4.19",
  44L, z_to,  a_eu, "planted", "conifer",    "all",   0.359,  0.145, "sd",        NA, NA, "28", "4.19",
  45L, z_to,  a_eu, "planted", "quercus",    "le125", 1.400,  0.90,  "default90", NA, NA, "29", "4.19",
  46L, z_to,  a_am, "natural", "conifer",    "le125", 0.337,  0.90,  "default90", NA, NA, "12", "4.19",
  47L, z_to,  a_am, "natural", "conifer",    "gt125", 0.338,  0.90,  "default90", NA, NA, "12", "4.19",
  48L, z_to,  a_am, "natural", "broadleaf",  "le125", 0.466,  0.90,  "default90", NA, NA, "12, 30", "4.19",
  49L, z_to,  a_am, "natural", "broadleaf",  "gt125", 0.190,  0.90,  "default90", NA, NA, "12, 31", "4.19",
  50L, z_to,  a_am, "planted", "conifer",    "gt125", 0.203,  0.90,  "default90", NA, NA, "12, 32", "4.19",
  51L, z_to,  a_oc, "natural", "eucalyptus", "le125", 0.464,  0.90,  "default90", NA, NA, "12", "4.20",
  52L, z_to,  a_oc, "natural", "eucalyptus", "gt125", 0.257,  0.90,  "default90", NA, NA, "12", "4.20",
  53L, z_to,  a_oc, "natural", "broadleaf",  "le125", 0.213,  0.90,  "default90", NA, NA, "34-36", "4.20",
  54L, z_to,  a_oc, "natural", "broadleaf",  "gt125", 0.313,  0.90,  "default90", NA, NA, "37, 38", "4.20",
  55L, z_to,  a_oc, "planted", "conifer",    "all",   0.190,  0.90,  "default90", NA, NA, "39", "4.20",
  56L, z_to,  a_oc, "planted", "conifer",    "le125", 0.634,  0.90,  "default90", NA, NA, "12", "4.20",
  57L, z_to,  a_oc, "planted", "conifer",    "gt125", 0.294,  0.90,  "default90", NA, NA, "12", "4.20",
  58L, z_to,  a_oc, "planted", "eucalyptus", "le125", 0.391,  0.90,  "default90", NA, NA, "12", "4.20",
  59L, z_to,  a_oc, "planted", "eucalyptus", "gt125", 0.188,  0.90,  "default90", NA, NA, "12, 40", "4.20",
  60L, z_tc,  a_eu, "natural", "quercus",    "gt125", 0.477,  0.90,  "default90", NA, NA, "12", "4.20",
  61L, z_tc,  a_eu, "planted", "conifer",    "le125", 0.340,  0.90,  "default90", NA, NA, "12", "4.20",
  62L, z_tc,  a_am, "natural", "broadleaf",  "le125", 0.481,  0.90,  "default90", NA, NA, "12", "4.20",
  63L, z_tc,  a_am, "natural", "broadleaf",  "gt125", 0.277,  0.90,  "default90", NA, NA, "12", "4.20",
  64L, z_tc,  a_am, "planted", "conifer",    "le125", 0.237,  0.90,  "default90", NA, NA, "12", "4.20",
  65L, z_ocm, a_as, "natural", "conifer",    "le125", 0.243,  0.90,  "default90", NA, NA, "33", "4.21",
  66L, z_ocm, a_as, "natural", "conifer",    "gt125", 0.262,  0.90,  "default90", NA, NA, "33", "4.21",
  67L, z_ocm, a_as, "natural", "broadleaf",  "le125", 0.225,  0.90,  "default90", NA, NA, "33", "4.21",
  68L, z_ocm, a_as, "natural", "broadleaf",  "gt125", 0.229,  0.90,  "default90", NA, NA, "33", "4.21",
  69L, z_ocm, a_as, "planted", "conifer",    "le125", 0.224,  0.90,  "default90", NA, NA, "33", "4.21",
  70L, z_ocm, a_as, "planted", "conifer",    "gt125", 0.232,  0.90,  "default90", NA, NA, "33", "4.21",
  71L, z_ocm, a_as, "planted", "broadleaf",  "le125", 0.307,  0.90,  "default90", NA, NA, "33", "4.21",
  72L, z_ocm, a_as, "planted", "broadleaf",  "gt125", 0.248,  0.90,  "default90", NA, NA, "33", "4.21",
  73L, z_b,   "-",  "-",       "-",          "le75",  0.390,  NA,    "range",     0.23, 0.96, "12, 46", "4.21",
  74L, z_b,   "-",  "-",       "-",          "gt75",  0.240,  NA,    "range",     0.15, 0.37, "12, 46", "4.21"
)

# zones of the fao gez 2010 ----------------------------------------------------
# zone of Table 4.4 of each GEZ code, outside Asia and in Asia, and the most
# similar zone of the expanded version for the zones without rows

gez_map <- tibble::tribble(
  ~gez, ~gez_name,                      ~zone,       ~zone_asia,  ~similar,
  0L,   "none",                         NA,          NA,          NA,
  11L,  "Tropical rainforest",          z_tr,        z_tr,        NA,
  12L,  "Tropical moist forest",        z_tm,        z_tm,        NA,
  13L,  "Tropical dry forest",          z_td,        z_td,        NA,
  14L,  "Tropical shrubland",           NA,          NA,          13L,
  15L,  "Tropical desert",              NA,          NA,          13L,
  16L,  "Tropical mountain system",     z_tmo,       z_tmo,       NA,
  21L,  "Subtropical humid forest",     z_sh,        z_sh,        NA,
  22L,  "Subtropical dry forest",       z_sd,        z_sd,        NA,
  23L,  "Subtropical steppe",           z_ss,        z_ss,        NA,
  24L,  "Subtropical desert",           NA,          NA,          23L,
  25L,  "Subtropical mountain system",  NA,          NA,          16L,
  31L,  "Temperate oceanic forest",     z_to,        z_ocm,       NA,
  32L,  "Temperate continental forest", z_tc,        z_ocm,       NA,
  33L,  "Temperate steppe",             NA,          NA,          23L,
  34L,  "Temperate desert",             NA,          NA,          23L,
  35L,  "Temperate mountain system",    NA,          z_ocm,       32L,
  41L,  "Boreal coniferous forest",     z_b,         z_b,         NA,
  42L,  "Boreal tundra woodland",       z_b,         z_b,         NA,
  43L,  "Boreal mountain system",       z_b,         z_b,         NA,
  50L,  "Polar",                        NA,          NA,          41L,
  90L,  "Water",                        NA,          NA,          NA
)
if (!setequal(gez_map$gez, n8_gez_codes)) stop("GEZ codes of the map differ from functions/carbon.R")
temperate <- c(z_to, z_tc, z_ocm)

# functions --------------------------------------------------------------------

zone_of <- function(gez, cont) {
  k <- match(gez, gez_map$gez)
  if (cont == 2L) gez_map$zone_asia[k] else gez_map$zone[k]
}
agb_ok <- function(agb, agbc) {
  agb == "all" | (agb == "le125" & agbc <= 2L) | (agb == "gt125" & agbc == 3L) |
    (agb == "le75" & agbc == 1L) | (agb == "gt75" & agbc >= 2L)
}
# the rows of Table 4.4 for one stratum, only the most specific ones (with
# any_continent FALSE, the rows without continent are left out)
match_rows <- function(zone, cont_name, origin, leaf, agbc, any_continent = TRUE) {
  k <- t44$zone == zone &
    (t44$continent == cont_name | (any_continent & t44$continent == "-")) &
    (t44$origin == origin | t44$origin %in% c("both", "-")) &
    (t44$leaf == "-" | t44$leaf == leaf) &
    agb_ok(t44$agb, agbc)
  m <- t44[k, ]
  if (nrow(m) == 0) return(m)
  score <- (m$continent != "-") + (m$origin %in% n8_origins) + (m$agb != "all") + (m$leaf != "-")
  m[score == max(score), ]
}
# mean of the other continents with a row: each continent once (in the
# temperate oceanic and continental zones Asia with its Oceanic Continental
# Mountain rows)
other_continents <- function(zone, origin, leaf, agbc) {
  per <- list()
  for (cn in n8_cont_names[-1]) {
    z <- if (zone %in% c(z_to, z_tc) && cn == a_as) z_ocm else zone
    m <- match_rows(z, cn, origin, leaf, agbc, any_continent = FALSE)
    if (nrow(m) > 0) per[[cn]] <- m$row
  }
  if (length(per) == 0) return(NULL)
  list(rows = unlist(per, use.names = FALSE),
       w = unlist(lapply(per, function(x) rep(1 / length(per) / length(x), length(x))), use.names = FALSE),
       step = paste0("other continents (", paste(names(per), collapse = ", "), ")"))
}
# one leaf type of the expanded version: own row, other continents, the
# other origin on the own continent, then on the other continents
resolve_expanded <- function(zone, cont_name, origin, leaf, agbc) {
  m <- match_rows(zone, cont_name, origin, leaf, agbc)
  if (nrow(m) > 0) {
    return(list(rows = m$row, w = rep(1 / nrow(m), nrow(m)), step = if (nrow(m) > 1) "tie averaged" else "own row"))
  }
  oc <- other_continents(zone, origin, leaf, agbc)
  if (!is.null(oc)) return(oc)
  o2 <- setdiff(n8_origins, origin)
  m <- match_rows(zone, cont_name, o2, leaf, agbc)
  if (nrow(m) > 0) return(list(rows = m$row, w = rep(1 / nrow(m), nrow(m)), step = paste0("as ", o2)))
  oc <- other_continents(zone, o2, leaf, agbc)
  if (!is.null(oc)) return(list(rows = oc$rows, w = oc$w, step = paste0("as ", o2, ", ", oc$step)))
  list(rows = integer(0), w = numeric(0), step = "no row")
}

# every stratum ----------------------------------------------------------------

combos <- expand.grid(agbc = 1:3, leaf = 1:3, origin = 1:2, cont = 0:5, gez = n8_gez_codes)
combos$combo_id <- n8_combo_id(combos$gez, combos$cont, combos$origin, combos$leaf, combos$agbc)
if (!identical(combos$combo_id, seq_len(n8_n_combos))) stop("stratum ids of n8_combo_id out of order")
res <- vector("list", nrow(combos))
long <- vector("list", nrow(combos))
for (i in seq_len(nrow(combos))) {
  cb <- combos[i, ]
  cont_name <- n8_cont_names[cb$cont + 1]
  origin <- n8_origins[cb$origin]
  leaf <- n8_leaves[cb$leaf]
  zone <- zone_of(cb$gez, cb$cont)
  # strict
  s_r <- NA_real_
  s_rows <- integer(0)
  if (is.na(zone)) {
    s_rule <- if (cb$gez %in% c(0L, 90L)) "no zone (none or water)" else "zone without rows"
  } else if (zone %in% temperate && leaf == "mixed") {
    s_rule <- "mixed leaf in a temperate zone"
  } else {
    m <- match_rows(zone, cont_name, origin, leaf, cb$agbc)
    if (nrow(m) == 1) {
      s_r <- m$r
      s_rows <- m$row
      s_rule <- "own row"
    } else if (nrow(m) > 1) {
      s_rows <- m$row
      s_rule <- "tie of rows"
    } else {
      s_rule <- "no row for the continent, origin or class"
    }
  }
  # expanded
  e_rule <- character(0)
  z2 <- zone
  if (is.na(z2)) {
    sim <- gez_map$similar[match(cb$gez, gez_map$gez)]
    if (!is.na(sim)) {
      z2 <- zone_of(sim, cb$cont)
      e_rule <- paste0("zone ", cb$gez, " as ", sim)
    }
  }
  e_rows <- integer(0)
  e_w <- numeric(0)
  if (is.na(z2)) {
    e_rule <- c(e_rule, "no zone (none or water)")
  } else {
    lv <- if (z2 %in% temperate && leaf == "mixed") c("conifer", "broadleaf") else leaf
    parts <- lapply(lv, function(lf) resolve_expanded(z2, cont_name, origin, lf, cb$agbc))
    steps <- vapply(parts, function(p) p$step, character(1))
    if (length(lv) == 2) {
      e_rule <- c(e_rule, paste0("mixed: mean of conifer (", steps[1], ") and broadleaf (", steps[2], ")"))
    } else {
      e_rule <- c(e_rule, steps)
    }
    parts <- parts[vapply(parts, function(p) length(p$rows) > 0, logical(1))]
    if (length(parts) > 0) {
      w_all <- unlist(lapply(parts, function(p) p$w / length(parts)), use.names = FALSE)
      r_all <- unlist(lapply(parts, function(p) p$rows), use.names = FALSE)
      agg <- tapply(w_all, r_all, sum)
      e_rows <- as.integer(names(agg))
      e_w <- as.numeric(agg)
    }
  }
  e_r <- if (length(e_rows) > 0) sum(e_w * t44$r[match(e_rows, t44$row)]) else NA_real_
  res[[i]] <- data.frame(
    combo_id = cb$combo_id, strict_r = s_r, strict_rows = paste(s_rows, collapse = "|"), strict_rule = s_rule,
    expanded_r = e_r, expanded_rows = paste(e_rows, collapse = "|"),
    expanded_weights = paste(format(round(e_w, 6), scientific = FALSE, trim = TRUE), collapse = "|"),
    expanded_rule = paste(e_rule, collapse = "; "), stringsAsFactors = FALSE
  )
  long[[i]] <- rbind(
    if (!is.na(s_r)) data.frame(combo_id = cb$combo_id, version = "strict", row = s_rows, weight = 1),
    if (length(e_rows) > 0) data.frame(combo_id = cb$combo_id, version = "expanded", row = e_rows, weight = e_w)
  )
}
lookup <- tibble::as_tibble(combos) %>%
  dplyr::mutate(
    gez_name = gez_map$gez_name[match(gez, gez_map$gez)],
    zone_ipcc = mapply(zone_of, gez, cont),
    continent = n8_cont_names[cont + 1],
    origin_name = n8_origins[origin],
    leaf_name = n8_leaves[leaf],
    agb_class = n8_agb_classes[agbc]
  ) %>%
  dplyr::left_join(dplyr::bind_rows(res), by = "combo_id") %>%
  dplyr::select(combo_id, gez, gez_name, zone_ipcc, cont, continent, origin, origin_name, leaf, leaf_name,
                agbc, agb_class, dplyr::starts_with("strict_"), dplyr::starts_with("expanded_"))
rows_long <- tibble::as_tibble(dplyr::bind_rows(long))

write_csv_project(t44, file.path(paths$tables, "n8_ipcc_table44.csv"))
write_csv_project(lookup, file.path(paths$tables, "n8_ipcc_lookup.csv"))
# Table S10 as published (a: the rows of Table 4.4; b: the strata), with
# headers for the reader (2026-12-01, writing chat): copies of the two
# tables above, which keep their column names for the carbon scripts of
# 06_applications and the checks
# the codes of the biomass class and of the uncertainty type as Table 4.4
# writes them (2026-12-01, writing chat)
agb_text <- c(le75 = "\u2264 75", "75to125" = "75 to 125", gt75 = "> 75", le125 = "\u2264 125",
              gt125 = "> 125", all = "all size classes")
unc_text <- c(default90 = "\u00b190% default", sd = "SD", range = "Range")
if (!all(t44$agb %in% names(agb_text)) || !all(lookup$agb_class %in% names(agb_text)) ||
    !all(t44$unc_type %in% names(unc_text))) {
  stop("biomass class or uncertainty type without a text for Table S10")
}
t44_pub <- t44 %>%
  dplyr::transmute(`Row` = row, `Ecological zone` = zone, `Continent` = continent, `Origin` = origin,
                   `Leaf type` = leaf, `Aboveground biomass class` = unname(agb_text[agb]), `Ratio` = r,
                   `Uncertainty` = unc, `Uncertainty type` = unname(unc_text[unc_type]),
                   `Lower bound` = unc_lo, `Upper bound` = unc_hi,
                   `Sources in Table 4.4` = refs, `Page` = page)
lookup_pub <- lookup %>%
  dplyr::transmute(`Stratum` = combo_id, `FAO zone code` = gez, `FAO ecological zone` = gez_name,
                   `IPCC zone` = zone_ipcc, `Continent code` = cont, `Continent` = continent,
                   `Origin code` = origin, `Origin` = origin_name, `Leaf code` = leaf, `Leaf type` = leaf_name,
                   `Biomass class code` = agbc, `Biomass class` = unname(agb_text[agb_class]), `Ratio, strict` = strict_r,
                   `Rows used, strict` = strict_rows, `Rule, strict` = strict_rule,
                   `Ratio, expanded` = expanded_r, `Rows used, expanded` = expanded_rows,
                   `Weights, expanded` = expanded_weights, `Rule, expanded` = expanded_rule)
write_csv_project(t44_pub, file.path(paths$tables, "table_s_ipcc_table44.csv"), na = "")
write_csv_project(lookup_pub, file.path(paths$tables, "table_s_ipcc_strata.csv"), na = "")
write_csv_project(rows_long, file.path(paths$tables, "n8_ipcc_lookup_rows.csv"))

# check ------------------------------------------------------------------------
# expected: 74 rows; 2,376 strata; weights summing to 1 in each stratum with a
# value; the expanded R equal to the weighted sum of the R of its rows; no
# tie; the examples equal to the values worked out by hand from Table 4.4

message("Table 4.4: ", nrow(t44), " rows (", length(unique(t44$row)), " distinct), R from ", min(t44$r), " to ", max(t44$r))
message("strata: ", nrow(lookup), "; with a value: strict ", sum(!is.na(lookup$strict_r)), ", expanded ",
        sum(!is.na(lookup$expanded_r)))
print(lookup %>% dplyr::count(strict_rule), n = Inf)
print(lookup %>% dplyr::mutate(step = sub("[;(].*", "", expanded_rule)) %>% dplyr::count(step), n = Inf)
ties <- lookup %>% dplyr::filter(strict_rule == "tie of rows")
message("ties in the strict version: ", nrow(ties))
if (nrow(ties) > 0) print(ties %>% dplyr::select(combo_id, zone_ipcc, continent, origin_name, leaf_name, agb_class, strict_rows))
wsum <- rows_long %>% dplyr::group_by(combo_id, version) %>% dplyr::summarise(w = sum(weight), .groups = "drop")
rsum <- rows_long %>% dplyr::filter(version == "expanded") %>%
  dplyr::mutate(r = t44$r[match(row, t44$row)]) %>%
  dplyr::group_by(combo_id) %>% dplyr::summarise(r_rows = sum(weight * r), .groups = "drop") %>%
  dplyr::left_join(lookup %>% dplyr::select(combo_id, expanded_r), by = "combo_id")
message("weights: largest distance of a sum from 1 ", signif(max(abs(wsum$w - 1)), 3),
        "; expanded R against its rows: largest difference ", signif(max(abs(rsum$r_rows - rsum$expanded_r)), 3))
message("rows never used: strict ", paste(setdiff(t44$row, rows_long$row[rows_long$version == "strict"]), collapse = ", "),
        "; expanded ", paste(setdiff(t44$row, rows_long$row[rows_long$version == "expanded"]), collapse = ", "))
ex <- tibble::tribble(
  ~place,                                ~gez, ~cont, ~origin, ~leaf, ~agbc, ~strict_exp, ~expanded_exp,
  "Amazon, closed forest",               11L,  4L,    1L,      2L,    3L,    0.221,       0.221,
  "Congo basin, closed forest",          11L,  1L,    1L,      2L,    3L,    0.532,       0.532,
  "Borneo, closed forest",               11L,  2L,    1L,      2L,    3L,    0.212,       0.212,
  "Central Finland, JRC planted",        41L,  3L,    2L,      1L,    1L,    0.390,       0.390,
  "Central Siberia, larch",              41L,  2L,    1L,      1L,    2L,    0.240,       0.240,
  "Scotland, Sitka > 125 t/ha",          31L,  3L,    2L,      1L,    3L,    0.206,       0.206,
  "Scotland, Sitka 75-125 t/ha",         31L,  3L,    2L,      1L,    2L,    0.359,       0.359,
  "Germany, natural conifer > 125",      32L,  3L,    1L,      1L,    3L,    NA,          0.262,
  "Spain, natural broadleaf <= 75",      22L,  3L,    1L,      2L,    1L,    NA,          (0.336 + 0.440) / 2,
  "SE Australia, broadleaf 75-125",      31L,  5L,    1L,      2L,    2L,    0.213,       0.213,
  "US continental, mixed 75-125",        32L,  4L,    1L,      3L,    2L,    NA,          (0.243 + 0.481) / 2,
  "Greenland, polar",                    50L,  4L,    1L,      1L,    1L,    NA,          0.390,
  "Mongolia, temperate steppe",          33L,  2L,    1L,      1L,    1L,    NA,          1.338,
  "Africa rainforest, plantation",       11L,  1L,    2L,      2L,    1L,    NA,          (0.170 + 0.325) / 2,
  "Poland, planted conifer 75-125",      32L,  3L,    2L,      1L,    2L,    0.340,       0.340
)
ex$combo_id <- n8_combo_id(ex$gez, ex$cont, ex$origin, ex$leaf, ex$agbc)
ex <- ex %>%
  dplyr::left_join(lookup %>% dplyr::select(combo_id, strict_r, strict_rows, expanded_r, expanded_rows, expanded_rule),
                   by = "combo_id") %>%
  dplyr::mutate(ok = (is.na(strict_exp) & is.na(strict_r) | abs(strict_r - strict_exp) < 1e-9) &
                  abs(expanded_r - expanded_exp) < 1e-9)
print(ex %>% dplyr::select(place, strict_exp, strict_r, strict_rows, expanded_exp, expanded_r, expanded_rows, ok,
                           expanded_rule), n = Inf, width = Inf)
message("examples equal to the values by hand: ", sum(ex$ok, na.rm = TRUE), " of ", nrow(ex))
