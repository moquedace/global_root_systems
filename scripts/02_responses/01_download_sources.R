rm(list = ls()); gc()

# open field sources of the three mapped properties
#
# Downloads the open files behind the compilation of maximum rooting depth,
# D95 and the root:shoot ratio, one folder per source in paths$roots_raw,
# and lists the files that must be saved by hand (Dryad and the
# Environmental Data Initiative ask for a login). Each file goes first to
# <file>.part and is renamed only after the checks: the size published by
# the repository, not an HTML page (a refused download often comes back as
# an HTML page with status 200) and the checksum when the repository
# publishes one. A file already present with the right size is kept, so the
# script can be run again. A source that fails does not stop the others;
# the table at the end says what happened to each file.
# - FRED 4.0 (Nikitin et al. 2026; ESS-DIVE doi:10.15485/2587359, CC BY
#   4.0): the whole database, its data dictionary, file-level metadata and
#   user guide
# - ForC v4.0 (GitHub tag v4.0 of forc-db/ForC, Zenodo
#   doi:10.5281/zenodo.13647060, CC BY 4.0): measurements, sites, plots,
#   variables, methodology and citations
# - Mailloux et al. 2025 (Dryad doi:10.5061/dryad.mgqnk99bg): by hand; the
#   sheets and columns of the file are printed
# - independent sources of rooting depth and D95 (read by
#   02_new_sources.R): NEON megapit DP1.10066.001 (RELEASE-2026, through
#   neonUtilities), the Root Systems of Individual Plants (RSIP 2022,
#   Harvard Forest hf426), Arctic Data Center and ESS-DIVE packages
#   (DataONE: the current version of each package is resolved at run time),
#   PANGAEA, the Environmental Information Data Centre and Zenodo
# - root:shoot ratio (read by 04_root_shoot_ratio.R): Schepaschenko et al.
#   2017 (PANGAEA 871492) and CForBioData (Luo et al. 2014, figshare
#   3559881); ForC above; the tundra records of Iversen et al. 2015 come
#   with the rooting-depth sources
# - overlap flags of the global representations (read by
#   scripts/05_representations): the table of Ma et al. 2021 (GitHub,
#   pinned commit) and Ding et al. 2025 (Zenodo 15170971, one zip of
#   9.56 GB; only its tables are extracted, not the global GeoTIFFs)
#
# NEON asks for an API token: set the environment variable NEON_TOKEN
# (for example in .Renviron); without it the request is made anonymously,
# which NEON may refuse or throttle.
#
# usage: source() it; run again after saving the manual files
# cost: about 10 GB of downloads (the Ding et al. zip is 9.56 GB); minutes
#   to hours, depending on the connection
#
# inputs: none (internet access); files saved by hand into
#   paths$roots_raw/<source>/ (list "manual" below)
# outputs: paths$roots_raw/<source>/ (fred4, forc_v4, neon_dp1_10066,
#   rsip_2022, hewitt_2022_cherskiy, ali_2015_korea, eight_mile_lake_2015,
#   kougarok_ngee, iversen_tundra_roots, cordeiro_2024_panama,
#   giacom_2026_cerrado, le_stradic_2025_cerrado, schepaschenko_2017_eurasia,
#   luo_2014_cforbiodata, ma_2021_root_shoot, ding_2025_root_shoot and its
#   extracted/ folder); console: status of every file
# other inputs of the next scripts, not downloaded here:
#   paths$raw/root_npp_by_depth_wang/Root Data.csv (Schenk and Jackson
#   profiles that come with the deposit of Xiao et al. 2023,
#   doi:10.6084/m9.figshare.12840050; see scripts/01_covariates);
#   paths$raw/wwf_terrestrial_ecoregions/wwf_terr_ecos.shp (Olson et al.
#   2001, by hand); paths$outputs/search/rooting_depth_refs_in_base.txt and
#   d95_refs_in_base.txt (references already in the compilation, by hand)
# supports: Methods "Field measurements" and "Global representations"
#   (overlap flag); Supplementary Note 5; Supplementary Tables 2 and 3

library(dplyr)
library(readr)
library(readxl)
library(tibble)
library(jsonlite)
library(digest)
library(neonUtilities)

source(file.path(getOption("root_systems.root", "."), "scripts/00_config.R"))

# settings ---------------------------------------------------------------------

# the 9.56 GB zip needs a long transfer
options(timeout = max(36000, getOption("timeout")), scipen = 999)

mn_essdive <- "https://data.ess-dive.lbl.gov/catalog/d1/mn/v2/"
mn_adc <- "https://arcticdata.io/metacat/d1/mn/v2/"
neon_release <- "RELEASE-2026"
fred_url <- "https://data.ess-dive.lbl.gov/catalog/d1/mn/v2/object/"
forc_url <- "https://raw.githubusercontent.com/forc-db/ForC/v4.0/data/"
ma_commit <- "c10b97815ae2ce06cce8c30c7afcaf0f2a6a047b"

# method: direct (id = URL, file = name to save, bytes and checksum when
# known), essdive / adc (DataONE, id = DOI of the package), zenodo (id =
# record), figshare (id = article, pattern = files to take), neon (id =
# data product)
spec <- tibble::tribble(
  ~source, ~used_for, ~method, ~id, ~file, ~bytes, ~sum, ~algo, ~pattern,
  # FRED 4.0: objects of the ESS-DIVE package; bytes from its metadata
  "fred4", "rooting depth; D95; ratio", "direct",
  paste0(fred_url, "ess-dive-beaa4e88172ef18-20260601T181444044"),
  "FRED4_Entire_Database_2026.csv", 133278151, NA, NA, NA,
  "fred4", "data dictionary", "direct", paste0(fred_url, "ess-dive-0240d40e5e95f2b-20260527T194518867"),
  "FRED4_dd.csv", 91068, NA, NA, NA,
  "fred4", "file-level metadata", "direct", paste0(fred_url, "ess-dive-89d2dd2a02a9237-20260521T210548053"),
  "FRED4_flmd.csv", 413, NA, NA, NA,
  "fred4", "user guide", "direct", paste0(fred_url, "ess-dive-d2cab5cf40224c0-20260601T165513514"),
  "FRED_4_User_Guidance_Doc_2026_ESS_DIVE.pdf", 3282071, NA, NA, NA,
  # ForC v4.0 (data unchanged on master since the tag)
  "forc_v4", "ratio", "direct", paste0(forc_url, "ForC_measurements.csv"), "ForC_measurements.csv",
  18182100, NA, NA, NA,
  "forc_v4", "ratio", "direct", paste0(forc_url, "ForC_sites.csv"), "ForC_sites.csv", 1749666, NA, NA, NA,
  "forc_v4", "ratio", "direct", paste0(forc_url, "ForC_plots.csv"), "ForC_plots.csv", 2494571, NA, NA, NA,
  "forc_v4", "ratio", "direct", paste0(forc_url, "ForC_variables.csv"), "ForC_variables.csv", 45044, NA, NA, NA,
  "forc_v4", "ratio", "direct", paste0(forc_url, "ForC_methodology.csv"), "ForC_methodology.csv",
  38043, NA, NA, NA,
  "forc_v4", "ratio", "direct", paste0(forc_url, "ForC_citations.csv"), "ForC_citations.csv",
  2851032, NA, NA, NA,
  # independent sources of rooting depth and D95
  "neon_dp1_10066", "D95", "neon", "DP1.10066.001", NA, NA, NA, NA, NA,
  "rsip_2022", "rooting depth", "direct", "https://harvardforest.fas.harvard.edu/data/p42/hf426/hf426-01-rsip.csv",
  "hf426-01-rsip.csv", NA, NA, NA, NA,
  "rsip_2022", "references", "direct",
  "https://harvardforest.fas.harvard.edu/data/p42/hf426/hf426-03-rsip-references.pdf",
  "hf426-03-rsip-references.pdf", NA, NA, NA, NA,
  "hewitt_2022_cherskiy", "rooting depth", "adc", "doi:10.18739/A2000018G", NA, NA, NA, NA, NA,
  "ali_2015_korea", "rooting depth", "direct", "https://doi.pangaea.de/10.1594/PANGAEA.848654?format=textfile",
  "pangaea_848654.tab", NA, NA, NA, NA,
  "eight_mile_lake_2015", "D95", "adc", "doi:10.18739/A2K06X08R", NA, NA, NA, NA, NA,
  "kougarok_ngee", "D95", "essdive", "doi:10.5440/1735941", NA, NA, NA, NA, NA,
  "iversen_tundra_roots", "rooting depth; ratio", "essdive", "doi:10.5440/1114222", NA, NA, NA, NA, NA,
  "cordeiro_2024_panama", "D95", "essdive", "doi:10.15485/2446720", NA, NA, NA, NA, NA,
  "giacom_2026_cerrado", "D95", "direct",
  "https://data-package.ceh.ac.uk/data/fe698eec-2868-43bf-8029-faa823a6f7d9.zip",
  "eidc_fe698eec.zip", NA, NA, NA, NA,
  "le_stradic_2025_cerrado", "D95", "zenodo", "14947049", NA, NA, NA, NA, NA,
  # root:shoot ratio
  "schepaschenko_2017_eurasia", "ratio", "direct",
  "https://store.pangaea.de/Publications/SchepaschenkoD-etal_2017/Biomass_plot_DB.xlsx",
  "Biomass_plot_DB.xlsx", 1898615, NA, NA, NA,
  "schepaschenko_2017_eurasia", "ratio (tree database)", "direct",
  "https://store.pangaea.de/Publications/SchepaschenkoD-etal_2017/Biomass_tree_DB.xlsx",
  "Biomass_tree_DB.xlsx", 1321845, NA, NA, NA,
  "luo_2014_cforbiodata", "ratio", "figshare", "3559881", NA, NA, NA, NA, "[.](txt|htm)$",
  # overlap flags of the representations (Ma et al. 2021 has no licence
  # file; the commit is pinned)
  "ma_2021_root_shoot", "overlap flag", "direct",
  paste0("https://raw.githubusercontent.com/haozhima95/Global_mapping_root_shoot_ratio/", ma_commit,
         "/RSR_data/Compiled_root_shoot_ratio_table_of_forest_shrubland_and_grassland.csv"),
  "Compiled_root_shoot_ratio_table_of_forest_shrubland_and_grassland.csv", 729084, NA, NA, NA,
  # last: one zip of 9.56 GB (the small files do not wait for it)
  "ding_2025_root_shoot", "overlap flag", "zenodo", "15170971", NA, NA, NA, NA, NA
)
# zips whose members are extracted to <source>/extracted/ (members skipped:
# the global GeoTIFFs and the site forcing of the model of Ding et al.)
unzip_spec <- tibble::tribble(
  ~source, ~file, ~skip,
  "ding_2025_root_shoot", "data_code.zip", "Other_predict/|Calculation_GPP/|Calculation_RZwc/|[.]tif+$"
)
# saved by hand from the page into paths$roots_raw/<source>/, with the file
# names that the next scripts read
manual <- tibble::tribble(
  ~source, ~used_for, ~page, ~files, ~why,
  "mailloux_2025", "rooting depth", "https://datadryad.org/dataset/doi:10.5061/dryad.mgqnk99bg",
  "S1-RootingDepthDataset.xls, README.md", "Dryad asks for a login",
  "werner_2026_abisko", "D95", "https://datadryad.org/dataset/doi:10.5061/dryad.mw6m906cr",
  "doi_10_5061_dryad_mw6m906cr__v20260910.zip", "Dryad asks for a login",
  "smith_martin_2020_costa_rica", "rooting depth", "https://datadryad.org/dataset/doi:10.5061/dryad.6djh9w0x4",
  "doi_10_5061_dryad_6djh9w0x4__v20191120.zip", "Dryad asks for a login",
  "brunei_peat_swamp", "D95 (no published coordinate: no unit enters)",
  "https://datadryad.org/dataset/doi:10.5061/dryad.qnk98sg0j",
  "doi_10_5061_dryad_qnk98sg0j__v20260925.zip", "Dryad asks for a login",
  "anaktuvuk_fire_roots", "D95", "https://doi.org/10.6073/pasta/7a21a62a4144c3c1d9a3750926bfc6a7",
  "2011ARF_RootBiomassCN_ByDepth.xlsx", "EDI asks for a login"
)

ensure_dir(paths$roots_raw)
t1 <- Sys.time()

# helpers ----------------------------------------------------------------------

status_rows <- list()
add_status <- function(source, file, status, note = "") {
  f <- file.path(paths$roots_raw, source, file)
  ok <- !is.na(file) && file.exists(f)
  status_rows[[length(status_rows) + 1]] <<- tibble::tibble(
    source = source, file = file, bytes = if (ok) file.size(f) else NA_real_, status = status, note = note)
  invisible(status)
}
# only the printable ASCII bytes of the start of the file: a zip or a PDF
# has bytes that are not valid text
looks_html <- function(f) {
  x <- readBin(f, "raw", n = 600)
  grepl("<!doctype html|<html", tolower(rawToChar(x[x >= as.raw(32) & x <= as.raw(126)])))
}
check_sum <- function(f, sum, algo) {
  if (is.null(sum) || is.na(sum) || sum == "") return(TRUE)
  a <- c(MD5 = "md5", `SHA-1` = "sha1", `SHA-256` = "sha256", md5 = "md5", sha1 = "sha1",
         sha256 = "sha256")[algo]
  if (is.na(a)) return(TRUE)
  identical(tolower(digest::digest(file = f, algo = unname(a))), tolower(sum))
}
# one file: kept when present with the right size; else .part, checks, rename
get_file <- function(source, file, url, bytes = NA, sum = NA, algo = NA) {
  d <- ensure_dir(file.path(paths$roots_raw, source))
  f <- file.path(d, file)
  if (file.exists(f) && (is.na(bytes) || file.size(f) == bytes)) return(add_status(source, file, "present"))
  tmp <- paste0(f, ".part")
  message(format(Sys.time(), "%H:%M:%S"), " ", source, "/", file,
          if (!is.na(bytes)) paste0(" (", format(round(bytes / 1e6, 1), nsmall = 1), " MB)") else "")
  res <- tryCatch({
    utils::download.file(url, tmp, mode = "wb", quiet = TRUE)
    if (!is.na(bytes) && file.size(tmp) != bytes) stop(file.size(tmp), " bytes, expected ", bytes)
    if (looks_html(tmp) && !grepl("[.]html?$", file)) stop("an HTML page came back instead of the file")
    if (!check_sum(tmp, sum, algo)) stop("checksum differs from the repository")
    if (file.exists(f)) file.remove(f)
    file.rename(tmp, f)
    "downloaded"
  }, error = function(e) {
    if (file.exists(tmp)) file.remove(tmp)
    paste("failed:", conditionMessage(e))
  })
  message("  ", res)
  add_status(source, file, if (startsWith(res, "failed")) "failed" else res, if (startsWith(res, "failed")) res else "")
}
# DataONE member node: current version of the package (not obsoleted,
# latest upload), then its data files with size and checksum
d1_files <- function(mn, doi) {
  q <- utils::URLencode(paste0('seriesId:"', doi, '" OR id:"', doi, '"'), reserved = TRUE)
  m <- jsonlite::fromJSON(paste0(mn, "query/solr/?q=", q,
                                 "&fl=id,formatType,dateUploaded,obsoletedBy,documents&rows=100&wt=json"),
                          simplifyVector = FALSE)$response$docs
  m <- Filter(function(x) identical(x$formatType, "METADATA"), m)
  if (length(m) == 0) stop("no metadata found for ", doi)
  # the current version when there is one; else the version the DOI names
  # (in the Arctic Data Center the DOI is the id of one version)
  cur <- Filter(function(x) is.null(x$obsoletedBy), m)
  if (length(cur) > 0) m <- cur
  m <- m[[order(vapply(m, function(x) x$dateUploaded, ""), decreasing = TRUE)[1]]]
  pids <- setdiff(unlist(m$documents), m$id)
  out <- lapply(pids, function(p) {
    q <- utils::URLencode(paste0('id:"', p, '"'), reserved = TRUE)
    x <- jsonlite::fromJSON(paste0(mn, "query/solr/?q=", q,
                                   "&fl=id,fileName,size,checksum,checksumAlgorithm,formatType&wt=json"),
                            simplifyVector = FALSE)$response$docs
    if (length(x) == 0 || !identical(x[[1]]$formatType, "DATA")) return(NULL)
    x <- x[[1]]
    tibble::tibble(pid = p, file = if (is.null(x$fileName)) gsub("[^A-Za-z0-9._-]", "_", p) else x$fileName,
                   bytes = as.numeric(x$size), sum = x$checksum, algo = x$checksumAlgorithm)
  })
  dplyr::bind_rows(out)
}

# repository and direct files --------------------------------------------------

for (i in seq_len(nrow(spec))) {
  s <- spec[i, ]
  if (s$method == "neon") next
  tryCatch({
    if (s$method == "direct") {
      get_file(s$source, s$file, s$id, s$bytes, s$sum, s$algo)
    } else if (s$method %in% c("essdive", "adc")) {
      mn <- if (s$method == "essdive") mn_essdive else mn_adc
      fl <- d1_files(mn, s$id)
      message(s$source, ": ", nrow(fl), " data files in the current version")
      for (j in seq_len(nrow(fl))) {
        get_file(s$source, fl$file[j], paste0(mn, "object/", utils::URLencode(fl$pid[j], reserved = TRUE)),
                 fl$bytes[j], fl$sum[j], fl$algo[j])
      }
    } else if (s$method == "zenodo") {
      r <- jsonlite::fromJSON(paste0("https://zenodo.org/api/records/", s$id), simplifyVector = FALSE)
      # the record must be the last version; a newer one is reported, not
      # followed
      if (isFALSE(r$versions$is_latest)) message(s$source, ": Zenodo record ", s$id, " is not the last version")
      for (z in r$files) {
        cs <- strsplit(z$checksum, ":")[[1]]
        get_file(s$source, z$key, z$links$self, as.numeric(z$size), cs[2], cs[1])
      }
    } else if (s$method == "figshare") {
      r <- jsonlite::fromJSON(paste0("https://api.figshare.com/v2/articles/", s$id), simplifyVector = FALSE)
      message(s$source, ": figshare ", s$id, " version ", r$version, " (", length(r$files), " files)")
      for (z in r$files) {
        if (!is.na(s$pattern) && !grepl(s$pattern, z$name)) next
        get_file(s$source, z$name, z$download_url, as.numeric(z$size),
                 if (!is.null(z$computed_md5) && nzchar(z$computed_md5)) z$computed_md5 else NA, "md5")
      }
    }
  }, error = function(e) {
    message(s$source, ": failed (", conditionMessage(e), ")")
    add_status(s$source, NA_character_, "failed", conditionMessage(e))
  })
}

# NEON megapit -----------------------------------------------------------------

# the raw product has the live and dead root mass of each depth increment
# of each pit (FRED 4.0 holds part of these pits, but not as a D95)
neon_token <- Sys.getenv("NEON_TOKEN")
for (s in spec$id[spec$method == "neon"]) {
  src <- spec$source[spec$id == s]
  dir_neon <- ensure_dir(file.path(paths$roots_raw, src))
  if (length(list.files(dir_neon, pattern = "[.]csv$")) > 0) {
    add_status(src, NA_character_, "present", "tables already saved")
    next
  }
  tryCatch({
    message(format(Sys.time(), "%H:%M:%S"), " NEON ", s, " ", neon_release)
    nb <- neonUtilities::loadByProduct(dpID = s, site = "all", package = "basic", release = neon_release,
                                       check.size = FALSE, token = if (neon_token == "") NA else neon_token)
    for (nm in names(nb)) {
      if (is.data.frame(nb[[nm]])) {
        readr::write_excel_csv2(nb[[nm]], file.path(dir_neon, paste0(nm, ".csv")))
        add_status(src, paste0(nm, ".csv"), "downloaded")
      }
    }
  }, error = function(e) {
    message("NEON: failed (", conditionMessage(e), ")")
    add_status(src, NA_character_, "failed", conditionMessage(e))
  })
}

# zips: list and extract -------------------------------------------------------

# utils::unzip first; the tar of the system (bsdtar reads zip64) when it
# fails on the 9.56 GB archive
zip_members <- function(zf) {
  m <- tryCatch(utils::unzip(zf, list = TRUE)$Name, error = function(e) NULL)
  if (is.null(m)) m <- system2("tar", c("-tf", shQuote(zf)), stdout = TRUE)
  m[!grepl("/$", m)]
}
for (i in seq_len(nrow(unzip_spec))) {
  u <- unzip_spec[i, ]
  zf <- file.path(paths$roots_raw, u$source, u$file)
  if (!file.exists(zf)) {
    message("zip not present: ", u$source, "/", u$file)
    next
  }
  ex <- ensure_dir(file.path(paths$roots_raw, u$source, "extracted"))
  m <- zip_members(zf)
  take <- m[!grepl(u$skip, m)]
  message(u$source, "/", u$file, ": ", length(m), " members, extracting ", length(take))
  todo <- take[!file.exists(file.path(ex, take))]
  if (length(todo) > 0) {
    ok <- tryCatch({
      utils::unzip(zf, files = todo, exdir = ex)
      TRUE
    }, error = function(e) FALSE, warning = function(w) FALSE)
    if (!ok || !all(file.exists(file.path(ex, todo)))) {
      rc <- system2("tar", c("-xf", shQuote(zf), "-C", shQuote(ex), shQuote(todo)))
      if (rc != 0) message("tar exit ", rc, " for ", u$file)
    }
  }
  got <- file.exists(file.path(ex, take))
  for (k in seq_along(take)) {
    add_status(u$source, file.path("extracted", take[k]), if (got[k]) "extracted" else "failed")
  }
}

# manual sources ---------------------------------------------------------------

for (i in seq_len(nrow(manual))) {
  d <- file.path(paths$roots_raw, manual$source[i])
  got <- if (dir.exists(d)) list.files(d) else character(0)
  if (length(got) == 0) {
    message("MANUAL (", manual$why[i], "): save ", manual$files[i], " of ", manual$page[i], " into ", d)
    add_status(manual$source[i], NA_character_, "manual", manual$page[i])
  } else {
    for (g in got) add_status(manual$source[i], g, "present (manual)")
  }
}

# check ------------------------------------------------------------------------
# expected: every file "downloaded" or "present" (or "extracted"), and the
# manual sources "present (manual)"; a "failed" row says why

status_tbl <- dplyr::bind_rows(status_rows)
print(as.data.frame(status_tbl %>% dplyr::count(status)))
print(as.data.frame(status_tbl %>%
                      dplyr::filter(status != "extracted") %>%
                      dplyr::select(source, file, bytes, status, note)), right = FALSE)
if (any(status_tbl$status %in% c("failed", "manual"))) {
  warning("files failed or still to be saved by hand: ",
          paste(unique(status_tbl$source[status_tbl$status %in% c("failed", "manual")]), collapse = ", "))
}

# the Mailloux et al. file: sheets and columns (the next scripts read the
# first sheet of S1-RootingDepthDataset.xls)
dir_mailloux <- file.path(paths$roots_raw, "mailloux_2025")
for (f in list.files(dir_mailloux, pattern = "[.]xlsx?$", full.names = TRUE)) {
  message("Mailloux et al. 2025: ", basename(f), ", ", file.size(f), " bytes")
  for (s in readxl::excel_sheets(f)) {
    x <- readxl::read_excel(f, sheet = s, n_max = 5)
    message("  sheet ", s, ": ", paste(names(x), collapse = " | "))
  }
}

message("raw sources: ", paths$roots_raw)
message("elapsed: ", format(Sys.time() - t1))
