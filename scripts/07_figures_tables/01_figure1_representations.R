rm(list = ls()); gc()

# Figure 1: the global representations of roots against the measured roots,
# on the same test points, beside the biome table and this study.
#
# One block per comparison, each on its own set of test points of the 100
# spatial hold-out runs, so that every estimate of a block is scored on the
# same points:
# - maximum rooting depth: Han et al. 2025, Lusk et al. 2026 and Stocker et
#   al. 2023 (water storage of the rooting zone converted to a depth, another
#   quantity, marked *), on the common set of the benchmark (points with the
#   three products); Fan et al. 2017 (depth above 95 % of the modelled root
#   water uptake, also marked *) in a block of its own, on the locations with
#   a Fan value (95.1 % of the common locations, below the 99 % rule of the
#   common set)
# - D95: ISLSCP II (Schenk and Jackson 2009), common set
# - root:shoot ratio: Huang et al. 2021 and Spawn et al. 2020, common set; Ma
#   et al. 2021 (public first-round maps, marked **) in two blocks of its
#   own, all its points (90 % of them in its training data) and those outside
#   its training data
# - root:shoot ratio of the forests: IPCC Tier 1, strict and expanded
#   versions, each on its own points
# - in every block the biome table (median and mean of the training
#   observations of the run) and this study (the map model of the run)
# Metrics: weighted NSE (declustering weights; 0 = the mean of the test
# points) and the bias factor (exp of the mean log error; 1 = no bias),
# median and P5-P95 of the 100 runs. Not Spearman: it ignores the level, and
# the failure of the products is mostly of level and bias. Products as grey
# squares, the biome table as open blue-grey circles, this study in the
# colour of its property; NSE below 0 shaded in a; the axis of a cut at
# -2.3, an arrow where a P5 runs beyond it (only Spawn et al. 2020).
#
# usage: source() it after 05_representations/02_benchmark.R,
#   03_modeling/04_simple_alternatives.R and
#   06_applications/05_carbon_at_sites.R
# cost: seconds
#
# inputs (paths$tables): benchmark_by_run.csv and ma2021_by_run.csv
#   (05_representations/02_benchmark.R; without the second the figure is
#   drawn without the Ma blocks), biome_baseline_by_run.csv
#   (03_modeling/04_simple_alternatives.R), ipcc_points_by_run.csv
#   (06_applications/05_carbon_at_sites.R)
# outputs: paths$figures/fig1_representations.png and .pdf;
#   paths$tables/fig1_representations.csv (the plotted values: median and
#   P5-P95 of the weighted NSE and of the bias factor per block and estimate)
# supports: Fig. 1; Results "Global representations tested against field
#   measurements" (eight of the nine representations no better than the mean
#   of the test points; the bias of each); Methods "Global representations"

library(dplyr)
library(tidyr)
library(readr)
library(tibble)
library(ggplot2)
library(patchwork)
library(ragg)

source(file.path(getOption("root_systems.root", "."), "scripts/00_config.R"))
source(file.path(project_root, "scripts/functions/figure_common.R"))
source(file.path(project_root, "scripts/functions/roots_figure.R"))

options(scipen = 999)

# settings -------------------------------------------------------------------

fig1_height_mm <- 162
f_bench <- file.path(paths$tables, "benchmark_by_run.csv")
f_biome <- file.path(paths$tables, "biome_baseline_by_run.csv")
f_ipcc <- file.path(paths$tables, "ipcc_points_by_run.csv")
f_ma <- file.path(paths$tables, "ma2021_by_run.csv")
est_label <- c(han = "Han et al. 2025", lusk = "Lusk et al. 2026", stocker = "Stocker et al. 2023*",
               fan = "Fan et al. 2017*", islscp = "Schenk & Jackson 2009 (ISLSCP II)", huang = "Huang et al. 2021",
               spawn = "Spawn et al. 2020", ma2021 = "Ma et al. 2021**",
               ipcc = "IPCC Tier 1", biome_median = "Biome table / median",
               biome_mean = "Biome table / mean", ours = "This study / map")
kind_of <- function(e) ifelse(e %in% c("biome_median", "biome_mean"), "table", ifelse(e == "ours", "ours", "product"))
# products in grey, the biome table in the blue-grey of the comparisons
col_product <- "#758185"
col_table <- col_secondary_r
# shading of the NSE below 0 in a (worse than the mean of the test points)
col_shade <- "#F1F2EE"
# the axis of a cut at -2.3: the P5 of Spawn (-2.9) squeezed the rest; at
# -2.3 the median (-1.60) and the P5 (-2.16) of Fan show and only the P5 of
# Spawn is cut (arrow, said in the note)
nse_floor <- -2.3

stop_if_missing(c(f_bench, f_biome, f_ipcc))

# per-run values of every block ----------------------------------------------

resp_block <- c(RDmax = "Maximum rooting depth", D95 = "D95", "R:S" = "Root:shoot ratio")
resp_target <- c(RDmax = "rooting_depth", D95 = "d95_extrapolated", "R:S" = "root_shoot_ratio")
bench <- read_csv_pt(f_bench) %>%
  dplyr::filter(set == "common") %>%
  dplyr::transmute(block = resp_block[response], target_var = resp_target[response], run, estimate, n, nse_w,
                   bias_factor)
tabs <- read_csv_pt(f_biome) %>%
  dplyr::filter(set == "common", estimate %in% c("biome_median", "biome_mean", "ours")) %>%
  dplyr::transmute(block = resp_block[response], target_var = resp_target[response], run, estimate, n, nse_w,
                   bias_factor)
# this study is in both tables, scored on the same common sets
chk <- bench %>%
  dplyr::filter(estimate == "ours") %>%
  dplyr::inner_join(tabs %>% dplyr::filter(estimate == "ours"), by = c("block", "run"), suffix = c("_bench", "_biome"))
message("this study, benchmark against biome table on the common sets: max |diff| of the weighted NSE ",
        signif(max(abs(chk$nse_w_bench - chk$nse_w_biome), na.rm = TRUE), 3), ", of n ",
        max(abs(chk$n_bench - chk$n_biome)))
ipcc <- read_csv_pt(f_ipcc) %>%
  dplyr::filter(subset == "all forest") %>%
  dplyr::transmute(block = paste0("Root:shoot ratio, forests (IPCC ", version, ")"), target_var = "root_shoot_ratio",
                   run, estimate, n, nse_w, bias_factor)
runs <- dplyr::bind_rows(bench, tabs %>% dplyr::filter(estimate != "ours"), ipcc)
# Fan et al. 2017: a block of its own, on the locations with a Fan value
# (set pairwise_fan): Fan and this study from the benchmark, the tables on
# the same points
own_block <- c(pairwise_fan = "Maximum rooting depth, Fan 2017 points")
runs <- dplyr::bind_rows(
  runs,
  read_csv_pt(f_bench) %>%
    dplyr::filter(set %in% names(own_block)) %>%
    dplyr::transmute(block = unname(own_block[set]), target_var = resp_target[response], run, estimate, n, nse_w,
                     bias_factor),
  read_csv_pt(f_biome) %>%
    dplyr::filter(set %in% names(own_block), estimate %in% c("biome_median", "biome_mean")) %>%
    dplyr::transmute(block = unname(own_block[set]), target_var = resp_target[response], run, estimate, n, nse_w,
                     bias_factor)
)
if (!any(runs$block == own_block[["pairwise_fan"]])) {
  stop("no Fan block: run 05_representations/02_benchmark.R and 03_modeling/04_simple_alternatives.R first")
}
# Ma et al. 2021: its own blocks, on the test points with a Ma value (fewer
# than Huang and Spawn, so it does not enter their common set), with this
# study and the tables on the same points: all the Ma points and those
# outside its training data (the fair comparison)
if (file.exists(f_ma)) {
  ma_block <- c(pairwise_ma2021 = "Root:shoot ratio, Ma 2021 points",
                pairwise_ma2021_outside_training = "Root:shoot ratio, Ma 2021 points outside its training data")
  runs <- dplyr::bind_rows(runs, read_csv_pt(f_ma) %>%
                             dplyr::filter(set %in% names(ma_block)) %>%
                             dplyr::transmute(block = unname(ma_block[set]), target_var = "root_shoot_ratio", run,
                                              estimate, n, nse_w, bias_factor))
} else {
  message("no ma2021_by_run.csv: figure without the Ma blocks")
}

# summary over the runs ------------------------------------------------------

q <- function(x, p) stats::quantile(x, p, na.rm = TRUE, names = FALSE)
blocks <- c(resp_block[1], own_block[["pairwise_fan"]], resp_block[-1], "Root:shoot ratio, Ma 2021 points",
            "Root:shoot ratio, Ma 2021 points outside its training data", "Root:shoot ratio, forests (IPCC strict)",
            "Root:shoot ratio, forests (IPCC expanded)")
est_order <- c("han", "lusk", "stocker", "fan", "islscp", "huang", "spawn", "ma2021", "ipcc", "biome_median",
               "biome_mean", "ours")
fd <- runs %>%
  dplyr::group_by(block, target_var, estimate) %>%
  dplyr::summarise(runs = dplyr::n(), n_median = stats::median(n),
                   nse_w_median = stats::median(nse_w, na.rm = TRUE), nse_w_p05 = q(nse_w, 0.05),
                   nse_w_p95 = q(nse_w, 0.95),
                   bias_median = stats::median(bias_factor, na.rm = TRUE), bias_p05 = q(bias_factor, 0.05),
                   bias_p95 = q(bias_factor, 0.95), .groups = "drop") %>%
  dplyr::filter(block %in% blocks) %>%
  dplyr::mutate(label = ifelse(estimate %in% names(est_label), est_label[estimate], estimate),
                kind = kind_of(estimate)) %>%
  dplyr::arrange(match(block, blocks), match(estimate, est_order))
n_block <- fd %>%
  dplyr::group_by(block) %>%
  dplyr::summarise(n = round(stats::median(n_median)), .groups = "drop")
# short labels of the blocks in two lines (the long strips squeezed panel b)
block_short <- c("Maximum rooting depth" = "Maximum rooting depth",
                 "Maximum rooting depth, Fan 2017 points" = "Maximum rooting depth /\nFan 2017 points", "D95" = "D95",
                 "Root:shoot ratio" = "Root:shoot ratio",
                 "Root:shoot ratio, Ma 2021 points" = "Ma 2021 /\nall matched sites",
                 "Root:shoot ratio, Ma 2021 points outside its training data" = "Ma 2021 /\noutside its training data",
                 "Root:shoot ratio, forests (IPCC strict)" = "Forest /\nIPCC strict",
                 "Root:shoot ratio, forests (IPCC expanded)" = "Forest /\nIPCC expanded")
fd <- fd %>%
  dplyr::left_join(n_block, by = "block") %>%
  dplyr::mutate(block_lab = paste0(block_short[block], "\n(median n = ", n, ")"),
                block_lab = factor(block_lab, levels = unique(block_lab[order(match(block, blocks))])),
                row_id = factor(paste(block, estimate), levels = rev(unique(paste(block, estimate)))),
                colour = ifelse(kind == "ours", unname(resp_colors[target_var]), ifelse(kind == "table", col_table,
                                                                                          col_product)))
fd_out <- fd %>%
  dplyr::select(block, estimate, label, runs, n_median, nse_w_median, nse_w_p05, nse_w_p95, bias_median, bias_p05,
                bias_p95) %>%
  dplyr::mutate(dplyr::across(tidyselect::where(is.double), ~ round(.x, 4)))
write_table(fd_out, "fig1_representations.csv", na = "")

# figure 1 -------------------------------------------------------------------

lab_y <- stats::setNames(fd$label, as.character(fd$row_id))
shape_of <- c(product = 15, table = 21, ours = 16)
base_plot <- function(xvar, lo, hi, ref, xlab, tag, shade_below = NULL) {
  p <- ggplot2::ggplot(fd, ggplot2::aes(x = .data[[xvar]], y = row_id))
  if (!is.null(shade_below)) {
    p <- p + ggplot2::annotate("rect", xmin = -Inf, xmax = shade_below, ymin = -Inf, ymax = Inf, fill = col_shade,
                               colour = NA)
  }
  p +
    ggplot2::geom_vline(xintercept = ref, colour = col_ref_line, linewidth = lw_ref_r, linetype = "22") +
    ggplot2::geom_linerange(ggplot2::aes(xmin = .data[[lo]], xmax = .data[[hi]], colour = colour),
                            linewidth = lw_interval_r) +
    ggplot2::geom_point(ggplot2::aes(colour = colour, shape = kind), fill = "white", size = pt_size_r,
                        stroke = pt_stroke_r) +
    ggplot2::facet_grid(block_lab ~ ., scales = "free_y", space = "free_y") +
    ggplot2::scale_y_discrete(labels = lab_y) +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_shape_manual(values = shape_of, guide = "none") +
    ggplot2::labs(x = xlab, y = NULL, tag = tag) +
    theme_roots() +
    ggplot2::theme(axis.line.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank(),
                   axis.text.y = ggplot2::element_text(size = 5.8))
}
pa <- base_plot("nse_w_median", "nse_w_p05", "nse_w_p95", 0,
                "Weighted NSE\n(0 = mean of the test points)", "a", shade_below = 0) +
  ggplot2::geom_point(data = dplyr::filter(fd, nse_w_p05 < nse_floor), ggplot2::aes(x = nse_floor + 0.02, y = row_id),
                      shape = 60, size = 1.9, colour = col_ink_r) +
  ggplot2::scale_x_continuous(labels = lab_num) +
  ggplot2::coord_cartesian(xlim = c(nse_floor, max(fd$nse_w_p95, na.rm = TRUE))) +
  ggplot2::theme(strip.text.y = ggplot2::element_blank())
pb <- base_plot("bias_median", "bias_p05", "bias_p95", 1, "Bias factor\n(prediction / observation, log scale)", "b") +
  ggplot2::scale_x_log10(labels = lab_num) +
  ggplot2::theme(axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank(),
                 strip.text.y = ggplot2::element_text(angle = 0, hjust = 0, size = 5.6, face = "bold"))
# key of the symbols above the panels: x in mm of the printed width, the
# three colours of this study side by side
key_pts <- tibble::tibble(
  x = c(40, 86, 112, 114.6, 117.2), shape = c(15, 21, 16, 16, 16),
  colour = c(col_product, col_table, unname(resp_colors[c("rooting_depth", "d95_extrapolated", "root_shoot_ratio")]))
)
key_txt <- tibble::tibble(x = c(42.5, 88.5, 119.7), label = c("Published representation", "Biome table", "This study"))
p_key <- ggplot2::ggplot() +
  ggplot2::geom_point(data = key_pts, ggplot2::aes(x, 0.5, shape = shape, colour = colour), fill = "white",
                      size = pt_size_r, stroke = pt_stroke_r) +
  ggplot2::geom_text(data = key_txt, ggplot2::aes(x, 0.5, label = label), hjust = 0, size = 2.1, colour = col_ink_r) +
  ggplot2::scale_shape_identity() +
  ggplot2::scale_colour_identity() +
  ggplot2::coord_cartesian(xlim = c(0, 176), ylim = c(0, 1), expand = FALSE, clip = "off") +
  ggplot2::theme_void(base_size = 7, base_family = "sans") +
  ggplot2::theme(plot.margin = ggplot2::margin(0, 2, 0, 2))
body <- patchwork::wrap_plots(pa, pb, ncol = 2, widths = c(1.15, 1))
fig1 <- patchwork::wrap_plots(p_key, body, ncol = 1, heights = c(0.035, 1)) +
  patchwork::plot_annotation(
    caption = paste0("* Hydrological depths, another quantity: Stocker et al. 2023 convert the water storage of the ",
                     "rooting zone into a depth; Fan et al. 2017 give the depth above 95% of the modelled root water ",
                     "uptake.\n** Ma et al. 2021: public first-round maps; 90% of the matched sites are in its ",
                     "training data.\nMedian and P5\u2013P95 of the 100 runs; ",
                     # "the rows of a group", not "the methods of a block": "block"
                     # read as the spatial blocks of the validation
                     "the rows of a group share the test points. ",
                     "Arrow: P5 below ", sub("^-", "\u2212", nse_floor), " (Spawn et al. 2020: ",
                     sub("^-", "\u2212", round(min(fd$nse_w_p05, na.rm = TRUE), 1)),
                     ").\nShading in a: NSE below 0, worse than the mean of the test points."),
    theme = ggplot2::theme(plot.caption = ggplot2::element_text(size = 5.6, colour = col_muted_r, hjust = 0))
  )
save_figure_pair(fig1, "fig1_representations", fig1_height_mm)

# check ----------------------------------------------------------------------
# expected: this study equal in the two tables (difference 0); weighted NSE
# of the products below 0 (Han -0.06, Lusk -0.35, Stocker -0.88, Huang -0.27,
# Spawn -1.18, IPCC -0.07) and ISLSCP near 0 (0.01); the tables 0.04 to
# 0.10; this study 0.24 (depth), 0.19 (D95), 0.10 (ratio), 0.08 (forests)

print(fd_out %>% dplyr::select(block, label, n_median, nse_w_median, nse_w_p05, nse_w_p95, bias_median),
      n = Inf, width = Inf)
