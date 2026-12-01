# Methods and code

[Back to the project overview](../README.md)

The article is the source of record for the methods and their
interpretation; its Methods and Supplementary Notes give the details. This
page links each part of the article to the script that produces it, lists
where the input data come from, gives the order of the steps and records
the software context.

## Article to scripts

| Article | What | Scripts |
|---|---|---|
| Methods, Field measurements; Supplementary Notes 5 and 6; Supplementary Tables 2 and 3 | Downloads of FRED 4.0, ForC, Mailloux et al. (2025), CForBioData, Schepaschenko et al. (2017) and the other sources | [`02_responses/01_download_sources.R`](../scripts/02_responses/01_download_sources.R) |
| | Sources outside the compilations, D95 from root profiles (logistic dose-response fit) | [`02_new_sources.R`](../scripts/02_responses/02_new_sources.R), [`functions/d95_fit.R`](../scripts/functions/d95_fit.R) |
| | Table of maximum rooting depth and D95 (100 cm rule, complete profiles) | [`03_depth_d95_table.R`](../scripts/02_responses/03_depth_d95_table.R) |
| | Table of the root:shoot ratio (stand rules, 10 km coordinate rule) | [`04_root_shoot_ratio.R`](../scripts/02_responses/04_root_shoot_ratio.R) |
| | Flow of the compilation: records, filters, sites and studies | [`05_compilation_flow.R`](../scripts/02_responses/05_compilation_flow.R) |
| Methods, Covariates; Supplementary Note 7; Supplementary Table 5 | Sources, grid and domain, class fractions, resampling, gap rules, the 146-layer stack and the added layers (147 in the models; 145 for the ratio) | [`01_covariates/`](../scripts/01_covariates/00_sources.R) (`00` to `06`), [`gee/`](../scripts/01_covariates/gee/README.md) |
| Methods, Models and maps; Supplementary Note 9 | Covariates at the sites, declustering weights, spatial blocks | [`03_modeling/01_extract_covariates.R`](../scripts/03_modeling/01_extract_covariates.R), [`functions/roots_model.R`](../scripts/functions/roots_model.R) |
| | Filters, recursive feature elimination and quantile regression forest of the map models | [`02_fit_final_model.R`](../scripts/03_modeling/02_fit_final_model.R), [`functions/model_common.R`](../scripts/functions/model_common.R) |
| | Prediction of the median, sd_log and the 5, 25, 75 and 95% quantiles at 250 m | [`04_prediction/01_predict_tiles.R`](../scripts/04_prediction/01_predict_tiles.R) |
| | Importance by SCORPAN group and accumulated local effects (Extended Data Fig. 1) | [`03_modeling/07_importance_ale.R`](../scripts/03_modeling/07_importance_ale.R) |
| Methods, Validation; Supplementary Note 9; Supplementary Tables 6, 7 and 8 | Spatial hold-out repeated 100 times (75% of the 2-degree blocks) | [`03_modeling/03_spatial_holdout.R`](../scripts/03_modeling/03_spatial_holdout.R), [`hpc/`](../hpc/README.md) |
| | Coverage of the intervals, interval score, results by biome | [`05_holdout_metrics.R`](../scripts/03_modeling/05_holdout_metrics.R) |
| | Final models scored at unseen studies, the 2x rule of the D95 in FRED and Schenk and Jackson, test points and blocks by distance class, selection frequency of the predictors, water table of Fan et al. in the importance, map medians by biome | [`08_model_diagnostics.R`](../scripts/03_modeling/08_model_diagnostics.R) |
| Methods, Biome table and coordinates-only model; Supplementary Note 10 | The two simple alternatives on the same test points | [`04_simple_alternatives.R`](../scripts/03_modeling/04_simple_alternatives.R) |
| Methods, Global representations | Published products at the sites (Lusk, Stocker, Han, Fan, ISLSCP II, Huang, Spawn, Ma) and their test on the same points | [`05_representations/01_products_at_sites.R`](../scripts/05_representations/01_products_at_sites.R), [`02_benchmark.R`](../scripts/05_representations/02_benchmark.R), [`gee/ma2021_sample_points.js`](../scripts/05_representations/gee/ma2021_sample_points.js) |
| | Pattern and level separated (recalibration on the training locations), Fan and Stocker against the deepest root, Ma et al. (2021) at its 49 sites outside the training data, runs in which the biome table wins | [`05_representations/03_benchmark_extensions.R`](../scripts/05_representations/03_benchmark_extensions.R) |
| Methods, Error with distance, area of applicability and gaps | Error by distance to the training data, expected error of the maps | [`03_modeling/06_error_with_distance.R`](../scripts/03_modeling/06_error_with_distance.R) |
| | Area of applicability: dissimilarity index, threshold, local training data point density | [`04_prediction/02_aoa.R`](../scripts/04_prediction/02_aoa.R), [`functions/aoa.R`](../scripts/functions/aoa.R) |
| | Map sample and print-grid data of the global maps | [`04_prediction/03_map_sample.R`](../scripts/04_prediction/03_map_sample.R) |
| Methods, Measured rooting depth and water balance | Measured depth against the water-balance rooting depth of Stocker et al. (2023) | [`06_applications/01_water_balance.R`](../scripts/06_applications/01_water_balance.R) |
| Methods, Forest root carbon; Supplementary Notes 4 and 12; Supplementary Table 10 | Strata of the IPCC Tier 1 (ecological zone, continent, origin, leaf type, biomass class) and the forest mask | [`02_carbon_layers.R`](../scripts/06_applications/02_carbon_layers.R), [`03_ipcc_lookup.R`](../scripts/06_applications/03_ipcc_lookup.R), [`functions/carbon.R`](../scripts/functions/carbon.R), [`gee/jrc_gft2020_v2_counts_7p5s.js`](../scripts/06_applications/gee/jrc_gft2020_v2_counts_7p5s.js) |
| | Global and biome sums, Monte Carlo of the IPCC uncertainty, sensitivities | [`04_carbon_sums.R`](../scripts/06_applications/04_carbon_sums.R) |
| | The IPCC ratios at the field sites, stock test | [`05_carbon_at_sites.R`](../scripts/06_applications/05_carbon_at_sites.R) |
| | Interval of the total with spatially correlated errors | [`06_carbon_interval.R`](../scripts/06_applications/06_carbon_interval.R) |
| | Regional differences, countries, forest biomass far from the data | [`07_carbon_regions.R`](../scripts/06_applications/07_carbon_regions.R) |
| | Total as the sum of the cell medians (the total of the article), its interval and its differences from the IPCC, Spawn et al. and Huang et al. | [`08_carbon_median_total.R`](../scripts/06_applications/08_carbon_median_total.R) |
| Methods and Supplementary Notes 2, 4 and 6 | The six checks reported in the article: D95 truncation, transfer to the Mailloux et al. compilation, complete test points and errors in units, water balance without the sites with a barrier, the IPCC ratio with the biomass class of the measured stand, and the depth model refitted on the complete sites | [`09_checks/01_reported_checks.R`](../scripts/09_checks/01_reported_checks.R) |
| Figure 1 | Global representations against field measurements | [`07_figures_tables/01_figure1_representations.R`](../scripts/07_figures_tables/01_figure1_representations.R) |
| Figure 2; Extended Data Figs. 3 and 7 | Predicted medians; area of applicability; uncertainty | [`02_maps_fig2_ed3_ed7.R`](../scripts/07_figures_tables/02_maps_fig2_ed3_ed7.R) |
| Figure 3; Extended Data Fig. 2 | Predictability and error with distance; classic performance | [`03_figure3_ed2_performance.R`](../scripts/07_figures_tables/03_figure3_ed2_performance.R) |
| Figure 4; Extended Data Fig. 4 | Measured and water-balance rooting depth | [`04_figure4_ed4_water.R`](../scripts/07_figures_tables/04_figure4_ed4_water.R) |
| Figure 5; Extended Data Fig. 10 | Forest root carbon | [`05_figure5_ed10_carbon.R`](../scripts/07_figures_tables/05_figure5_ed10_carbon.R) |
| Figure 6 | Where measurements are lacking | [`06_figure6_gaps.R`](../scripts/07_figures_tables/06_figure6_gaps.R) |
| Extended Data Figs. 5, 6 and 8 | Field sites, observed values and predicted values by biome | [`07_ed5_ed6_ed8_sites_biomes.R`](../scripts/07_figures_tables/07_ed5_ed6_ed8_sites_biomes.R) |
| Extended Data Fig. 1 | Importance and accumulated local effects | [`08_ed1_importance_ale.R`](../scripts/07_figures_tables/08_ed1_importance_ale.R) |
| Extended Data Fig. 9 | Distances of the test points and of the map to the training data | [`09_ed9_distances.R`](../scripts/07_figures_tables/09_ed9_distances.R) |
| Supplementary Tables 1, 5, 7, 8 and 9 | The representations recalibrated and against the deepest root; covariates; performance; test points by distance class | [`10_supplementary_tables.R`](../scripts/07_figures_tables/10_supplementary_tables.R) (Tables 2, 3, 6 and 10 are the CSVs of the scripts named above; Table 4, the screening of the root properties, is not part of this code) |
| Numbers in the text | Each number of the text that comes from code, with its table | [`11_numbers_in_text.R`](../scripts/07_figures_tables/11_numbers_in_text.R) |
| Source data | One workbook per figure | [`12_source_data.R`](../scripts/07_figures_tables/12_source_data.R), [`functions/site_terms.R`](../scripts/functions/site_terms.R) |
| Data availability | Integer copies for Zenodo (EPSG:8857) and Earth Engine (EPSG:4326 strips), table of field sites | [`08_distribution/01_distribution_copy.R`](../scripts/08_distribution/01_distribution_copy.R), [`02_site_table.R`](../scripts/08_distribution/02_site_table.R), [`gee/`](../scripts/08_distribution/gee/usage_example.js), [`gee/03_app.js`](../scripts/08_distribution/gee/03_app.js) (Earth Engine App) |

## Order of the steps

Each folder runs in numerical order, except where a step needs the output
of a later folder:

1. `01_covariates/` 01 to 06; `02_responses/` 01 to 04;
   `03_modeling/01_extract_covariates.R`.
2. `03_modeling/02_fit_final_model.R` and `03_spatial_holdout.R` (cluster).
3. `04_prediction/` 01 to 03 (the area of applicability reads the
   cross-validation partitions of the final models).
4. `03_modeling/05_holdout_metrics.R`; `05_representations/01` and `02`
   (part 1, the products); `03_modeling/04_simple_alternatives.R` (reads
   the benchmark tables); `05_representations/02_benchmark.R` again (part
   2, Ma et al. 2021, needs the biome table at the same points).
5. `03_modeling/06_error_with_distance.R` (reads the map sample of
   `04_prediction/03`) and `07_importance_ale.R`.
6. `06_applications/` 01 to 08 (08, the total by the sum of the cell
   medians, after 04 to 07); `05_representations/03_benchmark_extensions.R`
   (reads the water balance and the IPCC at the sites of 06_applications);
   `02_responses/05_compilation_flow.R`; `09_checks/01_reported_checks.R`.
7. `07_figures_tables/` 01 to 07; `03_modeling/08_model_diagnostics.R`
   (reads the biome contrasts of 07); `07_figures_tables/` 08 to 12 (the
   supplementary tables read the outputs of the two extension scripts);
   `08_distribution/` 01 and 02, then the Earth Engine scripts of
   `08_distribution/gee/` in the Code Editor.

## Input data

No input data are redistributed here; they are read from their original
sources. The field sites with their values and terms of use are in the
Zenodo record of the maps.

- **Field measurements, downloaded by script:** FRED 4.0 (Nikitin et al.,
  2026, [10.15485/2587359](https://doi.org/10.15485/2587359)), ForC v4.0,
  CForBioData, Schepaschenko et al. (2017), NEON megapit and root data
  (neonUtilities; a NEON token in the environment variable `NEON_TOKEN`
  helps with the rate limit), the Ma et al. (2021) and Ding et al. (2025)
  tables and the other sources listed in
  [`02_responses/01_download_sources.R`](../scripts/02_responses/01_download_sources.R).
- **Field measurements, downloaded by hand:** Mailloux et al. (2025) and
  three other Dryad packages, the Anaktuvuk River fire data (EDI), the root
  depth data of Wang et al. and the reference lists named in the header of
  [`02_new_sources.R`](../scripts/02_responses/02_new_sources.R).
- **Covariates:** the 146-layer stack of the companion fungi workflow
  (sources in [`00_sources.R`](../scripts/01_covariates/00_sources.R),
  Earth Engine exports in [`gee/`](../scripts/01_covariates/gee/README.md))
  plus the layers of
  [`06_added_layers.R`](../scripts/01_covariates/06_added_layers.R); the
  water-table depth NetCDFs of Fan et al. are a manual input. The
  WWF terrestrial ecoregions shapefile is downloaded by hand.
- **Global representations:** Lusk et al. (2026), Han et al. (2025) and
  Stocker et al. (2023) by script; Fan et al. (2017) (files from the
  authors), ISLSCP II (Earthdata login) and Huang et al. (2021, figshare
  12199637) by hand; Ma et al. (2021) sampled at the sites with
  [`ma2021_sample_points.js`](../scripts/05_representations/gee/ma2021_sample_points.js)
  (it reads assets of the authors of that study).
- **Forest root carbon:** FAO global ecological zones, the IPCC Table 4.4
  of root:shoot ratios (typed into
  [`03_ipcc_lookup.R`](../scripts/06_applications/03_ipcc_lookup.R)) and
  ESA CCI land cover 2010 by script; JRC Global Forest Types 2020 counts
  exported from Earth Engine with
  [`jrc_gft2020_v2_counts_7p5s.js`](../scripts/06_applications/gee/jrc_gft2020_v2_counts_7p5s.js).
- **Supplementary Table 5:** the dataset and unit of the 146 shared layers
  are read from Table S1 of the companion fungi article (a CSV placed by
  hand in `data/roots_raw/fungi_table_s1/`).

## Reproducibility notes

- The scripts keep the published protocol (seeds, settings, rules), but a
  rerun from the original sources is equivalent, not bit-identical, to the
  published maps. The D95 and root:shoot ratio tables are rebuilt here
  with the same sites and values in a different row order than the working
  tables (whose order came from a screening step that is not part of this
  release), and the fold assignment and the forest sampling follow the
  row order. The maps on Zenodo are the reference.
- In the transfer test to the Mailloux et al. compilation
  ([`09_checks/01_reported_checks.R`](../scripts/09_checks/01_reported_checks.R)),
  the quantile draw of ranger uses the random state of R; the published
  weighted NSE and Spearman correlation may differ in the third decimal.
- Screening analyses that chose which root properties to map are described
  in the Supplementary Information but are not part of this release.

## Software

- Selection, fitting and validation (cluster): R 4.5.0, caret 7.0-1,
  quantregForest 1.4-0.
- Prediction, area of applicability and the other steps (analysis
  machine): R 4.6.2, caret 7.1-0, quantregForest 1.4-0, randomForest
  4.7-1.2, ranger 0.18.0, CAST 1.1.2, terra 1.9-60.
- `terra::extract()` applies the scale factor of the first band to every
  band of the multi-band integer files of the deposit
  ([rspatial/terra#2242](https://github.com/rspatial/terra/issues/2242));
  [`08_distribution/01_distribution_copy.R`](../scripts/08_distribution/01_distribution_copy.R)
  reads the stored integers with `rast(raw = TRUE)` and applies the scales.
