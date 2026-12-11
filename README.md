# The global geography of plant roots and its implications for water and carbon

This repository contains the curated R and Google Earth Engine workflow behind global maps, at 250 m, of three root properties: the maximum rooting depth, the depth above which 95% of roots occur (D95) and the root:shoot ratio. It also contains the tests of nine global representations of roots against field measurements and the comparisons with water-balance rooting depth and forest root carbon. Every map comes with the uncertainty of the prediction and the area of applicability of its model.

<p align="center">
  <img src="assets/global_root_systems_maps_banner.png" alt="Predicted median of maximum rooting depth, D95 and root:shoot ratio" width="100%">
  <br><sub>Predicted medians of maximum rooting depth, D95 and root:shoot ratio at 250 m.</sub>
</p>

[Maps and field sites on Zenodo](https://doi.org/10.5281/zenodo.24489411) &middot; [Code on Zenodo](https://doi.org/10.5281/zenodo.24734113) &middot; [Interactive viewer](https://ee-cassiomoquedace.projects.earthengine.app/view/global-root-systems) &middot; [Quick start](#quick-start) &middot; [Methods and code](docs/methods_and_code.md) &middot; [Citation](#citation)

[![Repository validation](https://github.com/moquedace/global_root_systems/actions/workflows/validate.yml/badge.svg)](https://github.com/moquedace/global_root_systems/actions/workflows/validate.yml) [![Code license MIT](https://img.shields.io/badge/code%20license-MIT-6c757d)](LICENSE)

> **Canonical sources.** The article is the source of record for the methods and their interpretation. The maps and the table of field sites are versioned and preserved on Zenodo, and the maps are mirrored in Google Earth Engine. This code-only repository documents the computational sequence of the study; it does not redistribute the input data, which are read from their original sources.

## Paper first

**Moquedace, C.M.; Baldi, C.G.O.; Gomes, L.C.; Siqueira, R.G.; Pelegrino, M.H.P.; Poppiel, R.R.; Minasny, B.; Schaefer, C.E.G.R.; Francelino, M.R.; Cerri, C.E.P.; Dematt&#234;, J.A.M.; Fernandes-Filho, E.I.** The global geography of plant roots and its implications for water and carbon. *Manuscript under review; the reference will be added on publication.*

Eight of nine global representations of roots predicted measured roots no better than the mean of the measurements, the ninth lost its advantage outside its training data, and a table of field medians by biome outperformed them all out of sample. Rooting depth was predicted from the environment, even in studies the models had not seen, but allocation only by biome. Water-balance rooting depth was 3.3 to 5.5 times the deepest measured root in the tropics, and the ratio map places 52 Pg C in forest roots, a quarter less than the default values of the Intergovernmental Panel on Climate Change, which overestimated measured root biomass, most of all in tropical moist forests.


## At a glance

| Dimension | Design |
|---|---|
| Field data | 1,843 sites for maximum rooting depth, 202 for D95 and 701 for the root:shoot ratio, from FRED 4.0, the compilation of Mailloux et al. (2025), ForC, CForBioData, the Eurasian forest biomass database, NEON and other sources |
| Predictors | 147 layers from 21 datasets, grouped by SCORPAN factor; the ratio model without aboveground biomass and canopy height (145) |
| Grid | 250 m in the equal-area Equal Earth projection (EPSG:8857) |
| Model | Quantile regression forest (500 trees) on the natural logarithm of each property; predictors selected by recursive feature elimination in spatial block cross-validation |
| Validation | 100 runs with 2 x 2 degree blocks and declustering weights; benchmarks: a table of field medians by biome, a model using only the coordinates and nine global representations of roots |
| Uncertainty | Median, standard deviation and the 5, 25, 75 and 95% quantiles of the predictive distribution in every cell; area of applicability (mask, dissimilarity index and local training data point density) |
| Applications | Measured rooting depth against water-balance rooting depth; forest root carbon against the IPCC default values, Spawn et al. (2020) and Huang et al. (2021) |

## Workflow

```mermaid
flowchart LR
    A[FRED 4.0 and other compilations] --> B[Field sites of three properties]
    C[21 covariate datasets] --> D[147-layer stack at 250 m]
    B --> E[Model tables]
    D --> E
    E --> F[NZV and correlation filters]
    F --> G[RFE by spatial blocks]
    G --> H[Quantile regression forest]
    H --> I[Spatial hold-out x 100]
    I --> J[Biome table, coordinates-only model and nine global representations]
    H --> K[Prediction: median, sd, q05-q95]
    H --> L[Area of applicability]
    K --> M[Water balance and forest root carbon]
    K --> N[Figures, tables and numbers]
    J --> N
    M --> N
    K --> O[Zenodo and Earth Engine copies]
    L --> O
```

The correspondence between the article and the scripts, the data sources and the software versions are in [Methods and code](docs/methods_and_code.md).

## Quick start

Install the packages listed in [`DESCRIPTION`](DESCRIPTION), set the project root and the number of cores, and run the scripts in the order below (each folder in numerical order unless noted):

```r
options(root_systems.root = "path/to/global_root_systems", root_systems.cores = 8)

source("scripts/01_covariates/01_download_sources.R")       # then 02 to 06 (147-layer stack)
source("scripts/02_responses/01_download_sources.R")        # then 02 to 04 (field tables)
source("scripts/03_modeling/01_extract_covariates.R")
source("scripts/03_modeling/02_fit_final_model.R")          # then 03 (spatial hold-out; cluster, see hpc/)
source("scripts/04_prediction/01_predict_tiles.R")          # then 02 (AOA) and 03 (map sample)
source("scripts/03_modeling/05_holdout_metrics.R")
source("scripts/05_representations/01_products_at_sites.R") # then 02 (part 1, products)
source("scripts/03_modeling/04_simple_alternatives.R")      # biome table, coordinates-only model
source("scripts/05_representations/02_benchmark.R")         # again: part 2 (Ma et al. 2021)
source("scripts/03_modeling/06_error_with_distance.R")      # then 07 (importance, ALE)
source("scripts/06_applications/01_water_balance.R")        # then 02 to 08 (forest root carbon; 08: total by the medians)
source("scripts/05_representations/03_benchmark_extensions.R")  # recalibration, deepest root, Ma 2021 intervals
source("scripts/02_responses/05_compilation_flow.R")
source("scripts/09_checks/01_reported_checks.R")           # checks a to f
source("scripts/07_figures_tables/01_figure1_representations.R")  # then 02 to 07
source("scripts/03_modeling/08_model_diagnostics.R")       # unseen studies, D95 rule, distance classes (reads 07)
source("scripts/07_figures_tables/08_ed1_importance_ale.R")  # then 09 to 12
source("scripts/08_distribution/01_distribution_copy.R")    # then 02; gee/ in the Code Editor
```

The final models and the spatial hold-out are the heavy steps (about 40, 2 and 12 h for the final models of rooting depth, D95 and the ratio, and 73, 1.3 and 21 min per hold-out run on 20 cores); the article ran them on a SLURM cluster with the job in [`hpc/`](hpc/README.md). Some inputs need a manual download or an Earth Engine export first: see [Methods and code](docs/methods_and_code.md#input-data).

## Code map

```text
.
|-- .github/workflows/          # syntax, links and citation checks
|-- assets/                     # map banner and institution logos
|-- docs/methods_and_code.md    # article -> scripts, input data, run order, software
|-- hpc/                        # SLURM job, task table and setup for the heavy steps
|-- scripts/
|   |-- 00_config.R             # project root, folders, grid, properties, protocol
|   |-- functions/              # model, AOA, D95 fit, biomes, carbon strata, figures
|   |-- 01_covariates/          # sources, grid and domain, fractions, resampling, gaps, stack, added layers (+ gee/)
|   |-- 02_responses/           # field data downloads, new sources, depth and D95 table, ratio table, compilation flow
|   |-- 03_modeling/            # extraction, final models, spatial hold-out, simple alternatives, metrics, distance, importance, diagnostics
|   |-- 04_prediction/          # tiled prediction, area of applicability, map sample
|   |-- 05_representations/     # global products at the sites, their test and its extensions (+ gee/ for Ma et al. 2021)
|   |-- 06_applications/        # water balance; forest root carbon: strata, IPCC lookup, sums, sites, interval, regions, total by the medians (+ gee/)
|   |-- 07_figures_tables/      # Figures 1-6, Extended Data Figures 1-10, Supplementary Tables, numbers, source data
|   |-- 08_distribution/        # integer copies for Zenodo and Earth Engine, field-site table (+ gee/: assets, usage, app)
|   `-- 09_checks/              # six checks reported in the article
|-- tools/                      # documentation checks
|-- .zenodo.json
|-- CITATION.cff
|-- DESCRIPTION
|-- LICENSE
`-- README.md
```

## Figure numbering

Script, figure and source-data names here and in [Methods and code](docs/methods_and_code.md) follow the figure numbers of an earlier version of the manuscript. In the current version, the Extended Data figures became Supplementary Figures and Extended Data Fig. 1 became Fig. 3:

| In this repository | In the current manuscript |
|---|---|
| Figs. 1 and 2 | Figs. 1 and 2 |
| Extended Data Fig. 1 | Fig. 3 |
| Figs. 3 to 6 | Figs. 4 to 7 |
| Extended Data Figs. 2 to 4 | Supplementary Figs. 1 to 3 |
| Supplementary Fig. 1 | Supplementary Fig. 4 |
| Extended Data Figs. 5 to 10 | Supplementary Figs. 5 to 10 |

Supplementary Notes and Supplementary Tables keep their numbers.

## Data products

The maps and the table of field sites are on Zenodo ([10.5281/zenodo.24489411](https://doi.org/10.5281/zenodo.24489411)): one Cloud Optimized GeoTIFF per property, nine bands (median, sd_log, q05, q25, q75, q95 and the area of applicability: aoa, di, lpd), 250 m in Equal Earth (EPSG:8857), 16-bit integers with the scale factor of each band in the metadata. The record's README describes the files, units and how to read them, and the terms of use of each row of the field-site table.

An [interactive viewer](https://ee-cassiomoquedace.projects.earthengine.app/view/global-root-systems) (Earth Engine App, code in [`scripts/08_distribution/gee/03_app.js`](scripts/08_distribution/gee/03_app.js)) shows the three maps, their uncertainty and their area of applicability, and the three properties with their 90% prediction interval at any clicked point.

The same maps are public Google Earth Engine assets in geographic coordinates, one ImageCollection per property:

```javascript
var root = 'projects/ee-cassiomoquedace/assets/root_systems/';
var bands = ['median', 'sd_log', 'q05', 'q25', 'q75', 'q95', 'aoa', 'di', 'lpd'];
var col = ee.ImageCollection(root + 'max_rooting_depth');
var scale = ee.Image.constant(ee.String(col.get('scale_factors')).split(',')
  .map(function (x) { return ee.Number.parse(x); })).rename(bands);
var depth = col.mosaic().rename(bands).multiply(scale);
Map.addLayer(depth.select('median'), {min: 0, max: 10}, 'Maximum rooting depth, median (m)');
```

## Scope

The release separates three layers:

1. **Article:** methods, results and interpretation.
2. **GitHub:** curated code in the order of the published workflow.
3. **Zenodo and Earth Engine:** the citable maps and field sites.

The scripts keep the published protocol and drop what served only the working environment (logs, network retries, pilot runs, exploratory scripts). They show the computational sequence and where the data enter, but they are not a one-command reproduction: the inputs are large, several need a manual download or an Earth Engine export, and the heavy steps need a cluster.

## Citation

If you use the code, cite the article, the dataset and this code release ([10.5281/zenodo.24734113](https://doi.org/10.5281/zenodo.24734113), all versions; version 1.0.0, the one used in the article: [10.5281/zenodo.24734114](https://doi.org/10.5281/zenodo.24734114)). Machine-readable metadata are in [`CITATION.cff`](CITATION.cff).

> Moquedace, C.M.; Baldi, C.G.O.; Gomes, L.C.; Siqueira, R.G.; Pelegrino, M.H.P.; Poppiel, R.R.; Minasny, B.; Schaefer, C.E.G.R.; Francelino, M.R.; Cerri, C.E.P.; Dematt&#234;, J.A.M.; Fernandes-Filho, E.I. The global geography of plant roots and its implications for water and carbon. Manuscript under review; the reference will be added on publication.
>
> Moquedace, C.M.; Baldi, C.G.O.; Gomes, L.C.; Siqueira, R.G.; Pelegrino, M.H.P.; Poppiel, R.R.; Minasny, B.; Schaefer, C.E.G.R.; Francelino, M.R.; Cerri, C.E.P.; Dematt&#234;, J.A.M.; Fernandes-Filho, E.I. (2026). Global maps of maximum rooting depth, D95 and root:shoot ratio at 250 m, with the field measurements (Version 1.0) [Data set]. Zenodo. https://doi.org/10.5281/zenodo.24489411

The field measurements come from public compilations and data sets, each cited in the article and in the README of the Zenodo record; the main source is FRED 4.0 (Nikitin et al., 2026, https://doi.org/10.15485/2587359).

## License

The code is released under the [MIT License](LICENSE). The maps on Zenodo are licensed CC BY 4.0, and the field-site table is CC BY 4.0 except where noted in its README. The MIT License does not cover the input data, which keep the licenses of their sources.

## Contact

For questions about the code or the maps, write to cassiomoquedace@gmail.com or open a GitHub issue naming the script, the input and the error.

<p align="center">
  <img src="assets/institution_logos.png" alt="GeoCiS, ESALQ, CCARBON, The University of Sydney, UFRJ, LabGeo, Department of Soils (UFV), UFV and Aarhus University logos" width="800">
</p>
