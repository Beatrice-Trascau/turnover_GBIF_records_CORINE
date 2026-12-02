# Land-cover change and temporal turnover of GBIF biodiversity records in Norway

This repository holds the R code for a study of how land-cover change across Norway (2000–2018) relates to temporal change in GBIF occurrence records of **vascular plants** and **birds**.

Three CORINE Land Cover (CLC) transitions are studied on a 15 km × 15 km grid:

| Transition | Description |
|---|---|
| Forest → TWS | Forest converted to transitional woodland-shrub |
| TWS → Forest | Transitional woodland-shrub converted to forest |
| All → Artificial surfaces | Any class converted to urban / artificial surfaces |

For each grid cell and each CLC change period (2000–2006, 2006–2012, 2012–2018), species lists from a window *before* and a window *after* the change are compared:

| CLC period | Before window | After window |
|---|---|---|
| 2000–2006 | 1997–2000 | 2006–2009 |
| 2006–2012 | 2003–2006 | 2012–2015 |
| 2012–2018 | 2009–2012 | 2018–2021 |

Three response variables are modelled:

- **Temporal turnover** (β<sub>jtu</sub>), the replacement part of Jaccard dissimilarity (`betapart::beta.temp`)
- **Nestedness** (β<sub>jne</sub>), the gain/loss part of Jaccard dissimilarity
- **Richness change**, as log(species after / species before)

Only cells with at least 3 species in both windows are kept.

## Repository structure

```
.
├── scripts/              # R scripts (run in numbered order)
├── data/
│   ├── raw_data/         # downloaded inputs (not tracked)
│   ├── derived_data/     # processed rasters and data frames
│   └── models/
│       ├── exploratory/  # model trials and k-sensitivity fits
│       └── final/        # final fitted brms models (.rds)
├── figures/              # figures and supplementary tables
└── references/           # package citations (.bib / .ris)
```

`0_setup.R` creates this folder structure if it does not exist yet.

## Data sources

| Data | Source | Notes |
|---|---|---|
| Land cover | [CORINE Land Cover](https://land.copernicus.eu/en/products/corine-land-cover), status layers 2000/2006/2012/2018 (V2020_20u1) | 100 m resolution; downloaded automatically in `1.1` |
| Occurrences | [GBIF](https://www.gbif.org), download `0009294-250802193616735` | DOI: [10.15468/dl.tcgps5](https://doi.org/10.15468/dl.tcgps5), downloaded 04.08.2025 |
| Climate | [CHELSA v2.1](https://chelsa-climate.org), monthly mean temperature (`tas`) and precipitation (`pr`), 1997–2021 | Downloaded in `3.1` |
| Country boundary | [GADM](https://gadm.org) via `geodata::gadm()` | |
| SSB grid | Statistics Norway 50 km grid (`ssb50km.shp`) | Must be placed in `data/raw_data/SSB050KM/` by hand |

## Workflow

Run the scripts in order. Every script expects `0_setup.R` to have been run first (it loads packages and defines the helper functions).

| Script | Purpose |
|---|---|
| **0. Setup** | |
| `0_setup.R` | Installs/loads packages, creates the folder structure, defines helper functions (transition analysis, aggregation, plotting) |
| **1. Land cover** | |
| `1.1_CORINE_layers_preparation.R` | Downloads CLC layers, crops/masks to Norway, reclassifies classes |
| `1.2_CORINE_aggregation.R` | Computes the three transitions at 100 m and aggregates pixel counts to 15 km |
| `1.3_CORINE_exploration.R` | Summary tables, cell-occupancy table and transition maps (Figure 1) |
| `1.4_CORINE_edge_pixels_exploration.R` | Finds coastal/border cells and masks cells with > 50 % of their area outside Norway |
| **2. GBIF** | |
| `2.1_GBIF_import.R` | Imports the GBIF download |
| `2.2_GBIF_data_cleaning.R` | Filters records (basis of record, kingdom, species level, coordinate flags, uncertainty < 15 km, presence only) |
| `2.3_GBIF_taxonomic_composition.R` | Taxonomic composition of records through time |
| **3. Climate** | |
| `3.1_Chelsa_download.R` | Downloads monthly CHELSA temperature and precipitation |
| `3.2_Chelsa_preparation.R` | Reprojects, masks and averages climate to period means on the 15 km grid |
| **4. Turnover calculation** | |
| `4.1_turnover_plants_land_cover.R` | Vascular plants: assigns records to cells, calculates β<sub>jtu</sub>, β<sub>jne</sub>, β<sub>jac</sub>, joins land-cover, recorder effort, SSB ID and climate |
| `4.2_turnover_birds_land_cover.R` | Same as above for birds |
| **5–7. Models** | |
| `5.1_model_setup_turnover_forest_tws.R` | Ordered beta models for turnover (β<sub>jtu</sub>), all transitions and both taxa (Figure 2) |
| `6.1_model_setup_bayesian_ordebta_beta_jne.R` | Ordered beta models for nestedness (β<sub>jne</sub>), including model comparison and GP *k* sensitivity (Figure 3) |
| `7.1_model_setup_bayesian_logratio_richness_change.R` | Skew-normal models for log richness ratio (Figure 4) |
| **8. Packages** | |
| `8_packages.R` | Saves package versions (`renv` snapshot) and exports package citations |

## Models

All models are Bayesian and fitted with `brms` (Stan via `cmdstanr`):

- **Predictors** (continuous ones standardised): proportion of the cell with the land-cover change, proportion with no change, Δ recorder effort, log recorder effort, and CLC time period
- **Spatial term:** approximate Gaussian process `gp(x, y, k = 40, c = 5/4)`; *k* = 40 was chosen from a sensitivity test (*k* = 15, 30, 40, 50)
- **Turnover and nestedness:** ordered beta regression (`ordbetareg`) with a dispersion submodel (`phi ~ predictors`), which handles exact 0s and 1s
- **Richness change:** skew-normal with a dispersion submodel (`sigma ~ predictors`)
- 4 chains, 2000–4000 iterations, `adapt_delta = 0.99`

## Requirements

- R (≥ 4.1, for the native pipe `|>`)
- The CRAN packages listed in `0_setup.R`, plus `brms`, `posterior`, `bayesplot` and `ggcorrplot`
- [`cmdstanr`](https://mc-stan.org/cmdstanr/) and CmdStan (not on CRAN; see their install guide)
- Package versions are recorded with `renv`. To restore them, run `renv::restore()`

Note that the CHELSA download and the model fits take a long time and need a lot of memory.

## Citation

> *[Author(s)] ([Year]). [Paper title]. [Journal]. [DOI]*

## License

*[Add license]*

## Contact

*[Name, affiliation, email]*
