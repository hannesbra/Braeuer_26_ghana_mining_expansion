# Mining expansion in Ghana, 2000–2019

Annual Landsat composites (Google Earth Engine) are classified into Water / Mining /
Vegetation with one national random forest. The yearly maps are then combined per pixel in a
transition-constrained hidden Markov model (no return to undisturbed, onsets confirmed in
2 of the next 3 observed years, years without data filled from their neighbours). Areas
are summarised inside the Maus et al. (2022) mining polygons. The final product is a
yearly mining footprint (Mining + Water) for socio-economic analysis.

## Repository layout

```
R/
  00_config.R            paths, bands, classes, years, CV and model settings
  01_utils.R             shared helpers
  02_hmm_utils.R         hidden Markov model, domain grid, block reading/writing
  preprocessing/         00a tile merge (GEE export) and training data visualisation
  03_feature_importance_validation.R   band audit
  10_Training_Prediction.R             national RF, spatial CV, yearly rasters   -> P1
  20_Transition_Constraints_HMM.R      constrained yearly maps + areas          -> P2
  25_Transition_Rates_Corrected.R      misclassification-corrected rates/areas  -> P2
  30_Uncertainty_HMM.R                 uncertainty of the constrained series    -> P3
  40-45b                               validation and benchmarks                -> P4
  50_Visualisations_maps.R, 51, 52     figures and LaTeX tables                 -> P5
  60, 61                               district statistics                      -> P5
  70_final_footprint.R                 final data product                       -> P6
```

Run all scripts from the repository root (they call `source("R/00_config.R")`).
`20_Transition_Constraints.R` (backward rule) and `30_Uncertainty_Simulations.R`
(ensemble-draw simulation) are replaced by 20/25/30 above.

## Years and extent

* `PREDICT_CONFIG$report_years` (2000–2019): every table, map and figure.
* `PREDICT_CONFIG$predict_years` (2000–2021): years classified by 10. 2020 and 2021
  are used by 20 only to confirm onsets in 2018–2019. They are never reported.
* `DOMAIN_BUFFER_M` (5 km): 20, 30 and 70 write rasters on the bounding box of the
  mining polygons plus this buffer. 20 applies the constraint to every pixel of that
  domain, inside and outside the polygons, with the same fitted model.
  **All areas and validation statistics (20, 25, 30, 45, 60, 61, 70) count only
  cells whose centre lies inside a polygon.**

## Data layout (outside the repository)

Set `GHANA_MINING_DATA` (e.g. in `~/.Renviron`) to the data folder.

```
<GHANA_MINING_DATA>/
  Training_data/, Mining_polygons/, district_shapefiles/
  Ghana_Tifs/
    B_MERGED/              input composites (one 40-band GeoTIFF per year, 2000-2021)
    P1_UNCONSTRAINED/      model, OOF predictions, metrics, yearly rasters + probabilities
    P2_CONSTRAINED/        HMM model, constrained yearly maps (domain), onset rasters,
                           area tables (hmm_area_by_year.csv = main series),
                           corrected rates (25)
    P3_UNCERTAINTY/        member probabilities, uncertainty tables and rasters
    P4_VALIDATION/         validation tables, fold cache, caches
    P5_RESULTS/            everything that goes into the paper
      figures/<NN_topic>/  one folder per producing script
      tables/              .tex tables
      statistics/          key CSVs: area inside polygons per year,
                           district x year panel, district summary
    P6_FINAL_FOOTPRINT/    final product (see its README.txt)
      rasters/footprint_YYYY.tif, onset_year.tif, onset_q*.tif, p_disturbed_stack.tif,
      valid_count_stack.tif, mining_polygon_mask.tif
      footprint_polygons.gpkg
      tables/
```

Probability and SD rasters of 20/30/70 are stored in percent (0–100, uint8, 255 = NA).

## Run order

`03 → 10 → 20 → 25 → 30 → 40 → 41 → 42 → 44 → 45a → 45 → 45b → 50 → 51 → 52 → 60 → 61 → 70`

10 must have predicted 2020–2021 (`recompute_mode = "missing"` does this) before 20.
For a quick test of 20, set `cfg$decode_outside <- FALSE` (polygon pixels only).

## Requirements

R ≥ 4.3 with `pacman`; packages are loaded with `pacman::p_load()` in each script
(terra, sf, ranger, blockCV, automap, gstat, CAST, torch, ggplot2, patchwork, …).
