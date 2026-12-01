# ================================================================
# 70_final_footprint.R
# ----------------------------------------------------------------
# FINAL DATA PRODUCT for the socio-economic analysis: the annual
# mining footprint (Mining + Water) inside the Maus mining polygons,
# 2000-2019, from the transition-constrained hidden Markov model (20),
# with the uncertainty of 30.
#
# Run after 20 (required) and 30 (optional: uncertainty columns).
#
# Outputs (PATHS$final = Ghana_Tifs/P6_FINAL_FOOTPRINT):
#   rasters/footprint_{year}.tif   uint8, domain of 20 (polygon bounding box
#                                  + DOMAIN_BUFFER_M), 30 m UTM 30N
#                                  0 = inside polygon, undisturbed
#                                  1 = water (ponds, flooded pits)
#                                  2 = mining (bare, excavated)
#                                  3 = inside polygon, never observed 2000-2019
#                                  NA (255) = outside the mining polygons
#                                  Years without an observation are filled
#                                  by the HMM (see valid_count_stack.tif).
#   rasters/onset_year.tif         first disturbed year on the footprint maps
#                                  (2000 = disturbed in 2000 or earlier,
#                                   left-censored; NA = never disturbed)
#   rasters/onset_q10|q50|q90.tif  onset quantiles (posterior, given disturbance)
#   rasters/onset_p_ever.tif       P(disturbed by 2019), percent
#   rasters/p_disturbed_stack.tif  posterior P(disturbed) in percent, one layer per year
#   rasters/valid_count_stack.tif  valid Landsat observations per year
#                                  (0 = year filled from its neighbours)
#   rasters/mining_polygon_mask.tif 1 = inside a Maus polygon (cell centre rule)
#   footprint_polygons.gpkg        layer "footprint_{year}": one feature per
#                                  connected patch (class, area_ha, district)
#                                  layer "onset": patches dissolved by onset year
#   tables/mining_area_by_year.csv (copy of the key statistic, below)
#   tables/district_mining_panel.csv (copy from 60, if it was run)
#   README.txt                     coding, CRS, provenance
#
# Key statistic (PATHS$key_stats = P5_RESULTS/statistics):
#   mining_area_in_polygons_by_year.csv
#     map areas (footprint maps), expected area + 95% CI (30), data-gap
#     bounds, unconstrained raw-map area, new disturbance per year.
# ================================================================

source("R/00_config.R")
source("R/01_utils.R")

pacman::p_load(terra, sf, dplyr, readr)

terraOptions(memfrac = 0.6, tempdir = tempdir())
sf::sf_use_s2(FALSE)
start_time <- Sys.time()

# ================================================================
# 0. CONFIG
# ================================================================

FINAL_CONFIG <- list(
  years          = PREDICT_CONFIG$report_years,
  write_polygons = TRUE,
  min_patch_ha   = 0,      # drop patches smaller than this (0 = keep all;
  #                          0.45 ha = 5 Landsat pixels removes speckle)
  add_district   = TRUE,   # attach district (GEOLEVEL2, ADMIN_NAME) to patches
  gdal_opts      = c("COMPRESS=DEFLATE", "TILED=YES")
)
cfg <- FINAL_CONFIG

out_dir  <- PATHS$final
rast_dir <- file.path(out_dir, "rasters")
tab_out  <- file.path(out_dir, "tables")
for (d in c(rast_dir, tab_out)) dir.create(d, showWarnings = FALSE, recursive = TRUE)
gpkg     <- file.path(out_dir, "footprint_polygons.gpkg")

p2_pred  <- file.path(PATHS$out_constrained, "predictions")
path_hmm <- function(yr) file.path(p2_pred, sprintf("prediction_%d_hmm.tif", yr))
hmm_csv  <- file.path(PATHS$out_constrained, "statistics", "hmm_area_by_year.csv")
unc_csv  <- file.path(PATHS$out_uncertainty, "statistics", "hmm_area_uncertainty_by_year.csv")

years <- sort(cfg$years[file.exists(path_hmm(cfg$years))])
if (!length(years) || !file.exists(hmm_csv))
  stop("HMM outputs not found. Run 20 first.", call. = FALSE)

cat("================================================================\n")
cat("70 - FINAL FOOTPRINT (HMM, Mining + Water inside polygons)\n")
cat("================================================================\n")
cat(sprintf("Years: %d-%d (%d)\nOutput: %s\n", min(years), max(years),
            length(years), out_dir))

# ================================================================
# 1. GRID AND POLYGON MASK (domain of 20: polygon bounding box + buffer)
# ================================================================

cat("\n[1/5] Polygon mask\n")
ref    <- rast(path_hmm(max(years)))
polys  <- st_read(PATHS$mining_polygons, quiet = TRUE) |>
  st_transform(crs(ref)) |> st_make_valid()
inside  <- rasterize_polygons(polys, ref)                 # same rule as 20
in_mask <- ifel(inside == 1L, 1L, NA)
names(in_mask) <- "inside"
cell_ha  <- prod(res(ref)) / 1e4
n_inside <- as.numeric(global(in_mask, "sum", na.rm = TRUE)[1, 1])
cat(sprintf("  %s polygon cells (%.0f ha), cell = %.4f ha\n",
            format(n_inside, big.mark = ","), n_inside * cell_ha, cell_ha))

writeRaster(in_mask, file.path(rast_dir, "mining_polygon_mask.tif"),
            overwrite = TRUE, datatype = "INT1U", NAflag = 255,
            gdal = cfg$gdal_opts)

districts <- NULL
if (cfg$add_district && file.exists(PATHS$ghana_districts))
  districts <- st_read(PATHS$ghana_districts, quiet = TRUE) |>
  st_transform(crs(ref)) |> st_make_valid() |>
  select(any_of(c("GEOLEVEL2", "ADMIN_NAME")))

# ================================================================
# 2. YEARLY FOOTPRINT RASTERS + COPIES OF THE HMM LAYERS
# ================================================================

cat("\n[2/5] Yearly footprint rasters\n")

count_vals <- function(r, vals) {
  fr <- terra::freq(r)
  vapply(vals, function(v) {
    x <- fr$count[fr$value == v]
    if (length(x)) as.numeric(sum(x)) else 0
  }, numeric(1))
}

map_rows <- list()
for (yr in years) {
  r  <- rast(path_hmm(yr))                    # 1 water, 2 mining, 3 undisturbed
  fp <- ifel(is.na(in_mask), NA,
             ifel(is.na(r), 3L,
                  ifel(r == CLASS_IDS[["Water"]], 1L,
                       ifel(r == CLASS_IDS[["Mining"]], 2L, 0L))))
  names(fp) <- sprintf("footprint_%d", yr)
  writeRaster(fp, file.path(rast_dir, sprintf("footprint_%d.tif", yr)),
              overwrite = TRUE, datatype = "INT1U", NAflag = 255,
              gdal = cfg$gdal_opts)
  n <- count_vals(fp, 0:3)
  map_rows[[as.character(yr)]] <- data.frame(
    year = yr, polygon_area_ha = n_inside * cell_ha,
    water_ha = n[2] * cell_ha, mining_ha = n[3] * cell_ha,
    disturbed_ha = (n[2] + n[3]) * cell_ha, undisturbed_ha = n[1] * cell_ha,
    never_observed_ha = n[4] * cell_ha)
  cat(sprintf("  %d: disturbed %8.0f ha (mining %7.0f, water %6.0f)\n",
              yr, (n[2] + n[3]) * cell_ha, n[3] * cell_ha, n[2] * cell_ha))
  rm(r, fp); gc(verbose = FALSE)
}

# Onset and probability layers of 20, masked to the polygons
copy_layer <- function(src, dst, datatype, ...) {
  if (!file.exists(src)) { cat(sprintf("  [skip] %s missing\n", basename(src))); return(NULL) }
  x <- mask(rast(src), in_mask)
  writeRaster(x, dst, overwrite = TRUE, datatype = datatype, ...,
              gdal = cfg$gdal_opts)
  cat(sprintf("  %s\n", basename(dst)))
  invisible(x)
}
onset <- copy_layer(file.path(p2_pred, "onset_year.tif"),
                    file.path(rast_dir, "onset_year.tif"), "INT2U", NAflag = 65535)
for (q in c("q10", "q50", "q90"))
  copy_layer(file.path(p2_pred, sprintf("onset_%s.tif", q)),
             file.path(rast_dir, sprintf("onset_%s.tif", q)), "INT2U", NAflag = 65535)
copy_layer(file.path(p2_pred, "onset_p_ever.tif"),
           file.path(rast_dir, "onset_p_ever.tif"), "INT1U", NAflag = 255)
copy_layer(file.path(p2_pred, "hmm_p_disturbed_stack.tif"),
           file.path(rast_dir, "p_disturbed_stack.tif"), "INT1U", NAflag = 255)
copy_layer(file.path(p2_pred, "valid_count_stack.tif"),
           file.path(rast_dir, "valid_count_stack.tif"), "INT1U", NAflag = 255)

# ================================================================
# 3. KEY STATISTIC: AREA INSIDE POLYGONS PER YEAR
# ================================================================

cat("\n[3/5] Key statistic\n")
h <- read_csv(hmm_csv, show_col_types = FALSE)
onset_n <- if (is.null(onset)) rep(NA_real_, length(years)) else count_vals(onset, years)

area_tbl <- bind_rows(map_rows) |>
  mutate(new_disturbed_ha    = onset_n[match(year, years)] * cell_ha,
         cumulative_onset_ha = cumsum(new_disturbed_ha)) |>
  left_join(h |> transmute(year,
                           gap_filled_share           = gap_share,
                           expected_disturbed_ha      = hmm_expected_ha,
                           disturbed_unconstrained_ha = raw_maps_ha,
                           check_most_likely_ha       = hmm_most_likely_ha),
            by = "year")

if (file.exists(unc_csv)) {
  u <- read_csv(unc_csv, show_col_types = FALSE) |>
    select(year, expected_ensemble_ha = expected_ha, sd_total_ha,
           ci95_lower_ha, ci95_upper_ha, ci95_halfwidth_pct,
           gaps_as_undisturbed_ha, gaps_as_disturbed_ha, dominant_source)
  area_tbl <- left_join(area_tbl, u, by = "year")
} else cat("  (30 not run: no uncertainty columns)\n")

# Consistency: footprint maps vs 20's table, and onset vs maps (no return
# to undisturbed, so the cumulative onset area equals the map area)
cat(sprintf("  max |maps - 20 most likely|: %.1f ha\n",
            max(abs(area_tbl$disturbed_ha - area_tbl$check_most_likely_ha))))
cat(sprintf("  max |maps - cumulative onset|: %.1f ha\n",
            max(abs(area_tbl$disturbed_ha - area_tbl$cumulative_onset_ha), na.rm = TRUE)))
area_tbl$check_most_likely_ha <- NULL

area_tbl <- area_tbl |>
  mutate(across(ends_with("_ha"), ~ round(.x, 1)),
         across(any_of(c("gap_filled_share", "ci95_halfwidth_pct")), ~ round(.x, 4)))
key_csv <- file.path(results_stat_dir(), "mining_area_in_polygons_by_year.csv")
write_csv(area_tbl, key_csv)
file.copy(key_csv, file.path(tab_out, "mining_area_by_year.csv"), overwrite = TRUE)
cat(sprintf("  -> %s\n", key_csv))
print(area_tbl |> select(year, disturbed_ha, expected_disturbed_ha,
                         any_of(c("ci95_lower_ha", "ci95_upper_ha")),
                         disturbed_unconstrained_ha, new_disturbed_ha),
      row.names = FALSE)

# District x year panel from 60, copied into the final product
dp <- file.path(PATHS$key_stats, "district_mining_panel.csv")
if (file.exists(dp)) {
  file.copy(dp, file.path(tab_out, "district_mining_panel.csv"), overwrite = TRUE)
  cat("  district x year panel (60) copied\n")
} else cat("  run 60 for the district x year panel\n")

# ================================================================
# 4. POLYGONS (GeoPackage)
# ================================================================

to_patches <- function(r, value_name) {
  if (as.numeric(global(!is.na(r), "sum", na.rm = TRUE)[1, 1]) == 0) return(NULL)
  v <- as.polygons(r, dissolve = TRUE, values = TRUE, na.rm = TRUE)
  v <- disagg(v)                                   # one feature per patch
  s <- st_as_sf(v)
  names(s)[1] <- value_name
  s$area_ha <- round(as.numeric(st_area(s)) / 1e4, 3)
  s <- s[s$area_ha >= cfg$min_patch_ha, ]
  if (!is.null(districts) && nrow(s)) {
    pos <- st_point_on_surface(st_geometry(s))
    j   <- st_join(st_sf(id = seq_along(pos), geometry = pos), districts,
                   join = st_intersects, left = TRUE)
    j   <- j[!duplicated(j$id), ]
    s   <- cbind(s, st_drop_geometry(j)[, setdiff(names(j), c("id", "geometry")),
                                        drop = FALSE])
  }
  s
}

if (cfg$write_polygons) {
  cat("\n[4/5] Polygons -> ", gpkg, "\n", sep = "")
  if (file.exists(gpkg)) file.remove(gpkg)
  for (yr in years) {
    fp <- rast(file.path(rast_dir, sprintf("footprint_%d.tif", yr)))
    d  <- ifel(fp == 1L | fp == 2L, fp, NA)
    s  <- to_patches(d, "class")
    if (is.null(s) || !nrow(s)) next
    s$class_name <- c("Water", "Mining")[s$class]
    s$year       <- yr
    s$patch_id   <- seq_len(nrow(s))
    st_write(s, gpkg, layer = sprintf("footprint_%d", yr),
             delete_layer = TRUE, quiet = TRUE)
    cat(sprintf("  %d: %s patches\n", yr, format(nrow(s), big.mark = ",")))
  }
  if (!is.null(onset)) {
    s <- to_patches(onset, "onset_year")
    if (!is.null(s) && nrow(s)) {
      s$left_censored <- s$onset_year == min(years)
      st_write(s, gpkg, layer = "onset", delete_layer = TRUE, quiet = TRUE)
      cat(sprintf("  onset: %s patches\n", format(nrow(s), big.mark = ",")))
    }
  }
} else cat("\n[4/5] Polygons skipped (write_polygons = FALSE)\n")

# ================================================================
# 5. README
# ================================================================

cat("\n[5/5] README\n")
nm <- tryCatch(load_national_model(), error = function(e) NULL)
readme <- c(
  sprintf("Ghana mining footprint %d-%d (transition-constrained, hidden Markov model)",
          min(years), max(years)),
  "==========================================================================",
  sprintf("Created: %s", format(Sys.time(), "%Y-%m-%d %H:%M")),
  "",
  "What it is",
  "  Mining and water (water in mining areas = disturbed) inside the Maus et al.",
  "  (2022) mining polygons (cell-centre rule), one map per year.",
  "  Each pixel's class probabilities from the national random forest (script 10)",
  "  are combined over all years in a hidden Markov model (script 20):",
  "    - states undisturbed / mining / water; once disturbed, a pixel stays",
  "      disturbed (mining <-> water allowed, no return to undisturbed);",
  "    - an onset is allowed only where the raw yearly classes confirm",
  "      disturbance in 2 of the next 3 observed years (flicker shield);",
  "    - each year's evidence is weighted by its valid Landsat observation count;",
  "      years without observations are filled from the neighbouring years.",
  "  The maps are the most likely path; the expected area (sum of posterior",
  "  P(disturbed)) is the main area estimate and carries the uncertainty.",
  if (!is.null(nm)) sprintf("  Model: %d bands, %d ensemble members, trained %s.",
                            length(nm$features), length(nm$models),
                            format(nm$created, "%Y-%m-%d")),
  "",
  "Grid",
  sprintf("  CRS %s (UTM 30N), %.0f m cells (%.4f ha), extent = polygon bounding box + %.0f km.",
          GHANA_CRS, res(ref)[1], cell_ha, DOMAIN_BUFFER_M / 1000),
  "  The footprint covers only the polygons; constrained maps of the whole",
  "  extent (inside and outside the polygons) are in P2_CONSTRAINED/predictions.",
  "",
  "rasters/footprint_YYYY.tif (uint8)",
  "  0 = inside polygon, undisturbed   1 = water   2 = mining",
  "  3 = inside polygon, never observed   255 (NA) = outside polygons",
  "  Gap years are filled by the model; valid_count_stack.tif (0) marks them.",
  "rasters/onset_year.tif (uint16)",
  sprintf("  first disturbed year on the maps; %d = disturbed in %d or earlier",
          min(years), min(years)),
  "  (left-censored); NA = never disturbed. Footprint in year t = onset_year <= t.",
  "rasters/onset_q10|q50|q90.tif: onset quantiles given disturbance (posterior).",
  "rasters/onset_p_ever.tif: probability (percent) of being disturbed by the last year.",
  "rasters/p_disturbed_stack.tif: posterior P(disturbed) in percent, one layer per year.",
  "footprint_polygons.gpkg",
  "  footprint_YYYY: connected patches (class, class_name, area_ha, district, year)",
  "  onset: patches dissolved by onset year (left_censored flag)",
  sprintf("  patches smaller than %.2f ha removed.", cfg$min_patch_ha),
  "tables/mining_area_by_year.csv (ha)",
  "  disturbed_ha = area of the maps; expected_disturbed_ha = main estimate;",
  "  ci95_* / sd_total_ha = 5 forests through the same model (script 30);",
  "  gaps_as_* = bounds if all gap pixel-years were undisturbed / disturbed;",
  "  disturbed_unconstrained_ha = raw yearly maps of script 10.",
  "tables/district_mining_panel.csv: district x year (if script 60 was run).",
  "",
  "Notes",
  "  Onsets in the last report years can only be confirmed when later",
  "  composites (2020-2021) were predicted; otherwise they are conservative.",
  "  The confidence intervals cover classifier (forest) and pixel uncertainty",
  "  given the model, not the systematic omission of the classifier."
)
writeLines(readme, file.path(out_dir, "README.txt"))

elapsed <- difftime(Sys.time(), start_time, units = "mins")
cat("\n================================================================\n")
cat(sprintf("Final footprint complete in %.1f min -> %s\n", as.numeric(elapsed), out_dir))
cat("================================================================\n")