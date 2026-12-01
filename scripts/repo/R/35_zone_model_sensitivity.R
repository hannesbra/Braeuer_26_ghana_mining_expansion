# ================================================================
# 35_zone_model_sensitivity.R
# ----------------------------------------------------------------
# Sensitivity of the constrained area series to the classifier: zone
# models (M3 of 41: one forest per latitude zone, all 27 bands) instead
# of the national model.
#
#   1. Train a 5-member bootstrapped ensemble per zone, exactly like the
#      national ensemble of 10 (same bands, settings and seeds scheme),
#      on the training points of that zone.
#   2. Predict it at the polygon pixels only (pixel -> zone by latitude,
#      same rule as for the training points), 2000-2021.
#   3. Run the SAME constrained model of 20 (transitions, gate, weights
#      from VALID_PIXEL_COUNT) on these probabilities. The class prior is
#      taken from the zone models' out-of-fold predictions (41).
#   4. Compare with the national series of 20 and the 95% interval of 30.
#
# Run after 20, 30 and 41. Takes about 1 h (prediction cached per year).
#
# Outputs
#   P3_UNCERTAINTY/statistics/zone_model_sensitivity_by_year.csv
#   P3_UNCERTAINTY/statistics/zone_model_sensitivity_by_zone.csv
#   P3_UNCERTAINTY/zone_probs/zone_probs_{year}.rds   (cache)
#   P3_UNCERTAINTY/models/zone_models.rds             (cache)
#   P5_RESULTS/figures/35_zone_sensitivity/zone_vs_national.png
# ================================================================

source("R/00_config.R")
source("R/01_utils.R")
source("R/02_hmm_utils.R")
pacman::p_load(terra, sf, dplyr, tidyr, readr, ggplot2, patchwork, parallel)
terraOptions(memfrac = 0.6, tempdir = tempdir())
start_time <- Sys.time()

PREDICT_CHUNK <- 400000
N_THREADS <- max(1L, detectCores() - 1L)
in_dir    <- PATHS$out_constrained
out_dir   <- PATHS$out_uncertainty
cache_dir <- file.path(out_dir, "zone_probs")
ensure_output_dirs(out_dir, subdirs = c("statistics", "models", "zone_probs"))
plot_dir  <- results_fig_dir("35_zone_sensitivity")

cat("================================================================\n")
cat("35 - ZONE-MODEL SENSITIVITY OF THE CONSTRAINED SERIES\n")
cat("================================================================\n")

# ================================================================
# 1. INPUTS AND ZONE OF EACH POLYGON PIXEL
# ================================================================

model <- readRDS(file.path(in_dir, "models", "hmm_model.rds"))
ev    <- readRDS(file.path(in_dir, "models", "evidence_cache.rds"))
hp    <- readRDS(file.path(in_dir, "models", "hmm_pixels.rds"))
cfg   <- model$cfg
years <- model$years; years_rep <- model$report_years
rep_idx <- match(years_rep, years); Tn <- length(years); Tr <- length(years_rep)
ref_full <- rast(file.path(PATHS$national_predictions,
                           sprintf("prediction_%d.tif", PREDICT_CONFIG$base_year)))
geo <- hmm_domain(ref_full, if (is.null(cfg$domain_buffer_m)) DOMAIN_BUFFER_M else cfg$domain_buffer_m)
if (!identical(geo$cells_full, ev$cells_full) || !identical(hp$tag, ev$tag))
  stop("Outputs of 20 do not match. Rerun 20.", call. = FALSE)
n <- geo$n_pix; cell_ha <- geo$cell_ha

xy  <- xyFromCell(ref_full, geo$cells_full)
lat <- sf::sf_project(from = GHANA_CRS, to = "EPSG:4326", pts = xy)[, 2]
pix_zone <- assign_zone_from_latitude(lat)
rm(xy, lat)
cat("\n[1/5] Polygon pixels per zone:\n")
print(table(factor(pix_zone, ZONE_ORDER)))

# ================================================================
# 2. ZONE ENSEMBLES (as the national ensemble of 10, per zone)
# ================================================================

cat("\n[2/5] Zone ensembles\n")
nm    <- load_national_model()
feats <- nm$features
df    <- prepare_training_data()
y     <- as.integer(df$landcover_3class)
n_mem <- CV_CONFIG$n_models
zm_tag  <- paste(format(nm$created), nrow(df), paste(feats, collapse = ","), n_mem)
zm_path <- file.path(out_dir, "models", "zone_models.rds")
zm <- if (file.exists(zm_path)) readRDS(zm_path) else NULL
if (is.null(zm) || !identical(zm$tag, zm_tag)) {
  zm <- list(tag = zm_tag, models = list())
  for (zi in seq_along(ZONE_ORDER)) {
    z <- ZONE_ORDER[zi]; rows <- which(df$zone == z)
    zm$models[[z]] <- lapply(seq_len(n_mem), function(m) {
      set.seed(CV_CONFIG$seed + 100 * m + 1000 * zi)
      boot <- sample(rows, replace = TRUE)
      fit_rf_weighted(df[boot, feats, drop = FALSE], y[boot],
                      seed = CV_CONFIG$seed + 100 * m + 1000 * zi,
                      sample_frac = NATIONAL_CONFIG$ens_sample_frac,
                      threads = N_THREADS, importance = "none")
    })
    cat(sprintf("  %-18s %d training points, %d members\n", z, length(rows), n_mem))
  }
  saveRDS(zm, zm_path)
} else cat("  loaded from cache\n")

# ================================================================
# 3. ZONE-MODEL PROBABILITIES AT POLYGON PIXELS (cached per year)
# ================================================================

cat("\n[3/5] Probabilities at polygon pixels\n")
PW <- PD <- matrix(as.raw(255), n, Tn)
for (j in seq_len(Tn)) {
  yr <- years[j]
  cache <- file.path(cache_dir, sprintf("zone_probs_%d.rds", yr))
  obj <- if (file.exists(cache)) readRDS(cache) else NULL
  if (is.null(obj) || !identical(obj$tag, zm_tag) || obj$n_pix != n) {
    cp <- sprintf(NATIONAL_CONFIG$year_composite_fmt, yr)
    if (!file.exists(cp)) { cat(sprintf("  %d: no composite (gap)\n", yr)); next }
    t0 <- Sys.time()
    comp <- rast(cp); names(comp) <- BAND_NAMES
    X  <- clip_bands_to_limits(terra::extract(comp[[feats]], geo$cells_full))
    ok <- which(stats::complete.cases(X))
    pw <- pd <- rep(as.raw(255), n)
    for (z in ZONE_ORDER) {
      iz <- ok[pix_zone[ok] == z]
      if (!length(iz)) next
      for (s in seq(1, length(iz), by = PREDICT_CHUNK)) {
        ch <- iz[s:min(s + PREDICT_CHUNK - 1, length(iz))]
        p <- Reduce(`+`, lapply(zm$models[[z]], function(m)
          align_probs(predict(m, X[ch, , drop = FALSE], num.threads = N_THREADS,
                              verbose = FALSE)$predictions))) / n_mem
        pw[ch] <- hmm_enc(p[, "1"]); pd[ch] <- hmm_enc(p[, "1"] + p[, "2"])
      }
    }
    obj <- list(tag = zm_tag, year = yr, n_pix = n, pw = pw, pd = pd)
    saveRDS(obj, cache); rm(comp, X); gc(verbose = FALSE)
    cat(sprintf("  %d predicted (%.1f min)\n", yr,
                as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  } else cat(sprintf("  %d from cache\n", yr))
  PW[, j] <- obj$pw; PD[, j] <- obj$pd
  rm(obj)
}

# ================================================================
# 4. SAME CONSTRAINED MODEL ON THE ZONE PROBABILITIES
# ================================================================

cat("\n[4/5] Constrained model on zone-model probabilities\n")
model_z <- model
oof_b <- file.path(PATHS$out_validation, "tables", "benchmark_oof.csv")
if (isTRUE(cfg$divide_by_prior) && file.exists(oof_b)) {
  o <- read_csv(oof_b, show_col_types = FALSE) |> filter(approach == "M3_zone_all")
  pr <- colMeans(as.matrix(o[, c("prob_water", "prob_mining", "prob_veg")]), na.rm = TRUE)
  model_z$prior <- setNames(pr / sum(pr), CLASS_LEVELS)
  cat("  class prior from the zone models' out-of-fold predictions (41):",
      paste(round(model_z$prior, 3), collapse = " / "), "\n")
} else cat("  class prior of 20 used (benchmark_oof.csv of 41 not found)\n")

A_list <- rep(list(model$A), Tn - 1)
zn_lev <- ZONE_ORDER
zmat <- function() matrix(0, length(zn_lev), Tr, dimnames = list(zn_lev, years_rep))
acc <- list(exp = zmat(), vit = zmat(), raw = zmat(), nat_exp = zmat(), nat_vit = zmat())
add_by_zone <- function(M, X, zn) {
  for (z in zn_lev) { i <- zn == z; if (any(i)) M[z, ] <- M[z, ] + colSums(X[i, , drop = FALSE], na.rm = TRUE) }
  M
}
chunks <- split(seq_len(n), ceiling(seq_len(n) / cfg$chunk_n))
for (ci in seq_along(chunks)) {
  rows <- chunks[[ci]]; nr <- length(rows); t0 <- Sys.time()
  pw  <- hmm_dec(PW[rows, , drop = FALSE])
  pm  <- pmax(hmm_dec(PD[rows, , drop = FALSE]) - pw, 0)
  has <- !is.na(pw)
  w   <- hmm_weights_raw(has, hmm_dec_count(ev$vc[rows, , drop = FALSE]), years, cfg)
  d   <- hmm_decode(pw, pm, w, model_z, A_list, rep_idx, cfg, viterbi = TRUE)
  p   <- 1 - matrix(d$G[, , 1], nr)
  zn  <- pix_zone[rows]
  acc$exp <- add_by_zone(acc$exp, p, zn)
  acc$vit <- add_by_zone(acc$vit, d$path != 1L, zn)
  acc$raw <- add_by_zone(acc$raw, raw_class(pw[, rep_idx, drop = FALSE],
                                            pm[, rep_idx, drop = FALSE]) <= 2L, zn)
  # national series per zone, from 20's per-pixel results (never-observed
  # pixels are not stored there: per-zone national values are a hair low)
  st <- matrix(as.integer(hp$state[rows, , drop = FALSE]), nr, Tr)
  acc$nat_exp <- add_by_zone(acc$nat_exp, hmm_dec(hp$pdist[rows, , drop = FALSE]), zn)
  acc$nat_vit <- add_by_zone(acc$nat_vit, st >= 2L, zn)
  rm(pw, pm, has, w, d, p, st); gc(verbose = FALSE)
  cat(sprintf("  chunk %d/%d (%.1f s)\n", ci, length(chunks),
              as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}

# ================================================================
# 5. TABLES AND FIGURE
# ================================================================

cat("\n[5/5] Tables and figure\n")
a20 <- read_csv(file.path(in_dir, "statistics", "hmm_area_by_year.csv"), show_col_types = FALSE)
a30 <- read_csv(file.path(out_dir, "statistics", "hmm_area_uncertainty_by_year.csv"),
                show_col_types = FALSE)
tab <- data.frame(year = years_rep,
                  zone_expected_ha    = colSums(acc$exp) * cell_ha,
                  zone_most_likely_ha = colSums(acc$vit) * cell_ha,
                  zone_raw_ha         = colSums(acc$raw) * cell_ha) |>
  left_join(a20 |> select(year, national_expected_ha = hmm_expected_ha,
                          national_most_likely_ha = hmm_most_likely_ha,
                          national_raw_ha = raw_maps_ha), by = "year") |>
  left_join(a30 |> select(year, ci95_lower_ha, ci95_upper_ha, ci95_halfwidth_pct), by = "year") |>
  mutate(diff_ha  = zone_expected_ha - national_expected_ha,
         diff_pct = 100 * diff_ha / national_expected_ha,
         inside_ci95 = zone_expected_ha >= ci95_lower_ha & zone_expected_ha <= ci95_upper_ha)
write_csv(tab |> mutate(across(where(is.double), ~ round(.x, 2))),
          file.path(out_dir, "statistics", "zone_model_sensitivity_by_year.csv"))

by_zone <- bind_rows(lapply(zn_lev, function(z) data.frame(
  zone = z, year = years_rep,
  zone_expected_ha = acc$exp[z, ] * cell_ha, national_expected_ha = acc$nat_exp[z, ] * cell_ha,
  zone_most_likely_ha = acc$vit[z, ] * cell_ha, national_most_likely_ha = acc$nat_vit[z, ] * cell_ha))) |>
  mutate(diff_pct = 100 * (zone_expected_ha - national_expected_ha) / pmax(national_expected_ha, 1))
write_csv(by_zone |> mutate(across(where(is.double), ~ round(.x, 2))),
          file.path(out_dir, "statistics", "zone_model_sensitivity_by_zone.csv"))

print(tab |> select(year, national_expected_ha, zone_expected_ha, diff_pct,
                    ci95_halfwidth_pct, inside_ci95), digits = 4, row.names = FALSE)
cat("\n  2019 by zone (expected ha):\n")
print(by_zone |> filter(year == max(years_rep)) |>
        select(zone, national_expected_ha, zone_expected_ha, diff_pct), digits = 4, row.names = FALSE)
cat(sprintf("\n  Zone-model series inside the 95%% interval of 30 in %d of %d years; ",
            sum(tab$inside_ci95, na.rm = TRUE), Tr))
cat(sprintf("largest difference %+.1f%% (%d)\n", tab$diff_pct[which.max(abs(tab$diff_pct))],
            tab$year[which.max(abs(tab$diff_pct))]))

kha <- function(x) x / 1000
lab_nat  <- "National model (20), 95% interval (30)"
lab_zone <- "Zone models (M3)"
fig_a <- ggplot(tab, aes(year)) + era_band() +
  geom_ribbon(aes(ymin = kha(ci95_lower_ha), ymax = kha(ci95_upper_ha)), fill = "#0072B2", alpha = 0.18) +
  geom_line(aes(y = kha(national_expected_ha), colour = lab_nat), linewidth = 1) +
  geom_line(aes(y = kha(zone_expected_ha), colour = lab_zone), linewidth = 1, linetype = "22") +
  geom_point(aes(y = kha(zone_expected_ha), colour = lab_zone), size = 1.6) +
  scale_colour_manual(values = setNames(c("#0072B2", "#D55E00"), c(lab_nat, lab_zone)), name = NULL) +
  labs(x = NULL, y = "Expected disturbed area in polygons (kha)") + theme_pub(12)
fig_b <- ggplot(tab, aes(year)) + era_band() +
  geom_ribbon(aes(ymin = -ci95_halfwidth_pct, ymax = ci95_halfwidth_pct), fill = "grey80") +
  geom_hline(yintercept = 0, colour = "grey40") +
  geom_line(aes(y = diff_pct), colour = "#D55E00", linewidth = 0.9) +
  geom_point(aes(y = diff_pct), colour = "#D55E00", size = 1.6) +
  labs(x = NULL, y = "Zone minus national (%)",
       subtitle = "Grey: 95% interval half-width of the national series (30)") + theme_pub(12)
save_fig(fig_a / fig_b + plot_layout(heights = c(2, 1)), plot_dir, "zone_vs_national.png", 8, 7)

cat(sprintf("\n35 complete in %.1f min\n",
            as.numeric(difftime(Sys.time(), start_time, units = "mins"))))