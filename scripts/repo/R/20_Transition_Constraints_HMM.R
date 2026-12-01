# ================================================================
# 20_Transition_Constraints_HMM.R
# ----------------------------------------------------------------
# Transition-constrained yearly maps 2000-2019 (replaces the backward
# rule of the old 20).
#
#   * Hidden Markov model (02_hmm_utils.R): states undisturbed, mining,
#     water; once disturbed, a pixel stays disturbed.
#   * Flicker shield: onset only where the raw majority class confirms
#     disturbance in 2 of the next 3 observed years.
#   * Evidence = class probabilities of 10, weighted by VALID_PIXEL_COUNT;
#     years without data are filled from the neighbours, not set to 0.
#   * One constant onset rate (neutral prior on timing), fitted by EM on
#     the polygon pixels.
#   * Later years (HMM_CONFIG$confirm_years, if predicted by 10) only
#     confirm late onsets; outputs cover the report years.
#
# Extent: the maps cover the bounding box of the mining polygons plus
# DOMAIN_BUFFER_M (00_config.R). Every observed pixel of that domain runs
# through the same fitted model (same transitions, gate and weights),
# inside AND outside the polygons.
# ALL AREA STATISTICS COUNT ONLY POLYGON PIXELS (cell centre in a polygon);
# hmm_area_outside_polygons.csv is a descriptive comparison only.
#
# Main numbers: hmm_expected_ha (sum of posterior P(disturbed)) per year.
# Maps: the most likely path (Viterbi).
#
# Outputs (PATHS$out_constrained)
#   models/hmm_model.rds, evidence_cache.rds, hmm_pixels.rds (for 25, 30)
#   predictions/prediction_{yr}_hmm.tif     1 Water, 2 Mining, 3 Vegetation
#                                           (NA = never observed)
#   predictions/hmm_class_stack.tif         the same, one layer per year
#   predictions/hmm_p_disturbed_stack.tif   posterior P(disturbed), percent
#   predictions/valid_count_stack.tif       VALID_PIXEL_COUNT (0 = gap)
#   predictions/onset_year.tif              onset on the most likely path
#   predictions/onset_q10|q50|q90.tif       onset quantiles (given disturbance)
#   predictions/onset_p_ever.tif            P(disturbed by 2019), percent
#   predictions/mining_polygon_mask.tif     1 = polygon pixel, 0 = outside
#   statistics/hmm_area_by_year.csv         inside polygons (MAIN)
#   statistics/hmm_area_outside_polygons.csv  domain outside the polygons
#   statistics/hmm_onset_vs_rule.csv
#   figures -> P5_RESULTS/figures/20_transitions/
# ================================================================

source("R/00_config.R")
source("R/01_utils.R")
source("R/02_hmm_utils.R")
pacman::p_load(terra, sf, dplyr, tidyr, readr, ggplot2, patchwork, jsonlite)
terraOptions(memfrac = 0.6, tempdir = tempdir())
setGDALconfig("GDAL_CACHEMAX", as.character(HMM_CONFIG$gdal_cache_mb))
start_time <- Sys.time()

cfg <- HMM_CONFIG
# cfg$year_weight    <- c(`2005` = 0.8)   # optional overrides go here
# cfg$decode_outside <- FALSE              # polygon pixels only (fast test run)

out_dir  <- PATHS$out_constrained
ensure_output_dirs(out_dir, subdirs = c("models", "predictions", "statistics"))
pred_out <- file.path(out_dir, "predictions")
plot_dir <- results_fig_dir("20_transitions")

cat("================================================================\n")
cat("20 - TRANSITION CONSTRAINTS (HMM)\n")
cat("================================================================\n")

# ================================================================
# 1. DOMAIN, POLYGON PIXELS AND THEIR EVIDENCE
# ================================================================

cat("\n[1/5] Domain, polygon pixels and evidence\n")
years_rep <- cfg$report_years
years     <- hmm_model_years(cfg)
rep_idx   <- match(years_rep, years)
Tn <- length(years); Tr <- length(years_rep)
cat(sprintf("  report years %d-%d; confirmation years: %s\n", min(years_rep), max(years_rep),
            if (length(setdiff(years, years_rep))) paste(setdiff(years, years_rep), collapse = ", ")
            else "none (predict 2020-2021 with 10; late onsets are under-counted)"))

ref_full <- rast(file.path(PATHS$national_predictions,
                           sprintf("prediction_%d.tif", PREDICT_CONFIG$base_year)))
geo <- hmm_domain(ref_full, cfg$domain_buffer_m)
n <- geo$n_pix; cell_ha <- geo$cell_ha
cat(sprintf("  domain: polygon bounding box + %.1f km = %d x %d cells (%.0f km x %.0f km)\n",
            geo$buffer_m / 1000, geo$nrow_dom, geo$ncol_dom,
            geo$ncol_dom * res(ref_full)[1] / 1000, geo$nrow_dom * res(ref_full)[2] / 1000))
cat(sprintf("  polygon pixels: %s (%.0f ha)\n", format(n, big.mark = ","), n * cell_ha))
writeRaster(geo$mask_dom, file.path(pred_out, "mining_polygon_mask.tif"), overwrite = TRUE,
            datatype = "INT1U", gdal = GDAL_OPTS)

nm      <- load_national_model()
ev_tag  <- paste(format(nm$created), n, paste(years, collapse = ","))
ev_path <- file.path(out_dir, "models", "evidence_cache.rds")
ev <- if (file.exists(ev_path)) readRDS(ev_path) else NULL
if (is.null(ev) || !identical(ev$tag, ev_tag) || !identical(ev$cells_full, geo$cells_full)) {
  ev <- hmm_extract_evidence(geo, years); ev$tag <- ev_tag; saveRDS(ev, ev_path)
} else cat("  polygon evidence loaded from cache\n")

# ================================================================
# 2. FIT (polygon pixels)
# ================================================================

cat("\n[2/5] Fit transitions on polygon pixels\n")
model <- list(years = years, report_years = years_rep, states = HMM_STATES,
              Q = hmm_emission(cfg),
              prior = if (isTRUE(cfg$divide_by_prior))
                hmm_prior_from_oof(file.path(PATHS$out_unconstrained, "metrics",
                                             "oof_predictions.csv")) else NULL,
              A = cfg$A_init, p0 = cfg$p0_init, cfg = cfg, evidence_tag = ev_tag)
set.seed(cfg$seed)
cand <- which(rowSums(ev$pw != as.raw(255)) >= 1)
fit_rows <- sort(sample(cand, min(cfg$fit_n, length(cand))))
L_fit <- hmm_build_L(hmm_dec(ev$pw[fit_rows, , drop = FALSE]),
                     hmm_dec(ev$pm[fit_rows, , drop = FALSE]),
                     hmm_weights(ev, fit_rows, cfg), model)
model <- hmm_fit(L_fit, model, cfg); rm(L_fit); gc(verbose = FALSE)
cat("\n  start distribution:\n"); print(round(model$p0, 4))
cat("  transitions (rows = from):\n"); print(round(model$A, 4))
saveRDS(model, file.path(out_dir, "models", "hmm_model.rds"))
jsonlite::write_json(model[c("years", "states", "Q", "prior", "A", "p0", "loglik_trace")],
                     file.path(out_dir, "models", "hmm_model.json"),
                     auto_unbox = TRUE, pretty = TRUE, digits = 6)

# ================================================================
# 3. DECODE THE DOMAIN IN ROW BLOCKS
# ================================================================

cat("\n[3/5] Decoding the domain\n")
A_list <- rep(list(model$A), Tn - 1)
yrs_chr <- as.character(years_rep)

# polygon-pixel results (for 25, 30 and the tables)
state   <- matrix(as.raw(0),   n, Tr, dimnames = list(NULL, years_rep))
pdist   <- matrix(as.raw(255), n, Tr, dimnames = list(NULL, years_rep))
onset_q <- matrix(NA_real_, n, 3, dimnames = list(NULL, c("q10", "q50", "q90")))
p_ever <- onset_vit <- rule_maj <- rep(NA_real_, n)
n_obs_years <- integer(n)
z <- function() numeric(Tr)
acc <- list(exp_obs = z(), exp_gap = z(), n_gap = z(), var_pix = z(), vit = z(),
            raw = z(), ever = z(), blocked = z())
out_acc <- list(n_obs = z(), raw = z(), vit = z(), exp = z(), n_cells = 0)

W <- list(
  cls   = hmm_writer(geo, file.path(pred_out, "hmm_class_stack.tif"), yrs_chr, "INT1U"),
  pd    = hmm_writer(geo, file.path(pred_out, "hmm_p_disturbed_stack.tif"), yrs_chr, "INT1U"),
  vc    = hmm_writer(geo, file.path(pred_out, "valid_count_stack.tif"), yrs_chr, "INT1U"),
  onset = hmm_writer(geo, file.path(pred_out, "onset_year.tif"), "onset_year", "INT2U"),
  q10   = hmm_writer(geo, file.path(pred_out, "onset_q10.tif"), "onset_q10", "INT2U"),
  q50   = hmm_writer(geo, file.path(pred_out, "onset_q50.tif"), "onset_q50", "INT2U"),
  q90   = hmm_writer(geo, file.path(pred_out, "onset_q90.tif"), "onset_q90", "INT2U"),
  pever = hmm_writer(geo, file.path(pred_out, "onset_p_ever.tif"), "onset_p_ever", "INT1U"))

src    <- hmm_open_sources(geo, years)
blocks <- hmm_row_blocks(geo, cfg$read_cells)
cat(sprintf("  %d row blocks of %d rows\n", nrow(blocks), blocks$nrows[1]))
t_start <- Sys.time()
for (bi in seq_len(nrow(blocks))) {
  row <- blocks$row[bi]; nrows <- blocks$nrows[bi]
  eb  <- hmm_read_block(src, geo, row, nrows)
  nb  <- nrow(eb$pw)
  has <- !is.na(eb$pw)
  w   <- hmm_weights_raw(has, eb$cnt, years, cfg)
  rc  <- raw_class(eb$pw, eb$pm)                         # 1 W, 2 M, 3 V
  obs <- !is.na(rc) & w > 0
  obs_rep  <- obs[, rep_idx, drop = FALSE]
  rdist    <- rc[, rep_idx, drop = FALSE] <= 2L          # raw disturbed (NA = no data)
  seen_rep <- rowSums(has[, rep_idx, drop = FALSE]) > 0  # observed at least once
  pol <- hmm_block_polygon(geo, row, nrows)
  inside <- logical(nb); inside[pol$pos] <- TRUE
  # Same model for all pixels. Polygon pixels always run (never-observed
  # ones count as gaps, as in 25/30); outside pixels run if observed.
  run  <- inside | (cfg$decode_outside & seen_rep)
  path <- matrix(NA_integer_, nb, Tr); pd <- matrix(NA_real_, nb, Tr)
  cdf  <- matrix(NA_real_, nb, Tr); allow <- matrix(TRUE, nb, Tr)
  oq   <- matrix(NA_real_, nb, 3); pe <- rep(NA_real_, nb); ov <- rep(NA_real_, nb)
  run_i <- which(run)
  for (i in split(run_i, ceiling(seq_along(run_i) / cfg$chunk_n))) {
    d  <- hmm_decode(eb$pw[i, , drop = FALSE], eb$pm[i, , drop = FALSE],
                     w[i, , drop = FALSE], model, A_list, rep_idx, cfg)
    gU <- matrix(d$G[, , 1], length(i))                    # keeps 1-pixel chunks a matrix
    on <- hmm_onset(gU, years_rep)
    path[i, ] <- d$path; pd[i, ] <- 1 - gU
    cdf[i, ] <- on$cdf; allow[i, ] <- d$allow
    oq[i, ] <- on$q; pe[i] <- on$p_ever; ov[i] <- path_onset(d$path, years_rep)
    rm(d, on, gU)
  }

  # ---- polygon pixels: statistics (never-observed pixels included as
  #      gaps, exactly as in 30) and per-pixel results
  P <- pol$pos
  if (length(P)) {
    pdP <- pd[P, , drop = FALSE]; oP <- obs_rep[P, , drop = FALSE]
    acc$exp_obs <- acc$exp_obs + colSums(pdP * oP)
    acc$exp_gap <- acc$exp_gap + colSums(pdP * !oP)
    acc$n_gap   <- acc$n_gap   + colSums(!oP)
    acc$var_pix <- acc$var_pix + colSums(pdP * (1 - pdP))
    acc$vit     <- acc$vit     + colSums(path[P, , drop = FALSE] != 1L)
    acc$raw     <- acc$raw     + colSums(rdist[P, , drop = FALSE], na.rm = TRUE)
    acc$ever    <- acc$ever    + colSums(cdf[P, , drop = FALSE])
    acc$blocked <- acc$blocked + colSums(!allow[P, , drop = FALSE])
    ix <- pol$idx
    state[ix, ] <- as.raw(path[P, , drop = FALSE]); pdist[ix, ] <- hmm_enc(pdP)
    onset_q[ix, ] <- oq[P, , drop = FALSE]; p_ever[ix] <- pe[P]; onset_vit[ix] <- ov[P]
    rule_maj[ix] <- rule_onset(rdist[P, , drop = FALSE], years_rep)
    n_obs_years[ix] <- rowSums(has[P, rep_idx, drop = FALSE])
  }

  # ---- outside the polygons: descriptive comparison only
  O <- which(!inside & seen_rep)
  if (length(O)) {
    out_acc$n_obs <- out_acc$n_obs + colSums(obs_rep[O, , drop = FALSE])
    out_acc$raw   <- out_acc$raw + colSums(rdist[O, , drop = FALSE], na.rm = TRUE)
    out_acc$vit   <- out_acc$vit + colSums(path[O, , drop = FALSE] != 1L, na.rm = TRUE)
    out_acc$exp   <- out_acc$exp + colSums(pd[O, , drop = FALSE], na.rm = TRUE)
    out_acc$n_cells <- out_acc$n_cells + length(O)
  }

  # ---- maps: never-observed pixels are NA
  path[!seen_rep, ] <- NA; pd[!seen_rep, ] <- NA
  ov[!seen_rep] <- NA; oq[!seen_rep, ] <- NA; pe[!seen_rep] <- NA
  cls <- matrix(unname(HMM_TO_CLASS[path]), nb, Tr)
  vc  <- pmin(round(eb$cnt[, rep_idx, drop = FALSE]), 254)
  vc[!has[, rep_idx, drop = FALSE]] <- 0
  vc[!seen_rep, ] <- NA
  hmm_write_block(W$cls, cls, row, nrows)
  hmm_write_block(W$pd, pct(pd), row, nrows)
  hmm_write_block(W$vc, vc, row, nrows)
  hmm_write_block(W$onset, ov, row, nrows)
  hmm_write_block(W$q10, oq[, 1], row, nrows)
  hmm_write_block(W$q50, oq[, 2], row, nrows)
  hmm_write_block(W$q90, oq[, 3], row, nrows)
  hmm_write_block(W$pever, pct(pe), row, nrows)

  rm(eb, has, w, rc, obs, obs_rep, rdist, path, pd, cdf, allow, oq, pe, ov, cls, vc)
  gc(verbose = FALSE)
  if (bi %% 5 == 0 || bi == nrow(blocks)) {
    el <- as.numeric(difftime(Sys.time(), t_start, units = "mins"))
    cat(sprintf("  block %d/%d, %.1f min, about %.0f min left\n", bi, nrow(blocks), el,
                el / bi * (nrow(blocks) - bi)))
  }
}
for (r in W) writeStop(r)
hmm_close_sources(src)

never_obs <- n_obs_years == 0
state[never_obs, ] <- as.raw(0); pdist[never_obs, ] <- as.raw(255)
onset_q[never_obs, ] <- NA; p_ever[never_obs] <- NA; onset_vit[never_obs] <- NA

saveRDS(list(tag = ev_tag, years = years_rep, cells_full = geo$cells_full,
             state = state, pdist = pdist, n_obs_years = n_obs_years,
             onset_year = onset_vit, onset_q = onset_q, p_ever = p_ever,
             rule_majority = rule_maj),
        file.path(out_dir, "models", "hmm_pixels.rds"))

# One file per year (read by 45, 45a, 50, 60, 61, 70)
stk <- rast(file.path(pred_out, "hmm_class_stack.tif"))
for (j in seq_len(Tr))
  writeRaster(stk[[j]], file.path(pred_out, sprintf("prediction_%d_hmm.tif", years_rep[j])),
              overwrite = TRUE, datatype = "INT1U", NAflag = 255, gdal = GDAL_OPTS)
rm(stk)

# ================================================================
# 4. TABLES (inside the polygons)
# ================================================================

cat("\n[4/5] Tables\n")
cum_ha <- function(o) vapply(years_rep, function(y) sum(o <= y, na.rm = TRUE), numeric(1)) * cell_ha
area_tbl <- data.frame(
  year                  = years_rep,
  gap_share             = acc$n_gap / n,
  hmm_expected_ha       = (acc$exp_obs + acc$exp_gap) * cell_ha,   # MAIN NUMBER
  hmm_gaps_as_undisturbed_ha = acc$exp_obs * cell_ha,
  hmm_gaps_as_disturbed_ha   = (acc$exp_obs + acc$n_gap) * cell_ha,
  hmm_most_likely_ha    = acc$vit * cell_ha,
  raw_maps_ha           = acc$raw * cell_ha,
  hmm_ever_disturbed_ha = acc$ever * cell_ha,
  rule_2of3_ever_ha     = cum_ha(rule_maj),
  onsets_blocked_share  = acc$blocked / n)
old20 <- file.path(out_dir, "statistics", "area_within_mining_polygons.csv")
if (file.exists(old20)) {
  o <- read_csv(old20, show_col_types = FALSE) |>
    filter(class %in% HMM_TO_CLASS[c("M", "W")], stage == "shrinking") |>
    group_by(year) |> summarise(old20_constrained_ha = sum(area_ha_inside), .groups = "drop")
  area_tbl <- left_join(area_tbl, o, by = "year")
}
write_csv(area_tbl |> mutate(across(-year, ~ round(.x, 3))),
          file.path(out_dir, "statistics", "hmm_area_by_year.csv"))

outside_tbl <- data.frame(
  year = years_rep,
  observed_cells = out_acc$n_obs,
  raw_maps_ha = out_acc$raw * cell_ha,
  hmm_most_likely_ha = out_acc$vit * cell_ha,
  hmm_expected_ha = out_acc$exp * cell_ha,
  domain_cells_outside = out_acc$n_cells)
write_csv(outside_tbl |> mutate(across(-year, ~ round(.x, 3))),
          file.path(out_dir, "statistics", "hmm_area_outside_polygons.csv"))

both <- !is.na(onset_vit) & !is.na(rule_maj)
onset_tbl <- data.frame(
  hmm_ever_ha = sum(!is.na(onset_vit)) * cell_ha,
  rule_ever_ha = sum(!is.na(rule_maj)) * cell_ha,
  rule_only_ha = sum(is.na(onset_vit) & !is.na(rule_maj)) * cell_ha,
  hmm_only_ha  = sum(!is.na(onset_vit) & is.na(rule_maj)) * cell_ha,
  disturbed_last_year_raw_ha = tail(area_tbl$raw_maps_ha, 1),
  same_onset_year = mean(onset_vit[both] == rule_maj[both]),
  onset_within_1yr = mean(abs(onset_vit[both] - rule_maj[both]) <= 1))
write_csv(onset_tbl, file.path(out_dir, "statistics", "hmm_onset_vs_rule.csv"))
cat("  inside the polygons:\n")
print(area_tbl |> select(year, raw_maps_ha, hmm_expected_ha, hmm_most_likely_ha,
                         hmm_gaps_as_undisturbed_ha, hmm_gaps_as_disturbed_ha,
                         any_of("old20_constrained_ha")), digits = 4, row.names = FALSE)
print(onset_tbl, digits = 3, row.names = FALSE)
cat("  outside the polygons (domain, descriptive):\n")
print(outside_tbl |> select(year, raw_maps_ha, hmm_most_likely_ha, hmm_expected_ha),
      digits = 4, row.names = FALSE)

# ================================================================
# 5. FIGURES
# ================================================================

cat("\n[5/5] Figures\n")
kha <- function(x) x / 1000
lines_df <- area_tbl |>
  select(year, `Constrained (expected)` = hmm_expected_ha,
         `Constrained (most likely path)` = hmm_most_likely_ha,
         `Raw yearly maps (10)` = raw_maps_ha,
         any_of(c(`Old backward rule` = "old20_constrained_ha"))) |>
  pivot_longer(-year, names_to = "series", values_to = "ha")
fig1 <- ggplot() +
  era_band() +
  geom_ribbon(data = area_tbl, aes(year, ymin = kha(hmm_gaps_as_undisturbed_ha),
                                   ymax = kha(hmm_gaps_as_disturbed_ha)), fill = "grey80") +
  geom_line(data = lines_df, aes(year, kha(ha), colour = series), linewidth = 0.7) +
  scale_colour_manual(values = c("Constrained (expected)" = "#0072B2",
                                 "Constrained (most likely path)" = "#56B4E9",
                                 "Raw yearly maps (10)" = "grey45",
                                 "Old backward rule" = "#D55E00"), name = NULL) +
  labs(x = NULL, y = "Disturbed area in polygons (kha)",
       subtitle = "Inside the polygons. Grey band: data gaps counted as undisturbed / disturbed") +
  theme_pub()
fig2 <- area_tbl |>
  select(year, `Constrained model` = hmm_ever_disturbed_ha, `2-of-3 rule` = rule_2of3_ever_ha) |>
  pivot_longer(-year, names_to = "method", values_to = "ha") |>
  ggplot(aes(year, kha(ha), colour = method)) + geom_line(linewidth = 0.7) +
  scale_colour_manual(values = c(`Constrained model` = "#0072B2", `2-of-3 rule` = "#009E73"),
                      name = NULL) +
  labs(x = NULL, y = "Ever disturbed by year (kha)") + theme_pub()
fig3 <- outside_tbl |>
  select(year, `Raw yearly maps (10)` = raw_maps_ha,
         `Constrained (most likely path)` = hmm_most_likely_ha) |>
  pivot_longer(-year, names_to = "series", values_to = "ha") |>
  ggplot(aes(year, kha(ha), colour = series)) + era_band() + geom_line(linewidth = 0.7) +
  scale_colour_manual(values = c("Raw yearly maps (10)" = "grey45",
                                 "Constrained (most likely path)" = "#56B4E9"), name = NULL) +
  labs(x = NULL, y = "Mining + water outside polygons (kha)",
       subtitle = sprintf("Domain outside the polygons (bounding box + %.0f km), descriptive only",
                          geo$buffer_m / 1000)) + theme_pub()
save_fig(fig1 / fig2 / fig3, plot_dir, "area_by_year.png", 8, 11)

cat(sprintf("\n20 complete in %.1f min. Next: 25 (corrected rates), 30 (uncertainty)\n",
            as.numeric(difftime(Sys.time(), start_time, units = "mins"))))
