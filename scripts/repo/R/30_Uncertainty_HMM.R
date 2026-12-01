# ================================================================
# 30_Uncertainty_HMM.R
# ----------------------------------------------------------------
# Uncertainty of the constrained time series of 20, per pixel and per
# year. Each of the 5 ensemble forests of 10 is run through the same
# fitted HMM (same gate, weights and transitions). For a pixel and year
# with member posteriors p_m = P(disturbed):
#
#   within  = mean_m p_m (1 - p_m)   ambiguity left after combining all
#                                    years (weak/missing evidence)
#   between = var_m(p_m)             disagreement between the forests
#   total   = within + between       = pbar (1 - pbar)
#
# Area per year: expected area with
#   SD between forests (coherent model error, dominant) and
#   SD within (pixel ambiguity, assumes independent pixels),
#   plus bounds for data gaps (all undisturbed / all disturbed).
# Errors shared by all forests (training labels, sensor shift) are not
# included: treat the interval as a lower bound (25 estimates that
# systematic part).
#
# Only polygon pixels are used (all statistics are inside the polygons).
# Rasters are on the domain grid of 20 and NA outside the polygons;
# probabilities and SDs are in percent.
#
# Outputs (PATHS$out_uncertainty):
#   statistics/hmm_area_uncertainty_by_year.csv     main uncertainty table
#   statistics/hmm_pixel_uncertainty_by_year.csv    all / ever-disturbed / near onset
#   statistics/hmm_uncertainty_by_valid_count.csv
#   statistics/hmm_noise_by_year.csv                flicker of raw maps vs constrained
#   predictions/unc_p_mean_stack.tif, unc_sd_total|within|between_stack.tif (percent)
#   predictions/onset_mix_q10|q50|q90.tif, onset_mix_width.tif, onset_n_members.tif
#   figures -> P5_RESULTS/figures/30_uncertainty/
# ================================================================

source("R/00_config.R")
source("R/01_utils.R")
source("R/02_hmm_utils.R")
pacman::p_load(terra, sf, dplyr, tidyr, readr, ggplot2, patchwork, parallel)
terraOptions(memfrac = 0.6, tempdir = tempdir())
start_time <- Sys.time()

PREDICT_CHUNK <- 400000
N_THREADS <- max(1L, detectCores() - 1L)
in_dir   <- PATHS$out_constrained
out_dir  <- PATHS$out_uncertainty
ensure_output_dirs(out_dir, subdirs = c("predictions", "statistics", "member_probs"))
pred_out <- file.path(out_dir, "predictions")
plot_dir <- results_fig_dir("30_uncertainty")

cat("================================================================\n")
cat("30 - UNCERTAINTY OF THE CONSTRAINED TIME SERIES\n")
cat("================================================================\n")

# ================================================================
# 1. INPUTS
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
A_list <- rep(list(model$A), Tn - 1)

# ================================================================
# 2. MEMBER PROBABILITIES AT POLYGON PIXELS (cached per year)
# ================================================================

cat("\n[1/4] Ensemble member probabilities\n")
nm <- load_national_model(); feats <- nm$features; models <- nm$models
n_mem <- length(models)
model_tag <- paste(format(nm$created), n_mem, paste(feats, collapse = ","))
PW <- lapply(seq_len(n_mem), function(m) matrix(as.raw(255), n, Tn))
PD <- lapply(seq_len(n_mem), function(m) matrix(as.raw(255), n, Tn))
for (j in seq_len(Tn)) {
  yr <- years[j]
  cache <- file.path(out_dir, "member_probs", sprintf("member_probs_%d.rds", yr))
  obj <- if (file.exists(cache)) readRDS(cache) else NULL
  if (is.null(obj) || !identical(obj$tag, model_tag) || obj$n_pix != n) {
    cp <- sprintf(NATIONAL_CONFIG$year_composite_fmt, yr)
    if (!file.exists(cp)) { cat(sprintf("  %d: no composite (gap)\n", yr)); next }
    t0 <- Sys.time()
    comp <- rast(cp); names(comp) <- BAND_NAMES
    X  <- clip_bands_to_limits(terra::extract(comp[[feats]], geo$cells_full))
    ok <- which(stats::complete.cases(X))
    pw <- pd <- matrix(as.raw(255), n, n_mem)
    for (s in seq(1, length(ok), by = PREDICT_CHUNK)) {
      ch <- ok[s:min(s + PREDICT_CHUNK - 1, length(ok))]
      for (m in seq_len(n_mem)) {
        p <- align_probs(predict(models[[m]], X[ch, , drop = FALSE],
                                 num.threads = N_THREADS, verbose = FALSE)$predictions)
        pw[ch, m] <- hmm_enc(p[, "1"]); pd[ch, m] <- hmm_enc(p[, "1"] + p[, "2"])
      }
    }
    obj <- list(tag = model_tag, year = yr, n_pix = n, pw = pw, pd = pd)
    saveRDS(obj, cache); rm(comp, X); gc(verbose = FALSE)
    cat(sprintf("  %d predicted (%.1f min)\n", yr,
                as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  } else cat(sprintf("  %d from cache\n", yr))
  for (m in seq_len(n_mem)) { PW[[m]][, j] <- obj$pw[, m]; PD[[m]][, j] <- obj$pd[, m] }
  rm(obj)
}

# ================================================================
# 3. MEMBER POSTERIORS AND NOISE
# ================================================================

cat("\n[2/4] Member posteriors\n")
p_mean <- sd_within <- sd_between <- matrix(as.raw(255), n, Tr)
mix_q <- matrix(NA_real_, n, 3, dimnames = list(NULL, c("q10", "q50", "q90")))
mix_p_ever <- rep(NA_real_, n); n_mem_dist <- rep(NA_integer_, n)
z <- function() numeric(Tr)
area_m <- matrix(0, n_mem, Tr)
acc <- list(within = z(), pbar_obs = z(), n_gap = z(), spikes = z(), spike_base = z(),
            disagree = z(), n_cmp = z())
cb_rows <- list()

chunks <- split(seq_len(n), ceiling(seq_len(n) / cfg$chunk_n))
for (ci in seq_along(chunks)) {
  rows <- chunks[[ci]]; nr <- length(rows); t0 <- Sys.time()
  w <- hmm_weights(ev, rows, cfg)
  s1 <- s2 <- wi <- Fsum <- matrix(0, nr, Tr); med_m <- matrix(NA_real_, nr, n_mem)
  for (m in seq_len(n_mem)) {
    pw <- hmm_dec(PW[[m]][rows, , drop = FALSE])
    pm <- pmax(hmm_dec(PD[[m]][rows, , drop = FALSE]) - pw, 0)
    d  <- hmm_decode(pw, pm, w, model, A_list, rep_idx, cfg, viterbi = FALSE)
    gU <- matrix(d$G[, , 1], nr)
    p  <- 1 - gU
    s1 <- s1 + p; s2 <- s2 + p^2; wi <- wi + p * (1 - p)
    area_m[m, ] <- area_m[m, ] + colSums(p)
    on <- hmm_onset(gU, years_rep)
    Fsum <- Fsum + on$cdf
    med_m[, m] <- hmm_first_year(on$cdf, years_rep, 0.5)
    rm(pw, pm, d, gU, p, on)
  }
  pbar <- s1 / n_mem; within <- pmax(wi / n_mem, 0); between <- pmax(s2 / n_mem - pbar^2, 0)
  p_mean[rows, ] <- hmm_enc(pbar)
  sd_within[rows, ] <- hmm_enc(sqrt(within)); sd_between[rows, ] <- hmm_enc(sqrt(between))
  mo <- hmm_onset(1 - Fsum / n_mem, years_rep)
  mix_q[rows, ] <- mo$q; mix_p_ever[rows] <- mo$p_ever
  n_mem_dist[rows] <- rowSums(!is.na(med_m))

  obs <- w[, rep_idx, drop = FALSE] > 0
  cnt <- hmm_dec_count(ev$vc[rows, rep_idx, drop = FALSE])
  acc$within   <- acc$within   + colSums(within)
  acc$pbar_obs <- acc$pbar_obs + colSums(pbar * obs)
  acc$n_gap    <- acc$n_gap    + colSums(!obs)
  for (t in seq_len(Tr)) {
    mm <- rowsum(cbind(n = 1, within = within[, t], between = between[, t]),
                 count_bin(cnt[, t], obs[, t]))
    cb_rows[[length(cb_rows) + 1]] <- data.frame(year = years_rep[t], bin = rownames(mm),
                                                 mm, row.names = NULL)
  }
  # Noise: raw yearly maps of 10 vs constrained path of 20
  rdist <- raw_class(hmm_dec(ev$pw[rows, rep_idx, drop = FALSE]),
                     hmm_dec(ev$pm[rows, rep_idx, drop = FALSE])) <= 2L
  st <- matrix(as.integer(hp$state[rows, , drop = FALSE]), nr, Tr)
  hdist <- st >= 2L; hdist[st == 0L] <- NA
  if (Tr > 2) for (t in 2:(Tr - 1)) {
    base <- !is.na(rdist[, t - 1]) & !is.na(rdist[, t]) & !is.na(rdist[, t + 1]) &
      rdist[, t - 1] == rdist[, t + 1]
    acc$spikes[t]     <- acc$spikes[t] + sum(base & rdist[, t] != rdist[, t - 1])
    acc$spike_base[t] <- acc$spike_base[t] + sum(base)
  }
  dis <- rdist != hdist
  acc$disagree <- acc$disagree + colSums(dis, na.rm = TRUE)
  acc$n_cmp    <- acc$n_cmp + colSums(!is.na(dis))
  rm(s1, s2, wi, Fsum, pbar, within, between, w, obs, cnt, rdist, st, hdist, dis)
  gc(verbose = FALSE)
  cat(sprintf("  chunk %d/%d (%.1f s)\n", ci, length(chunks),
              as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
never_obs <- hp$n_obs_years == 0
p_mean[never_obs, ] <- sd_within[never_obs, ] <- sd_between[never_obs, ] <- as.raw(255)
mix_q[never_obs, ] <- NA; mix_p_ever[never_obs] <- NA; n_mem_dist[never_obs] <- NA

# ================================================================
# 4. TABLES
# ================================================================

cat("\n[3/4] Tables\n")
mean_ha <- colMeans(area_m) * cell_ha
sd_b <- apply(area_m, 2, stats::sd) * cell_ha
sd_w <- sqrt(acc$within) * cell_ha
sd_t <- sqrt(sd_b^2 + sd_w^2)
area_tbl <- data.frame(
  year = years_rep, era = era_of(years_rep), gap_share = acc$n_gap / n,
  expected_ha = mean_ha, sd_between_ha = sd_b, sd_within_ha = sd_w, sd_total_ha = sd_t,
  ci95_lower_ha = pmax(mean_ha - 1.96 * sd_t, 0), ci95_upper_ha = mean_ha + 1.96 * sd_t,
  ci95_halfwidth_pct = 100 * 1.96 * sd_t / mean_ha,
  member_min_ha = apply(area_m, 2, min) * cell_ha, member_max_ha = apply(area_m, 2, max) * cell_ha,
  gaps_as_undisturbed_ha = acc$pbar_obs * cell_ha,
  gaps_as_disturbed_ha = (acc$pbar_obs + acc$n_gap) * cell_ha) |>
  mutate(gap_range_pct = 100 * (gaps_as_disturbed_ha - gaps_as_undisturbed_ha) / expected_ha,
         dominant_source = ifelse(gap_range_pct / 2 > ci95_halfwidth_pct, "data gaps", "forests"))
for (m in seq_len(n_mem)) area_tbl[[sprintf("member%d_ha", m)]] <- area_m[m, ] * cell_ha
write_csv(area_tbl |> mutate(across(where(is.numeric) & !year, ~ round(.x, 3))),
          file.path(out_dir, "statistics", "hmm_area_uncertainty_by_year.csv"))

ever_px <- which(!is.na(mix_p_ever) & mix_p_ever >= 0.5)
on_med  <- mix_q[ever_px, "q50"]
pix_tbl <- bind_rows(lapply(seq_len(Tr), function(j) {
  vw <- hmm_dec(sd_within[, j])^2; vb <- hmm_dec(sd_between[, j])^2
  sets <- list(all_pixels = seq_len(n), ever_disturbed = ever_px,
               near_onset = ever_px[!is.na(on_med) & abs(years_rep[j] - on_med) <= 2])
  bind_rows(lapply(names(sets), function(s) { i <- sets[[s]]
    data.frame(year = years_rep[j], subset = s, n_pixels = length(i),
               sd_within = sqrt(mean(vw[i], na.rm = TRUE)),
               sd_between = sqrt(mean(vb[i], na.rm = TRUE)),
               sd_total = sqrt(mean(vw[i] + vb[i], na.rm = TRUE))) }))
})) |> mutate(era = era_of(year))
write_csv(pix_tbl, file.path(out_dir, "statistics", "hmm_pixel_uncertainty_by_year.csv"))

cb <- bind_rows(cb_rows) |> group_by(year, bin) |>
  summarise(across(c(n, within, between), sum), .groups = "drop") |> mutate(era = era_of(year))
write_csv(cb, file.path(out_dir, "statistics", "hmm_uncertainty_by_valid_count.csv"))

noise_tbl <- data.frame(year = years_rep, era = era_of(years_rep),
                        spike_share = ifelse(acc$spike_base > 0, acc$spikes / acc$spike_base, NA),
                        raw_vs_constrained_disagree = acc$disagree / pmax(acc$n_cmp, 1))
write_csv(noise_tbl, file.path(out_dir, "statistics", "hmm_noise_by_year.csv"))

print(area_tbl |> select(year, expected_ha, ci95_lower_ha, ci95_upper_ha, ci95_halfwidth_pct,
                         gaps_as_undisturbed_ha, gaps_as_disturbed_ha, dominant_source),
      digits = 4, row.names = FALSE)
print(pix_tbl |> group_by(subset, era) |>
        summarise(sd_total = sqrt(mean(sd_total^2, na.rm = TRUE)), .groups = "drop"), digits = 3)

# ================================================================
# 5. RASTERS AND FIGURES
# ================================================================

cat("\n[4/4] Rasters and figures\n")
yrs_chr <- as.character(years_rep)
pmd <- hmm_dec(p_mean)
write_cells_stack(pct(pmd), file.path(pred_out, "unc_p_mean_stack.tif"), geo, yrs_chr, "INT1U")
write_cells_stack(pct(sqrt(pmd * (1 - pmd))), file.path(pred_out, "unc_sd_total_stack.tif"),
                  geo, yrs_chr, "INT1U")
rm(pmd)
write_cells_stack(pct(hmm_dec(sd_within)), file.path(pred_out, "unc_sd_within_stack.tif"),
                  geo, yrs_chr, "INT1U")
write_cells_stack(pct(hmm_dec(sd_between)), file.path(pred_out, "unc_sd_between_stack.tif"),
                  geo, yrs_chr, "INT1U")
singles <- list(onset_mix_q10 = list(mix_q[, 1], "INT2U"), onset_mix_q50 = list(mix_q[, 2], "INT2U"),
                onset_mix_q90 = list(mix_q[, 3], "INT2U"),
                onset_mix_width = list(mix_q[, 3] - mix_q[, 1], "INT1U"),
                onset_n_members = list(n_mem_dist, "INT1U"))
for (k in names(singles))
  write_cells_stack(cbind(singles[[k]][[1]]), file.path(pred_out, paste0(k, ".tif")),
                    geo, k, singles[[k]][[2]])

kha <- function(x) x / 1000
mem_long <- area_tbl |> select(year, matches("^member[0-9]+_ha$")) |>
  pivot_longer(-year, names_to = "member", values_to = "ha")
fig_a <- ggplot(area_tbl, aes(year)) + era_band() +
  geom_ribbon(aes(ymin = kha(gaps_as_undisturbed_ha), ymax = kha(gaps_as_disturbed_ha),
                  fill = "Data-gap bounds")) +
  geom_ribbon(aes(ymin = kha(ci95_lower_ha), ymax = kha(ci95_upper_ha),
                  fill = "95% interval (forests + pixels)"), alpha = 0.8) +
  geom_line(data = mem_long, aes(year, kha(ha), group = member), colour = "#0072B2",
            linewidth = 0.25, alpha = 0.6) +
  geom_line(aes(y = kha(expected_ha)), colour = "#0072B2", linewidth = 0.8) +
  scale_fill_manual(values = c("Data-gap bounds" = "grey80",
                               "95% interval (forests + pixels)" = "#9ecae1"), name = NULL) +
  labs(x = NULL, y = "Disturbed area in polygons (kha)",
       subtitle = "Thin lines: the 5 forests through the same constrained model") + theme_pub()
save_fig(fig_a, plot_dir, "area_uncertainty.png", 8, 5)

fig_b <- pix_tbl |>
  mutate(subset = recode(subset, all_pixels = "All polygon pixels",
                         ever_disturbed = "Ever-disturbed pixels",
                         near_onset = "Ever-disturbed, +-2 yr of onset")) |>
  ggplot(aes(year, sd_total, colour = subset)) + era_band() +
  geom_line(linewidth = 0.7, na.rm = TRUE) + geom_point(size = 1.1, na.rm = TRUE) +
  scale_colour_manual(values = c("All polygon pixels" = "grey50",
                                 "Ever-disturbed pixels" = "#0072B2",
                                 "Ever-disturbed, +-2 yr of onset" = "#D55E00"), name = NULL) +
  labs(x = NULL, y = "Pixel SD of P(disturbed)") + theme_pub()
fig_c <- area_tbl |>
  select(year, `Forests: 95% CI half-width` = ci95_halfwidth_pct,
         `Data gaps: full range` = gap_range_pct) |>
  pivot_longer(-year, names_to = "source", values_to = "pct") |>
  ggplot(aes(year, pct, colour = source)) + era_band(ymin = 0) +
  geom_line(linewidth = 0.7) + geom_point(size = 1.2) +
  scale_y_sqrt(breaks = c(0, 1, 5, 10, 25, 50, 100, 150)) +
  scale_colour_manual(values = c(`Forests: 95% CI half-width` = "#0072B2",
                                 `Data gaps: full range` = "#D55E00"), name = NULL) +
  labs(x = NULL, y = "% of expected area (sqrt scale)") + theme_pub()
save_fig(fig_b / fig_c, plot_dir, "uncertainty_pixels_and_sources.png", 8, 8)

fig_d <- cb |> group_by(era, bin) |>
  summarise(Within = sum(within) / sum(n), Between = sum(between) / sum(n), .groups = "drop") |>
  mutate(bin = factor(bin, levels = COUNT_LEVELS)) |>
  pivot_longer(c(Within, Between), names_to = "component", values_to = "v") |>
  ggplot(aes(bin, v, fill = component)) + geom_col(width = 0.75) + facet_wrap(~ era) +
  scale_fill_manual(values = c(Within = "#0072B2", Between = "#E69F00"), name = NULL) +
  labs(x = "Valid observations in the composite", y = "Mean pixel variance of P(disturbed)") +
  theme_pub() + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig_e <- noise_tbl |>
  select(year, `Single-year flicker in raw maps` = spike_share,
         `Raw map differs from constrained` = raw_vs_constrained_disagree) |>
  pivot_longer(-year, names_to = "what", values_to = "share") |>
  ggplot(aes(year, share, colour = what)) + era_band() +
  geom_line(linewidth = 0.6, na.rm = TRUE) + geom_point(size = 1.1, na.rm = TRUE) +
  scale_y_continuous(labels = scales::percent) +
  scale_colour_manual(values = c(`Single-year flicker in raw maps` = "grey30",
                                 `Raw map differs from constrained` = "#0072B2"), name = NULL) +
  labs(x = NULL, y = "Share of observed pixels") + theme_pub()
save_fig(fig_d / fig_e, plot_dir, "uncertainty_count_and_noise.png", 8, 8)

cat(sprintf("\n30 complete in %.1f min\n",
            as.numeric(difftime(Sys.time(), start_time, units = "mins"))))
