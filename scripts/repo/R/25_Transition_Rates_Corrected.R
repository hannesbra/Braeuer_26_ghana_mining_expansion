# ================================================================
# 25_Transition_Rates_Corrected.R
# ----------------------------------------------------------------
# Misclassification-corrected yearly onset rates and disturbed area,
# following the hidden Markov model approach of Torchiana, Rosenbaum,
# Scott & Souza-Rodrigues (2025, Review of Economics and Statistics).
#
# Idea: the yearly raw maps of 10 are noisy measurements of the true
# state. If misclassification is (i) the same for every year within a
# sensor era and (ii) independent between years given the true state,
# the panel of 20 yearly classifications identifies BOTH the true
# transition rates AND the misclassification probabilities, without
# ground truth. Naive rates from raw map changes are badly inflated by
# flicker; the corrected rates are not.
#
# Model (fitted by EM on a random sample of polygon pixels)
#   hidden states  U undisturbed, M mining, W water; no return to U
#   observations   raw majority class of 10 (Water / Mining / Vegetation),
#                  missing where the composite has no valid observation
#   misclassification: one free 3x3 matrix per era (2000-2012, 2013+)
#   transitions    one onset rate per year (U -> M/W, the quantity of
#                  interest), M <-> W constant
# Uncertainty: spatial block bootstrap (10 km tiles, refit each time).
#
# This is a check on and complement to 20: it gives aggregate rates and
# areas, not pixel maps, and uses only the yearly classes (no
# probabilities, no 2-of-3 gate). Polygon pixels only (evidence cache of
# 20); the confirmation years 2020-2021 enter the fit but are not reported.
#
# Outputs (PATHS$out_constrained/statistics, figures -> 25_corrected_rates/)
#   corrected_onset_rates_by_year.csv   naive vs corrected rate, 95% CI,
#                                       new disturbed area per year
#   corrected_area_by_year.csv          naive raw, corrected, constrained (20)
#   misclassification_by_era.csv        P(called class | true state), 95% CI
#   models/corrected_rates_model.rds
# ================================================================

source("R/00_config.R")
source("R/01_utils.R")
source("R/02_hmm_utils.R")
pacman::p_load(terra, sf, dplyr, tidyr, readr, ggplot2, patchwork)
start_time <- Sys.time()

TC <- list(fit_n = 150000,        # pixels for the point estimate
           boot_n = 30,           # bootstrap replicates
           boot_fit_n = 100000,   # pixels per replicate
           tile_m = 10000,        # bootstrap block size
           max_iter = 300, boot_max_iter = 80, tol = 1e-8,
           seed = CV_CONFIG$seed)

in_dir   <- PATHS$out_constrained
plot_dir <- results_fig_dir("25_corrected_rates")
model20  <- readRDS(file.path(in_dir, "models", "hmm_model.rds"))
ev       <- readRDS(file.path(in_dir, "models", "evidence_cache.rds"))
years <- ev$years; years_rep <- model20$report_years; rep_idx <- match(years_rep, years)
Tn <- length(years)
era_t <- ifelse(years < ERA_BREAK, 1L, 2L)
ERA_NAMES <- c("2000-2012 (Landsat 5/7)", "2013+ (Landsat 7/8)")
ref_full <- rast(file.path(PATHS$national_predictions,
                           sprintf("prediction_%d.tif", PREDICT_CONFIG$base_year)))
n <- ev$n_pix; cell_ha <- prod(res(ref_full)) / 1e4

cat("================================================================\n")
cat("25 - MISCLASSIFICATION-CORRECTED TRANSITION RATES\n")
cat("================================================================\n")

# ---- Observations: raw class where the composite has valid data -----
cnt <- hmm_dec_count(ev$vc)
obs <- raw_class(hmm_dec(ev$pw), hmm_dec(ev$pm))          # 1 W, 2 M, 3 V
obs[!is.na(cnt) & cnt == 0] <- NA
storage.mode(obs) <- "integer"
rm(cnt); gc(verbose = FALSE)

# ================================================================
# MODEL FUNCTIONS
# ================================================================

tc_A_list <- function(par) lapply(seq_len(Tn - 1), function(t) {
  A <- par$A; A[1, ] <- par$U_rows[t, ]; A })

# Likelihood of the observed class under each state: E[state, class].
tc_lik <- function(o_mat, E) lapply(seq_len(Tn), function(t) {
  L <- matrix(1, nrow(o_mat), 3); o <- o_mat[, t]; m <- !is.na(o)
  if (any(m)) L[m, ] <- t(E[[era_t[t]]][, o[m], drop = FALSE])
  L })

tc_fit <- function(o_mat, par, max_iter, tol, verbose = FALSE) {
  prev <- NA
  for (it in seq_len(max_iter)) {
    A_list <- tc_A_list(par)
    L  <- tc_lik(o_mat, par$E)
    po <- hmm_posterior(L, A_list, par$p0)
    xi <- hmm_xi(L, A_list, po$alpha, po$beta)
    par$p0 <- colMeans(po$gamma[, 1, ])
    par$U_rows <- t(vapply(xi, function(x) x[1, ] / sum(x[1, ]), numeric(3)))
    tot <- Reduce(`+`, xi)
    par$A[2:3, ] <- tot[2:3, ] / rowSums(tot[2:3, ])
    for (e in seq_along(par$E)) {
      num <- matrix(1e-9, 3, 3)
      for (t in which(era_t == e)) {
        g <- po$gamma[, t, ]; o <- o_mat[, t]
        for (cl in 1:3) { k <- which(o == cl); if (length(k)) num[, cl] <- num[, cl] + colSums(g[k, , drop = FALSE]) }
      }
      par$E[[e]] <- num / rowSums(num)
    }
    ll <- mean(po$loglik)
    if (verbose && (it %% 10 == 1)) cat(sprintf("    EM %3d: mean log-lik %.6f\n", it, ll))
    if (!is.na(prev) && abs(ll - prev) < tol * abs(prev)) break
    prev <- ll
  }
  par$iterations <- it; par$loglik <- ll
  par
}

# Population quantities implied by the parameters
tc_summary <- function(par) {
  A_list <- tc_A_list(par)
  pi_t <- matrix(NA_real_, Tn, 3); pi_t[1, ] <- par$p0
  for (t in 2:Tn) pi_t[t, ] <- pi_t[t - 1, ] %*% A_list[[t - 1]]
  onset <- par$U_rows[, 2] + par$U_rows[, 3]               # rate for step t-1 -> t
  list(share = 1 - pi_t[, 1],
       onset_rate = c(NA, onset),
       new_share = c(NA, pi_t[-Tn, 1] * onset),
       E_diag = c(vapply(par$E, function(E) diag(E[, c(3, 2, 1)]), numeric(3))))
}

# ================================================================
# 1. POINT ESTIMATE
# ================================================================

cat("\n[1/3] Point estimate\n")
oof <- read_csv(file.path(PATHS$out_unconstrained, "metrics", "oof_predictions.csv"),
                show_col_types = FALSE)
cm <- table(factor(oof$y_true, 1:3), factor(oof$y_pred, 1:3)) + 1   # rows true W,M,V
E0 <- (cm / rowSums(cm))[c(3, 2, 1), ]                               # rows U(=V), M, W
E0 <- matrix(as.numeric(E0), 3, 3)
par0 <- list(E = list(E0, E0), A = model20$A,
             U_rows = matrix(model20$A[1, ], Tn - 1, 3, byrow = TRUE), p0 = model20$p0)

set.seed(TC$seed)
has_obs <- which(rowSums(!is.na(obs)) >= 3)
fit_rows <- sort(sample(has_obs, min(TC$fit_n, length(has_obs))))
par_hat <- tc_fit(obs[fit_rows, , drop = FALSE], par0, TC$max_iter, TC$tol, verbose = TRUE)
cat(sprintf("  converged after %d iterations\n", par_hat$iterations))
for (e in 1:2) {
  dimnames(par_hat$E[[e]]) <- list(HMM_STATES, c("called_W", "called_M", "called_V"))
  cat("  misclassification,", ERA_NAMES[e], "(rows = true state):\n")
  print(round(par_hat$E[[e]], 3))
  d <- diag(par_hat$E[[e]][, c(3, 2, 1)])
  if (any(d < apply(par_hat$E[[e]], 1, max)))
    warning("A true state is not mostly called as itself in era ", e,
            ": check for label switching.", call. = FALSE)
}
sm_hat <- tc_summary(par_hat)

# ================================================================
# 2. SPATIAL BLOCK BOOTSTRAP
# ================================================================

cat(sprintf("\n[2/3] Block bootstrap (%d replicates, %d km tiles)\n", TC$boot_n, TC$tile_m / 1000))
xy <- terra::xyFromCell(ref_full, ev$cells_full)
tile <- paste(floor(xy[, 1] / TC$tile_m), floor(xy[, 2] / TC$tile_m))
rows_by_tile <- split(has_obs, tile[has_obs])
boot <- lapply(seq_len(TC$boot_n), function(b) {
  set.seed(TC$seed + b)
  rows <- unlist(rows_by_tile[sample(length(rows_by_tile), replace = TRUE)], use.names = FALSE)
  if (length(rows) > TC$boot_fit_n) rows <- rows[sample.int(length(rows), TC$boot_fit_n)]
  p <- tc_fit(obs[rows, , drop = FALSE], par_hat, TC$boot_max_iter, TC$tol * 10)
  cat(sprintf("  replicate %d/%d (%d iterations)\n", b, TC$boot_n, p$iterations))
  tc_summary(p)
})
ci <- function(field) {
  M <- do.call(cbind, lapply(boot, `[[`, field))
  cbind(lo = apply(M, 1, stats::quantile, 0.025, na.rm = TRUE),
        hi = apply(M, 1, stats::quantile, 0.975, na.rm = TRUE))
}
ci_share <- ci("share"); ci_rate <- ci("onset_rate"); ci_new <- ci("new_share"); ci_E <- ci("E_diag")

# ================================================================
# 3. TABLES AND FIGURES
# ================================================================

cat("\n[3/3] Tables and figures\n")
naive_share <- vapply(seq_len(Tn), function(t) { o <- obs[, t]; mean(o[!is.na(o)] <= 2) }, numeric(1))
naive_rate  <- c(NA, vapply(2:Tn, function(t) {
  base <- !is.na(obs[, t - 1]) & obs[, t - 1] == 3L & !is.na(obs[, t])
  mean(obs[base, t] <= 2) }, numeric(1)))
tot_ha <- n * cell_ha

rates <- data.frame(year = years, naive_onset_rate = naive_rate,
                    corrected_onset_rate = sm_hat$onset_rate,
                    ci95_lower = ci_rate[, "lo"], ci95_upper = ci_rate[, "hi"],
                    new_disturbed_ha = sm_hat$new_share * tot_ha,
                    new_ci95_lower_ha = ci_new[, "lo"] * tot_ha,
                    new_ci95_upper_ha = ci_new[, "hi"] * tot_ha)[rep_idx, ]
area <- data.frame(year = years, naive_raw_ha = naive_share * tot_ha,
                   corrected_ha = sm_hat$share * tot_ha,
                   corrected_ci95_lower_ha = ci_share[, "lo"] * tot_ha,
                   corrected_ci95_upper_ha = ci_share[, "hi"] * tot_ha)[rep_idx, ]
a20 <- file.path(in_dir, "statistics", "hmm_area_by_year.csv")
if (file.exists(a20))
  area <- left_join(area, read_csv(a20, show_col_types = FALSE) |>
                      select(year, constrained_hmm_ha = hmm_expected_ha), by = "year")
a30 <- file.path(PATHS$out_uncertainty, "statistics", "hmm_area_uncertainty_by_year.csv")
if (file.exists(a30))
  area <- left_join(area, read_csv(a30, show_col_types = FALSE) |>
                      select(year, constrained_ci95_lower_ha = ci95_lower_ha,
                             constrained_ci95_upper_ha = ci95_upper_ha), by = "year")
mis <- bind_rows(lapply(1:2, function(e) {
  E <- par_hat$E[[e]]
  expand.grid(true_state = HMM_STATES, called = c("Water", "Mining", "Vegetation"),
              stringsAsFactors = FALSE) |>
    mutate(era = ERA_NAMES[e], prob = as.vector(E))
})) |>
  left_join(data.frame(era = rep(ERA_NAMES, each = 3), true_state = rep(HMM_STATES, 2),
                       called = rep(c("Vegetation", "Mining", "Water"), 2),
                       ci95_lower = ci_E[, "lo"], ci95_upper = ci_E[, "hi"]),
            by = c("era", "true_state", "called"))

out_stat <- file.path(in_dir, "statistics")
write_csv(rates |> mutate(across(-year, ~ signif(.x, 5))),
          file.path(out_stat, "corrected_onset_rates_by_year.csv"))
write_csv(area |> mutate(across(-year, ~ round(.x, 1))),
          file.path(out_stat, "corrected_area_by_year.csv"))
write_csv(mis, file.path(out_stat, "misclassification_by_era.csv"))
saveRDS(list(par = par_hat, boot = boot, config = TC, years = years),
        file.path(in_dir, "models", "corrected_rates_model.rds"))
print(rates, digits = 3, row.names = FALSE)
print(area, digits = 4, row.names = FALSE)

kha <- function(x) x / 1000
fig1 <- ggplot(rates, aes(year)) +
  geom_ribbon(aes(ymin = ci95_lower, ymax = ci95_upper), fill = "#9ecae1", na.rm = TRUE) +
  geom_line(aes(y = corrected_onset_rate, colour = "Corrected (HMM)"), linewidth = 0.8, na.rm = TRUE) +
  geom_line(aes(y = naive_onset_rate, colour = "Naive (raw map changes)"), linewidth = 0.6, na.rm = TRUE) +
  scale_y_log10(labels = scales::percent) +
  scale_colour_manual(values = c("Corrected (HMM)" = "#0072B2",
                                 "Naive (raw map changes)" = "grey45"), name = NULL) +
  labs(x = NULL, y = "Yearly onset rate (log scale)",
       subtitle = "Share of undisturbed polygon pixels that become mining/water") + theme_pub()
area_long <- area |>
  select(year, `Naive raw maps` = naive_raw_ha, `Corrected (Torchiana-type)` = corrected_ha,
         any_of(c(`Constrained (20)` = "constrained_hmm_ha"))) |>
  pivot_longer(-year, names_to = "series", values_to = "ha")
fig2 <- ggplot() + era_band() +
  geom_ribbon(data = area, aes(year, ymin = kha(corrected_ci95_lower_ha),
                               ymax = kha(corrected_ci95_upper_ha)), fill = "#9ecae1") +
  { if ("constrained_ci95_lower_ha" %in% names(area))
      geom_ribbon(data = area, aes(year, ymin = kha(constrained_ci95_lower_ha),
                                   ymax = kha(constrained_ci95_upper_ha)),
                  fill = "#fdd0a2", alpha = 0.6) } +
  geom_line(data = area_long, aes(year, kha(ha), colour = series), linewidth = 0.7) +
  scale_colour_manual(values = c(`Naive raw maps` = "grey45",
                                 `Corrected (Torchiana-type)` = "#0072B2",
                                 `Constrained (20)` = "#D55E00"), name = NULL) +
  labs(x = NULL, y = "Disturbed area in polygons (kha)") + theme_pub()
save_fig(fig1 / fig2, plot_dir, "corrected_rates_and_area.png", 8, 8)
fig3 <- mis |>
  ggplot(aes(called, prob, fill = era)) +
  geom_col(position = position_dodge(0.8), width = 0.75) +
  geom_errorbar(aes(ymin = ci95_lower, ymax = ci95_upper), position = position_dodge(0.8),
                width = 0.25, na.rm = TRUE) +
  facet_wrap(~ factor(true_state, HMM_STATES, HMM_LABELS)) +
  scale_fill_manual(values = c("#E69F00", "#0072B2"), name = NULL) +
  labs(x = "Class in the yearly map", y = "P(called class | true state)") + theme_pub()
save_fig(fig3, plot_dir, "misclassification_by_era.png", 9, 4)

cat(sprintf("\n25 complete in %.1f min\n", as.numeric(difftime(Sys.time(), start_time, units = "mins"))))
