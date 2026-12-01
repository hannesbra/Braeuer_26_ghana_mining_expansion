# ================================================================
# 02_hmm_utils.R
# ----------------------------------------------------------------
# Hidden Markov model (HMM) for yearly pixel trajectories. Used by 20
# (transition constraints), 25 (corrected transition rates) and 30
# (uncertainty). Source 00_config.R and 01_utils.R first.
#
# Domain: the bounding box of the mining polygons plus DOMAIN_BUFFER_M
# (00_config.R), on the grid of the national rasters of 10. 20 decodes
# every pixel of the domain (inside and outside the polygons); all area
# statistics (20, 25, 30) use only the polygon pixels (cell centre in a
# Maus polygon).
#
# Hidden states (raster code)
#   U [1] undisturbed     shows up as Vegetation
#   M [2] mining          shows up as Mining
#   W [3] water in a mining area (contaminated, counts as disturbed)
# U can be left but never re-entered (revegetation is assumed rare). The
# same fitted model is applied inside and outside the polygons. M and W move freely between each other.
#
# Evidence per pixel and year = the 3-class probabilities of 10,
# divided by the effective class prior (OOF predictions of 10) and raised
# to a weight w in [0, 1] that grows with VALID_PIXEL_COUNT. w = 0 (no
# data) means the year carries no information: it is filled in from the
# neighbouring years with uncertainty, not counted as undisturbed.
#
# Flicker shield: onset (U -> M/W) in year t is only possible if the raw
# majority class confirms disturbance in >= 2 of the next 3 observed
# years (gaps skipped). Inside that limit the probabilities decide.
#
#   A. Constants and config   B. Encoding and pixel geometry
#   C. Evidence               D. Gate, forward-backward, EM, Viterbi
#   E. Summaries              F. Raster writing
# ================================================================

# ================================================================
# A. CONSTANTS AND CONFIG
# ================================================================

HMM_STATES   <- c("U", "M", "W")
HMM_LABELS   <- c(U = "Undisturbed", M = "Mining", W = "Water (mining area)")
HMM_TO_CLASS <- c(U = CLASS_IDS[["Vegetation"]], M = CLASS_IDS[["Mining"]],
                  W = CLASS_IDS[["Water"]])
HMM_DIST     <- c(2L, 3L)                        # disturbed states

# Always (re)defined when sourced. Override single settings in a script
# after sourcing (cfg$... <- ...), never by editing a running session.
HMM_CONFIG <- list(
  report_years  = PREDICT_CONFIG$report_years,     # 2000-2019
  # Later years used ONLY to confirm late onsets (used if prob_{yr}.tif
  # exists; predict them with 10). Without them the last year cannot be
  # confirmed and new onsets in it are under-counted.
  confirm_years = setdiff(PREDICT_CONFIG$predict_years, PREDICT_CONFIG$report_years),
  domain_buffer_m = DOMAIN_BUFFER_M,
  # TRUE: decode all domain pixels (maps inside + outside the polygons).
  # FALSE: polygon pixels only (fast; maps are NA outside the polygons).
  decode_outside  = TRUE,

  eps_emission    = 0.02,   # any class can be seen in any state
  divide_by_prior = TRUE,   # class probabilities -> likelihoods

  # Evidence weight: w = year_weight * (1 - exp(-count / n_scale))
  # count 1 -> 0.28, 2 -> 0.49, 3 -> 0.63, 5 -> 0.81, 10 -> 0.96
  n_scale     = 3,
  w_count_na  = 0.5,        # probabilities present but count missing
  year_weight = NULL,       # optional, e.g. c(`2005` = 0.8)

  # Transitions (rows = from, cols = to): start values for EM. Zeros stay.
  A_init = matrix(c(0.985, 0.012, 0.003,
                    0.000, 0.950, 0.050,
                    0.000, 0.100, 0.900), 3, byrow = TRUE,
                  dimnames = list(HMM_STATES, HMM_STATES)),
  p0_init = c(U = 0.95, M = 0.04, W = 0.01),

  gate_k      = 2L,         # confirmation: k disturbed calls ...
  gate_window = 3L,         # ... in the next `window` observed years

  fit_n       = 200000,     # pixels used to fit transitions
  em_max_iter = 60,
  em_tol      = 1e-7,
  chunk_n     = 200000,     # pixels per decoding chunk
  read_cells  = 1e6,        # cells per row block read from disk in 20 (memory ~1-2 GB)
  gdal_cache_mb = 1024,     # GDAL tile cache: neighbouring row blocks reuse tiles
  seed        = CV_CONFIG$seed
)

# ================================================================
# B. ENCODING AND PIXEL GEOMETRY
# ================================================================

# Probabilities as raw bytes (p * 250, 255 = no data); keeps dims.
hmm_enc <- function(p) {
  d <- dim(p); x <- round(p * 250); x <- pmin(pmax(x, 0), 250)
  x[is.na(x)] <- 255; out <- as.raw(x); if (!is.null(d)) dim(out) <- d; out
}
hmm_dec <- function(r) {
  d <- dim(r); x <- as.integer(r); x[x == 255L] <- NA_integer_
  out <- x / 250; if (!is.null(d)) dim(out) <- d; out
}
hmm_enc_count <- function(n) {
  d <- dim(n); x <- round(n); x[!is.na(x) & x < 0] <- 0; x <- pmin(x, 254)
  x[is.na(x)] <- 255; out <- as.raw(x); if (!is.null(d)) dim(out) <- d; out
}
hmm_dec_count <- function(r) {
  d <- dim(r); x <- as.integer(r); x[x == 255L] <- NA_integer_
  if (!is.null(d)) dim(x) <- d; x
}

# Domain grid = polygon bounding box + buffer, cut from the national grid
# of 10 (same origin and resolution). Polygon pixels = cell centre inside
# a Maus polygon (rasterize_polygons(), same rule everywhere).
#   ref_full   national grid          ref_dom   domain grid (template)
#   mask_dom   1 inside / 0 outside   cells_dom / cells_full  polygon pixels
#   row_off, col_off  offset of the domain inside the national grid
hmm_domain <- function(ref_full, buffer_m = DOMAIN_BUFFER_M,
                       polygons = PATHS$mining_polygons) {
  polys <- sf::st_read(polygons, quiet = TRUE) |>
    sf::st_transform(terra::crs(ref_full))
  e <- terra::ext(terra::vect(polys))
  e <- terra::ext(terra::xmin(e) - buffer_m, terra::xmax(e) + buffer_m,
                  terra::ymin(e) - buffer_m, terra::ymax(e) + buffer_m)
  e <- terra::intersect(e, terra::ext(ref_full))
  ref_dom  <- terra::rast(terra::crop(terra::rast(ref_full), e, snap = "out"))
  mask_dom <- rasterize_polygons(polys, ref_dom)
  cells_dom  <- terra::cells(mask_dom, 1)[[1]]
  cells_full <- terra::cellFromXY(ref_full, terra::xyFromCell(ref_dom, cells_dom))
  stopifnot(!anyNA(cells_full), !is.unsorted(cells_full))
  rs <- terra::res(ref_full)
  list(ref_full = ref_full, ref_dom = ref_dom, mask_dom = mask_dom,
       cells_dom = cells_dom, cells_full = cells_full, n_pix = length(cells_dom),
       cell_ha = prod(rs) / 1e4, buffer_m = buffer_m,
       nrow_dom = terra::nrow(ref_dom), ncol_dom = terra::ncol(ref_dom),
       row_off = terra::rowFromY(ref_full, terra::ymax(ref_dom) - rs[2] / 2) - 1L,
       col_off = terra::colFromX(ref_full, terra::xmin(ref_dom) + rs[1] / 2) - 1L)
}

# Row blocks of the domain with about n_cells cells each.
hmm_row_blocks <- function(geo, n_cells = HMM_CONFIG$read_cells) {
  nr <- max(1L, floor(n_cells / geo$ncol_dom))
  start <- seq(1L, geo$nrow_dom, by = nr)
  data.frame(row = start, nrows = pmin(nr, geo$nrow_dom - start + 1L))
}

# Polygon pixels (indices into cells_dom) in domain rows row..row+nrows-1,
# and their position inside the block.
hmm_block_polygon <- function(geo, row, nrows) {
  c0 <- (row - 1) * geo$ncol_dom + 1; c1 <- (row + nrows - 1) * geo$ncol_dom
  lo <- findInterval(c0 - 1, geo$cells_dom) + 1L; hi <- findInterval(c1, geo$cells_dom)
  idx <- if (hi >= lo) lo:hi else integer(0)
  list(idx = idx, pos = geo$cells_dom[idx] - c0 + 1)
}

# Report years plus the confirmation years that have predictions.
hmm_model_years <- function(cfg = HMM_CONFIG) {
  extra <- cfg$confirm_years[file.exists(file.path(
    PATHS$national_probabilities, sprintf("prob_%d.tif", cfg$confirm_years)))]
  sort(unique(c(cfg$report_years, extra)))
}

# ================================================================
# C. EVIDENCE
# ================================================================

# Ensemble probabilities (prob_{year}.tif of 10) and VALID_PIXEL_COUNT
# at the polygon pixels.
hmm_extract_evidence <- function(geo, years, verbose = TRUE) {
  n  <- geo$n_pix; Tn <- length(years)
  pw <- pm <- vc <- matrix(as.raw(255), n, Tn, dimnames = list(NULL, years))
  vpc_idx <- match("VALID_PIXEL_COUNT", BAND_NAMES)
  for (j in seq_len(Tn)) {
    yr <- years[j]
    pr <- file.path(PATHS$national_probabilities, sprintf("prob_%d.tif", yr))
    if (file.exists(pr)) {
      r <- terra::rast(pr)
      if (!terra::compareGeom(r, geo$ref_full, stopOnError = FALSE))
        stop("prob_", yr, ".tif is not on the prediction grid.", call. = FALSE)
      v <- terra::extract(r, geo$cells_full)
      pw[, j] <- hmm_enc(v[[1]]); pm[, j] <- hmm_enc(v[[2]])
    }
    cp <- sprintf(NATIONAL_CONFIG$year_composite_fmt, yr)
    if (file.exists(cp)) {
      comp <- terra::rast(cp)
      if (terra::nlyr(comp) == length(BAND_NAMES) &&
          terra::compareGeom(comp, geo$ref_full, stopOnError = FALSE))
        vc[, j] <- hmm_enc_count(terra::extract(comp[[vpc_idx]], geo$cells_full)[[1]])
    }
    if (verbose)
      cat(sprintf("  %d: %5.1f%% with probabilities, median valid count %s\n", yr,
                  100 * mean(pw[, j] != as.raw(255)),
                  format(stats::median(hmm_dec_count(vc[, j]), na.rm = TRUE))))
  }
  list(pw = pw, pm = pm, vc = vc, years = years, n_pix = n, cells_full = geo$cells_full)
}

hmm_year_weight <- function(years, cfg = HMM_CONFIG) {
  w <- rep(1, length(years))
  if (!is.null(cfg$year_weight)) {
    i <- match(as.character(years), names(cfg$year_weight))
    w[!is.na(i)] <- cfg$year_weight[i[!is.na(i)]]
  }
  w
}

# Evidence weight per pixel and year (rows x years); 0 = no information.
#   has: probabilities present; cnt: VALID_PIXEL_COUNT (NA = unknown)
hmm_weights_raw <- function(has, cnt, years, cfg = HMM_CONFIG) {
  w <- 1 - exp(-cnt / cfg$n_scale)
  w[is.na(cnt)] <- cfg$w_count_na
  w[!has] <- 0
  sweep(w, 2, hmm_year_weight(years, cfg), "*")
}
hmm_weights <- function(ev, rows, cfg = HMM_CONFIG)
  hmm_weights_raw(ev$pw[rows, , drop = FALSE] != as.raw(255),
                  hmm_dec_count(ev$vc[rows, , drop = FALSE]), ev$years, cfg)

# Open the probability rasters of 10 and the VALID_PIXEL_COUNT band of the
# composites for block reading (all on the national grid).
hmm_open_sources <- function(geo, years) {
  vpc_idx <- match("VALID_PIXEL_COUNT", BAND_NAMES)
  src <- lapply(years, function(yr) {
    out <- list(prob = NULL, vpc = NULL)
    pr <- file.path(PATHS$national_probabilities, sprintf("prob_%d.tif", yr))
    if (file.exists(pr)) {
      r <- terra::rast(pr, lyrs = 1:2)
      if (!terra::compareGeom(r, geo$ref_full, stopOnError = FALSE))
        stop("prob_", yr, ".tif is not on the prediction grid.", call. = FALSE)
      terra::readStart(r); out$prob <- r
    }
    cp <- sprintf(NATIONAL_CONFIG$year_composite_fmt, yr)
    if (file.exists(cp)) {
      comp <- terra::rast(cp)
      if (terra::nlyr(comp) == length(BAND_NAMES) &&
          terra::compareGeom(comp, geo$ref_full, stopOnError = FALSE)) {
        v <- comp[[vpc_idx]]; terra::readStart(v); out$vpc <- v
      }
    }
    out
  })
  stats::setNames(src, years)
}
hmm_close_sources <- function(src)
  for (s in src) for (r in s) if (!is.null(r)) try(terra::readStop(r), silent = TRUE)

# Evidence for domain rows row..row+nrows-1: pw, pm, cnt (cells x years).
hmm_read_block <- function(src, geo, row, nrows) {
  n <- nrows * geo$ncol_dom; Tn <- length(src)
  pw <- pm <- cnt <- matrix(NA_real_, n, Tn, dimnames = list(NULL, names(src)))
  for (j in seq_len(Tn)) {
    if (!is.null(src[[j]]$prob)) {
      v <- terra::readValues(src[[j]]$prob, row = row + geo$row_off, nrows = nrows,
                             col = geo$col_off + 1, ncols = geo$ncol_dom, mat = TRUE)
      pw[, j] <- v[, 1]; pm[, j] <- v[, 2]
    }
    if (!is.null(src[[j]]$vpc))
      cnt[, j] <- terra::readValues(src[[j]]$vpc, row = row + geo$row_off, nrows = nrows,
                                    col = geo$col_off + 1, ncols = geo$ncol_dom)
  }
  list(pw = pw, pm = pm, cnt = cnt)
}

hmm_probs_year <- function(pw, pm) {
  pv <- pmax(1 - pw - pm, 0); P <- cbind(pw, pm, pv); P / rowSums(P)
}

# Raw argmax class (1 Water, 2 Mining, 3 Vegetation; ties as which.max).
raw_class <- function(pw, pm) {
  pv <- pmax(1 - pw - pm, 0)
  ifelse(pw >= pm & pw >= pv, 1L, ifelse(pm >= pv, 2L, 3L))
}

# What each state looks like in (Water, Mining, Vegetation).
hmm_emission <- function(cfg = HMM_CONFIG) {
  e <- cfg$eps_emission
  Q <- rbind(U = c(e, e, 1 - 2 * e), M = c(e, 1 - 2 * e, e), W = c(1 - 2 * e, e, e))
  colnames(Q) <- CLASS_LEVELS
  Q
}

# Effective class prior = mean OOF probability of 10.
hmm_prior_from_oof <- function(oof_path) {
  oof <- readr::read_csv(oof_path, show_col_types = FALSE)
  P <- as.matrix(oof[, c("prob_water", "prob_mining", "prob_veg")])
  pr <- colMeans(P, na.rm = TRUE)
  stats::setNames(pr / sum(pr), CLASS_LEVELS)
}

# Likelihood of one year's evidence under each state (n x 3).
hmm_lik_year <- function(P, w, model) {
  L <- matrix(1, nrow(P), length(HMM_STATES))
  ok <- !is.na(P[, 1]) & !is.na(w) & w > 0
  if (any(ok)) {
    pc <- pmax(P[ok, , drop = FALSE], 1e-6)
    if (!is.null(model$prior)) pc <- sweep(pc, 2, model$prior, "/")
    l <- pc %*% t(model$Q)
    l <- l / l[cbind(seq_len(nrow(l)), max.col(l, ties.method = "first"))]
    L[ok, ] <- exp(w[ok] * log(l))
  }
  L
}

hmm_build_L <- function(pw, pm, w, model)
  lapply(seq_len(ncol(w)), function(t)
    hmm_lik_year(hmm_probs_year(pw[, t], pm[, t]), w[, t], model))

# ================================================================
# D. GATE, FORWARD-BACKWARD, EM, VITERBI
# ================================================================

GATE_PAIRS <- rbind(c(1L, 2L), c(1L, 3L))         # U -> M, U -> W

# allow[n, t]: onset at year t confirmed by >= k hits in the next
# `window` observed years from t on (k reduced at the series end).
gate_allow <- function(hit, obs, k = 2L, window = 3L) {
  n <- nrow(hit); Tn <- ncol(hit)
  hit <- hit & obs; hit[is.na(hit)] <- FALSE
  allow <- matrix(TRUE, n, Tn)
  for (t in seq_len(Tn)) {
    seen <- integer(n); hits <- integer(n)
    for (j in t:Tn) {
      take <- obs[, j] & seen < window
      seen <- seen + take
      hits <- hits + (take & hit[, j])
    }
    allow[, t] <- hits >= pmin(k, seen)
  }
  allow
}

hmm_gate <- function(pw, pm, w, cfg = HMM_CONFIG) {
  rc  <- raw_class(pw, pm)
  obs <- !is.na(rc) & !is.na(w) & w > 0
  gate_allow(rc <= 2L, obs, cfg$gate_k, cfg$gate_window)
}

# Start distribution per pixel: start as M/W only if confirmed.
hmm_p0_matrix <- function(p0, n, allow = NULL) {
  P <- matrix(p0, n, length(p0), byrow = TRUE)
  if (!is.null(allow)) {
    blk <- which(!allow[, 1])
    if (length(blk)) { P[blk, 1] <- rowSums(P[blk, , drop = FALSE]); P[blk, 2:3] <- 0 }
  }
  P
}

# alpha %*% A with blocked onsets redirected to "stay undisturbed".
hmm_step_fwd <- function(alpha, A, allow, t_next) {
  a <- alpha %*% A
  if (!is.null(allow)) {
    blk <- which(!allow[, t_next])
    if (length(blk)) for (k in seq_len(nrow(GATE_PAIRS))) {
      i <- GATE_PAIRS[k, 1]; j <- GATE_PAIRS[k, 2]
      mv <- alpha[blk, i] * A[i, j]
      a[blk, j] <- a[blk, j] - mv; a[blk, i] <- a[blk, i] + mv
    }
  }
  pmax(a, 0)
}
hmm_step_bwd <- function(y, A, allow, t_next) {
  b <- y %*% t(A)
  if (!is.null(allow)) {
    blk <- which(!allow[, t_next])
    if (length(blk)) for (k in seq_len(nrow(GATE_PAIRS))) {
      i <- GATE_PAIRS[k, 1]; j <- GATE_PAIRS[k, 2]
      b[blk, i] <- b[blk, i] + A[i, j] * (y[blk, i] - y[blk, j])
    }
  }
  pmax(b, 0)
}

# A_list: one transition matrix per step t -> t+1. allow: gate or NULL.
hmm_forward <- function(L, A_list, p0, allow = NULL) {
  Tn <- length(L); alpha <- vector("list", Tn)
  a <- L[[1]] * hmm_p0_matrix(p0, nrow(L[[1]]), allow)
  s <- rowSums(a); alpha[[1]] <- a / s; ll <- log(s)
  if (Tn > 1) for (t in 2:Tn) {
    a <- hmm_step_fwd(alpha[[t - 1]], A_list[[t - 1]], allow, t) * L[[t]]
    s <- rowSums(a); alpha[[t]] <- a / s; ll <- ll + log(s)
  }
  list(alpha = alpha, loglik = ll)
}
hmm_backward <- function(L, A_list, allow = NULL) {
  Tn <- length(L); beta <- vector("list", Tn)
  beta[[Tn]] <- matrix(1, nrow(L[[Tn]]), ncol(L[[Tn]]))
  if (Tn > 1) for (t in (Tn - 1):1) {
    b <- hmm_step_bwd(L[[t + 1]] * beta[[t + 1]], A_list[[t]], allow, t + 1)
    beta[[t]] <- b / rowSums(b)
  }
  beta
}
# Posterior P(state_t | all years): array [pixel, year, state].
hmm_posterior <- function(L, A_list, p0, allow = NULL) {
  fw <- hmm_forward(L, A_list, p0, allow); bw <- hmm_backward(L, A_list, allow)
  G <- array(NA_real_, c(nrow(L[[1]]), length(L), ncol(L[[1]])))
  for (t in seq_along(L)) { g <- fw$alpha[[t]] * bw[[t]]; G[, t, ] <- g / rowSums(g) }
  list(gamma = G, loglik = fw$loglik, alpha = fw$alpha, beta = bw)
}

# Expected transition counts per step (for EM), no gate.
hmm_xi <- function(L, A_list, alpha, beta)
  lapply(seq_len(length(L) - 1), function(t) {
    Lb   <- L[[t + 1]] * beta[[t + 1]]
    norm <- rowSums((alpha[[t]] %*% A_list[[t]]) * Lb)
    A_list[[t]] * crossprod(alpha[[t]] / norm, Lb)
  })

# EM for one homogeneous transition matrix + start distribution
# (emission fixed). Fitted without the gate; the gate acts in decoding.
hmm_fit <- function(L, model, cfg = HMM_CONFIG, verbose = TRUE) {
  Tn <- length(L); trace <- numeric(0)
  for (it in seq_len(cfg$em_max_iter)) {
    A_list <- rep(list(model$A), Tn - 1)
    po <- hmm_posterior(L, A_list, model$p0)
    tot <- Reduce(`+`, hmm_xi(L, A_list, po$alpha, po$beta))
    model$A  <- tot / rowSums(tot); dimnames(model$A) <- list(HMM_STATES, HMM_STATES)
    model$p0 <- stats::setNames(colMeans(po$gamma[, 1, ]), HMM_STATES)
    trace <- c(trace, mean(po$loglik))
    if (verbose) cat(sprintf("    EM %2d: mean log-lik %.6f\n", it, trace[it]))
    if (it > 1 && abs(trace[it] - trace[it - 1]) < cfg$em_tol * abs(trace[it - 1])) break
  }
  model$loglik_trace <- trace
  model
}

# Most likely state path (n x years, values 1..3).
hmm_viterbi <- function(L, A_list, p0, allow = NULL) {
  Tn <- length(L); n <- nrow(L[[1]]); S <- ncol(L[[1]])
  lg <- function(x) log(pmax(x, 1e-300))
  delta <- lg(L[[1]]) + lg(hmm_p0_matrix(p0, n, allow))
  psi <- vector("list", Tn)
  if (Tn > 1) for (t in 2:Tn) {
    A <- A_list[[t - 1]]; logA <- lg(A)
    blk <- if (is.null(allow)) integer(0) else which(!allow[, t])
    nd <- matrix(0, n, S); ps <- matrix(0L, n, S)
    for (j in seq_len(S)) {
      m <- sweep(delta, 2, logA[, j], "+")
      if (length(blk)) {
        if (j == 1L) m[blk, 1] <- delta[blk, 1] + lg(sum(A[1, ]))   # U stays U
        else         m[blk, 1] <- -1e300                            # no onset
      }
      k <- max.col(m, ties.method = "first")
      ps[, j] <- k; nd[, j] <- m[cbind(seq_len(n), k)]
    }
    delta <- nd + lg(L[[t]]); psi[[t]] <- ps
  }
  path <- matrix(0L, n, Tn)
  path[, Tn] <- max.col(delta, ties.method = "first")
  if (Tn > 1) for (t in (Tn - 1):1) path[, t] <- psi[[t + 1]][cbind(seq_len(n), path[, t + 1])]
  path
}

# Gate + posterior + most likely path for a set of pixels; outputs for the
# report years (rep_idx).
hmm_decode <- function(pw, pm, w, model, A_list, rep_idx, cfg = HMM_CONFIG,
                       viterbi = TRUE) {
  L  <- hmm_build_L(pw, pm, w, model)
  al <- hmm_gate(pw, pm, w, cfg)
  G  <- hmm_posterior(L, A_list, model$p0, al)$gamma[, rep_idx, , drop = FALSE]
  path <- if (viterbi) hmm_viterbi(L, A_list, model$p0, al)[, rep_idx, drop = FALSE] else NULL
  list(G = G, path = path, allow = al[, rep_idx, drop = FALSE])
}

# ================================================================
# E. SUMMARIES
# ================================================================

hmm_first_year <- function(F, years, p) {
  out <- rep(NA_real_, nrow(F))
  for (t in seq_along(years)) {
    hit <- is.na(out) & !is.na(F[, t]) & F[, t] >= p - 1e-9
    out[hit] <- years[t]
  }
  out
}

# Onset distribution: P(onset <= t) = 1 - P(U_t) (U cannot be re-entered).
# Quantiles conditional on onset within the years given; a value equal
# to the first year means "at or before the first year".
hmm_onset <- function(pU, years, probs = c(0.1, 0.5, 0.9)) {
  F <- 1 - pU
  if (ncol(F) > 1) for (t in 2:ncol(F)) F[, t] <- pmax(F[, t], F[, t - 1])
  ever <- F[, ncol(F)]
  G <- F / ifelse(ever > 0, ever, NA_real_)
  q <- matrix(vapply(probs, function(p) hmm_first_year(G, years, p), numeric(nrow(F))),
              ncol = length(probs), dimnames = list(NULL, paste0("q", round(100 * probs))))
  list(cdf = F, p_ever = ever, q = q)
}

# First year that is disturbed on the path (NA if never).
path_onset <- function(path, years) {
  out <- rep(NA_real_, nrow(path))
  for (t in rev(seq_along(years))) out[path[, t] != 1L] <- years[t]
  out
}

# Rule baseline: first year with >= k disturbed calls in t..t+window-1.
rule_onset <- function(D, years, k = 2L, window = 3L) {
  D0 <- D; D0[is.na(D0)] <- FALSE; Tn <- ncol(D0); out <- rep(NA_real_, nrow(D0))
  for (t in seq_len(Tn)) {
    cnt <- rowSums(D0[, t:min(Tn, t + window - 1L), drop = FALSE])
    hit <- is.na(out) & D0[, t] & cnt >= k
    out[hit] <- years[t]
  }
  out
}

COUNT_BREAKS <- c(-Inf, 0, 1, 2, 4, 9, 19, Inf)
COUNT_LABELS <- c("0", "1", "2", "3-4", "5-9", "10-19", "20+")
COUNT_LEVELS <- c("no data", COUNT_LABELS[-1], "count missing")
count_bin <- function(cnt, has) {
  b <- as.character(cut(cnt, COUNT_BREAKS, labels = COUNT_LABELS))
  b[has & is.na(cnt)] <- "count missing"
  b[!has | b %in% "0"] <- "no data"
  b
}

ERA_BREAK <- 2013   # Landsat 8 era starts
era_of <- function(year) ifelse(year < ERA_BREAK, "2000-2012 (Landsat 5/7)",
                                "2013-2019 (Landsat 7/8)")

# ================================================================
# F. RASTER WRITING (block-wise, domain grid)
# ================================================================
# Integer rasters: NA flag 255 (INT1U) / 65535 (INT2U). Probabilities and
# SDs are written as percent (0-100, INT1U) to keep the files small.

NA_FLAG <- c(INT1U = 255, INT2U = 65535)
GDAL_OPTS <- c("COMPRESS=DEFLATE", "BIGTIFF=IF_SAFER")
na_flag <- function(datatype) if (datatype %in% names(NA_FLAG)) NA_FLAG[[datatype]] else NA
pct <- function(p) round(100 * p)

# Open a domain-grid raster for writing in row blocks.
hmm_writer <- function(geo, path, layer_names, datatype = "INT1U") {
  r <- terra::rast(geo$ref_dom, nlyrs = length(layer_names))
  names(r) <- as.character(layer_names)
  terra::writeStart(r, path, overwrite = TRUE, datatype = datatype,
                    NAflag = na_flag(datatype), gdal = GDAL_OPTS)
  r
}
hmm_write_block <- function(r, vals, row, nrows) {
  vals <- as.matrix(vals); storage.mode(vals) <- "double"
  terra::writeValues(r, vals, row, nrows)
}

# Values at the polygon pixels only (NA elsewhere) -> domain raster.
write_cells_stack <- function(vals, path, geo, layer_names = colnames(vals),
                              datatype = "FLT4S") {
  vals <- as.matrix(vals); storage.mode(vals) <- "double"
  if (datatype %in% names(NA_FLAG)) vals <- round(vals)
  r <- terra::rast(geo$ref_dom, nlyrs = ncol(vals))
  names(r) <- if (is.null(layer_names)) paste0("lyr", seq_len(ncol(vals))) else
    as.character(layer_names)
  nc <- terra::ncol(r); cs <- geo$cells_dom; ord <- seq_along(cs)   # cells_dom is sorted
  rowi <- terra::rowFromCell(r, cs)
  b <- terra::writeStart(r, path, overwrite = TRUE, datatype = datatype,
                         NAflag = na_flag(datatype), gdal = GDAL_OPTS)
  blk <- split(seq_along(cs), factor(findInterval(rowi, b$row), levels = seq_len(b$n)))
  for (i in seq_len(b$n)) {
    nr <- b$nrows[i]; v <- matrix(NA_real_, nr * nc, ncol(vals)); sel <- blk[[i]]
    if (length(sel)) v[cs[sel] - (b$row[i] - 1) * nc, ] <- vals[ord[sel], , drop = FALSE]
    terra::writeValues(r, v, b$row[i], nr)
  }
  terra::writeStop(r)
  invisible(path)
}

# Shared figure helpers
theme_pub <- function(base = 10) {
  ggplot2::theme_bw(base_size = base) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   panel.grid.major = ggplot2::element_line(colour = "grey92", linewidth = 0.25),
                   strip.background = ggplot2::element_rect(fill = "grey96", colour = NA),
                   strip.text = ggplot2::element_text(face = "bold"),
                   legend.position = "bottom",
                   plot.background = ggplot2::element_rect(fill = "white", colour = NA))
}
save_fig <- function(fig, dir, name, w, h) {
  dev <- if (requireNamespace("ragg", quietly = TRUE)) ragg::agg_png else "png"
  ggplot2::ggsave(file.path(dir, name), fig, device = dev, width = w, height = h,
                  units = "in", dpi = 400, bg = "white")
  ggplot2::ggsave(sub("\\.png$", ".pdf", file.path(dir, name)), fig,
                  width = w, height = h, units = "in", bg = "white")
}
era_band <- function(ymin = -Inf)
  ggplot2::annotate("rect", xmin = -Inf, xmax = ERA_BREAK - 0.5, ymin = ymin, ymax = Inf,
                    fill = "grey50", alpha = 0.06)
