# ================================================================
# 54_northern_polygons_check.R
# ----------------------------------------------------------------
# Close look at the only two Maus mining polygons in the Northern
# zone (near 8.57 N, 2.16 W) and their classification in 2000, 2007,
# 2013 and 2019.
#
# Output (P5_RESULTS/figures/54_northern_polygons):
#   fig_northern_polygons_4panel.png / .pdf
#       2 x 2 maps, one per year, with grid, scale bar, north arrow.
#       Colours as in 50 (A/H): water = blue (in and outside polygons),
#       mining inside a polygon = yellow, outside = dark red,
#       no data inside the composite footprint = grey; polygon
#       outlines in white (imagery) or pink (class background).
#   northern_polygons_class_counts.csv
#       Per year: pixel counts per class inside the two polygons and in
#       the rest of the window, for the raw maps (10) and the HMM maps
#       (20), plus the mean valid-observation count and, if available,
#       the HMM expected disturbed area inside the polygons.
#
# Needs: 00_config.R, 01_utils.R, composites, raw maps of 10, HMM maps
# of 20. No legend or headers beyond the year (set in LaTeX).
# ================================================================

source("R/00_config.R")
source("R/01_utils.R")

if (!require("pacman")) install.packages("pacman")
pacman::p_load(terra, sf, dplyr, tidyr, ggplot2, patchwork, scales,
               ggnewscale, ggspatial)
HAS_TIDYTERRA <- requireNamespace("tidyterra", quietly = TRUE)
sf::sf_use_s2(FALSE)

# ---------------- settings ----------------
YEARS       <- c(2000, 2007, 2013, 2019)
SERIES      <- "hmm"        # "hmm" = constrained maps of 20, "raw" = maps of 10
BACKGROUND  <- "imagery"    # "imagery" = grey composite as in fig A (vegetation
# transparent); "classes" = vegetation green as in fig H
PAD_M       <- 1500         # margin around the two polygons (m)
SHOW_YEAR   <- TRUE         # year as small panel title; FALSE = no titles

# The two northern polygons (lon, lat)
NORTH_PTS <- data.frame(id  = c(0, 1),
                        lon = c(-2.16477846627511, -2.152075524380579),
                        lat = c( 8.571907482752348,  8.566136148138916))

out_fig  <- results_fig_dir("54_northern_polygons")
out_stat <- out_fig
p2_dir   <- PATHS$out_constrained

# ---------------- colours (as in 50) ----------------
COL_WATER      <- unname(CLASS_COLS["Water"])
COL_MINING     <- "#FFD300"
COL_WATER_OUT  <- COL_WATER
COL_MINING_OUT <- "#8B0000"
COL_VEG        <- unname(CLASS_COLS["Vegetation"])
COL_NODATA     <- "grey70"
CLS_LEVELS <- c("water_in", "mining_in", "water_out", "mining_out", "veg", "nodata")
CLS_COLS   <- c(water_in = COL_WATER, mining_in = COL_MINING,
                water_out = COL_WATER_OUT, mining_out = COL_MINING_OUT,
                veg = COL_VEG, nodata = COL_NODATA)
WATER_ID  <- CLASS_IDS[["Water"]]
MINING_ID <- CLASS_IDS[["Mining"]]
POLY_COL  <- if (BACKGROUND == "imagery") scales::alpha("white", 0.85) else "#FF1493"

# ---------------- map furniture (as in 50) ----------------
theme_map_grid <- function(base = 9, dark = FALSE) {
  grid_col <- if (dark) scales::alpha("white", 0.45) else scales::alpha("grey30", 0.45)
  theme_bw(base_size = base) +
    theme(panel.ontop       = TRUE,
          panel.background  = element_rect(fill = NA, colour = NA),
          panel.grid.major  = element_line(colour = grid_col, linewidth = 0.25,
                                           linetype = "dashed"),
          panel.grid.minor  = element_blank(),
          panel.border      = element_rect(fill = NA, colour = "grey20", linewidth = 0.5),
          plot.background   = element_rect(fill = "white", colour = NA),
          axis.title        = element_blank(),
          axis.text         = element_text(size = base - 2, colour = "grey25"),
          axis.text.y       = element_text(angle = 90, hjust = 0.5),
          axis.ticks        = element_line(colour = "grey40", linewidth = 0.25),
          axis.ticks.length = unit(0.08, "cm"),
          plot.title        = element_text(face = "bold", hjust = 0, size = base + 2,
                                           margin = margin(b = 3)),
          legend.position   = "none")
}
grat_scales <- function(xlim, ylim, n = 3, crs = GHANA_CRS) {
  bb <- sf::st_bbox(c(xmin = xlim[1], ymin = ylim[1], xmax = xlim[2], ymax = ylim[2]),
                    crs = sf::st_crs(crs))
  ll <- sf::st_bbox(sf::st_transform(sf::st_as_sfc(bb), 4326))
  list(scale_x_continuous(breaks = pretty(c(ll[["xmin"]], ll[["xmax"]]), n = n)),
       scale_y_continuous(breaks = pretty(c(ll[["ymin"]], ll[["ymax"]]), n = n)))
}
map_furniture <- function(dark = FALSE, size = 0.9) {
  fg <- if (dark) "white" else "black"
  list(
    ggspatial::annotation_scale(
      location = "bl", width_hint = 0.3, style = "bar", unit_category = "metric",
      bar_cols = c("black", "white"), line_col = fg, text_col = fg,
      height = unit(0.18 * size, "cm"), text_cex = 0.75 * size,
      pad_x = unit(0.3, "cm"), pad_y = unit(0.3, "cm")),
    ggspatial::annotation_north_arrow(
      location = "tr", which_north = "true",
      height = unit(0.9 * size, "cm"), width = unit(0.9 * size, "cm"),
      pad_x = unit(0.25, "cm"), pad_y = unit(0.25, "cm"),
      style = ggspatial::north_arrow_fancy_orienteering(
        line_col = fg, text_col = fg,
        fill = if (dark) c("black", "white") else c("white", "black"),
        text_size = 7 * size)))
}

# ---------------- raster helpers (as in 50) ----------------
hmm_path_for <- function(year)
  file.path(p2_dir, "predictions", sprintf("prediction_%d_hmm.tif", year))
raw_path_for <- function(year)
  file.path(PATHS$national_predictions, sprintf("prediction_%d.tif", year))
comp_path_for <- function(year) sprintf(NATIONAL_CONFIG$year_composite_fmt, year)

align_to <- function(r, tmpl)
  if (compareGeom(r, tmpl, stopOnError = FALSE)) r else resample(r, tmpl, method = "near")

read_pred <- function(year, bx, series = "hmm") {
  raw <- crop(rast(raw_path_for(year)), bx)
  if (series == "raw") return(raw)
  hp <- hmm_path_for(year)
  if (!file.exists(hp)) { message("  HMM map missing for ", year, " - raw used"); return(raw) }
  h <- tryCatch(crop(rast(hp), bx), error = function(e) NULL)
  if (is.null(h)) return(raw)
  cover(align_to(crop(extend(h, raw), raw), raw), raw)
}
read_rgb <- function(year, bx) {
  r <- rast(comp_path_for(year), lyrs = match(c("RED", "GREEN", "BLUE"), BAND_NAMES))
  names(r) <- c("RED", "GREEN", "BLUE")
  crop(r, bx)
}
valid_mask <- function(rgb) {
  s <- rgb$RED + rgb$GREEN + rgb$BLUE
  ifel(!is.na(s) & s > 0, 1L, NA)
}
classify_cells <- function(pred, inside, valid, study, veg_code = 5L) {
  cls <- ifel(pred == WATER_ID,  ifel(inside, 1L, 3L),
              ifel(pred == MINING_ID, ifel(inside, 2L, 4L), veg_code))
  cls <- mask(cls, valid)
  nod <- !is.na(study) & (is.na(valid) | is.na(pred))
  cls <- ifel(nod, 6L, cls)
  mask(cls, study)
}

# ---------------- the two polygons and the view window ----------------
mining_p <- sf::st_read(PATHS$mining_polygons, quiet = TRUE)
if (is.na(sf::st_crs(mining_p))) sf::st_crs(mining_p) <- 4326
mining_p <- sf::st_make_valid(sf::st_transform(mining_p, GHANA_CRS))
mining_p <- mining_p[!sf::st_is_empty(mining_p), ]

pts <- sf::st_transform(sf::st_as_sf(NORTH_PTS, coords = c("lon", "lat"), crs = 4326),
                        GHANA_CRS)
idx <- sf::st_nearest_feature(pts, mining_p)
d_m <- as.numeric(sf::st_distance(pts, mining_p[idx, ], by_element = TRUE))
cat("Northern polygons:\n")
print(data.frame(point = NORTH_PTS$id, polygon_row = idx, distance_m = round(d_m, 1)))
if (any(d_m > 500)) warning("A point is > 500 m from the nearest polygon - check the coordinates.")
sel <- mining_p[unique(idx), ]
cat(sprintf("  polygon area: %s ha\n",
            paste(round(as.numeric(sf::st_area(sel)) / 1e4, 1), collapse = ", ")))

bb   <- sf::st_bbox(sel)
cx   <- mean(bb[c("xmin", "xmax")]); cy <- mean(bb[c("ymin", "ymax")])
half <- max(bb["xmax"] - bb["xmin"], bb["ymax"] - bb["ymin"]) / 2 + PAD_M
bx   <- ext(cx - half, cx + half, cy - half, cy + half)
bsf  <- sf::st_as_sfc(sf::st_bbox(c(xmin = xmin(bx), ymin = ymin(bx),
                                    xmax = xmax(bx), ymax = ymax(bx)), crs = GHANA_CRS))
cat(sprintf("  window: %.1f x %.1f km\n", 2 * half / 1000, 2 * half / 1000))

# all polygons touching the window (normally just the two)
maus <- suppressWarnings(sf::st_intersection(mining_p, bsf))
xl <- c(xmin(bx), xmax(bx)); yl <- c(ymin(bx), ymax(bx))

# ---------------- one panel ----------------
draw_panel <- function(year) {
  if (!file.exists(comp_path_for(year)) || !file.exists(raw_path_for(year))) {
    message("  ", year, ": composite or map missing"); return(patchwork::plot_spacer())
  }
  pred   <- read_pred(year, bx, SERIES)
  rgb    <- read_rgb(year, bx)
  valid  <- align_to(valid_mask(rgb), pred)
  study  <- align_to(valid_mask(read_rgb(2019, bx)), pred)   # composite footprint
  inside <- rasterize_polygons(maus, pred) == 1
  cls    <- classify_cells(pred, inside, valid, study,
                           veg_code = if (BACKGROUND == "imagery") NA else 5L)
  odf <- as.data.frame(cls, xy = TRUE, na.rm = TRUE)
  names(odf)[3] <- "type"
  odf$type <- factor(CLS_LEVELS[odf$type], levels = CLS_LEVELS)
  
  g <- ggplot()
  dark <- FALSE
  if (BACKGROUND == "imagery") {
    rgbc <- clamp(align_to(rgb, pred), lower = 0, upper = 0.4, values = TRUE)
    gray <- mask(0.299 * rgbc$RED + 0.587 * rgbc$GREEN + 0.114 * rgbc$BLUE, valid)
    names(gray) <- "lum"
    gdf <- as.data.frame(gray, xy = TRUE, na.rm = TRUE)
    if (nrow(gdf)) {
      qs <- as.numeric(quantile(gdf$lum, c(0.02, 0.98)))
      if (diff(qs) <= 0) qs <- range(gdf$lum) + c(0, 1e-6)
      gdf$lum <- pmin(pmax(gdf$lum, qs[1]), qs[2])
      g <- g + geom_raster(data = gdf, aes(x, y, fill = lum)) +
        scale_fill_gradient(low = "black", high = "white", limits = qs, guide = "none") +
        ggnewscale::new_scale_fill()
      dark <- TRUE
    }
  }
  if (nrow(odf))
    g <- g + geom_raster(data = odf, aes(x, y, fill = type)) +
    scale_fill_manual(values = CLS_COLS, drop = FALSE, guide = "none")
  if (nrow(maus))
    g <- g + geom_sf(data = maus, fill = NA, colour = POLY_COL, linewidth = 0.5)
  
  g + map_furniture(dark = dark) + grat_scales(xl, yl) +
    coord_sf(crs = GHANA_CRS, datum = sf::st_crs(4326),
             xlim = xl, ylim = yl, expand = FALSE) +
    labs(title = if (SHOW_YEAR) as.character(year) else NULL) +
    theme_map_grid(dark = dark)
}

# ---------------- figure ----------------
cat("\nBuilding panels\n")
panels <- lapply(YEARS, function(yr) {
  cat("  ", yr, "\n")
  tryCatch(draw_panel(yr), error = function(e) {
    message("    failed: ", conditionMessage(e)); patchwork::plot_spacer() })
})
fig <- (panels[[1]] | panels[[2]]) / (panels[[3]] | panels[[4]])
png_out <- file.path(out_fig, "fig_northern_polygons_4panel.png")
ggsave(png_out, fig, width = 9, height = 9.4, dpi = 500, bg = "white")
ggsave(sub("\\.png$", ".pdf", png_out), fig, width = 9, height = 9.4, bg = "white",
       device = if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf)
cat(sprintf("  -> %s (+ .pdf)\n", png_out))

# ---------------- class counts inside / outside the polygons ----------------
cat("\nClass counts (cells; inside = cell centre in one of the polygons)\n")
p_stack_path <- file.path(p2_dir, "predictions", "hmm_p_disturbed_stack.tif")
p_stack <- if (file.exists(p_stack_path)) rast(p_stack_path) else NULL
vpc_lyr <- which(BAND_NAMES == "VALID_PIXEL_COUNT")

count_year <- function(year) {
  if (!file.exists(raw_path_for(year))) return(NULL)
  raw  <- read_pred(year, bx, "raw")
  hmm  <- align_to(read_pred(year, bx, "hmm"), raw)
  ins  <- rasterize_polygons(maus, raw) == 1
  vpc  <- if (file.exists(comp_path_for(year)))
    align_to(crop(rast(comp_path_for(year), lyrs = vpc_lyr), bx), raw) else NULL
  v <- data.frame(inside = values(ins)[, 1] == 1,
                  raw = values(raw)[, 1], hmm = values(hmm)[, 1],
                  vpc = if (is.null(vpc)) NA_real_ else values(vpc)[, 1])
  out <- v |>
    tidyr::pivot_longer(c(raw, hmm), names_to = "series", values_to = "cls") |>
    dplyr::group_by(year = year, series, zone = ifelse(inside, "inside", "outside")) |>
    dplyr::summarise(cells      = dplyr::n(),
                     water      = sum(cls == WATER_ID,  na.rm = TRUE),
                     mining     = sum(cls == MINING_ID, na.rm = TRUE),
                     vegetation = sum(!is.na(cls) & !cls %in% c(WATER_ID, MINING_ID)),
                     no_data    = sum(is.na(cls)),
                     mean_valid_obs = round(mean(vpc, na.rm = TRUE), 1),
                     .groups = "drop") |>
    dplyr::mutate(disturbed_ha = (water + mining) * prod(res(raw)) / 1e4)
  
  # expected disturbed area (sum of P(disturbed)) from 20, if the stack
  # has one layer per report year
  out$expected_ha <- NA_real_
  li <- match(year, PREDICT_CONFIG$report_years)
  if (!is.null(p_stack) && !is.na(li) && nlyr(p_stack) == length(PREDICT_CONFIG$report_years)) {
    pd <- align_to(crop(p_stack[[li]], bx), raw)
    pv <- values(pd)[, 1]; pv[pv == 255] <- NA          # 255 = NA flag
    e_in  <- sum(pv[v$inside],  na.rm = TRUE) / 100 * prod(res(raw)) / 1e4
    e_out <- sum(pv[!v$inside], na.rm = TRUE) / 100 * prod(res(raw)) / 1e4
    out$expected_ha[out$series == "hmm" & out$zone == "inside"]  <- e_in
    out$expected_ha[out$series == "hmm" & out$zone == "outside"] <- e_out
  }
  out
}
counts <- dplyr::bind_rows(lapply(YEARS, count_year))
counts$series <- factor(counts$series, levels = c("raw", "hmm"))
counts <- dplyr::arrange(counts, zone, series, year)
print(as.data.frame(counts), row.names = FALSE)
write.csv(counts, file.path(out_stat, "northern_polygons_class_counts.csv"), row.names = FALSE)
cat(sprintf("  -> %s\n", file.path(out_stat, "northern_polygons_class_counts.csv")))

cat("\nDone.\n")