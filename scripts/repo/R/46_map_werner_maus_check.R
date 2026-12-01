# ================================================================
# 46_map_werner_maus.R
# ----------------------------------------------------------------
# Loads the Tang & Werner (2023) mine polygons and the Maus polygons,
# clips them to Ghana and maps them.
#
#   Map A: Maus vs Werner (all 74,548 polygons) - national + gold-belt zoom
#   Map B: Werner split into artisanal/small-scale vs large-scale
#
# Outputs: P5_RESULTS/figures/46_werner_maus/
# ================================================================

suppressPackageStartupMessages({
  library(sf)
  library(dplyr)
  library(ggplot2)
})
source("00_config.R")
sf_use_s2(FALSE)

OUT_FIG <- results_fig_dir("46_werner_maus")

# ---------------------------------------------------------------
# 1. Locate the Werner files
# ---------------------------------------------------------------
# The folder name "Supplementary 1：mine area polygons" contains a
# full-width colon, which is easy to mistype - so find it instead.
WERNER_BASE <- Sys.getenv("WERNER_BASE",
                          unset = file.path(DATA_ROOT, "Werner_polygons"))
sup_dir <- list.dirs(WERNER_BASE, recursive = FALSE)
sup_dir <- sup_dir[grepl("^Supplementary", basename(sup_dir))][1]
if (is.na(sup_dir)) stop("No 'Supplementary...' folder in ", WERNER_BASE)

find_one <- function(subdir, pattern) {
  d <- list.dirs(sup_dir, recursive = FALSE)
  d <- d[grepl(subdir, basename(d), ignore.case = TRUE)][1]
  f <- list.files(d, pattern = pattern, full.names = TRUE,
                  ignore.case = TRUE, include.dirs = TRUE)
  if (!length(f)) stop("Nothing matching ", pattern, " in ", d)
  f[1]
}

f_all <- find_one("74548",      "\\.shp$")
f_asm <- find_one("Artisanal",  "\\.shp$")
f_lsm <- find_one("Larger",     "\\.gdb$")    # file geodatabase (a folder)

message("All polygons : ", f_all)
message("ASM          : ", f_asm)
message("Large-scale  : ", f_lsm, "  layers: ",
        paste(st_layers(f_lsm)$name, collapse = ", "))

# ---------------------------------------------------------------
# 2. Ghana outline and a reader that clips to it
# ---------------------------------------------------------------
ghana <- st_read(PATHS$ghana_districts, quiet = TRUE) |>
  st_make_valid() |> st_transform(GHANA_CRS) |>
  st_union() |> st_make_valid()

read_ghana <- function(path, layer = NULL, label) {
  x <- if (is.null(layer)) st_read(path, quiet = TRUE)
  else st_read(path, layer = layer, quiet = TRUE)
  x <- x[, 0] |> st_zm() |> st_make_valid() |> st_transform(GHANA_CRS)
  x <- x[!st_is_empty(x), ]
  x <- x[lengths(st_intersects(x, ghana)) > 0, ]
  x <- suppressWarnings(st_intersection(x, ghana))
  x <- suppressWarnings(st_collection_extract(x, "POLYGON"))
  # same columns for every source (the .gdb names its geometry "Shape")
  x <- st_sf(source = label, geometry = st_geometry(x))
  message(sprintf("%-22s %6d polygons  %8.1f km2 in Ghana",
                  label, nrow(x), sum(as.numeric(st_area(x))) / 1e6))
  x
}

W_all <- read_ghana(f_all, label = "Werner (all)")
W_asm <- read_ghana(f_asm, label = "Werner ASM")
W_lsm <- read_ghana(f_lsm, layer = st_layers(f_lsm)$name[1],
                    label = "Werner large-scale")
MAUS  <- read_ghana(PATHS$mining_polygons, label = "Maus")

# ---------------------------------------------------------------
# 3. Plot helpers
# ---------------------------------------------------------------
# Zone boundaries from 00_config (lat 6 and 8) for orientation
zone_lines <- st_sfc(
  st_linestring(cbind(c(-3.5, 1.5), c(COASTAL_LAT,  COASTAL_LAT))),
  st_linestring(cbind(c(-3.5, 1.5), c(NORTHERN_LAT, NORTHERN_LAT))),
  crs = 4326) |> st_transform(GHANA_CRS) |> st_intersection(ghana)

# Zoom box over the SW gold belt (Tarkwa - Prestea - Obuasi - Pra/Offin)
zoom <- st_bbox(c(xmin = -2.6, xmax = -1.3, ymin = 5.0, ymax = 6.8),
                crs = st_crs(4326)) |> st_as_sfc() |> st_transform(GHANA_CRS)
zb <- st_bbox(zoom)

base_map <- function(layers, cols, title, bbox = NULL, lw = 0.35) {
  p <- ggplot() +
    geom_sf(data = ghana, fill = "grey97", colour = "grey55", linewidth = 0.3) +
    geom_sf(data = zone_lines, colour = "grey70", linetype = "dashed",
            linewidth = 0.3)
  for (nm in names(layers))
    # colour = fill makes small polygons visible at national scale
    p <- p + geom_sf(data = layers[[nm]], aes(fill = source, colour = source),
                     linewidth = lw, alpha = 0.6)
  p <- p +
    scale_fill_manual(values = cols, name = NULL) +
    scale_colour_manual(values = cols, name = NULL) +
    labs(title = title) +
    theme_minimal(base_size = 10) +
    theme(legend.position = "bottom",
          axis.title = element_blank())
  if (is.null(bbox)) {
    p <- p + geom_sf(data = zoom, fill = NA, colour = "black", linewidth = 0.4)
  } else {
    p <- p + coord_sf(xlim = bbox[c("xmin", "xmax")],
                      ylim = bbox[c("ymin", "ymax")], expand = FALSE)
  }
  p
}

# ---------------------------------------------------------------
# 4. Map A: Maus vs Werner (all)
# ---------------------------------------------------------------
cols_A <- c("Maus" = "#0072B2", "Werner (all)" = "#D55E00")
lay_A  <- list(maus = MAUS, werner = W_all)

pA_nat  <- base_map(lay_A, cols_A, "Maus vs Tang & Werner - Ghana")
pA_zoom <- base_map(lay_A, cols_A, "SW gold belt (box on national map)",
                    bbox = zb, lw = 0.15)

ggsave(file.path(OUT_FIG, "46_maus_vs_werner_ghana.png"),
       pA_nat,  width = 7, height = 9, dpi = 300, bg = "white")
ggsave(file.path(OUT_FIG, "46_maus_vs_werner_goldbelt.png"),
       pA_zoom, width = 7, height = 9, dpi = 300, bg = "white")

# ---------------------------------------------------------------
# 5. Map B: Werner ASM vs large-scale
# ---------------------------------------------------------------
cols_B <- c("Werner ASM" = "#E69F00", "Werner large-scale" = "#CC79A7")
lay_B  <- list(lsm = W_lsm, asm = W_asm)

pB_nat  <- base_map(lay_B, cols_B, "Tang & Werner: ASM vs large-scale - Ghana")
pB_zoom <- base_map(lay_B, cols_B, "SW gold belt", bbox = zb, lw = 0.15)

ggsave(file.path(OUT_FIG, "46_werner_asm_vs_lsm_ghana.png"),
       pB_nat,  width = 7, height = 9, dpi = 300, bg = "white")
ggsave(file.path(OUT_FIG, "46_werner_asm_vs_lsm_goldbelt.png"),
       pB_zoom, width = 7, height = 9, dpi = 300, bg = "white")

# Show in the RStudio plot pane
print(pA_nat); print(pA_zoom); print(pB_nat); print(pB_zoom)

# Keep the clipped layers for 47_compare_tang_werner.R
st_write(rbind(W_all, W_asm, W_lsm, MAUS),
         file.path(OUT_FIG, "46_werner_maus_ghana.gpkg"),
         delete_dsn = TRUE, quiet = TRUE)
message("Maps written to ", OUT_FIG)

# ================================================================
# 47_compare_tang_werner.R
# ----------------------------------------------------------------
# Compares three 2019 mining footprints for Ghana:
#   W = Tang & Werner (2023), all 74,548 polygons (= ASM + large-scale)
#   M = Maus et al. polygons (PATHS$mining_polygons; the P2 constraint)
#   F = own constrained footprint (P6_FINAL_FOOTPRINT/footprint_polygons.gpkg)
#
# Question: does W contain real mining that M misses AND that the
# classifier detects? If so, the Maus mask is too narrow and the
# constraint should become Maus UNION Werner.
#
# Reads the clipped layers from 46 if they exist (fast), otherwise the
# raw Werner shapefile.
#
# Outputs
#   P5_RESULTS/statistics/47_*.csv
#   P5_RESULTS/statistics/47_werner_ghana_annotated.gpkg
#   P5_RESULTS/figures/47_werner_comparison/*.png
# ================================================================

suppressPackageStartupMessages({
  library(sf)
  library(dplyr)
  library(ggplot2)
})
if (!exists("PATHS")) source("00_config.R")
sf_use_s2(FALSE)

WERNER_BASE <- Sys.getenv("WERNER_BASE",
                          unset = file.path(DATA_ROOT, "Werner_polygons"))
CLIPPED_46  <- file.path(PATHS$figures, "46_werner_maus",
                         "46_werner_maus_ghana.gpkg")
FOOTPRINT   <- file.path(PATHS$final, "footprint_polygons.gpkg")
FP_YEAR     <- 2019
NEW_SITE_MAX_MAUS <- 0.05   # Werner polygon counts as "new" if <5% inside Maus
DETECTED_MIN_FP   <- 0.10   # ... and as "detected" if >=10% inside footprint

OUT_STAT <- results_stat_dir()
OUT_FIG  <- results_fig_dir("47_werner_comparison")

# ---------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------
ghana <- st_read(PATHS$ghana_districts, quiet = TRUE) |>
  st_make_valid() |> st_transform(GHANA_CRS) |>
  st_union() |> st_make_valid()

# Clip to Ghana and normalise columns (the .gdb calls its geometry
# "Shape", shapefiles "geometry" - st_sf() makes them identical)
prep <- function(x) {
  x <- st_zm(x) |> st_make_valid() |> st_transform(GHANA_CRS)
  x <- x[!st_is_empty(x), ]
  x <- x[lengths(st_intersects(x, ghana)) > 0, ]
  x <- suppressWarnings(st_intersection(x, ghana))
  x <- suppressWarnings(st_collection_extract(x, "POLYGON"))
  st_sf(geometry = st_geometry(x))
}
dissolve <- function(x) st_make_valid(st_union(st_geometry(x)))
km2      <- function(g) sum(as.numeric(st_area(g))) / 1e6
pct      <- function(a, b) 100 * a / b

# Share of each polygon in `polys` that lies inside the dissolved `mask`
cover_share <- function(polys, mask) {
  pid <- seq_len(nrow(polys))
  i <- suppressWarnings(st_intersection(st_sf(pid = pid,
                                              geometry = st_geometry(polys)),
                                        mask))
  out <- numeric(nrow(polys))
  if (nrow(i)) {
    a <- tapply(as.numeric(st_area(i)), i$pid, sum)
    out[as.integer(names(a))] <- a
  }
  out / as.numeric(st_area(polys))
}

zone_of <- function(x) {
  lat <- st_coordinates(st_transform(st_centroid(st_geometry(x)), 4326))[, 2]
  factor(ifelse(lat >= NORTHERN_LAT, "northern_savannah",
                ifelse(lat >= COASTAL_LAT, "forest_transition", "coastal")),
         levels = ZONE_ORDER)
}

# ---------------------------------------------------------------
# 1. Read data
# ---------------------------------------------------------------
if (file.exists(CLIPPED_46)) {
  message("Reading clipped layers from 46")
  L <- st_read(CLIPPED_46, quiet = TRUE)
  W <- st_sf(geometry = st_geometry(L[L$source == "Werner (all)", ]))
  M <- st_sf(geometry = st_geometry(L[L$source == "Maus", ]))
} else {
  message("46 output not found - reading raw files")
  sup <- list.dirs(WERNER_BASE, recursive = FALSE)
  sup <- sup[grepl("^Supplementary", basename(sup))][1]
  f_w <- list.files(file.path(sup, "74548 mine polygons"),
                    pattern = "\\.shp$", full.names = TRUE)[1]
  W <- prep(st_read(f_w, quiet = TRUE))
  M <- prep(st_read(PATHS$mining_polygons, quiet = TRUE))
}

# Own footprint: keep the 2019 mining polygons
fp_layers <- st_layers(FOOTPRINT)
message("Footprint layers: ", paste(fp_layers$name, collapse = ", "))
# One layer per year (footprint_2000 ... footprint_2019, onset)
fp_layer <- paste0("footprint_", FP_YEAR)
if (!fp_layer %in% fp_layers$name) stop("Layer ", fp_layer, " not in ", FOOTPRINT)
F_raw <- st_read(FOOTPRINT, layer = fp_layer, quiet = TRUE)
message("Footprint layer ", fp_layer, ": ", nrow(F_raw), " polygons; columns: ",
        paste(names(F_raw), collapse = ", "))

# Prefer the readable class_name column over the numeric class id
ccol <- intersect(c("class_name", "class"), names(F_raw))[1]
if (!is.na(ccol)) {
  cat("\nFootprint classes:\n"); print(table(F_raw[[ccol]], useNA = "ifany"))
  is_min <- grepl("min", F_raw[[ccol]], ignore.case = TRUE) |
    as.character(F_raw[[ccol]]) == as.character(CLASS_IDS[["Mining"]])
  if (any(is_min)) {
    F_raw <- F_raw[is_min, ]
    message("Using mining class only (", sum(is_min), " polygons)")
  } else {
    message("No mining class recognised - using all footprint polygons")
  }
}
F <- prep(F_raw)
if (!nrow(F)) stop("Footprint is empty after filtering - check layer and class column.")

W_u <- dissolve(W); M_u <- dissolve(M); F_u <- dissolve(F)
WM_u <- st_make_valid(st_union(W_u, M_u))

# ---------------------------------------------------------------
# 2. Totals and pairwise area overlap
# ---------------------------------------------------------------
sets <- list(Werner = W_u, Maus = M_u, Footprint = F_u)
area <- sapply(sets, km2)

totals <- data.frame(dataset  = names(sets),
                     n_polys  = c(nrow(W), nrow(M), nrow(F)),
                     area_km2 = round(area, 1))

ov <- matrix(NA_real_, 3, 3, dimnames = list(share_of = names(sets),
                                             inside   = names(sets)))
for (a in names(sets)) for (b in names(sets))
  ov[a, b] <- if (a == b) 1 else
    km2(st_intersection(sets[[a]], sets[[b]])) / area[[a]]

# ---------------------------------------------------------------
# 3. What Werner adds beyond Maus, and what the footprint sees there
# ---------------------------------------------------------------
W_only <- st_make_valid(st_difference(W_u, M_u))
M_only <- st_make_valid(st_difference(M_u, W_u))
F_in_M      <- km2(st_intersection(F_u, M_u))
F_in_W_only <- km2(st_intersection(F_u, W_only))
F_outside   <- km2(st_difference(F_u, WM_u))

additions <- data.frame(
  metric = c("Werner-only area (km2)",
             "Maus-only area (km2)",
             "Mask gain if Maus U Werner (% of Maus area)",
             "Footprint inside Maus (km2)",
             "Footprint inside Werner-only (km2)",
             "Footprint gain if Maus U Werner (% of footprint in Maus)",
             "Footprint outside both (km2)"),
  value = round(c(km2(W_only), km2(M_only),
                  pct(km2(W_only), area[["Maus"]]),
                  F_in_M, F_in_W_only,
                  pct(F_in_W_only, F_in_M),
                  F_outside), 2))

# ---------------------------------------------------------------
# 4. Per-polygon view: Werner sites missing from Maus
# ---------------------------------------------------------------
W$area_ha    <- as.numeric(st_area(W)) / 1e4
W$share_maus <- cover_share(W, M_u)
W$share_fp   <- cover_share(W, F_u)
W$zone       <- zone_of(W)
W$new_site   <- W$share_maus <  NEW_SITE_MAX_MAUS
W$detected   <- W$share_fp   >= DETECTED_MIN_FP
W$status     <- factor(ifelse(!W$new_site, "Also in Maus",
                              ifelse(W$detected, "New - detected by footprint",
                                     "New - not detected")),
                       levels = c("Also in Maus", "New - detected by footprint",
                                  "New - not detected"))

# Mirror view: Maus polygons that Werner misses
M$share_werner <- cover_share(M, W_u)

by_zone <- st_drop_geometry(W) |>
  group_by(zone) |>
  summarise(n_werner          = n(),
            area_werner_km2   = sum(area_ha) / 100,
            n_new             = sum(new_site),
            area_new_km2      = sum(area_ha[new_site]) / 100,
            n_new_detected    = sum(new_site & detected),
            area_new_det_km2  = sum(area_ha[new_site & detected]) / 100,
            pct_new_detected  = 100 * n_new_detected / pmax(n_new, 1),
            .groups = "drop") |>
  mutate(across(where(is.numeric), ~ round(.x, 2)))

size_classes <- st_drop_geometry(W) |>
  filter(new_site) |>
  mutate(size = cut(area_ha, c(0, 1, 5, 25, 100, Inf),
                    labels = c("<1 ha", "1-5 ha", "5-25 ha",
                               "25-100 ha", ">100 ha"))) |>
  group_by(size) |>
  summarise(n = n(), area_km2 = round(sum(area_ha) / 100, 2),
            pct_detected = round(100 * mean(detected), 1), .groups = "drop")

# ---------------------------------------------------------------
# 5. Write tables and layers
# ---------------------------------------------------------------
write.csv(totals,       file.path(OUT_STAT, "47_totals.csv"), row.names = FALSE)
write.csv(round(ov, 3), file.path(OUT_STAT, "47_overlap_matrix.csv"))
write.csv(additions,    file.path(OUT_STAT, "47_werner_additions.csv"), row.names = FALSE)
write.csv(by_zone,      file.path(OUT_STAT, "47_werner_by_zone.csv"), row.names = FALSE)
write.csv(size_classes, file.path(OUT_STAT, "47_new_sites_by_size.csv"), row.names = FALSE)
st_write(W, file.path(OUT_STAT, "47_werner_ghana_annotated.gpkg"),
         delete_dsn = TRUE, quiet = TRUE)

# ---------------------------------------------------------------
# 6. Maps
# ---------------------------------------------------------------
zoom <- st_bbox(c(xmin = -2.6, xmax = -1.3, ymin = 5.0, ymax = 6.8),
                crs = st_crs(4326)) |> st_as_sfc() |> st_transform(GHANA_CRS)
zb <- st_bbox(zoom)

status_cols <- c("Also in Maus"                = "grey55",
                 "New - detected by footprint" = "#D55E00",
                 "New - not detected"          = "#E69F00")

status_map <- function(bbox = NULL, lw = 0.4) {
  p <- ggplot() +
    geom_sf(data = ghana, fill = "grey97", colour = "grey55", linewidth = 0.3) +
    geom_sf(data = st_sf(geometry = M_u), fill = "#56B4E9", colour = NA,
            alpha = 0.5) +
    geom_sf(data = W, aes(fill = status, colour = status), linewidth = lw) +
    scale_fill_manual(values = status_cols, name = NULL, drop = FALSE) +
    scale_colour_manual(values = status_cols, name = NULL, drop = FALSE) +
    labs(title = "Tang & Werner polygons vs Maus mask (blue)",
         subtitle = sprintf("New = <%.0f%% inside Maus; detected = >=%.0f%% inside own footprint",
                            100 * NEW_SITE_MAX_MAUS, 100 * DETECTED_MIN_FP)) +
    theme_minimal(base_size = 10) +
    theme(legend.position = "bottom", axis.title = element_blank())
  if (is.null(bbox))
    p + geom_sf(data = zoom, fill = NA, colour = "black", linewidth = 0.4)
  else
    p + coord_sf(xlim = bbox[c("xmin", "xmax")],
                 ylim = bbox[c("ymin", "ymax")], expand = FALSE)
}

p_nat  <- status_map()
p_zoom <- status_map(zb, lw = 0.2)
ggsave(file.path(OUT_FIG, "47_werner_status_ghana.png"),
       p_nat,  width = 7, height = 9, dpi = 300, bg = "white")
ggsave(file.path(OUT_FIG, "47_werner_status_goldbelt.png"),
       p_zoom, width = 7, height = 9, dpi = 300, bg = "white")
print(p_nat); print(p_zoom)

# ---------------------------------------------------------------
# 7. Console summary
# ---------------------------------------------------------------
cat("\n==== Totals (Ghana, 2019) ====\n");          print(totals, row.names = FALSE)
cat("\n==== Overlap: share of ROW inside COLUMN ====\n"); print(round(ov, 3))
cat("\n==== What Werner adds beyond Maus ====\n");  print(additions, row.names = FALSE)
cat("\n==== Werner polygons by zone ====\n");      print(as.data.frame(by_zone))
cat("\n==== New Werner sites by size ====\n");     print(as.data.frame(size_classes))
cat(sprintf("\nMaus polygons with <5%% Werner cover: %d of %d (%.1f km2)\n",
            sum(M$share_werner < 0.05), nrow(M),
            sum(as.numeric(st_area(M))[M$share_werner < 0.05]) / 1e6))

mask_gain <- pct(km2(W_only), area[["Maus"]])
fp_gain   <- pct(F_in_W_only, F_in_M)
n_new <- sum(W$new_site); n_det <- sum(W$new_site & W$detected)

cat(sprintf(paste0(
  "\n==== Verdict inputs ====\n",
  "Mask gain from adding Werner : %5.1f %% of Maus area\n",
  "Footprint gain               : %5.1f %% of current footprint\n",
  "New Werner sites detected    : %d of %d (%.0f %%)\n"),
  mask_gain, fp_gain, n_det, n_new, pct(n_det, max(n_new, 1))))

if (!is.finite(fp_gain)) fp_gain <- 0
cat(if (fp_gain > 10 && pct(n_det, max(n_new, 1)) > 30)
  "-> Maus mask cuts off real mining your model finds: constrain with Maus U Werner.\n"
  else if (fp_gain > 5)
    "-> Borderline: run 30/70 with Maus U Werner as a sensitivity check and report both.\n"
  else
    "-> Little is lost: keep Maus as the constraint, use Werner as independent validation.\n")