# =============================================================
# MERGER: ROUND-1 (mining buffer) + ROUND-2 (eco-zone) TRAINING DATA
# -------------------------------------------------------------
# INPUTS:
#   - round_1_csv : original Mining_Training_Data_2019.csv
#   - round_2_dir : directory containing the 3 NewSamples_All_*.csv
#                   files exported from GEE (Northern, ForestTransition,
#                   Coastal). The script auto-detects all matching files.
#
# OUTPUT:
#   - combined CSV with the original 10 columns in the original order,
#     plus 'source' and 'eco_zone' appended at the end. The original
#     R pipeline ignores the trailing columns; downstream scripts can
#     use them for ablations and stratified CV.
#
# DESIGN CHOICES:
#   - 'zone' (numeric) is preserved: 1/2/3 for round-1 mining buffers,
#     0 for round-2 eco-zone samples. Allows filtering by sampling stratum.
#   - 'zone_name' is "Mining_Areas"/"Buffer_1_2km"/"Buffer_2_5km" for
#     round-1, "EcoZone_<Zone>" for round-2. round-1 samples get assigned eco_zone
#   - Duplicate detection: rows with identical (lon, lat) are flagged
#     and the round-2 row is dropped (round-1 takes priority).
# =============================================================

# --- CONFIG -------------------------------------------------------
# Data folder: same convention as 00_config.R (env var GHANA_MINING_DATA)
DATA_ROOT   <- Sys.getenv("GHANA_MINING_DATA", unset = "data")
round_1_csv <- file.path(DATA_ROOT, "Training_data", "Mining_Training_Data_2019.csv")
round_2_dir <- file.path(DATA_ROOT, "round2")
output_csv  <- file.path(DATA_ROOT, "Mining_Training_Data_2019_combined.csv")

# Yamba 2023 latitude boundaries (deg N) for assigning eco-zone
# to round-1 points (which were sampled by mining buffer, not zone).
# Adjust here if you switch to actual zone polygons.
LAT_NORTHERN_MIN         <- 8.0   # >= this → Northern Savannah
LAT_FOREST_TRANSITION_MIN <- 6.0  # 6.0 <= lat < 8.0 → Forest-Transition
# < 6.0 → Coastal
# -----------------------------------------------------------------


# --- 1. Load round-1 ---------------------------------------------
r1 <- read.csv(round_1_csv, stringsAsFactors = FALSE)
expected_r1 <- c("longitude","latitude","zone","zone_name",
                 "landcover_code","class_name","sampling_method",
                 "notes","verified","timestamp")
missing_r1 <- setdiff(expected_r1, names(r1))
if (length(missing_r1) > 0) {
  stop("Round-1 CSV missing columns: ", paste(missing_r1, collapse = ", "))
}
r1 <- r1[, expected_r1]                 # enforce column order
r1$source <- "round_1_mining_buffer"

# Assign eco-zone to round-1 points by latitude
assign_eco_zone <- function(lat) {
  ifelse(lat >= LAT_NORTHERN_MIN, "Northern",
         ifelse(lat >= LAT_FOREST_TRANSITION_MIN, "ForestTransition",
                "Coastal"))
}
r1$eco_zone <- assign_eco_zone(r1$latitude)

cat(sprintf("Round-1 loaded: %d rows from %s\n", nrow(r1), round_1_csv))


# --- 2. Load all round-2 CSVs ------------------------------------
r2_files <- list.files(round_2_dir,
                       pattern = "^NewSamples_All_.*\\.csv$",
                       full.names = TRUE)
if (length(r2_files) == 0) {
  stop("No round-2 CSVs found in ", round_2_dir,
       ". Expected files like NewSamples_All_Northern_Drive.csv")
}
cat(sprintf("Found %d round-2 file(s): %s\n",
            length(r2_files),
            paste(basename(r2_files), collapse = ", ")))

r2_list <- lapply(r2_files, function(f) {
  d <- read.csv(f, stringsAsFactors = FALSE)
  # Round-2 export columns from the GEE script:
  #   longitude, latitude, class_name, landcover_code, eco_zone,
  #   zone, zone_name, sampling_method, notes, verified, source, timestamp
  expected_r2 <- c("longitude","latitude","class_name","landcover_code",
                   "eco_zone","zone","zone_name","sampling_method",
                   "notes","verified","source","timestamp")
  missing_r2 <- setdiff(expected_r2, names(d))
  if (length(missing_r2) > 0) {
    stop("Round-2 CSV ", f, " missing columns: ",
         paste(missing_r2, collapse = ", "))
  }
  d
})
r2 <- do.call(rbind, r2_list)

# Reorder to match round-1 column order, then append source + eco_zone
r2 <- r2[, c(expected_r1, "source", "eco_zone")]

cat(sprintf("Round-2 loaded: %d rows total\n", nrow(r2)))


# --- 3. Duplicate detection (lon/lat at 6 decimal precision ~0.1 m) -
key_r1 <- paste(round(r1$longitude, 6), round(r1$latitude, 6), sep = "_")
key_r2 <- paste(round(r2$longitude, 6), round(r2$latitude, 6), sep = "_")
dup_in_r2 <- key_r2 %in% key_r1
if (any(dup_in_r2)) {
  cat(sprintf("WARNING: %d round-2 rows duplicate round-1 coordinates — dropped.\n",
              sum(dup_in_r2)))
  r2 <- r2[!dup_in_r2, , drop = FALSE]
}
# Round-2 internal duplicates
dup_within_r2 <- duplicated(key_r2[!dup_in_r2])
if (any(dup_within_r2)) {
  cat(sprintf("WARNING: %d round-2 rows duplicate other round-2 rows — dropped.\n",
              sum(dup_within_r2)))
  r2 <- r2[!dup_within_r2, , drop = FALSE]
}


# --- 4. Bind and validate ----------------------------------------
combined <- rbind(r1, r2)

# Sanity: every row has a class, code, source, eco_zone
stopifnot(all(!is.na(combined$class_name)),
          all(!is.na(combined$landcover_code)),
          all(combined$source %in% c("round_1_mining_buffer",
                                     "round_2_eco_zone")),
          all(combined$eco_zone %in% c("Northern",
                                       "ForestTransition",
                                       "Coastal")))

# Sanity: class_name ↔ landcover_code consistency
class_map <- unique(combined[, c("class_name","landcover_code")])
if (nrow(class_map) != length(unique(class_map$class_name))) {
  stop("Inconsistent class_name ↔ landcover_code mapping in inputs.")
}


# --- 5. Summary --------------------------------------------------
cat("\n=========================================\n")
cat("MERGE SUMMARY\n")
cat("=========================================\n")
cat(sprintf("Round-1 rows:  %d\n", sum(combined$source == "round_1_mining_buffer")))
cat(sprintf("Round-2 rows:  %d\n", sum(combined$source == "round_2_eco_zone")))
cat(sprintf("TOTAL rows:    %d\n\n", nrow(combined)))

cat("Per-zone counts:\n")
print(table(combined$eco_zone, combined$source))

cat("\nPer-class x per-zone counts:\n")
print(table(combined$class_name, combined$eco_zone))


# --- 6. Write output ---------------------------------------------
dir.create(dirname(output_csv), showWarnings = FALSE, recursive = TRUE)
write.csv(combined, output_csv, row.names = FALSE)
cat(sprintf("\nWritten: %s\n", output_csv))
cat(sprintf("Schema: %s\n", paste(names(combined), collapse = ", ")))