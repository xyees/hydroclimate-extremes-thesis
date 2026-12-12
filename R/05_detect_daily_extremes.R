# 05_detect_daily_extremes.R
# Purpose: Detect wet days, heavy precipitation days (wet-day Q90), and
#          Extreme AET Events (ExEvEs: pentad-standardized Q80 runs with
#          at least one peak day > Q95) using the 1961–1990 baseline.

source("00_config.R")

library(data.table)

# 1. Load daily data prepared in Step 04
daily_file <- file.path(cfg$processed_folder, "daily_spain_basin.rds")
if (!file.exists(daily_file)) {
  stop("Missing daily input file: ", daily_file, ". Run Step 04 first.")
}

daily <- as.data.table(readRDS(daily_file))
setorder(daily, date)

required_cols <- c("date", "basin", "P", "AET", "PET", "Q", "Q_surf", "TWS")
if (!all(required_cols %in% names(daily))) {
  stop("Daily dataset is missing required columns.")
}

if (!"year" %in% names(daily)) {
  daily[, year := as.integer(format(date, "%Y"))]
}

# Safe fallbacks if cfg fields are not set
base_start  <- if (!is.null(cfg$baseline_start)) cfg$baseline_start else 1961L
base_end    <- if (!is.null(cfg$baseline_end))   cfg$baseline_end   else 1990L
wet_min_mm  <- if (!is.null(cfg$wet_day_min_mm)) wet_min_mm <- cfg$wet_day_min_mm else 1
p_q90_prob  <- if (!is.null(cfg$P_wet_percentile)) p_q90_prob <- cfg$P_wet_percentile else 0.90
aet_q80_prob <- if (!is.null(cfg$AET_start_percentile)) cfg$AET_start_percentile else 0.80
aet_q95_prob <- if (!is.null(cfg$AET_peak_percentile))  cfg$AET_peak_percentile  else 0.95

daily[, in_reference_period := (year >= base_start) & (year <= base_end)]

# 2. Wet days and heavy precipitation days (P > Q90 of 1961–1990 wet days) --
daily[, wet_day := is.finite(P) & (P >= wet_min_mm)]

ref_wet_P <- daily[in_reference_period & wet_day & is.finite(P), P]
if (length(ref_wet_P) == 0L) {
  stop("No finite precipitation values found on 1961–1990 wet days.")
}

P_Q90 <- as.numeric(quantile(ref_wet_P, probs = p_q90_prob, names = FALSE))
daily[, heavy_P_day := wet_day & is.finite(P) & (P > P_Q90)]

# 3. Five-day (pentad) climatology and standardized AET_z
month_day <- format(daily$date, "%m-%d")
month_day[month_day == "02-29"] <- "02-28"
day_of_year <- as.integer(format(as.Date(paste0("2001-", month_day)), "%j"))
daily[, pentad := ((day_of_year - 1L) %/% 5L) + 1L]

aet_clim <- daily[in_reference_period & is.finite(AET), .(
  AET_pentad_mean = mean(AET),
  AET_pentad_sd   = sd(AET)
), by = pentad]

if (any(!is.finite(aet_clim$AET_pentad_sd)) || any(aet_clim$AET_pentad_sd <= 0)) {
  stop("Invalid or zero pentad standard deviation in AET climatology.")
}

daily <- merge(daily, aet_clim, by = "pentad", all.x = TRUE)
setorder(daily, date)

daily[, AET_z := (AET - AET_pentad_mean) / AET_pentad_sd]

ref_aet_z <- daily[in_reference_period & is.finite(AET_z), AET_z]
if (length(ref_aet_z) == 0L) {
  stop("No finite standardized AET_z values in 1961–1990 reference period.")
}

AET_Q80 <- as.numeric(quantile(ref_aet_z, probs = aet_q80_prob, names = FALSE))
AET_Q95 <- as.numeric(quantile(ref_aet_z, probs = aet_q95_prob, names = FALSE))

# 4. Identify Extreme AET Events (ExEvEs) 
# Consecutive runs where AET_z > Q80 containing at least one peak day > Q95
daily[, above_AET_Q80 := is.finite(AET_z) & (AET_z > AET_Q80)]
daily[, run_id := rleid(above_AET_Q80)]

daily[, AET_event_day := FALSE]
daily[above_AET_Q80 == TRUE, AET_event_day := any(AET_z > AET_Q95), by = run_id]

aet_event_catalogue <- daily[AET_event_day == TRUE, .(
  start_date           = min(date),
  end_date             = max(date),
  duration_days        = .N,
  peak_AET_z           = max(AET_z),
  mean_AET_z           = mean(AET_z),
  total_AET_mm         = sum(AET),
  touches_study_window = (min(date) == cfg$study_start) | (max(date) == cfg$study_end)
), by = .(basin, event_id = run_id)]

setorder(aet_event_catalogue, start_date)

# 5. Annual extreme summaries
annual_extremes <- daily[, .(
  wet_days        = sum(wet_day),
  dry_days        = sum(!wet_day),
  heavy_P_days    = sum(heavy_P_day),
  P_total_mm      = sum(P),
  P_heavy_mm      = sum(P[heavy_P_day]),
  P_other_mm      = sum(P[!heavy_P_day]),
  AET_event_days  = sum(AET_event_day),
  AET_total_mm    = sum(AET),
  AET_event_mm    = sum(AET[AET_event_day]),
  AET_other_mm    = sum(AET[!AET_event_day])
), by = .(basin, year)]

annual_extremes[, P_heavy_percent := fifelse(
  P_total_mm > 0, 100 * P_heavy_mm / P_total_mm, NA_real_
)]
annual_extremes[, AET_event_percent := fifelse(
  AET_total_mm > 0, 100 * AET_event_mm / AET_total_mm, NA_real_
)]
setorder(annual_extremes, year)

# 6. Save outputs
thresholds <- data.table(
  basin                  = daily$basin[1],
  reference_start        = base_start,
  reference_end          = base_end,
  wet_day_min_mm         = wet_min_mm,
  P_wet_day_Q90_mm       = P_Q90,
  AET_standardized_Q80   = AET_Q80,
  AET_standardized_Q95   = AET_Q95,
  n_exeve_events_1960_2019 = nrow(aet_event_catalogue)
)

saveRDS(daily, file.path(cfg$processed_folder, "daily_spain_extremes.rds"))
fwrite(thresholds, file.path(cfg$table_folder, "extreme_thresholds.csv"))
fwrite(aet_event_catalogue, file.path(cfg$table_folder, "aet_event_catalogue.csv"))
fwrite(annual_extremes, file.path(cfg$table_folder, "annual_extremes.csv"), na = "NA")

print(thresholds)
message(
  "Step 05 complete: Detected ", sum(daily$heavy_P_day),
  " heavy-rain days and ", nrow(aet_event_catalogue),
  " ExEvEs (", sum(daily$AET_event_day), " event days)."
)