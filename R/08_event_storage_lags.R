# 08_event_storage_lags.R
# Purpose: Analyze TWS and Q responses from day 0 to day +7 after normal vs.
#          extreme wet days for the Spanish study basin (1960–2019).


source("00_config.R")

library(data.table)

# 1. Resolve folders and lag settings with safe fallbacks
processed_dir <- if (!is.null(cfg$processed_folder)) {
  cfg$processed_folder
} else {
  file.path("data", "processed")
}

table_dir <- if (!is.null(cfg$table_folder)) {
  cfg$table_folder
} else {
  file.path("results", "tables", "spain")
}

dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

days_after <- if (!is.null(cfg$lag_days_after)) {
  as.integer(cfg$lag_days_after)
} else if (!is.null(cfg$max_lag_days)) {
  as.integer(cfg$max_lag_days)
} else {
  7L
}

wet_min_mm <- if (!is.null(cfg$wet_day_min_mm)) {
  as.numeric(cfg$wet_day_min_mm)
} else if (!is.null(cfg$wet_day_threshold_mm)) {
  as.numeric(cfg$wet_day_threshold_mm)
} else {
  1.0
}

lags <- 0:days_after

# 2. Load daily extremes file from Step 05
daily_file <- file.path(processed_dir, "daily_spain_extremes.rds")
if (!file.exists(daily_file)) {
  stop("Missing daily extremes file: ", daily_file, ". Run Step 05 first.")
}

daily <- as.data.table(readRDS(daily_file))
daily[, date := calendar_day(date)]
setorder(daily, date)

if (!"wet_day" %in% names(daily)) {
  daily[, wet_day := is.finite(P) & (P >= wet_min_mm)]
}
if (!"heavy_P_day" %in% names(daily)) {
  stop("Missing 'heavy_P_day' column in daily_spain_extremes.rds. Run Step 05 first.")
}

basin_id <- as.character(daily$basin[1])

# 3. Select wet days with complete [-1, +days_after] window
rain_days <- daily[
  wet_day == TRUE &
    is.finite(P) &
    is.finite(TWS) &
    is.finite(Q) &
    date > min(daily$date) &
    date <= (max(daily$date) - days_after),
  .(rain_date = date, rainfall_mm = P, extreme = as.logical(heavy_P_day))
]

rain_days[is.na(extreme), extreme := FALSE]
rain_days[, rain_group := fifelse(extreme, "Extreme wet day", "Normal wet day")]

# Match storage and runoff on the day immediately before rainfall (day -1)
prev_idx <- match(rain_days$rain_date - 1L, daily$date)
rain_days[, `:=`(
  TWS_before_mm = daily$TWS[prev_idx],
  Q_before_mm   = daily$Q[prev_idx]
)]
rain_days <- rain_days[is.finite(TWS_before_mm) & is.finite(Q_before_mm)]

# 4. Expand across lags 0..days_after and compute changes from day -1
n_rain <- nrow(rain_days)
windows <- rain_days[rep(seq_len(n_rain), each = length(lags))]
windows[, days_after_rain := rep(lags, times = n_rain)]
windows[, followup_date := rain_date + days_after_rain]

fup_idx <- match(windows$followup_date, daily$date)
windows[, `:=`(
  basin             = basin_id,
  TWS_followup_mm   = daily$TWS[fup_idx],
  Q_followup_mm     = daily$Q[fup_idx]
)]

windows[, `:=`(
  storage_change_mm = TWS_followup_mm - TWS_before_mm,
  runoff_change_mm  = Q_followup_mm - Q_before_mm
)]
windows <- windows[is.finite(storage_change_mm) & is.finite(runoff_change_mm)]

# 5. Summarize lag response by rainfall group
summary_by_lag <- windows[, .(
  basin                     = basin_id,
  wet_days_used             = .N,
  mean_rainfall_mm          = mean(rainfall_mm),
  mean_storage_before_mm    = mean(TWS_before_mm),
  mean_storage_change_mm    = mean(storage_change_mm),
  median_storage_change_mm  = median(storage_change_mm),
  pct_with_storage_gain     = 100 * mean(storage_change_mm > 0),
  mean_runoff_followup_mm   = mean(Q_followup_mm),
  mean_runoff_change_mm     = mean(runoff_change_mm)
), by = .(rain_group, days_after_rain)]

setorder(summary_by_lag, days_after_rain, rain_group)

comparison <- dcast(
  summary_by_lag,
  basin + days_after_rain ~ rain_group,
  value.var = "mean_storage_change_mm"
)
setnames(
  comparison,
  c("Normal wet day", "Extreme wet day"),
  c("normal_mean_change_mm", "extreme_mean_change_mm")
)
comparison[, extreme_minus_normal_mm := extreme_mean_change_mm - normal_mean_change_mm]
setorder(comparison, days_after_rain)

# 6. Save lag tables and processed windows
saveRDS(windows, file.path(processed_dir, "spain_rain_lag_windows.rds"))
fwrite(summary_by_lag, file.path(table_dir, "rainfall_storage_by_lag.csv"), na = "NA")
fwrite(comparison, file.path(table_dir, "normal_vs_extreme_rain_storage.csv"), na = "NA")

print(comparison[days_after_rain %in% intersect(c(0L, 1L, 3L, 7L), lags)])
message("Step 08 complete: Saved storage and runoff lag tables to ", table_dir)