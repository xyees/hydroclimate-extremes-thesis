# 04_prepare_daily_and_wb.R
# Purpose: Build clean daily wide data (1960–2019), annual water-balance
#          totals & residuals, and meteorological seasonal totals (DJF–SON).

source("00_config.R")

library(data.table)

# 1. Read selected basin ID and raw daily PM_CO2 data
id_file <- file.path(cfg$processed_folder, "selected_spain_basin_id.rds")
if (!file.exists(id_file)) {
  stop("Selected basin ID not found: ", id_file, ". Run the basin selection step first.")
}
basin_id <- as.character(readRDS(id_file))

daily_file_name <- paste0(
  "hydrological_component_pre_aet_q_tws_1960_2019_daily_",
  cfg$pet_method,
  ".rds"
)
daily_file <- find_raw_file(daily_file_name)

raw_data <- as.data.table(readRDS(daily_file))

raw_vars <- c("pre", "aet", "pet", "qsim", "q_surf", "tws")
clean_vars <- c("P", "AET", "PET", "Q", "Q_surf", "TWS")

basin_data <- raw_data[
  as.character(basin) == basin_id &
    as.character(pet_method) == cfg$pet_method &
    tolower(trimws(as.character(variable))) %in% raw_vars,
  .(
    date = calendar_day(date),
    variable = tolower(trimws(as.character(variable))),
    values
  )
]
rm(raw_data)

# Keep 31 Dec 1959 if available so 1 Jan 1960 has a storage change
basin_data <- unique(
  basin_data[date >= (cfg$study_start - 1L) & date <= cfg$study_end]
)

if (anyDuplicated(basin_data, by = c("date", "variable")) > 0L) {
  stop("Conflicting duplicate values found for the same date and variable.")
}

# 2. Reshape to wide daily table and compute daily storage change
daily_wide <- dcast(basin_data, date ~ variable, value.var = "values")
setnames(daily_wide, old = raw_vars, new = clean_vars)

calendar <- data.table(
  date = seq(cfg$study_start - 1L, cfg$study_end, by = "day")
)
daily <- merge(calendar, daily_wide, by = "date", all.x = TRUE)
setorder(daily, date)

# TWS is end-of-day storage (mm); daily change = today minus yesterday
daily[, delta_TWS := TWS - shift(TWS, 1L, type = "lag")]

# Restrict main daily table to the study period (1960-01-01 to 2019-12-31)
daily <- daily[date >= cfg$study_start & date <= cfg$study_end]
daily[, `:=`(
  basin = basin_id,
  year  = as.integer(format(date, "%Y")),
  month = as.integer(format(date, "%m"))
)]

if (any(!vapply(daily[, ..clean_vars], function(x) all(is.finite(x)), logical(1)))) {
  stop("Missing or non-finite values found in daily components for basin ", basin_id)
}

saveRDS(daily, file.path(cfg$processed_folder, "daily_spain_basin.rds"))

# 3. Calculate annual totals and water-balance closure (1960–2019)
annual <- daily[, .(
  days         = .N,
  P_mm         = sum(P),
  AET_mm       = sum(AET),
  PET_mm       = sum(PET),
  Q_mm         = sum(Q),
  Q_surf_mm    = sum(Q_surf),
  mean_TWS_mm  = mean(TWS),
  delta_TWS_mm = sum(delta_TWS)
), by = .(basin, year)]

annual[, P_minus_AET_minus_Q_mm := P_mm - AET_mm - Q_mm]
annual[, residual_mm := P_minus_AET_minus_Q_mm - delta_TWS_mm]
annual[, residual_percent_P := fifelse(
  P_mm > 0, 100 * residual_mm / P_mm, NA_real_
)]

saveRDS(annual, file.path(cfg$processed_folder, "annual_spain_basin.rds"))
fwrite(
  annual,
  file.path(cfg$table_folder, "spain_annual_water_balance.csv"),
  na = "NA"
)

# 4. Calculate complete meteorological seasonal totals (DJF, MAM, JJA, SON)
daily[, season := fifelse(
  month %in% c(12L, 1L, 2L), "DJF",
  fifelse(
    month %in% c(3L, 4L, 5L), "MAM",
    fifelse(month %in% c(6L, 7L, 8L), "JJA", "SON")
  )
)]

# December belongs to the following year's DJF season
daily[, season_year := fifelse(month == 12L, year + 1L, year)]
daily[, season := factor(season, levels = c("DJF", "MAM", "JJA", "SON"))]

seasonal <- daily[, .(
  days_present = .N,
  P_mm         = sum(P),
  AET_mm       = sum(AET),
  PET_mm       = sum(PET),
  Q_mm         = sum(Q),
  Q_surf_mm    = sum(Q_surf),
  mean_TWS_mm  = mean(TWS),
  delta_TWS_mm = sum(delta_TWS)
), by = .(basin, season_year, season)]

seasonal[, season_start := fifelse(
  season == "DJF", as.Date(paste0(season_year - 1L, "-12-01")),
  fifelse(
    season == "MAM", as.Date(paste0(season_year, "-03-01")),
    fifelse(
      season == "JJA", as.Date(paste0(season_year, "-06-01")),
      as.Date(paste0(season_year, "-09-01"))
    )
  )
)]

seasonal[, season_end := fifelse(
  season == "DJF", as.Date(paste0(season_year, "-02-28")),
  fifelse(
    season == "MAM", as.Date(paste0(season_year, "-05-31")),
    fifelse(
      season == "JJA", as.Date(paste0(season_year, "-08-31")),
      as.Date(paste0(season_year, "-11-30"))
    )
  )
)]

is_leap <- (seasonal$season_year %% 4L == 0L & seasonal$season_year %% 100L != 0L) |
  (seasonal$season_year %% 400L == 0L)
seasonal[
  season == "DJF" & is_leap,
  season_end := as.Date(paste0(season_year, "-02-29"))
]

seasonal[, expected_days := as.integer(season_end - season_start) + 1L]

seasonal_complete <- seasonal[
  days_present == expected_days &
    season_start >= cfg$study_start &
    season_end <= cfg$study_end
]
setorder(seasonal_complete, season, season_year)

saveRDS(seasonal_complete, file.path(cfg$processed_folder, "seasonal_spain_basin.rds"))
fwrite(
  seasonal_complete,
  file.path(cfg$table_folder, "seasonal_totals_1960_2019.csv"),
  na = "NA"
)

valid_wb <- annual[is.finite(residual_mm)]
message(
  "Step 04 complete for basin ", basin_id,
  ": Mean annual water-balance residual = ",
  round(mean(valid_wb$residual_mm), 2), " mm (",
  round(mean(abs(valid_wb$residual_percent_P)), 2), "% mean abs % of P)."
)