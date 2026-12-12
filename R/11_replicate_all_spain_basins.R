# 11_replicate_all_spain_basins.R
# Replicate the complete Spain analytical pipeline (water balance, seasonal
# totals, daily P>Q90 & ExEvEs, extreme/non-extreme partitions, annual &
# seasonal trends, 15-yr moving-window variance, quantile regression, and
# lag 0..7 storage response) across ALL qualifying Spanish basins (>=90% overlap).

library(data.table)
library(sf)
library(Kendall)
library(quantreg)

if (file.exists("00_config.R")) {
  source("00_config.R")
}

raw_dir     <- file.path("data", "raw")
out_root    <- file.path("results", "tables", "spain_all_basins")
dir.create(out_root, recursive = TRUE, showWarnings = FALSE)

study_start <- as.Date("1960-01-01")
study_end   <- as.Date("2019-12-31")
ref_start   <- 1961L
ref_end     <- 1990L
sig_level   <- 0.05


# Helper Functions

find_file <- function(pattern) {
  hits <- list.files(raw_dir, pattern = pattern, recursive = TRUE, full.names = TRUE)
  if (length(hits) == 0L) stop("Could not find file matching: ", pattern, " in ", raw_dir)
  hits[1L]
}

safe_trend <- function(yr, val) {
  ok  <- is.finite(yr) & is.finite(val)
  yr  <- as.integer(yr[ok])
  val <- as.numeric(val[ok])
  
  if (length(val) < 10L) {
    return(data.table(years_used = length(val), sen_slope_per_decade = NA_real_, mk_p_value = NA_real_))
  }
  ord <- order(yr)
  yr  <- yr[ord]
  val <- val[ord]
  n   <- length(val)
  
  pairs       <- combn(seq_len(n), 2L)
  pair_slopes <- (val[pairs[2L, ]] - val[pairs[1L, ]]) / (yr[pairs[2L, ]] - yr[pairs[1L, ]])
  p_val       <- if (uniqueN(val) > 1L) as.numeric(Kendall::MannKendall(val)$sl) else 1.0
  
  data.table(
    years_used           = n,
    sen_slope_per_decade = 10 * median(pair_slopes),
    mk_p_value           = p_val
  )
}


# 1. Identify All Qualifying Spanish Basins (>=90% overlap + complete 1960-2019)

country_file <- file.path("results", "tables", "basin_main_country.csv")
if (!file.exists(country_file)) {
  country_file <- file.path("results", "tables", "audit", "basin_main_country.csv")
}
if (!file.exists(country_file)) {
  stop("Missing basin_main_country.csv in results/tables/ or results/tables/audit/.")
}

country_dt <- fread(country_file, colClasses = c(basin = "character"))
spain_cand <- country_dt[main_country == "Spain" & main_country_overlap_percent >= 90]
setorder(spain_cand, basin, -main_country_overlap_percent)
spain_cand <- unique(spain_cand, by = "basin")

# Calculate catchment area in km2 from catchment_info_table.rds
boundaries <- readRDS(find_file("^catchment_info_table[.]rds$"))
if (!inherits(boundaries, "sf")) {
  boundaries <- st_as_sf(as.data.frame(boundaries), sf_column_name = "geometry")
}
if (is.na(st_crs(boundaries))) st_crs(boundaries) <- 4326
boundaries$basin <- as.character(boundaries$basin)
boundaries <- boundaries[boundaries$basin %in% spain_cand$basin, ]
boundaries <- st_make_valid(st_transform(boundaries, 3035))

spain_cand[, basin_area_km2 := NA_real_]
for (i in seq_len(nrow(spain_cand))) {
  bid  <- spain_cand$basin[i]
  poly <- st_union(st_geometry(boundaries[boundaries$basin == bid, ]))
  spain_cand$basin_area_km2[i] <- as.numeric(st_area(poly)) / 1e6
}

# Read daily PM_CO2 dataset once into memory and filter to Spanish candidates
daily_rds <- find_file("^hydrological_component_pre_aet_q_tws_1960_2019_daily_pet_co2[.]rds$")
message("Loading daily PM_CO2 RDS file...")
raw_all <- as.data.table(readRDS(daily_rds))

req_vars <- c("pre", "aet", "pet", "qsim", "q_surf", "tws")
raw_spain <- raw_all[
  as.character(basin) %in% spain_cand$basin &
    as.character(pet_method) == "pet_co2" &
    variable %in% req_vars,
  .(basin = as.character(basin),
    date = as.Date(floor(as.numeric(date)), origin = "1970-01-01"),
    variable,
    values)
]
rm(raw_all)
gc()

raw_spain <- unique(raw_spain[date >= (study_start - 1L) & date <= study_end])

expected_days <- as.integer(study_end - study_start) + 1L
cov_dt <- raw_spain[
  date >= study_start & date <= study_end & is.finite(values),
  .(n_days = uniqueN(date)),
  by = .(basin, variable)
]
complete_ids <- cov_dt[n_days == expected_days, .(n_vars = .N), by = basin][n_vars == length(req_vars), basin]

eligible_spain <- spain_cand[basin %in% complete_ids]
setorder(eligible_spain, -basin_area_km2, basin)

cat("\nQualifying Spanish basins (>=90% overlap & complete 1960-2019 data):", nrow(eligible_spain), "\n")
print(eligible_spain)

# Containers for cross-basin master tables
master_summary   <- list()
master_wb        <- list()
master_extremes  <- list()
master_ann_tr    <- list()
master_seas_tr   <- list()
master_var_tr    <- list()
master_qr_tr     <- list()
master_lags      <- list()


# 2. Loop Over Every Qualifying Spanish Basin
for (b_idx in seq_len(nrow(eligible_spain))) {
  bid   <- eligible_spain$basin[b_idx]
  barea <- eligible_spain$basin_area_km2[b_idx]
  b_dir <- file.path(out_root, bid)
  dir.create(b_dir, recursive = TRUE, showWarnings = FALSE)
  
  message(sprintf("\n[%d/%d] Processing Spanish basin %s (%.1f km2)...",
                  b_idx, nrow(eligible_spain), bid, barea))
  
  # --- Step A: Daily Wide Table & delta_TWS
  b_long <- raw_spain[basin == bid]
  wide   <- dcast(b_long, date ~ variable, value.var = "values")
  setnames(wide, c("pre", "aet", "pet", "qsim", "q_surf", "tws"),
           c("P", "AET", "PET", "Q", "Q_surf", "TWS"))
  
  cal <- data.table(date = seq(study_start - 1L, study_end, by = "day"))
  daily <- merge(cal, wide, by = "date", all.x = TRUE)
  setorder(daily, date)
  daily[, delta_TWS := TWS - shift(TWS)]
  daily <- daily[date >= study_start]
  daily[, `:=`(
    basin = bid,
    year  = as.integer(format(date, "%Y")),
    month = as.integer(format(date, "%m")),
    doy   = as.integer(format(date, "%j"))
  )]
  daily[, in_ref := year >= ref_start & year <= ref_end]
  
  # --- Step B: Annual Water Balance
  ann_wb <- daily[, .(
    days         = .N,
    P_mm         = sum(P),
    AET_mm       = sum(AET),
    PET_mm       = sum(PET),
    Q_mm         = sum(Q),
    Q_surf_mm    = sum(Q_surf),
    mean_TWS_mm  = mean(TWS),
    delta_TWS_mm = sum(delta_TWS)
  ), by = .(basin, year)]
  
  ann_wb[, P_minus_AET_minus_Q_mm := P_mm - AET_mm - Q_mm]
  ann_wb[, residual_mm := P_minus_AET_minus_Q_mm - delta_TWS_mm]
  ann_wb[, residual_percent_P := fifelse(P_mm > 0, 100 * residual_mm / P_mm, NA_real_)]
  fwrite(ann_wb, file.path(b_dir, "water_balance.csv"), na = "NA")
  
  # --- Step C: Meteorological Seasonal Totals
  daily[, season := fifelse(month %in% c(12L, 1L, 2L), "DJF",
                            fifelse(month %in% c(3L, 4L, 5L), "MAM",
                                    fifelse(month %in% c(6L, 7L, 8L), "JJA", "SON")))]
  daily[, season_year := fifelse(month == 12L, year + 1L, year)]
  daily[, season := factor(season, levels = c("DJF", "MAM", "JJA", "SON"))]
  
  seas <- daily[, .(
    days_present = .N,
    P_mm         = sum(P),
    AET_mm       = sum(AET),
    PET_mm       = sum(PET),
    Q_mm         = sum(Q),
    Q_surf_mm    = sum(Q_surf),
    mean_TWS_mm  = mean(TWS),
    delta_TWS_mm = sum(delta_TWS)
  ), by = .(basin, season_year, season)]
  
  seas[, season_start := fifelse(season == "DJF", as.Date(paste0(season_year - 1L, "-12-01")),
                                 fifelse(season == "MAM", as.Date(paste0(season_year, "-03-01")),
                                         fifelse(season == "JJA", as.Date(paste0(season_year, "-06-01")),
                                                 as.Date(paste0(season_year, "-09-01")))))]
  seas[, season_end   := fifelse(season == "DJF", as.Date(paste0(season_year, "-02-28")),
                                 fifelse(season == "MAM", as.Date(paste0(season_year, "-05-31")),
                                         fifelse(season == "JJA", as.Date(paste0(season_year, "-08-31")),
                                                 as.Date(paste0(season_year, "-11-30")))))]
  seas[season == "DJF" & ((season_year %% 4L == 0L & season_year %% 100L != 0L) | season_year %% 400L == 0L),
       season_end := as.Date(paste0(season_year, "-02-29"))]
  seas[, expected_days := as.integer(season_end - season_start) + 1L]
  seas_comp <- seas[days_present == expected_days & season_start >= study_start & season_end <= study_end]
  setorder(seas_comp, season, season_year)
  fwrite(seas_comp, file.path(b_dir, "seasonal_totals.csv"), na = "NA")
  
  # --- Step D: Daily Extremes (Heavy Rain P > Q90 & ExEvEs)
  daily[, wet_day := P >= 1.0]
  p_q90 <- as.numeric(quantile(daily[in_ref & wet_day, P], probs = 0.90, na.rm = TRUE))
  daily[, heavy_P := wet_day & (P > p_q90)]
  
  # 5-day pentad standardized AET (1961-1990 baseline)
  daily[, doy_pentad := pmin(73L, (pmin(doy, 365L) - 1L) %/% 5L + 1L)]
  pentad_clim <- daily[in_ref == TRUE, .(
    clim_mean = mean(AET, na.rm = TRUE),
    clim_sd   = sd(AET, na.rm = TRUE)
  ), by = doy_pentad]
  
  daily <- merge(daily, pentad_clim, by = "doy_pentad", all.x = TRUE)
  setorder(daily, date)
  daily[, AET_z := fifelse(clim_sd > 0, (AET - clim_mean) / clim_sd, 0)]
  
  aet_q80 <- as.numeric(quantile(daily[in_ref == TRUE, AET_z], probs = 0.80, na.rm = TRUE))
  aet_q95 <- as.numeric(quantile(daily[in_ref == TRUE, AET_z], probs = 0.95, na.rm = TRUE))
  
  daily[, above_q80 := AET_z > aet_q80]
  daily[, run_id := rleid(above_q80)]
  run_stats <- daily[above_q80 == TRUE, .(
    peak_z = max(AET_z, na.rm = TRUE)
  ), by = run_id]
  valid_runs <- run_stats[peak_z > aet_q95, run_id]
  daily[, AET_event := above_q80 & (run_id %in% valid_runs)]
  
  # Event catalogue
  daily[, event_id := fifelse(AET_event, run_id, NA_integer_)]
  cat_dt <- daily[AET_event == TRUE, .(
    start_date    = min(date),
    end_date      = max(date),
    duration_days = .N,
    peak_AET_z    = max(AET_z),
    total_AET_mm  = sum(AET)
  ), by = .(basin, event_id)]
  fwrite(cat_dt, file.path(b_dir, "aet_event_catalogue.csv"), na = "NA")
  
  thresh_dt <- data.table(
    basin = bid, reference_start = ref_start, reference_end = ref_end,
    wet_day_min_mm = 1.0, P_wet_day_Q90_mm = p_q90,
    AET_standardized_Q80 = aet_q80, AET_standardized_Q95 = aet_q95
  )
  fwrite(thresh_dt, file.path(b_dir, "extreme_thresholds.csv"), na = "NA")
  
  # Annual extremes partition
  ann_ext <- daily[, .(
    wet_days          = sum(wet_day),
    dry_days          = sum(!wet_day),
    heavy_P_days      = sum(heavy_P),
    P_total_mm        = sum(P),
    P_heavy_mm        = sum(P[heavy_P]),
    P_other_mm        = sum(P[!heavy_P]),
    AET_event_days    = sum(AET_event),
    AET_total_mm      = sum(AET),
    AET_event_mm      = sum(AET[AET_event]),
    AET_other_mm      = sum(AET[!AET_event])
  ), by = .(basin, year)]
  ann_ext[, P_heavy_percent   := fifelse(P_total_mm > 0, 100 * P_heavy_mm / P_total_mm, 0)]
  ann_ext[, AET_event_percent := fifelse(AET_total_mm > 0, 100 * AET_event_mm / AET_total_mm, 0)]
  fwrite(ann_ext, file.path(b_dir, "annual_extremes.csv"), na = "NA")
  
  # --- Step E: Component Wet-Day Q90 & Shared-Event Partitions
  comp_names <- c("P", "AET", "PET", "Q", "Q_surf")
  ref_wet_n  <- sum(daily$in_ref & daily$wet_day)
  q90_th_list <- lapply(comp_names, function(cn) {
    qv <- as.numeric(quantile(daily[in_ref & wet_day, get(cn)], probs = 0.90, na.rm = TRUE))
    data.table(basin = bid, component = cn, reference_start = ref_start, reference_end = ref_end,
               reference_wet_days = ref_wet_n, wet_day_q90_mm = qv)
  })
  q90_th_dt <- rbindlist(q90_th_list)
  fwrite(q90_th_dt, file.path(b_dir, "component_wet_day_Q90_thresholds.csv"), na = "NA")
  
  q90_ann_dt <- rbindlist(lapply(seq_len(nrow(q90_th_dt)), function(k) {
    cn <- q90_th_dt$component[k]
    qv <- q90_th_dt$wet_day_q90_mm[k]
    daily[, .(
      component                 = cn,
      annual_total_mm           = sum(get(cn)),
      wet_day_total_mm          = sum(get(cn)[wet_day]),
      wet_day_q90_amount_mm     = sum(get(cn)[wet_day & get(cn) > qv]),
      other_days_amount_mm      = sum(get(cn)[!(wet_day & get(cn) > qv)]),
      wet_day_q90_count         = sum(wet_day & get(cn) > qv)
    ), by = .(basin, year)][, wet_day_q90_percent_of_annual := fifelse(annual_total_mm > 0, 100 * wet_day_q90_amount_mm / annual_total_mm, 0)]
  }))
  fwrite(q90_ann_dt, file.path(b_dir, "component_wet_day_Q90_annual_comparison.csv"), na = "NA")
  
  # Shared event contributions (heavy_precipitation vs extreme_aet)
  shared_list <- list()
  for (ev_type in c("heavy_precipitation", "extreme_aet")) {
    flag_col <- if (ev_type == "heavy_precipitation") "heavy_P" else "AET_event"
    for (cn in comp_names) {
      tmp <- daily[, .(
        event_definition = ev_type,
        component        = cn,
        event_days       = sum(get(flag_col)),
        total_amount     = sum(get(cn)),
        event_amount     = sum(get(cn)[get(flag_col) == TRUE]),
        other_amount     = sum(get(cn)[get(flag_col) == FALSE])
      ), by = .(basin, year)]
      tmp[, event_share_percent := fifelse(total_amount != 0, 100 * event_amount / total_amount, 0)]
      shared_list[[length(shared_list) + 1L]] <- tmp
    }
    tws_tmp <- daily[is.finite(delta_TWS), .(
      event_definition    = ev_type,
      component           = "TWS_movement",
      event_days          = sum(get(flag_col)),
      total_amount        = sum(abs(delta_TWS)),
      event_amount        = sum(abs(delta_TWS[get(flag_col) == TRUE])),
      other_amount        = sum(abs(delta_TWS[get(flag_col) == FALSE])),
      event_net_change_mm = sum(delta_TWS[get(flag_col) == TRUE]),
      other_net_change_mm = sum(delta_TWS[get(flag_col) == FALSE])
    ), by = .(basin, year)]
    tws_tmp[, event_share_percent := fifelse(total_amount > 0, 100 * event_amount / total_amount, 0)]
    shared_list[[length(shared_list) + 1L]] <- tws_tmp
  }
  shared_dt <- rbindlist(shared_list, fill = TRUE)
  fwrite(shared_dt, file.path(b_dir, "annual_shared_event_contributions.csv"), na = "NA")
  
  # --- Step F: Annual, Seasonal, Variability & Quantile Trends
  ann_spec <- data.table(
    column     = c("P_total_mm", "AET_total_mm", "P_heavy_mm", "P_other_mm",
                   "AET_event_mm", "AET_other_mm", "heavy_P_days", "AET_event_days",
                   "P_heavy_percent", "AET_event_percent"),
    analysis   = c("Primary", "Primary", rep("Exploratory", 8L)),
    slope_unit = c(rep("mm per decade", 6L), rep("days per decade", 2L), rep("percentage points per decade", 2L))
  )
  ann_tr <- rbindlist(lapply(seq_len(nrow(ann_spec)), function(k) {
    cn <- ann_spec$column[k]
    tr <- safe_trend(ann_ext$year, ann_ext[[cn]])
    tr[, `:=`(basin = bid, column = cn, analysis = ann_spec$analysis[k], slope_unit = ann_spec$slope_unit[k])]
    tr
  }))
  ann_tr[, p_for_decision := mk_p_value]
  ann_tr[analysis == "Exploratory", p_for_decision := p.adjust(mk_p_value, method = "BH")]
  ann_tr[, significant_at_0_05 := !is.na(p_for_decision) & p_for_decision <= sig_level]
  fwrite(ann_tr, file.path(b_dir, "annual_trend_results.csv"), na = "NA")
  
  # Seasonal trends
  seas_vars <- c("P_mm", "AET_mm", "PET_mm", "Q_mm", "Q_surf_mm", "mean_TWS_mm", "delta_TWS_mm")
  seas_tr <- rbindlist(lapply(levels(seas_comp$season), function(sn) {
    sub_s <- seas_comp[season == sn]
    rbindlist(lapply(seas_vars, function(vn) {
      tr <- safe_trend(sub_s$season_year, sub_s[[vn]])
      tr[, `:=`(basin = bid, season = sn, variable = vn,
                analysis = fifelse(vn %in% c("P_mm", "AET_mm"), "Primary", "Exploratory"))]
      tr
    }))
  }))
  seas_tr[, p_for_decision := mk_p_value]
  seas_tr[analysis == "Exploratory", p_for_decision := p.adjust(mk_p_value, method = "BH")]
  seas_tr[, significant_at_0_05 := !is.na(p_for_decision) & p_for_decision <= sig_level]
  fwrite(seas_tr, file.path(b_dir, "seasonal_trend_results.csv"), na = "NA")
  
  # Moving-window variability (15-yr centered SD & variance) + Quantile regression
  df_m <- merge(ann_wb, ann_ext, by = c("basin", "year"))
  setorder(df_m, year)
  df_m[, year_centered := year - 1990L]
  var_cols <- c("P_mm", "AET_mm", "PET_mm", "Q_mm", "Q_surf_mm", "mean_TWS_mm", "P_heavy_mm", "AET_event_mm")
  w <- 15L; half_w <- w %/% 2L
  
  mv_dt <- rbindlist(lapply(var_cols, function(col) {
    vals <- df_m[[col]]; yrs <- df_m$year; n <- length(vals)
    win_sd <- rep(NA_real_, n); win_var <- rep(NA_real_, n)
    for (i in (half_w + 1L):(n - half_w)) {
      win_sd[i]  <- sd(vals[(i - half_w):(i + half_w)])
      win_var[i] <- var(vals[(i - half_w):(i + half_w)])
    }
    tr_sd  <- safe_trend(yrs, win_sd)
    tr_var <- safe_trend(yrs, win_var)
    data.table(
      basin = bid, variable = col, window_years = w, valid_windows = sum(is.finite(win_sd)),
      mean_15yr_SD_mm = round(mean(win_sd, na.rm = TRUE), 2),
      sd_sen_slope_mm_per_decade = round(tr_sd$sen_slope_per_decade, 3),
      sd_mk_p_value = round(tr_sd$mk_p_value, 5),
      var_sen_slope_mm2_per_decade = round(tr_var$sen_slope_per_decade, 2),
      var_mk_p_value = round(tr_var$mk_p_value, 5),
      significant_at_0_05 = tr_sd$mk_p_value <= sig_level
    )
  }))
  fwrite(mv_dt, file.path(b_dir, "moving_window_variability_trends.csv"), na = "NA")
  
  qr_dt <- rbindlist(lapply(var_cols, function(col) {
    rbindlist(lapply(c(0.10, 0.50, 0.90), function(tau) {
      fit <- rq(as.formula(paste(col, "~ year_centered")), tau = tau, data = df_m)
      co  <- suppressWarnings(summary(fit, se = "nid")$coefficients)
      data.table(
        basin = bid, variable = col, quantile = paste0("Q", as.integer(tau * 100)), tau = tau,
        slope_mm_per_decade = round(co[2L, 1L] * 10, 3),
        std_error_per_decade = round(co[2L, 2L] * 10, 3),
        p_value = round(co[2L, 4L], 5),
        significant_at_0_05 = co[2L, 4L] <= sig_level
      )
    }))
  }))
  fwrite(qr_dt, file.path(b_dir, "annual_quantile_regression_trends.csv"), na = "NA")
  
  # --- Step G: Post-Rain Storage Lags (Day 0 to +7)
  daily[, prev_TWS := shift(TWS, 1L)]
  n_days <- nrow(daily)
  lag_rows <- list()
  for (grp in c("Extreme wet day", "Normal wet day")) {
    idx <- if (grp == "Extreme wet day") {
      which(daily$heavy_P & is.finite(daily$prev_TWS) & (seq_len(n_days) <= n_days - 7L))
    } else {
      which(daily$wet_day & !daily$heavy_P & is.finite(daily$prev_TWS) & (seq_len(n_days) <= n_days - 7L))
    }
    for (lg in 0L:7L) {
      chg <- daily$TWS[idx + lg] - daily$prev_TWS[idx]
      lag_rows[[length(lag_rows) + 1L]] <- data.table(
        basin                            = bid,
        rain_group                       = grp,
        days_after_rain                  = lg,
        wet_days_used                    = length(idx),
        mean_rainfall_on_selected_day_mm = mean(daily$P[idx]),
        mean_storage_before_rain_mm      = mean(daily$prev_TWS[idx]),
        mean_storage_change_mm           = mean(chg),
        median_storage_change_mm         = median(chg),
        percent_with_storage_gain        = 100 * mean(chg > 0)
      )
    }
  }
  lag_dt <- rbindlist(lag_rows)
  fwrite(lag_dt, file.path(b_dir, "rainfall_storage_by_lag.csv"), na = "NA")
  
  # --- Step H: Summary Row for Cross-Basin Comparison
  mean_P   <- mean(ann_wb$P_mm)
  mean_AET <- mean(ann_wb$AET_mm)
  mean_PET <- mean(ann_wb$PET_mm)
  mean_Q   <- mean(ann_wb$Q_mm)
  
  master_summary[[b_idx]] <- data.table(
    basin                 = bid,
    basin_area_km2        = round(barea, 2),
    overlap_pct           = round(eligible_spain$main_country_overlap_percent[b_idx], 2),
    mean_P_mm             = round(mean_P, 2),
    mean_AET_mm           = round(mean_AET, 2),
    mean_PET_mm           = round(mean_PET, 2),
    mean_Q_mm             = round(mean_Q, 2),
    aridity_index_PET_P   = round(mean_PET / mean_P, 3),
    evap_index_AET_P      = round(mean_AET / mean_P, 3),
    runoff_ratio_Q_P      = round(mean_Q / mean_P, 3),
    mean_residual_mm      = round(mean(ann_wb$residual_mm[ann_wb$year >= 1961L]), 2),
    P_wet_day_Q90_mm      = round(p_q90, 2),
    total_ExEvEs          = nrow(cat_dt),
    mean_P_heavy_pct      = round(mean(ann_ext$P_heavy_percent), 2),
    mean_AET_event_pct    = round(mean(ann_ext$AET_event_percent), 2)
  )
  
  master_wb[[b_idx]]       <- ann_wb
  master_extremes[[b_idx]] <- ann_ext
  master_ann_tr[[b_idx]]   <- ann_tr
  master_seas_tr[[b_idx]]  <- seas_tr
  master_var_tr[[b_idx]]   <- mv_dt
  master_qr_tr[[b_idx]]    <- qr_dt
  master_lags[[b_idx]]     <- lag_dt
}


# 3. Save Combined All-Spain Master Tables
fwrite(rbindlist(master_summary),  file.path(out_root, "all_spain_basin_summary.csv"), na = "NA")
fwrite(rbindlist(master_wb),       file.path(out_root, "all_spain_annual_water_balance.csv"), na = "NA")
fwrite(rbindlist(master_extremes), file.path(out_root, "all_spain_annual_extremes.csv"), na = "NA")
fwrite(rbindlist(master_ann_tr),   file.path(out_root, "all_spain_annual_trends.csv"), na = "NA")
fwrite(rbindlist(master_seas_tr),  file.path(out_root, "all_spain_seasonal_trends.csv"), na = "NA")
fwrite(rbindlist(master_var_tr),   file.path(out_root, "all_spain_variability_trends.csv"), na = "NA")
fwrite(rbindlist(master_qr_tr),    file.path(out_root, "all_spain_quantile_trends.csv"), na = "NA")
fwrite(rbindlist(master_lags),     file.path(out_root, "all_spain_storage_lags.csv"), na = "NA")

cat("\n====================================================================\n")
cat("ALL-SPAIN REPLICATION COMPLETE (", nrow(eligible_spain), " basins)\n", sep = "")
cat("Outputs saved to: ", out_root, "\n")
cat("====================================================================\n")
print(rbindlist(master_summary))