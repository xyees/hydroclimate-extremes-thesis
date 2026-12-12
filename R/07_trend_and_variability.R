# 07_trend_and_variability.R
# Complete trend, moving-window variability, and quantile regression script
# for Spain (Basin 7004014, 1960–2019).

library(data.table)
library(Kendall)
library(quantreg)

# Load R/00_config.R if available
if (file.exists("R/00_config.R")) {
  source("00_config.R")
}

processed_dir <- if (exists("cfg") && !is.null(cfg$processed_folder)) {
  cfg$processed_folder
} else {
  file.path("data", "processed")
}

table_dir <- if (exists("cfg") && !is.null(cfg$table_folder)) {
  cfg$table_folder
} else {
  file.path("results", "tables", "spain")
}

sig_level <- if (exists("cfg") && !is.null(cfg$significance_level)) {
  cfg$significance_level
} else {
  0.05
}

dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)


# Helper: Safe Sen's slope (per decade) + Mann-Kendall p-value
safe_trend <- function(yr, val) {
  ok  <- is.finite(yr) & is.finite(val)
  yr  <- as.integer(yr[ok])
  val <- as.numeric(val[ok])
  
  if (length(val) == 0L) {
    return(data.table(
      years_used           = 0L,
      sen_slope_per_decade = NA_real_,
      mk_p_value           = NA_real_
    ))
  }
  
  # Remove any duplicate years cleanly
  if (anyDuplicated(yr) > 0L) {
    dt  <- data.table(yr = yr, val = val)[, .(val = mean(val)), by = yr]
    setorder(dt, yr)
    yr  <- dt$yr
    val <- dt$val
  } else {
    ord <- order(yr)
    yr  <- yr[ord]
    val <- val[ord]
  }
  
  n <- length(val)
  if (n < 10L) {
    return(data.table(
      years_used           = n,
      sen_slope_per_decade = NA_real_,
      mk_p_value           = NA_real_
    ))
  }
  
  pairs       <- combn(seq_len(n), 2L)
  pair_slopes <- (val[pairs[2L, ]] - val[pairs[1L, ]]) /
    (yr[pairs[2L, ]]  - yr[pairs[1L, ]])
  
  p_val <- if (uniqueN(val) > 1L) {
    as.numeric(Kendall::MannKendall(val)$sl)
  } else {
    1.0
  }
  
  data.table(
    years_used           = n,
    sen_slope_per_decade = 10 * median(pair_slopes),
    mk_p_value           = p_val
  )
}


# PART A: Annual Extreme & Total Trends (annual_trend_results.csv)
ann_ext_file <- file.path(table_dir, "annual_extremes.csv")
if (!file.exists(ann_ext_file)) {
  stop("Missing ", ann_ext_file, ". Run Step 05 first.")
}

annual_ext <- fread(ann_ext_file, colClasses = c(basin = "character"))
annual_ext <- unique(annual_ext, by = "year")
setorder(annual_ext, year)
basin_id <- as.character(annual_ext$basin[1L])

ann_series <- data.table(
  column = c(
    "P_total_mm", "AET_total_mm",
    "P_heavy_mm", "P_other_mm",
    "AET_event_mm", "AET_other_mm",
    "heavy_P_days", "AET_event_days",
    "P_heavy_percent", "AET_event_percent"
  ),
  analysis = c(rep("Primary", 2L), rep("Exploratory", 8L)),
  slope_unit = c(
    rep("mm per decade", 6L),
    rep("days per decade", 2L),
    rep("percentage points per decade", 2L)
  )
)

ann_rows <- lapply(seq_len(nrow(ann_series)), function(i) {
  col_nm <- ann_series$column[i]
  tr <- safe_trend(annual_ext$year, annual_ext[[col_nm]])
  tr[, `:=`(
    basin      = basin_id,
    column     = col_nm,
    analysis   = ann_series$analysis[i],
    slope_unit = ann_series$slope_unit[i]
  )]
  tr
})

annual_trends <- rbindlist(ann_rows)
annual_trends[, p_for_decision := mk_p_value]
annual_trends[analysis == "Exploratory", p_for_decision := p.adjust(mk_p_value, method = "BH")]
annual_trends[, significant_at_0_05 := !is.na(p_for_decision) & (p_for_decision <= sig_level)]
setcolorder(annual_trends, c("basin", "column", "analysis", "slope_unit"))

fwrite(annual_trends, file.path(table_dir, "annual_trend_results.csv"), na = "NA")


# PART B: Component Wet-Day Q90 Trends

q90_ann_file <- file.path(table_dir, "component_wet_day_Q90_annual_comparison.csv")
if (!file.exists(q90_ann_file)) {
  stop("Missing ", q90_ann_file, ". Run Step 06 first.")
}

annual_q90 <- fread(q90_ann_file, colClasses = c(basin = "character"))

amount_cols <- c(
  all_days    = "annual_total_mm",
  wet_day_Q90 = "wet_day_q90_amount_mm",
  other_days  = "other_days_amount_mm"
)

q90_long <- melt(
  annual_q90,
  id.vars = c("basin", "component", "year"),
  measure.vars = unname(amount_cols),
  variable.name = "raw_col",
  value.name = "amount_mm",
  variable.factor = FALSE
)
q90_long[, series := names(amount_cols)[match(raw_col, unname(amount_cols))]]
q90_long <- unique(q90_long, by = c("basin", "component", "series", "year"))
setorder(q90_long, basin, component, series, year)

q90_trends <- q90_long[, safe_trend(year, amount_mm), by = .(basin, component, series)]
setnames(q90_trends, "sen_slope_per_decade", "sen_slope_mm_per_decade")
q90_trends[, mk_p_BH := p.adjust(mk_p_value, method = "BH")]
q90_trends[, significant_at_0_05 := !is.na(mk_p_BH) & (mk_p_BH <= sig_level)]

q90_comparison <- dcast(
  q90_trends,
  basin + component ~ series,
  value.var = c("sen_slope_mm_per_decade", "mk_p_BH")
)

fwrite(q90_trends, file.path(table_dir, "component_wet_day_Q90_trend_results.csv"), na = "NA")
fwrite(q90_comparison, file.path(table_dir, "component_total_vs_wet_day_Q90_trends.csv"), na = "NA")


# PART C: Meteorological Seasonal Trends (DJF, MAM, JJA, SON)

seas_file <- file.path(processed_dir, "seasonal_spain_basin.rds")
if (!file.exists(seas_file)) {
  stop("Missing ", seas_file, ". Run Step 04 first.")
}

seasonal_complete <- as.data.table(readRDS(seas_file))
seasonal_complete[, season := factor(season, levels = c("DJF", "MAM", "JJA", "SON"))]

seas_vars <- data.table(
  variable   = c("P_mm", "AET_mm", "PET_mm", "Q_mm", "Q_surf_mm", "mean_TWS_mm", "delta_TWS_mm"),
  component  = c("P", "AET", "PM CO2 PET", "qsim", "q_surf", "Mean TWS", "Change in TWS"),
  slope_unit = rep("mm per decade", 7L),
  analysis   = c("Primary", "Primary", rep("Exploratory", 5L))
)

seas_rows <- list()
for (s_name in levels(seasonal_complete$season)) {
  s_sub <- unique(seasonal_complete[season == s_name], by = "season_year")
  for (j in seq_len(nrow(seas_vars))) {
    v_nm <- seas_vars$variable[j]
    tr <- safe_trend(s_sub$season_year, s_sub[[v_nm]])
    tr[, `:=`(
      basin      = basin_id,
      season     = s_name,
      component  = seas_vars$component[j],
      variable   = v_nm,
      slope_unit = seas_vars$slope_unit[j],
      analysis   = seas_vars$analysis[j]
    )]
    seas_rows[[length(seas_rows) + 1L]] <- tr
  }
}

seasonal_trends <- rbindlist(seas_rows)
seasonal_trends[, p_for_decision := mk_p_value]
seasonal_trends[analysis == "Exploratory", p_for_decision := p.adjust(mk_p_value, method = "BH")]
seasonal_trends[, significant_at_0_05 := !is.na(p_for_decision) & (p_for_decision <= sig_level)]
setorder(seasonal_trends, season, component)

fwrite(seasonal_trends, file.path(table_dir, "seasonal_trend_results.csv"), na = "NA")


# PART D: 15-Year Moving-Window Variability & Quantile Regression (Q10, Q50, Q90)

wb_csv_file <- file.path(table_dir, "spain_annual_water_balance.csv")
wb_rds_file <- file.path(processed_dir, "annual_spain_basin.rds")

if (file.exists(wb_csv_file)) {
  annual_wb <- fread(wb_csv_file, colClasses = c(basin = "character"))
} else if (file.exists(wb_rds_file)) {
  annual_wb <- as.data.table(readRDS(wb_rds_file))
  annual_wb[, basin := as.character(basin)]
} else {
  stop("Missing annual water balance file for Spain.")
}

df <- merge(annual_wb, annual_ext, by = c("basin", "year"))
setorder(df, year)
df[, year_centered := year - 1990L]

w      <- 15L
half_w <- w %/% 2L
var_cols <- c("P_mm", "AET_mm", "PET_mm", "Q_mm", "Q_surf_mm", "mean_TWS_mm", "P_heavy_mm", "AET_event_mm")

# 1. 15-year centered moving-window SD & Variance
mv_list <- lapply(var_cols, function(col) {
  vals <- df[[col]]
  yrs  <- df$year
  n    <- length(vals)
  win_sd  <- rep(NA_real_, n)
  win_var <- rep(NA_real_, n)
  
  for (i in (half_w + 1L):(n - half_w)) {
    sub <- vals[(i - half_w):(i + half_w)]
    win_sd[i]  <- sd(sub)
    win_var[i] <- var(sub)
  }
  
  tr_sd  <- safe_trend(yrs, win_sd)
  tr_var <- safe_trend(yrs, win_var)
  
  data.table(
    basin                        = basin_id,
    variable                     = col,
    window_years                 = w,
    valid_windows                = sum(is.finite(win_sd)),
    mean_15yr_SD_mm              = round(mean(win_sd, na.rm = TRUE), 2),
    sd_sen_slope_mm_per_decade   = round(tr_sd$sen_slope_per_decade, 3),
    sd_mk_p_value                = round(tr_sd$mk_p_value, 5),
    var_sen_slope_mm2_per_decade = round(tr_var$sen_slope_per_decade, 2),
    var_mk_p_value               = round(tr_var$mk_p_value, 5),
    significant_at_0_05          = tr_sd$mk_p_value <= sig_level
  )
})

moving_var_trends <- rbindlist(mv_list)
fwrite(moving_var_trends, file.path(table_dir, "moving_window_variability_trends.csv"), na = "NA")

# 2. Annual Quantile Regression (Q10, Q50, Q90)
taus <- c(0.10, 0.50, 0.90)
qr_list <- rbindlist(lapply(var_cols, function(col) {
  rbindlist(lapply(taus, function(tau) {
    fit <- rq(as.formula(paste(col, "~ year_centered")), tau = tau, data = df)
    co  <- suppressWarnings(summary(fit, se = "nid")$coefficients)
    data.table(
      basin                = basin_id,
      variable             = col,
      quantile             = paste0("Q", as.integer(tau * 100)),
      tau                  = tau,
      slope_mm_per_decade  = round(co[2L, 1L] * 10, 3),
      std_error_per_decade = round(co[2L, 2L] * 10, 3),
      p_value              = round(co[2L, 4L], 5),
      significant_at_0_05  = co[2L, 4L] <= sig_level
    )
  }))
}))

fwrite(qr_list, file.path(table_dir, "annual_quantile_regression_trends.csv"), na = "NA")

cat("\n=== Moving-Window Variability Trends ===\n")
print(moving_var_trends)

cat("\n=== Annual Quantile Regression Trends ===\n")
print(qr_list)

message("\nStep 07 complete! All 6 tables saved in: ", table_dir)