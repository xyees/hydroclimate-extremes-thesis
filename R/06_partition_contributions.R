# 06_partition_contributions.R
# Calculate component-specific wet-day Q90 shares AND shared
# extreme-event shares across all five fluxes (P, AET, PET, Q, Q_surf)
# plus TWS storage movement / net change.

source("00_config.R")

library(data.table)

# 1. Resolve folders and settings with safe defaults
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

dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

base_start <- if (!is.null(cfg$baseline_start)) {
  as.integer(cfg$baseline_start)
} else if (!is.null(cfg$baseline_years)) {
  as.integer(min(cfg$baseline_years))
} else {
  1961L
}

base_end <- if (!is.null(cfg$baseline_end)) {
  as.integer(cfg$baseline_end)
} else if (!is.null(cfg$baseline_years)) {
  as.integer(max(cfg$baseline_years))
} else {
  1990L
}

wet_min_mm <- if (!is.null(cfg$wet_day_min_mm)) {
  as.numeric(cfg$wet_day_min_mm)
} else if (!is.null(cfg$wet_day_threshold_mm)) {
  as.numeric(cfg$wet_day_threshold_mm)
} else {
  1.0
}

q90_prob <- if (!is.null(cfg$P_wet_percentile)) {
  as.numeric(cfg$P_wet_percentile)
} else if (!is.null(cfg$precip_percentile)) {
  as.numeric(cfg$precip_percentile)
} else {
  0.90
}

country_label <- if (!is.null(cfg$country_name) && nzchar(as.character(cfg$country_name))) {
  as.character(cfg$country_name)
} else if (!is.null(cfg$country) && nzchar(as.character(cfg$country))) {
  as.character(cfg$country)
} else {
  "Spain"
}

# 2. Load daily extremes file from Step 05
daily_file <- file.path(processed_dir, "daily_spain_extremes.rds")
if (!file.exists(daily_file)) {
  stop("Run Step 05 first. Missing file: ", daily_file)
}

daily <- as.data.table(readRDS(daily_file))
setorder(daily, date)

if (!"year" %in% names(daily)) {
  daily[, year := as.integer(format(date, "%Y"))]
}

if (!"in_reference_period" %in% names(daily)) {
  daily[, in_reference_period := (year >= base_start) & (year <= base_end)]
}

if (!"wet_day" %in% names(daily)) {
  daily[, wet_day := is.finite(P) & (P >= wet_min_mm)]
}

if (!"delta_TWS" %in% names(daily) && "TWS" %in% names(daily)) {
  daily[, delta_TWS := TWS - shift(TWS, 1L, type = "lag")]
}

basin_id <- as.character(daily$basin[1])
components <- intersect(c("P", "AET", "PET", "Q", "Q_surf"), names(daily))

reference_wet_days <- sum(
  daily$in_reference_period & daily$wet_day & is.finite(daily$P),
  na.rm = TRUE
)

if (reference_wet_days == 0L) {
  stop("No wet days found in ", base_start, "-", base_end, ". Check daily_spain_extremes.rds.")
}

# 3. Part A: Component-specific wet-day Q90 thresholds & annual shares
threshold_rows <- vector("list", length(components))
annual_rows    <- vector("list", length(components))

for (i in seq_along(components)) {
  component_name <- components[i]
  vals <- daily[[component_name]]
  
  ref_idx <- which(daily$in_reference_period & daily$wet_day & is.finite(vals))
  if (length(ref_idx) == 0L) {
    stop("No valid values found on ", base_start, "-", base_end,
         " wet days for component: ", component_name)
  }
  
  component_q90 <- as.numeric(quantile(vals[ref_idx], probs = q90_prob, names = FALSE))
  
  threshold_rows[[i]] <- data.table(
    basin              = basin_id,
    component          = component_name,
    reference_start    = base_start,
    reference_end      = base_end,
    reference_wet_days = length(ref_idx),
    wet_day_q90_mm     = component_q90
  )
  
  is_above_q90 <- daily$wet_day & is.finite(vals) & (vals > component_q90)
  
  annual_component <- daily[, .(
    annual_total_mm       = sum(vals[.I], na.rm = TRUE),
    wet_day_total_mm      = sum(vals[.I][wet_day[.I]], na.rm = TRUE),
    wet_day_q90_amount_mm = sum(vals[.I][is_above_q90[.I]], na.rm = TRUE),
    other_days_amount_mm  = sum(vals[.I][!is_above_q90[.I]], na.rm = TRUE),
    wet_day_q90_count     = sum(is_above_q90[.I], na.rm = TRUE)
  ), by = year]
  
  annual_component[, `:=`(
    basin     = basin_id,
    component = component_name,
    wet_day_q90_percent_of_annual = fifelse(
      annual_total_mm > 0,
      100 * wet_day_q90_amount_mm / annual_total_mm,
      NA_real_
    )
  )]
  
  setcolorder(annual_component, c("basin", "component", "year"))
  annual_rows[[i]] <- annual_component
}

thresholds <- rbindlist(threshold_rows)
annual_comparison <- rbindlist(annual_rows)

fwrite(thresholds, file.path(table_dir, "component_wet_day_Q90_thresholds.csv"))
fwrite(
  annual_comparison,
  file.path(table_dir, "component_wet_day_Q90_annual_comparison.csv"),
  na = "NA"
)

# 4. Part B: Shared extreme-day shares across fluxes and TWS ----------------
event_flags <- list(
  heavy_precipitation = "heavy_P_day",
  extreme_aet         = "AET_event_day"
)

shared_list <- list()

for (def_name in names(event_flags)) {
  flag_col <- event_flags[[def_name]]
  if (!flag_col %in% names(daily)) {
    stop("Missing event indicator column in daily_spain_extremes.rds: ", flag_col)
  }
  
  flag_vals <- as.logical(daily[[flag_col]])
  flag_vals[is.na(flag_vals)] <- FALSE
  
  for (comp in components) {
    comp_vals <- daily[[comp]]
    
    tmp <- daily[, .(
      annual_total = sum(comp_vals[.I], na.rm = TRUE),
      event_amount = sum(comp_vals[.I][flag_vals[.I]], na.rm = TRUE),
      other_amount = sum(comp_vals[.I][!flag_vals[.I]], na.rm = TRUE),
      event_days   = sum(flag_vals[.I], na.rm = TRUE)
    ), by = year]
    
    tmp[, `:=`(
      basin                   = basin_id,
      country                 = country_label,
      event_definition        = def_name,
      component               = comp,
      event_percent_of_annual = fifelse(
        annual_total > 0,
        100 * event_amount / annual_total,
        NA_real_
      ),
      event_net_change_mm     = NA_real_,
      other_net_change_mm     = NA_real_
    )]
    
    setcolorder(tmp, c(
      "basin", "country", "year", "event_definition", "component",
      "event_days", "annual_total", "event_amount", "other_amount",
      "event_percent_of_annual", "event_net_change_mm", "other_net_change_mm"
    ))
    shared_list[[length(shared_list) + 1L]] <- tmp
  }
  
  if ("delta_TWS" %in% names(daily)) {
    dt_tws <- daily[is.finite(delta_TWS), .(
      annual_total        = sum(abs(delta_TWS)),
      event_amount        = sum(abs(delta_TWS[flag_vals[.I]])),
      other_amount        = sum(abs(delta_TWS[!flag_vals[.I]])),
      event_days          = sum(flag_vals[.I]),
      event_net_change_mm = sum(delta_TWS[flag_vals[.I]]),
      other_net_change_mm = sum(delta_TWS[!flag_vals[.I]])
    ), by = year]
    
    dt_tws[, `:=`(
      basin                   = basin_id,
      country                 = country_label,
      event_definition        = def_name,
      component               = "TWS_movement",
      event_percent_of_annual = fifelse(
        annual_total > 0,
        100 * event_amount / annual_total,
        NA_real_
      )
    )]
    
    setcolorder(dt_tws, c(
      "basin", "country", "year", "event_definition", "component",
      "event_days", "annual_total", "event_amount", "other_amount",
      "event_percent_of_annual", "event_net_change_mm", "other_net_change_mm"
    ))
    shared_list[[length(shared_list) + 1L]] <- dt_tws
  }
}

shared_contributions <- rbindlist(shared_list)
setorder(shared_contributions, event_definition, component, year)

fwrite(
  shared_contributions,
  file.path(table_dir, "annual_shared_event_contributions.csv"),
  na = "NA"
)

print(thresholds)
print(head(annual_comparison))
print(head(shared_contributions))

message("Step 06 complete: Saved partition tables to ", table_dir)