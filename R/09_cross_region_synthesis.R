# 09_cross_region_synthesis.R
# Combine Spain, Czechia, and Ireland outputs into comparative tables across
# the European hydroclimate gradient (Objective 4).

source("00_config.R")
library(data.table)

# 1. Resolve folders and country list with safe fallbacks
processed_dir <- if (!is.null(cfg$processed_folder)) {
  cfg$processed_folder
} else {
  file.path("data", "processed")
}

base_table_dir <- if (!is.null(cfg$table_folder)) {
  cfg$table_folder
} else {
  file.path("results", "tables")
}

comp_dir <- file.path(base_table_dir, "comparative")
dir.create(comp_dir, recursive = TRUE, showWarnings = FALSE)

regions <- data.table(
  country_key = c("spain", "czechia", "ireland"),
  country     = c("Spain", "Czechia", "Ireland"),
  regime      = c(
    "Water-limited (Mediterranean)",
    "Transitional (Continental)",
    "Energy-limited (Atlantic)"
  )
)

# Helper to find a country table whether stored under results/tables/<country>/
# or directly under results/tables/ (as in your current Spain layout)
find_country_table <- function(country_key, file_name) {
  candidates <- c(
    file.path(base_table_dir, country_key, file_name),
    file.path("results", "tables", country_key, file_name),
    file.path(base_table_dir, file_name)
  )
  existing <- candidates[file.exists(candidates)]
  if (length(existing) == 0L) {
    return(NULL)
  }
  fread(existing[1L], colClasses = list(character = "basin"))
}

# 2. Collect available tables across the three countries
wb_list      <- list()
ext_list     <- list()
ann_tr_list  <- list()
seas_tr_list <- list()
q90_tr_list  <- list()
shares_list  <- list()
lags_list    <- list()

for (i in seq_len(nrow(regions))) {
  ck     <- regions$country_key[i]
  cname  <- regions$country[i]
  regime <- regions$regime[i]
  
  wb <- find_country_table(ck, "spain_annual_water_balance.csv")
  if (is.null(wb)) wb <- find_country_table(ck, "annual_water_balance.csv")
  if (!is.null(wb)) {
    wb[, `:=`(country_key = ck, country = cname, regime = regime)]
    wb_list[[ck]] <- wb
  }
  
  ext <- find_country_table(ck, "annual_extremes.csv")
  if (!is.null(ext)) {
    ext[, `:=`(country_key = ck, country = cname, regime = regime)]
    ext_list[[ck]] <- ext
  }
  
  ann_tr <- find_country_table(ck, "annual_trend_results.csv")
  if (!is.null(ann_tr)) {
    ann_tr[, `:=`(country_key = ck, country = cname, regime = regime)]
    ann_tr_list[[ck]] <- ann_tr
  }
  
  seas_tr <- find_country_table(ck, "seasonal_trend_results.csv")
  if (!is.null(seas_tr)) {
    seas_tr[, `:=`(country_key = ck, country = cname, regime = regime)]
    seas_tr_list[[ck]] <- seas_tr
  }
  
  q90_tr <- find_country_table(ck, "component_wet_day_Q90_trend_results.csv")
  if (!is.null(q90_tr)) {
    q90_tr[, `:=`(country_key = ck, country = cname, regime = regime)]
    q90_tr_list[[ck]] <- q90_tr
  }
  
  sh <- find_country_table(ck, "annual_shared_event_contributions.csv")
  if (!is.null(sh)) {
    sh[, `:=`(country_key = ck, country = cname, regime = regime)]
    shares_list[[ck]] <- sh
  }
  
  lg <- find_country_table(ck, "rainfall_storage_by_lag.csv")
  if (!is.null(lg)) {
    lg[, `:=`(country_key = ck, country = cname, regime = regime)]
    lags_list[[ck]] <- lg
  }
}

# 3. Build regime summary & comparative tables
if (length(wb_list) > 0L) {
  wb_all <- rbindlist(wb_list, fill = TRUE)
  fwrite(wb_all, file.path(comp_dir, "comparative_annual_water_balance.csv"), na = "NA")
  
  regime_summary <- wb_all[, .(
    years_count         = uniqueN(year),
    mean_P_mm           = mean(P_mm, na.rm = TRUE),
    mean_AET_mm         = mean(AET_mm, na.rm = TRUE),
    mean_PET_mm         = mean(PET_mm, na.rm = TRUE),
    mean_Q_mm           = mean(Q_mm, na.rm = TRUE),
    aridity_index_PET_P = mean(PET_mm, na.rm = TRUE) / mean(P_mm, na.rm = TRUE),
    evap_index_AET_P    = mean(AET_mm, na.rm = TRUE) / mean(P_mm, na.rm = TRUE),
    runoff_ratio_Q_P    = mean(Q_mm, na.rm = TRUE) / mean(P_mm, na.rm = TRUE),
    mean_residual_mm    = mean(residual_mm, na.rm = TRUE)
  ), by = .(country_key, country, regime, basin)]
  
  fwrite(regime_summary, file.path(comp_dir, "three_basin_regime_summary.csv"), na = "NA")
  print(regime_summary)
}

if (length(ext_list) > 0L) {
  fwrite(rbindlist(ext_list, fill = TRUE), file.path(comp_dir, "comparative_annual_extremes.csv"), na = "NA")
}

if (length(ann_tr_list) > 0L) {
  fwrite(rbindlist(ann_tr_list, fill = TRUE), file.path(comp_dir, "comparative_annual_trends.csv"), na = "NA")
}

if (length(seas_tr_list) > 0L) {
  fwrite(rbindlist(seas_tr_list, fill = TRUE), file.path(comp_dir, "comparative_seasonal_trends.csv"), na = "NA")
}

if (length(q90_tr_list) > 0L) {
  fwrite(rbindlist(q90_tr_list, fill = TRUE), file.path(comp_dir, "comparative_wet_day_Q90_trends.csv"), na = "NA")
}

if (length(shares_list) > 0L) {
  sh_all <- rbindlist(shares_list, fill = TRUE)
  fwrite(sh_all, file.path(comp_dir, "comparative_annual_shared_contributions.csv"), na = "NA")
  
  sh_means <- sh_all[is.finite(event_percent_of_annual), .(
    mean_event_days      = mean(event_days, na.rm = TRUE),
    mean_share_pct       = mean(event_percent_of_annual, na.rm = TRUE),
    sd_share_pct         = sd(event_percent_of_annual, na.rm = TRUE),
    mean_event_net_tws   = mean(event_net_change_mm, na.rm = TRUE),
    mean_other_net_tws   = mean(other_net_change_mm, na.rm = TRUE)
  ), by = .(country_key, country, regime, basin, event_definition, component)]
  
  fwrite(sh_means, file.path(comp_dir, "comparative_mean_extreme_shares.csv"), na = "NA")
}

if (length(lags_list) > 0L) {
  fwrite(rbindlist(lags_list, fill = TRUE), file.path(comp_dir, "comparative_storage_lags.csv"), na = "NA")
}

message("Step 09 complete: Comparative tables written to ", comp_dir)