# 00_config.R
# Settings shared by all analysis scripts.


library(data.table)


# 1. Project folder


project_folder <- paste0(
  "C:/Users/Shwe Yee Win/",
  "OneDrive - CZU v Praze/THESIS"
)

if (!dir.exists(project_folder)) {
  stop("Project folder not found: ", project_folder)
}

setwd(project_folder)



# 2. Analysis settings


cfg <- list(
  
  basin = "6340620",
  
  # Intended study country.
  # The selected basin's country assignment needs verification.
  country = "Czechia",
  
  pet_method = "pet_co2",
  
  study_start = as.Date("1960-01-01"),
  study_end = as.Date("2019-12-31"),
  
  years = 1960:2019,
  
  # Reference period for fixed extreme thresholds.
  baseline_years = 1961:1990,
  
  wet_day_threshold_mm = 1,
  precipitation_percentile = 0.90,
  et_percentile = 0.90,
  
  minimum_event_duration_days = 3,
  
  exeve_start_percentile = 0.80,
  exeve_peak_percentile = 0.95,
  
  significance_level = 0.05,
  
  raw_folder = "data/raw",
  processed_folder = "data/processed",
  table_folder = "results/tables",
  figure_folder = "results/figures"
)

for (folder in c(
  cfg$raw_folder,
  cfg$processed_folder,
  cfg$table_folder,
  cfg$figure_folder
)) {
  
  dir.create(
    folder,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
}



# 3. Find an original downloaded file


find_raw_file <- function(file_name) {
  
  files <- list.files(
    cfg$raw_folder,
    recursive = TRUE,
    full.names = TRUE
  )
  
  matches <- files[basename(files) == file_name]
  
  if (length(matches) == 0) {
    stop("Input file not found: ", file_name)
  }
  
  # Prefer the newer record if it contains the file.
  newer <- matches[
    grepl("zenodo_21223242", matches, fixed = TRUE)
  ]
  
  if (length(newer) > 0) {
    matches <- newer
  }
  
  # Do not silently select between different copies.
  if (length(matches) > 1) {
    
    checksums <- unname(tools::md5sum(matches))
    
    if (length(unique(checksums)) > 1) {
      
      stop(
        "Different copies of this file were found:\n",
        paste(matches, collapse = "\n")
      )
      
    }
  }
  
  matches[1]
}



# 4. Convert original dates to calendar dates


calendar_day <- function(date_values) {
  
  if (inherits(date_values, "Date")) {
    
    # Some original Date values contain fractional days.
    as.Date(
      floor(as.numeric(date_values)),
      origin = "1970-01-01"
    )
    
  } else {
    
    as.Date(
      substr(as.character(date_values), 1, 10)
    )
    
  }
}



# 5. Number of calendar days in a year


expected_days <- function(year) {
  
  as.integer(
    as.Date(paste0(year + 1, "-01-01")) -
      as.Date(paste0(year, "-01-01"))
  )
}



# 6. Sum only complete annual data


complete_sum <- function(values, full_year) {
  
  if (!full_year || any(!is.finite(values))) {
    return(NA_real_)
  }
  
  sum(values)
}



# 7. Sen slope and Mann-Kendall test


calculate_trend <- function(values, years) {
  
  valid <- is.finite(values) & is.finite(years)
  
  values <- values[valid]
  years <- years[valid]
  
  order_years <- order(years)
  
  values <- values[order_years]
  years <- years[order_years]
  
  result <- data.table(
    years_used = length(values),
    sen_slope_per_decade = NA_real_,
    mann_kendall_p = NA_real_,
    significant_at_0_05 = NA,
    lag1_detrended = NA_real_,
    check_serial_dependence = NA
  )
  
  if (length(values) < 10) {
    return(result)
  }
  
  if (anyDuplicated(years)) {
    stop("Duplicate years in a trend series.")
  }
  
  # Sen slope is the median of all pairwise slopes.
  pairs <- combn(seq_along(values), 2)
  
  slopes <- (
    values[pairs[2, ]] - values[pairs[1, ]]
  ) / (
    years[pairs[2, ]] - years[pairs[1, ]]
  )
  
  slope <- median(slopes)
  
  if (length(unique(values)) == 1) {
    
    p_value <- 1
    
  } else {
    
    mk <- Kendall::MannKendall(values)
    p_value <- as.numeric(mk$sl)
    
  }
  
  # Simple serial-dependence check after removing the trend.
  detrended <- values - slope * years
  
  lag1 <- NA_real_
  
  if (
    all(diff(years) == 1) &&
    sd(head(detrended, -1)) > 0 &&
    sd(tail(detrended, -1)) > 0
  ) {
    
    lag1 <- cor(
      head(detrended, -1),
      tail(detrended, -1)
    )
    
  }
  
  result[, sen_slope_per_decade := slope * 10]
  result[, mann_kendall_p := p_value]
  
  result[
    ,
    significant_at_0_05 :=
      p_value < cfg$significance_level
  ]
  
  result[, lag1_detrended := lag1]
  
  result[
    ,
    check_serial_dependence := ifelse(
      is.finite(lag1),
      abs(lag1) > 1.96 / sqrt(length(values)),
      NA
    )
  ]
  
  result
}

message("Configuration loaded.")
message("Basin: ", cfg$basin)
message("Experiment: ", cfg$pet_method)
message("Study period: 1960–2019")
message("Threshold reference period: 1961–1990")