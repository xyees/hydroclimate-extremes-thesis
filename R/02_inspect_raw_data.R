# 02_check_original_data.R
# Check the original downloaded data before processing.


source("00_config.R")

library(data.table)



# 1. Create a separate folder for the check results


output_folder <- file.path(
  cfg$table_folder,
  "original_data_check"
)

dir.create(
  output_folder,
  recursive = TRUE,
  showWarnings = FALSE
)


# 2. Function to find an original file


find_original_file <- function(file_name) {
  
  files <- list.files(
    path = cfg$raw_folder,
    recursive = TRUE,
    full.names = TRUE
  )
  
  matches <- files[
    basename(files) == file_name
  ]
  
  if (length(matches) == 0) {
    stop("Original file not found: ", file_name)
  }
  
  # Prefer the newer record if it contains this file.
  newer_files <- matches[
    grepl(
      "zenodo_21223242",
      matches,
      fixed = TRUE
    )
  ]
  
  if (length(newer_files) > 0) {
    matches <- newer_files
  }
  
  # Do not silently choose between different copies.
  if (length(matches) > 1) {
    
    checksums <- unname(
      tools::md5sum(matches)
    )
    
    if (length(unique(checksums)) > 1) {
      
      stop(
        "Different copies of this file were found:\n",
        paste(matches, collapse = "\n")
      )
      
    }
  }
  
  matches[1]
}


# 3. Read the original daily data


daily_file_name <- paste0(
  "hydrological_component_pre_aet_q_tws_",
  "1960_2019_daily_",
  cfg$pet_method,
  ".rds"
)

daily_file <- find_original_file(
  daily_file_name
)

message("Reading original file: ", daily_file)

original_data <- as.data.table(
  readRDS(daily_file)
)

required_columns <- c(
  "basin",
  "variable",
  "date",
  "values",
  "pet_method"
)

if (!all(required_columns %in% names(original_data))) {
  
  stop(
    "Missing columns: ",
    paste(
      setdiff(required_columns, names(original_data)),
      collapse = ", "
    )
  )
  
}

if (!is.numeric(original_data$values)) {
  stop("The values column is not numeric.")
}



# 4. Inspect the whole original table


original_columns <- names(original_data)

original_classes <- vapply(
  original_data,
  function(column) {
    paste(class(column), collapse = ", ")
  },
  character(1)
)

column_information <- data.table(
  column = original_columns,
  class = original_classes
)

basin_inventory <- original_data[
  ,
  .(
    rows = .N,
    variables = paste(
      sort(unique(as.character(variable))),
      collapse = ", "
    )
  ),
  by = basin
]

number_of_basins <- uniqueN(
  original_data$basin
)

available_methods <- unique(
  as.character(original_data$pet_method)
)

available_variables <- unique(
  as.character(original_data$variable)
)

fwrite(
  column_information,
  file.path(output_folder, "original_column_classes.csv")
)

fwrite(
  basin_inventory,
  file.path(output_folder, "original_basin_inventory.csv")
)


# 5. Select the configured basin and experiment


selected_data <- copy(
  original_data[
    as.character(basin) == cfg$basin &
      as.character(pet_method) == cfg$pet_method
  ]
)

if (nrow(selected_data) == 0) {
  
  stop(
    "Basin ",
    cfg$basin,
    " was not found for ",
    cfg$pet_method
  )
  
}

# Retain the original date column unchanged.
original_date_class <- paste(
  class(selected_data$date),
  collapse = ", "
)

# Check whether unit information is stored as an attribute.
value_units <- attr(
  original_data$values,
  "units"
)

if (is.null(value_units)) {
  value_units <- "No units attribute stored in the values column."
}

rm(original_data)
gc()


# 6. Inspect the original dates


if (inherits(selected_data$date, "Date")) {
  
  selected_data[
    ,
    original_day_number := as.numeric(date)
  ]
  
  selected_data[
    ,
    fractional_day := original_day_number -
      floor(original_day_number)
  ]
  
  selected_data[
    ,
    calendar_date := as.Date(
      floor(original_day_number),
      origin = "1970-01-01"
    )
  ]
  
} else if (
  inherits(selected_data$date, c("POSIXct", "POSIXlt"))
) {
  
  # Retain the date labels in the timestamp's timezone.
  selected_data[
    ,
    calendar_date := as.Date(
      format(date, "%Y-%m-%d")
    )
  ]
  
  selected_data[
    ,
    fractional_day := (
      as.numeric(format(date, "%H")) * 3600 +
        as.numeric(format(date, "%M")) * 60 +
        as.numeric(format(date, "%S"))
    ) / 86400
  ]
  
} else {
  
  selected_data[
    ,
    calendar_date := as.Date(
      substr(as.character(date), 1, 10)
    )
  ]
  
  selected_data[
    ,
    fractional_day := NA_real_
  ]
}

if (anyNA(selected_data$calendar_date)) {
  stop("Some original dates could not be interpreted.")
}

date_examples <- selected_data[
  ,
  head(
    .SD,
    3
  ),
  by = variable,
  .SDcols = c(
    "date",
    "calendar_date",
    "fractional_day",
    "values"
  )
]

fwrite(
  date_examples,
  file.path(output_folder, "original_date_examples.csv")
)



# 7. Check the values of each component


component_summary <- selected_data[
  ,
  {
    valid_values <- values[
      is.finite(values)
    ]
    
    list(
      rows = .N,
      
      unique_days = uniqueN(calendar_date),
      
      first_date = min(calendar_date),
      
      last_date = max(calendar_date),
      
      missing_NA = sum(is.na(values)),
      
      infinite_values = sum(is.infinite(values)),
      
      negative_values = sum(
        values < 0,
        na.rm = TRUE
      ),
      
      zero_values = sum(
        values == 0,
        na.rm = TRUE
      ),
      
      minimum = if (length(valid_values) > 0) {
        min(valid_values)
      } else {
        NA_real_
      },
      
      mean = if (length(valid_values) > 0) {
        mean(valid_values)
      } else {
        NA_real_
      },
      
      maximum = if (length(valid_values) > 0) {
        max(valid_values)
      } else {
        NA_real_
      }
    )
  },
  by = variable
]

setorder(component_summary, variable)

fwrite(
  component_summary,
  file.path(output_folder, "original_component_summary.csv")
)


# 8. Check duplicate dates


duplicate_check <- selected_data[
  ,
  .(
    rows = .N,
    
    different_valid_values = uniqueN(
      values[is.finite(values)]
    )
  ),
  by = .(
    variable,
    calendar_date
  )
]

duplicate_dates <- duplicate_check[
  rows > 1
]

conflicting_dates <- duplicate_dates[
  different_valid_values > 1
]

fwrite(
  duplicate_dates,
  file.path(output_folder, "original_duplicate_dates.csv")
)

fwrite(
  conflicting_dates,
  file.path(output_folder, "original_conflicting_values.csv")
)


# 9. Check for missing calendar days


missing_date_results <- list()

for (component in unique(selected_data$variable)) {
  
  component_dates <- sort(
    unique(
      selected_data[
        variable == component,
        calendar_date
      ]
    )
  )
  
  expected_dates <- seq(
    min(component_dates),
    max(component_dates),
    by = "day"
  )
  
  missing_dates <- expected_dates[
    !expected_dates %in% component_dates
  ]
  
  if (length(missing_dates) > 0) {
    
    missing_date_results[[length(missing_date_results) + 1]] <-
      data.table(
        variable = component,
        missing_date = missing_dates
      )
    
  }
}

if (length(missing_date_results) > 0) {
  
  missing_dates_table <- rbindlist(
    missing_date_results
  )
  
} else {
  
  missing_dates_table <- data.table(
    variable = character(),
    missing_date = as.Date(character())
  )
  
}

fwrite(
  missing_dates_table,
  file.path(output_folder, "original_missing_dates.csv")
)


# 10. Compare original qsim and q_surf


runoff_comparison <- NULL

if (nrow(conflicting_dates) == 0) {
  
  runoff_data <- selected_data[
    variable %in% c("qsim", "q_surf"),
    .(
      values = if (any(is.finite(values))) {
        values[which(is.finite(values))[1]]
      } else {
        NA_real_
      }
    ),
    by = .(
      calendar_date,
      variable
    )
  ]
  
  runoff_wide <- dcast(
    runoff_data,
    calendar_date ~ variable,
    value.var = "values"
  )
  
  if (
    all(
      c("qsim", "q_surf") %in% names(runoff_wide)
    )
  ) {
    
    valid_runoff <- runoff_wide[
      is.finite(qsim) &
        is.finite(q_surf)
    ]
    
    if (nrow(valid_runoff) > 1) {
      
      correlation <- NA_real_
      
      if (
        sd(valid_runoff$qsim) > 0 &&
        sd(valid_runoff$q_surf) > 0
      ) {
        
        correlation <- cor(
          valid_runoff$qsim,
          valid_runoff$q_surf
        )
        
      }
      
      runoff_comparison <- data.table(
        compared_days = nrow(valid_runoff),
        
        mean_daily_qsim = mean(
          valid_runoff$qsim
        ),
        
        mean_daily_q_surf = mean(
          valid_runoff$q_surf
        ),
        
        correlation = correlation,
        
        mean_absolute_difference = mean(
          abs(
            valid_runoff$qsim -
              valid_runoff$q_surf
          )
        ),
        
        maximum_absolute_difference = max(
          abs(
            valid_runoff$qsim -
              valid_runoff$q_surf
          )
        ),
        
        identical_days = sum(
          abs(
            valid_runoff$qsim -
              valid_runoff$q_surf
          ) < 0.000001
        )
      )
      
      fwrite(
        runoff_comparison,
        file.path(
          output_folder,
          "original_qsim_vs_q_surf.csv"
        )
      )
      
    }
  }
  
}


# 11. Read the original basin metadata


catchment_file <- find_original_file(
  "catchment_info_table.rds"
)

catchments <- readRDS(
  catchment_file
)

selected_metadata <- as.data.frame(
  catchments
)

selected_metadata <- selected_metadata[
  as.character(selected_metadata$basin) == cfg$basin,
  ,
  drop = FALSE
]

if (nrow(selected_metadata) == 0) {
  stop("The basin was not found in the original catchment metadata.")
}

# Exclude geometry from the CSV attribute table.
metadata_columns <- setdiff(
  names(selected_metadata),
  "geometry"
)

# Keep ordinary columns that can be written to CSV.
metadata_columns <- metadata_columns[
  vapply(
    selected_metadata[, metadata_columns, drop = FALSE],
    function(column) {
      is.atomic(column) || is.factor(column)
    },
    logical(1)
  )
]

fwrite(
  as.data.table(
    selected_metadata[
      ,
      metadata_columns,
      drop = FALSE
    ]
  ),
  file.path(output_folder, "original_selected_basin_metadata.csv")
)


# 12. Optional geographical check


# This check uses the approximate maps-package country outline.
# It is a screening check, not an authoritative basin assignment.

geography_result <- NULL

if (
  requireNamespace("sf", quietly = TRUE) &&
  requireNamespace("maps", quietly = TRUE)
) {
  
  geography_result <- tryCatch(
    
    {
      basin_boundary <- sf::st_as_sf(
        selected_metadata,
        sf_column_name = "geometry"
      )
      
      if (is.na(sf::st_crs(basin_boundary))) {
        stop("The original basin boundary has no CRS.")
      }
      
      basin_boundary <- sf::st_transform(
        basin_boundary,
        3035
      )
      
      basin_geometry <- sf::st_union(
        sf::st_make_valid(basin_boundary)
      )
      
      world_names <- maps::map(
        "world",
        namesonly = TRUE,
        plot = FALSE
      )
      
      czech_names <- grep(
        "^Czech",
        world_names,
        value = TRUE
      )
      
      if (length(czech_names) == 0) {
        stop("Czechia was not found in the maps package.")
      }
      
      country_map <- maps::map(
        "world",
        regions = czech_names,
        exact = TRUE,
        fill = TRUE,
        plot = FALSE
      )
      
      country_boundary <- sf::st_as_sf(
        country_map
      )
      
      country_boundary <- sf::st_transform(
        country_boundary,
        3035
      )
      
      country_geometry <- sf::st_union(
        sf::st_make_valid(country_boundary)
      )
      
      overlap <- suppressWarnings(
        sf::st_intersection(
          basin_geometry,
          country_geometry
        )
      )
      
      basin_area <- as.numeric(
        sum(sf::st_area(basin_geometry))
      )
      
      overlap_area <- as.numeric(
        sum(sf::st_area(overlap))
      )
      
      data.table(
        basin = cfg$basin,
        
        basin_area_km2_from_geometry =
          basin_area / 1000000,
        
        approximate_percent_inside_Czechia =
          100 * overlap_area / basin_area,
        
        boundary_source =
          "maps package country outline; screening only"
      )
    },
    
    error = function(e) {
      
      message(
        "Geographical check could not be completed: ",
        e$message
      )
      
      NULL
    }
  )
  
  if (!is.null(geography_result)) {
    
    fwrite(
      geography_result,
      file.path(
        output_folder,
        "original_basin_geography_check.csv"
      )
    )
    
  }
  
} else {
  
  message(
    "Geographical check skipped: sf and maps are required."
  )
  
}


# 13. Write the report


report_file <- file.path(
  output_folder,
  "original_data_check_report.txt"
)

report <- capture.output({
  
  cat("ORIGINAL DATA CHECK\n")
  cat("===================\n\n")
  
  cat("Original daily file:\n")
  cat(daily_file, "\n\n")
  
  cat("Original catchment file:\n")
  cat(catchment_file, "\n\n")
  
  cat("Basins in the daily file:", number_of_basins, "\n")
  
  cat(
    "Available PET methods:",
    paste(available_methods, collapse = ", "),
    "\n"
  )
  
  cat(
    "Available variables:",
    paste(available_variables, collapse = ", "),
    "\n\n"
  )
  
  cat("Selected basin:", cfg$basin, "\n")
  cat("Selected PET method:", cfg$pet_method, "\n")
  cat("Original date class:", original_date_class, "\n\n")
  
  cat("COLUMN CLASSES\n")
  print(column_information)
  
  cat("\nCOMPONENT SUMMARY\n")
  print(component_summary)
  
  cat("\nDATE EXAMPLES\n")
  print(date_examples)
  
  cat("\nDUPLICATE AND MISSING DATES\n")
  
  cat(
    "Duplicate component-date combinations:",
    nrow(duplicate_dates),
    "\n"
  )
  
  cat(
    "Conflicting component-date combinations:",
    nrow(conflicting_dates),
    "\n"
  )
  
  cat(
    "Missing component-date records:",
    nrow(missing_dates_table),
    "\n"
  )
  
  cat("\nQSIM AND Q_SURF COMPARISON\n")
  
  if (!is.null(runoff_comparison)) {
    
    print(runoff_comparison)
    
  } else {
    
    cat("Comparison could not be calculated.\n")
    
  }
  
  cat("\nBASIN GEOGRAPHY\n")
  
  if (!is.null(geography_result)) {
    
    print(geography_result)
    
    cat(
      "\nA small overlap means the country assignment ",
      "requires investigation.\n",
      sep = ""
    )
    
  } else {
    
    cat("No geographical result is available.\n")
    
  }
  
  cat("\nUNITS ATTRIBUTE IN THE ORIGINAL VALUES COLUMN\n")
  print(value_units)
  
  cat("\nDATA OWNER INFORMATION\n")
  
  cat("Daily flux records are in mm per daily interval.\n")
  cat("TWS is end-of-day storage in mm.\n")
  cat("qsim has already been converted from m3/s.\n")
  
  cat(
    "\nThese unit statements come from the data owner. ",
    "This script cannot prove units from numerical values alone.\n",
    sep = ""
  )
  
  cat("\nOriginal files were read only and were not changed.\n")
  
})

writeLines(
  report,
  report_file
)

cat(
  paste(report, collapse = "\n"),
  "\n"
)

message("Original data check completed.")
message("Report saved to: ", report_file)



# 02_Explore_data .R
# Inspect the selected daily dataset.


source("00_config.R")

library(data.table)

file_name <- paste0(
  "hydrological_component_pre_aet_q_tws_1960_2019_daily_",
  cfg$pet_method,
  ".rds"
)

daily_file <- find_raw_file(file_name)

daily_data <- as.data.table(
  readRDS(daily_file)
)

required <- c(
  "basin", "variable", "date", "values", "pet_method"
)

if (!all(required %in% names(daily_data))) {
  stop("Required columns are missing.")
}

number_of_basins <- uniqueN(daily_data$basin)

daily_data <- daily_data[
  as.character(basin) == cfg$basin &
    as.character(pet_method) == cfg$pet_method
]

if (nrow(daily_data) == 0) {
  stop("The selected basin or experiment was not found.")
}

# Record fractional dates before aligning them.
if (inherits(daily_data$date, "Date")) {
  
  date_numbers <- as.numeric(daily_data$date)
  
  daily_data[
    ,
    fractional_date := abs(
      date_numbers - round(date_numbers)
    ) > 0.000001
  ]
  
} else {
  
  daily_data[, fractional_date := FALSE]
  
}

daily_data[
  ,
  calendar_date := calendar_day(date)
]

if (anyNA(daily_data$calendar_date)) {
  stop("Some dates could not be read.")
}

inspection <- daily_data[
  ,
  {
    valid <- values[is.finite(values)]
    
    list(
      first_date = min(calendar_date),
      last_date = max(calendar_date),
      rows = .N,
      unique_days = uniqueN(calendar_date),
      missing_values = sum(!is.finite(values)),
      fractional_date_rows = sum(fractional_date),
      
      minimum = if (length(valid) > 0) {
        min(valid)
      } else {
        NA_real_
      },
      
      maximum = if (length(valid) > 0) {
        max(valid)
      } else {
        NA_real_
      }
    )
  },
  by = variable
]

duplicates <- daily_data[
  ,
  .(
    rows = .N,
    different_values = uniqueN(
      values[is.finite(values)]
    )
  ),
  by = .(variable, calendar_date)
][rows > 1]

fwrite(
  inspection,
  file.path(
    cfg$table_folder,
    "daily_component_inspection.csv"
  )
)

fwrite(
  duplicates,
  file.path(
    cfg$table_folder,
    "duplicate_calendar_dates.csv"
  )
)

report <- capture.output({
  
  cat("DAILY DATA INSPECTION\n\n")
  cat("Source:", daily_file, "\n")
  cat("Basins in source:", number_of_basins, "\n")
  cat("Selected basin:", cfg$basin, "\n")
  cat("Experiment:", cfg$pet_method, "\n")
  cat("Study period: 1960–2019\n\n")
  
  print(inspection)
  
  cat("\nDuplicate component-date combinations:\n")
  print(duplicates)
  
  cat("\nDaily flux records are mm per daily interval.\n")
  cat("TWS is end-of-day storage in mm.\n")
  cat("qsim has already been converted from m3/s.\n")
})

writeLines(
  report,
  file.path(
    cfg$table_folder,
    "downloaded_data_summary.txt"
  )
)

cat(paste(report, collapse = "\n"), "\n")