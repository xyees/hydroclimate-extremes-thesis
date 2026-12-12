# 03_select_spain_basin.R
# Select the largest qualifying study basin for Spain (>=90% overlap in Spain,
# complete 1960–2019 daily PM_CO2 data across all 6 variables).

source("00_config.R")
library(sf)
library(maps)

audit_dir   <- if (!is.null(cfg$audit_folder)) cfg$audit_folder else file.path("results", "tables", "audit")
overlap_csv <- file.path("results", "tables", "basin_main_country.csv")

dir.create(audit_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(cfg$processed_folder, recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(overlap_csv), recursive = TRUE, showWarnings = FALSE)

min_overlap <- if (!is.null(cfg$min_country_overlap_pct)) {
  cfg$min_country_overlap_pct
} else if (!is.null(cfg$min_country_overlap_percent)) {
  cfg$min_country_overlap_percent
} else {
  90
}

# 1. Load catchment polygons and transform to European equal-area (EPSG:3035)
boundaries <- readRDS(find_raw_file("catchment_info_table.rds"))
if (!inherits(boundaries, "sf")) {
  boundaries <- st_as_sf(as.data.frame(boundaries), sf_column_name = "geometry")
}
if (is.na(st_crs(boundaries))) {
  st_crs(boundaries) <- 4326
}

sf::sf_use_s2(FALSE)
boundaries$basin <- as.character(boundaries$basin)
boundaries <- boundaries[!is.na(boundaries$basin) & nzchar(boundaries$basin), ]
boundaries <- st_make_valid(st_transform(boundaries, 3035))

unique_ids <- unique(boundaries$basin)
basin_geoms <- lapply(unique_ids, function(bid) {
  st_union(st_geometry(boundaries[boundaries$basin == bid, ]))
})
basins_sf <- st_sf(
  basin = unique_ids,
  geometry = do.call(c, basin_geoms),
  crs = 3035
)
basins_sf$basin_area_km2 <- as.numeric(st_area(basins_sf)) / 1e6

# 2. Load or generate basin_main_country.csv
if (file.exists(overlap_csv)) {
  country_table <- fread(overlap_csv, colClasses = c(basin = "character"))
  setorder(country_table, basin, -main_country_overlap_percent)
  country_table <- unique(country_table, by = "basin")
} else {
  message("Generating basin_main_country.csv from catchment polygons...")
  world_sf <- st_as_sf(maps::map("world", fill = TRUE, plot = FALSE))
  world_sf <- st_make_valid(st_transform(world_sf, 3035))
  
  overlap_rows <- vector("list", nrow(basins_sf))
  for (i in seq_len(nrow(basins_sf))) {
    b_poly <- st_geometry(basins_sf)[i]
    b_area_m2 <- as.numeric(st_area(b_poly))
    hits <- suppressWarnings(st_intersection(world_sf, b_poly))
    
    if (nrow(hits) > 0L) {
      hits$ov_m2 <- as.numeric(st_area(hits))
      agg <- as.data.table(sf::st_drop_geometry(hits))[, .(ov_m2 = sum(ov_m2)), by = ID]
      setorder(agg, -ov_m2)
      overlap_rows[[i]] <- data.table(
        basin = basins_sf$basin[i],
        main_country = agg$ID[1],
        main_country_overlap_percent = 100 * agg$ov_m2[1] / b_area_m2
      )
    } else {
      overlap_rows[[i]] <- data.table(
        basin = basins_sf$basin[i],
        main_country = NA_character_,
        main_country_overlap_percent = 0
      )
    }
  }
  
  country_table <- rbindlist(overlap_rows)
  fwrite(country_table, overlap_csv)
  message("Saved: ", overlap_csv)
}

area_dt <- as.data.table(st_drop_geometry(basins_sf))[, .(basin, basin_area_km2)]
country_table <- merge(country_table, area_dt, by = "basin", all.x = TRUE)

# 3. Filter for Spain (>= min_overlap%)
spain_candidates <- country_table[
  main_country == "Spain" & main_country_overlap_percent >= min_overlap
]

if (nrow(spain_candidates) == 0L) {
  stop("No basin found with at least ", min_overlap, "% overlap with Spain.")
}

# 4. Verify complete 1960–2019 daily PM_CO2 coverage for all 6 variables
required_vars <- c("pre", "aet", "pet", "qsim", "q_surf", "tws")
expected_days <- as.integer(cfg$study_end - cfg$study_start) + 1L

daily_file <- find_raw_file(
  paste0("hydrological_component_pre_aet_q_tws_1960_2019_daily_", cfg$pet_method, ".rds")
)
raw_daily <- as.data.table(readRDS(daily_file))

sub_daily <- unique(raw_daily[
  as.character(basin) %in% spain_candidates$basin &
    as.character(pet_method) == cfg$pet_method &
    tolower(trimws(as.character(variable))) %in% required_vars,
  .(
    basin = as.character(basin),
    variable = tolower(trimws(as.character(variable))),
    date = calendar_day(date),
    values
  )
])
rm(raw_daily)
sub_daily <- sub_daily[date >= cfg$study_start & date <= cfg$study_end]

coverage <- sub_daily[, .(
  rows           = .N,
  unique_days    = uniqueN(date),
  invalid_values = sum(!is.finite(values))
), by = .(basin, variable)]

complete_ids <- coverage[
  rows == expected_days & unique_days == expected_days & invalid_values == 0L,
  .(n_complete_vars = .N),
  by = basin
][n_complete_vars == length(required_vars), basin]

eligible_spain <- spain_candidates[basin %in% complete_ids]
if (nrow(eligible_spain) == 0L) {
  stop("No qualifying Spanish basin has complete 1960–2019 PM_CO2 data for all 6 variables.")
}

setorder(eligible_spain, -basin_area_km2, basin)
selected_spain <- eligible_spain[1L]
selected_spain[, `:=`(country_key = "spain", regime = "Water-limited / Mediterranean")]

# 5. Save selection outputs
fwrite(selected_spain, file.path(audit_dir, "selected_spain_basin.csv"))
saveRDS(selected_spain, file.path(cfg$processed_folder, "selected_spain_basin.rds"))
saveRDS(selected_spain$basin[1L], file.path(cfg$processed_folder, "selected_spain_basin_id.rds"))

print(selected_spain)
message("Selected Spain basin: ", selected_spain$basin[1L],
        " (", round(selected_spain$basin_area_km2[1L], 1), " km2)")