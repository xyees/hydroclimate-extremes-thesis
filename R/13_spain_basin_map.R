# 13_spain_basin_map.R
# Purpose: Create a spatial map of all 24 qualifying Spanish study basins
#          showing their aridity gradient (PET/P) and ExEvE AET trends.

library(data.table)
library(sf)
library(maps)
library(ggplot2)
library(patchwork)

# 1. Locate raw catchment polygons and Spanish summary tables automatically ----
raw_cat_files <- list.files(
  path = ".",
  pattern = "^catchment_info_table\\.rds$",
  recursive = TRUE,
  full.names = TRUE
)
if (length(raw_cat_files) == 0L) {
  stop("Could not find 'catchment_info_table.rds' in your project folder.")
}

sum_files <- list.files(
  path = ".",
  pattern = "^all_spain_basin_summary\\.csv$",
  recursive = TRUE,
  full.names = TRUE
)
if (length(sum_files) == 0L) {
  stop("Could not find 'all_spain_basin_summary.csv' in your project folder.")
}

tables_dir <- dirname(sum_files[1])
out_fig_dir <- file.path("results", "figures", "spain")
dir.create(out_fig_dir, recursive = TRUE, showWarnings = FALSE)

# 2. Load 24-basin summary & ExEvE AET trends -----------------------------------
basin_sum <- fread(
  file.path(tables_dir, "all_spain_basin_summary.csv"),
  colClasses = list(character = "basin")
)

ann_tr <- fread(
  file.path(tables_dir, "all_spain_annual_trends.csv"),
  colClasses = list(character = "basin")
)

exeve_tr <- ann_tr[
  column == "AET_event_mm",
  .(basin, exeve_slope = sen_slope_per_decade, exeve_sig = significant_at_0_05)
]

spain_stats <- merge(basin_sum, exeve_tr, by = "basin")

# 3. Load and dissolve catchment polygons for the 24 Spanish basins ------------
boundaries <- readRDS(raw_cat_files[1])
if (!inherits(boundaries, "sf")) {
  boundaries <- st_as_sf(as.data.frame(boundaries), sf_column_name = "geometry")
}
if (is.na(st_crs(boundaries))) {
  st_crs(boundaries) <- 4326
}

sf::sf_use_s2(FALSE)
boundaries$basin <- as.character(boundaries$basin)
boundaries <- boundaries[boundaries$basin %in% spain_stats$basin, ]
boundaries <- st_make_valid(st_transform(boundaries, 4326))

# Merge multi-part polygons into one clean polygon per basin ID
basin_polys <- aggregate(
  boundaries["basin"],
  by = list(basin_id = boundaries$basin),
  FUN = first
)
basin_polys$basin_id <- NULL

# Join hydrological stats to spatial polygons
map_sf <- merge(basin_polys, spain_stats, by = "basin")

# Sort so smaller nested sub-basins draw on top of larger mainstem basins
map_sf <- map_sf[order(-map_sf$basin_area_km2), ]

# Create centroid label for the primary study basin (7004014)
primary_sf <- map_sf[map_sf$basin == "7004014", ]
primary_pt <- suppressWarnings(st_point_on_surface(primary_sf))
primary_coords <- as.data.table(st_coordinates(primary_pt))
primary_coords[, label := "Basin 7004014\n(35,070 km²)"]

# 4. Load Iberian Peninsula & neighboring country borders for context ----------
world_sf <- st_as_sf(
  maps::map("world", regions = c("Spain", "Portugal", "France", "Andorra"),
            fill = TRUE, plot = FALSE)
)
world_sf <- st_make_valid(st_transform(world_sf, 4326))

# Bounding box covering mainland Spain
xlim_spain <- c(-9.8, 3.8)
ylim_spain <- c(35.8, 44.0)

pal_primary <- "#143543"

theme_map <- theme_minimal(base_size = 11) +
  theme(
    plot.title       = element_text(face = "bold", colour = pal_primary, size = 12.5),
    plot.subtitle    = element_text(colour = "#355360", size = 10),
    panel.background = element_rect(fill = "#EEF5F8", colour = NA),
    panel.grid.major = element_line(colour = "white", linewidth = 0.4),
    panel.grid.minor = element_blank(),
    legend.position  = "bottom",
    legend.key.width = unit(1.3, "cm")
  )

# 5. Panel A: Aridity Index (PET / P) across the 24 Spanish basins
p_map_aridity <- ggplot() +
  geom_sf(data = world_sf, fill = "#F4F4F2", colour = "#B0B5B8", linewidth = 0.4) +
  geom_sf(
    data = map_sf,
    aes(fill = aridity_index_PET_P),
    colour = "#243B46",
    linewidth = 0.35,
    alpha = 0.85
  ) +
  geom_sf(
    data = primary_sf,
    fill = NA,
    colour = pal_primary,
    linewidth = 1.1
  ) +
  geom_label(
    data = primary_coords,
    aes(x = X, y = Y, label = label),
    size = 3, fontface = "bold", colour = pal_primary,
    fill = alpha("white", 0.85), label.size = 0.25,
    nudge_y = -0.35
  ) +
  scale_fill_gradient(
    low = "#74ADD1",
    high = "#D73027",
    name = "Aridity Index (PET / P)"
  ) +
  coord_sf(xlim = xlim_spain, ylim = ylim_spain, expand = FALSE) +
  labs(
    title = "A. Hydroclimatic Aridity Regime",
    subtitle = "All 24 Spanish basins are water-limited (PET/P = 1.45–2.13)",
    x = NULL, y = NULL
  ) +
  theme_map

# 6. Panel B: ExEvE AET Trend (mm/decade) across the 24 Spanish basins
p_map_exeve <- ggplot() +
  geom_sf(data = world_sf, fill = "#F4F4F2", colour = "#B0B5B8", linewidth = 0.4) +
  geom_sf(
    data = map_sf,
    aes(fill = exeve_slope, linetype = exeve_sig),
    colour = "#243B46",
    linewidth = 0.45,
    alpha = 0.88
  ) +
  scale_fill_gradient(
    low = "#FEE090",
    high = "#B2182B",
    name = "ExEvE AET slope (mm/decade)"
  ) +
  scale_linetype_manual(
    values = c("TRUE" = "solid", "FALSE" = "dashed"),
    labels = c("TRUE" = "p <= 0.05", "FALSE" = "p > 0.05"),
    name = "Border"
  ) +
  coord_sf(xlim = xlim_spain, ylim = ylim_spain, expand = FALSE) +
  labs(
    title = "B. Extreme AET (ExEvE) Intensification",
    subtitle = "Positive slopes in 24/24 basins (+4.5 to +9.0 mm/dec; 12/24 sig.)",
    x = NULL, y = NULL
  ) +
  theme_map

# 7. Combine and save high-resolution map
fig21 <- (p_map_aridity | p_map_exeve) +
  plot_annotation(
    title = "Spatial Distribution of Qualifying Spanish Study Basins (1960–2019)",
    subtitle = "24 catchments with 100% overlap inside Spain and complete daily PM_CO2 records",
    theme = theme(
      plot.title    = element_text(size = 15, face = "bold", colour = pal_primary),
      plot.subtitle = element_text(size = 11, colour = "#355360")
    )
  ) &
  theme(
    legend.position   = "bottom",
    legend.box        = "vertical",
    legend.margin     = margin(t = 4, b = 2),
    legend.key.width  = unit(1.1, "cm"),
    legend.key.height = unit(0.35, "cm")
  )

ggsave(
  file.path(out_fig_dir, "21_spain_24basins_spatial_map.png"),
  plot = fig21, width = 12.5, height = 6.8, dpi = 300, bg = "white"
)