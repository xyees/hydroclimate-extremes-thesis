# 12_spain_regional_synthesis.R
# Purpose: Synthesize hydroclimatic regimes, multi-decadal trends, and
#          storage-lag responses across all 24 qualifying Spanish basins.

library(data.table)
library(ggplot2)
library(patchwork)

# 1. Locate all_spain_basin_summary.csv anywhere inside your THESIS folder
found_files <- list.files(
  path       = ".",
  pattern    = "^all_spain_basin_summary\\.csv$",
  recursive  = TRUE,
  full.names = TRUE
)

if (length(found_files) == 0L) {
  stop(
    "Could not find 'all_spain_basin_summary.csv' anywhere inside:\n  ",
    getwd(), "\n",
    "Please move your 8 'all_spain_*.csv' files into:\n  ",
    file.path(getwd(), "results", "tables", "spain")
  )
}

tables_dir <- dirname(found_files[1])
message("Found all_spain_*.csv files in: ", tables_dir)

out_table_dir  <- file.path("results", "tables", "spain")
out_figure_dir <- file.path("results", "figures", "spain")
dir.create(out_table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(out_figure_dir, recursive = TRUE, showWarnings = FALSE)

# 2. Read the 24-basin Spanish summary tables
basin_sum <- fread(file.path(tables_dir, "all_spain_basin_summary.csv"),
                   colClasses = list(character = "basin"))
ann_wb    <- fread(file.path(tables_dir, "all_spain_annual_water_balance.csv"),
                   colClasses = list(character = "basin"))
ann_tr    <- fread(file.path(tables_dir, "all_spain_annual_trends.csv"),
                   colClasses = list(character = "basin"))
seas_tr   <- fread(file.path(tables_dir, "all_spain_seasonal_trends.csv"),
                   colClasses = list(character = "basin"))
var_tr    <- fread(file.path(tables_dir, "all_spain_variability_trends.csv"),
                   colClasses = list(character = "basin"))
quant_tr  <- fread(file.path(tables_dir, "all_spain_quantile_trends.csv"),
                   colClasses = list(character = "basin"))
lags_all  <- fread(file.path(tables_dir, "all_spain_storage_lags.csv"),
                   colClasses = list(character = "basin"))

cat("Loaded", uniqueN(basin_sum$basin), "qualifying Spanish basins.\n")

# 3. Build Regional Ensemble Summary Table (Median, IQR, % Significant)
ensemble_ann <- ann_tr[, .(
  category        = "Annual Partition",
  metric          = column,
  sub_group       = analysis,
  n_basins        = .N,
  median_slope    = median(sen_slope_per_decade, na.rm = TRUE),
  q25_slope       = quantile(sen_slope_per_decade, 0.25, na.rm = TRUE),
  q75_slope       = quantile(sen_slope_per_decade, 0.75, na.rm = TRUE),
  n_sig_0_05      = sum(significant_at_0_05, na.rm = TRUE),
  pct_sig_0_05    = round(100 * mean(significant_at_0_05, na.rm = TRUE), 1)
), by = .(column, analysis)][, .(
  category, metric, sub_group, n_basins,
  median_slope, q25_slope, q75_slope, n_sig_0_05, pct_sig_0_05
)]

ensemble_seas <- seas_tr[, .(
  category        = "Seasonal Flux/Storage",
  metric          = variable,
  sub_group       = season,
  n_basins        = .N,
  median_slope    = median(sen_slope_per_decade, na.rm = TRUE),
  q25_slope       = quantile(sen_slope_per_decade, 0.25, na.rm = TRUE),
  q75_slope       = quantile(sen_slope_per_decade, 0.75, na.rm = TRUE),
  n_sig_0_05      = sum(significant_at_0_05, na.rm = TRUE),
  pct_sig_0_05    = round(100 * mean(significant_at_0_05, na.rm = TRUE), 1)
), by = .(variable, season)][, .(
  category, metric, sub_group, n_basins,
  median_slope, q25_slope, q75_slope, n_sig_0_05, pct_sig_0_05
)]

ensemble_var <- var_tr[, .(
  category        = "15-yr Moving SD",
  metric          = variable,
  sub_group       = "Interannual SD",
  n_basins        = .N,
  median_slope    = median(sd_sen_slope_mm_per_decade, na.rm = TRUE),
  q25_slope       = quantile(sd_sen_slope_mm_per_decade, 0.25, na.rm = TRUE),
  q75_slope       = quantile(sd_sen_slope_mm_per_decade, 0.75, na.rm = TRUE),
  n_sig_0_05      = sum(significant_at_0_05, na.rm = TRUE),
  pct_sig_0_05    = round(100 * mean(significant_at_0_05, na.rm = TRUE), 1)
), by = .(variable)][, .(
  category, metric, sub_group, n_basins,
  median_slope, q25_slope, q75_slope, n_sig_0_05, pct_sig_0_05
)]

ensemble_summary <- rbindlist(list(ensemble_ann, ensemble_seas, ensemble_var))
fwrite(
  ensemble_summary,
  file.path(out_table_dir, "spain_regional_ensemble_summary.csv"),
  na = "NA"
)

# 4. FIGURE 18: 24-Basin Budyko Space Colored by ExEvE AET Trend
exeve_slopes <- ann_tr[
  column == "AET_event_mm",
  .(basin, exeve_slope = sen_slope_per_decade, exeve_sig = significant_at_0_05)
]

budyko_dt <- merge(basin_sum, exeve_slopes, by = "basin")

# Theoretical Turc–Pike Budyko curve: AET/P = 1 / sqrt(1 + (PET/P)^(-2))
ai_grid <- seq(1.3, 2.25, length.out = 200)
budyko_curve <- data.table(
  aridity_index_PET_P = ai_grid,
  evap_index_AET_P    = 1 / sqrt(1 + ai_grid^(-2))
)

fig18 <- ggplot(budyko_dt, aes(x = aridity_index_PET_P, y = evap_index_AET_P)) +
  geom_hline(yintercept = 1, linetype = "dotted", colour = "grey55") +
  geom_line(
    data = budyko_curve,
    colour = pal_primary,
    linetype = "dashed",
    linewidth = 0.8
  ) +
  geom_point(
    aes(size = basin_area_km2, fill = exeve_slope, shape = exeve_sig),
    colour = pal_primary,
    stroke = 0.8,
    alpha = 0.9
  ) +
  # Label the largest primary study basin (7004014)
  geom_text(
    data = budyko_dt[basin == "7004014"],
    aes(label = paste0("Basin ", basin, "\n(35,070 km²)")),
    nudge_x = 0.04, nudge_y = -0.025,
    size = 3.5, fontface = "bold", colour = pal_primary
  ) +
  scale_shape_manual(
    values = c("TRUE" = 21, "FALSE" = 24),
    labels = c("TRUE" = "Significant (p <= 0.05)", "FALSE" = "Not significant"),
    name = "ExEvE AET trend"
  ) +
  scale_fill_gradient(
    low = pal_light,
    high = pal_orange,
    name = "ExEvE AET slope\n(mm/decade)"
  ) +
  scale_size_continuous(
    range = c(3, 10),
    breaks = c(1000, 10000, 25000, 35000),
    labels = scales::comma,
    name = "Basin area (km²)"
  ) +
  labs(
    title = "Spanish catchments in Budyko space and ExEvE intensification",
    subtitle = "All 24 qualifying basins (1960–2019) | Dashed curve: theoretical Turc–Pike relationship",
    x = "Aridity Index (PET / P)",
    y = "Evaporative Index (AET / P)"
  ) +
  theme_thesis +
  theme(legend.box = "vertical")

ggsave(
  file.path(out_figure_dir, "18_spain_regional_budyko.png"),
  plot = fig18, width = 9.5, height = 6.5, dpi = 300, bg = "white"
)

# 5. FIGURE 19: 24-Basin Partitioned Trend Distributions
part_dt <- ann_tr[
  column %in% c(
    "P_total_mm", "P_heavy_mm", "P_other_mm",
    "AET_total_mm", "AET_event_mm", "AET_other_mm"
  )
]

part_dt[, component := fifelse(
  grepl("^P_", column),
  "Precipitation (P)",
  "Actual Evapotranspiration (AET)"
)]

part_dt[, partition := fifelse(
  grepl("_total_", column), "All days (Total)",
  fifelse(grepl("_other_", column), "Other days", "Extreme days")
)]

part_dt[, partition := factor(
  partition,
  levels = c("Other days", "Extreme days", "All days (Total)")
)]

# Compute regional median and IQR per partition
part_med <- part_dt[, .(
  med_slope = median(sen_slope_per_decade),
  q25       = quantile(sen_slope_per_decade, 0.25),
  q75       = quantile(sen_slope_per_decade, 0.75),
  sig_count = sprintf("%d/24 sig.", sum(significant_at_0_05))
), by = .(component, partition)]

fig19 <- ggplot(part_dt, aes(x = sen_slope_per_decade, y = partition)) +
  geom_vline(xintercept = 0, colour = "grey45", linetype = "dashed", linewidth = 0.7) +
  # Individual basin points (jittered vertically)
  geom_jitter(
    aes(colour = significant_at_0_05),
    height = 0.14, width = 0, size = 2.4, alpha = 0.85
  ) +
  # Regional IQR bar + median diamond
  geom_errorbarh(
    data = part_med,
    aes(x = med_slope, xmin = q25, xmax = q75),
    height = 0.22, linewidth = 1.1, colour = pal_primary
  ) +
  geom_point(
    data = part_med,
    aes(x = med_slope),
    shape = 18, size = 4.2, colour = pal_primary
  ) +
  geom_text(
    data = part_med,
    aes(x = q75, label = sprintf("  Med: %+.1f (%s)", med_slope, sig_count)),
    hjust = 0, size = 3.4, fontface = "bold", colour = pal_primary
  ) +
  facet_wrap(~ component, ncol = 1, scales = "free_x") +
  scale_colour_manual(
    values = c("TRUE" = pal_orange, "FALSE" = pal_muted),
    labels = c("TRUE" = "Significant (p <= 0.05)", "FALSE" = "Not significant (p > 0.05)"),
    name = "Individual basin trend"
  ) +
  scale_x_continuous(expand = expansion(mult = c(0.1, 0.35))) +
  labs(
    title = "Regional decomposition of P and AET trends across 24 Spanish basins",
    subtitle = "Diamonds and bars show regional median and IQR (1960–2019); dots show individual catchments",
    x = "Sen's slope (mm per decade)",
    y = NULL
  ) +
  theme_thesis

ggsave(
  file.path(out_figure_dir, "19_spain_regional_trend_distributions.png"),
  plot = fig19, width = 10, height = 6.5, dpi = 300, bg = "white"
)

# 6. FIGURE 20: 24-Basin Storage Lag Response (Day 0 to +7)
lag_summary <- lags_all[, .(
  med_change = median(median_storage_change_mm, na.rm = TRUE),
  q25_change = quantile(median_storage_change_mm, 0.25, na.rm = TRUE),
  q75_change = quantile(median_storage_change_mm, 0.75, na.rm = TRUE),
  med_pct_gain = median(percent_with_storage_gain, na.rm = TRUE)
), by = .(rain_group, days_after_rain)]

fig20 <- ggplot(
  lag_summary,
  aes(x = days_after_rain, y = med_change, colour = rain_group, fill = rain_group)
) +
  geom_hline(yintercept = 0, colour = "grey55", linetype = "dotted") +
  geom_ribbon(aes(ymin = q25_change, ymax = q75_change), alpha = 0.22, colour = NA) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 2.6) +
  scale_colour_manual(
    values = c("Extreme wet day" = pal_orange, "Normal wet day" = pal_blue),
    name = NULL
  ) +
  scale_fill_manual(
    values = c("Extreme wet day" = pal_orange, "Normal wet day" = pal_blue),
    name = NULL
  ) +
  scale_x_continuous(breaks = 0:7, labels = paste0("+", 0:7, "d")) +
  labs(
    title = "Terrestrial water storage (TWS) recharge lags across all 24 Spanish basins",
    subtitle = "Solid line: regional median of basin median ΔTWS; shaded ribbon: 25th–75th percentile across basins",
    x = "Days after rainfall event",
    y = "Cumulative storage change relative to pre-rain day (mm)"
  ) +
  theme_thesis

ggsave(
  file.path(out_figure_dir, "20_spain_regional_storage_lags.png"),
  plot = fig20, width = 9, height = 5.2, dpi = 300, bg = "white"
)

print(fig18)
print(fig19)
print(fig20)

cat("\nSaved regional ensemble table and Figures 18–20 in:\n",
    out_table_dir, "\n", out_figure_dir, "\n")