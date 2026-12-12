# 10_generate_figures.R
# Generate single-basin figures (lag responses, heavy-rain & ExEvE component
# shares, annual time series, seasonal trends, and trend decomposition) and
# three-region comparative figures across Spain, Czechia, and Ireland.

source("00_config.R")
library(data.table)
library(ggplot2)
library(patchwork)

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

base_fig_dir <- if (!is.null(cfg$figure_folder)) {
  cfg$figure_folder
} else {
  file.path("results", "figures")
}

dir.create(base_fig_dir, recursive = TRUE, showWarnings = FALSE)

# Shared clean theme
theme_thesis <- function() {
  theme_minimal(base_size = 12) +
    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", size = 13),
      plot.subtitle = element_text(color = "grey30", size = 10.5),
      strip.text = element_text(face = "bold"),
      legend.position = "bottom"
    )
}

# Helper to locate country-specific tables or RDS files
find_country_file <- function(country_key, filename, is_rds = FALSE) {
  root_dir <- if (is_rds) processed_dir else base_table_dir
  candidates <- c(
    file.path(root_dir, country_key, filename),
    file.path(root_dir, filename)
  )
  existing <- candidates[file.exists(candidates)]
  if (length(existing) == 0L) return(NULL)
  existing[1L]
}

regions <- data.table(
  country_key = c("spain", "czechia", "ireland"),
  country     = c("Spain", "Czechia", "Ireland"),
  regime      = c(
    "Water-limited (Mediterranean)",
    "Transitional (Continental)",
    "Energy-limited (Atlantic)"
  )
)


# PART 1: Single-Basin Figures (loops over Spain, Czechia, Ireland)
for (i in seq_len(nrow(regions))) {
  ck     <- regions$country_key[i]
  cname  <- regions$country[i]
  regime <- regions$regime[i]
  
  wb_path     <- find_country_file(ck, paste0(ck, "_annual_water_balance.csv"))
  if (is.null(wb_path)) wb_path <- find_country_file(ck, "annual_water_balance.csv")
  ext_path    <- find_country_file(ck, "annual_extremes.csv")
  tr_path     <- find_country_file(ck, "annual_trend_results.csv")
  seas_path   <- find_country_file(ck, "seasonal_trend_results.csv")
  share_path  <- find_country_file(ck, "annual_shared_event_contributions.csv")
  lag_path    <- find_country_file(ck, "rainfall_storage_by_lag.csv")
  win_path    <- find_country_file(ck, paste0(ck, "_rain_lag_windows.rds"), is_rds = TRUE)
  
  if (is.null(wb_path) || is.null(ext_path)) {
    message("Skipping ", cname, " figures (upstream tables not found yet).")
    next
  }
  
  fig_dir <- file.path(base_fig_dir, ck)
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
  
  wb  <- fread(wb_path, colClasses = c(basin = "character"))
  ext <- fread(ext_path, colClasses = c(basin = "character"))
  basin_id <- as.character(wb$basin[1L])
  sub_txt  <- paste0(cname, " (Basin ", basin_id, ", ", regime, ", 1960–2019)")
  

  # Figures 08 & 09: Post-Rainfall Storage & Runoff Lag Response (Days 0 to +7)

  if (!is.null(lag_path)) {
    lag_dt <- fread(lag_path, colClasses = c(basin = "character"))
    
    p08 <- ggplot(lag_dt, aes(x = days_after_rain, y = mean_storage_change_mm, color = rain_group)) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
      geom_line(linewidth = 1.1) +
      geom_point(size = 2.6) +
      scale_x_continuous(breaks = sort(unique(lag_dt$days_after_rain))) +
      scale_color_manual(values = c("Normal wet day" = "#4E79A7", "Extreme wet day" = "#E15759")) +
      labs(
        title = "Post-Rainfall Terrestrial Water Storage Response (Days 0 to +7)",
        subtitle = sub_txt,
        x = "Days After Rainfall Event",
        y = "Mean ΔTWS Relative to Day -1 (mm)",
        color = NULL
      ) +
      theme_thesis()
    
    ggsave(file.path(fig_dir, "08_normal_vs_extreme_rain_storage.png"), p08, width = 8.5, height = 5, dpi = 300)
  }
  
  if (!is.null(win_path)) {
    win_dt <- as.data.table(readRDS(win_path))[days_after_rain == 0L]
    
    p09 <- ggplot(win_dt, aes(x = rain_group, y = storage_change_mm, fill = rain_group)) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
      geom_boxplot(width = 0.45, outlier.alpha = 0.25) +
      scale_fill_manual(values = c("Normal wet day" = "#4E79A7", "Extreme wet day" = "#E15759")) +
      labs(
        title = "Same-Day (Lag 0) Storage Change After Normal vs. Extreme Wet Days",
        subtitle = sub_txt,
        x = NULL,
        y = "Same-Day ΔTWS (mm)"
      ) +
      theme_thesis() +
      theme(legend.position = "none")
    
    ggsave(file.path(fig_dir, "09_same_day_rain_storage_boxplot.png"), p09, width = 7.5, height = 5, dpi = 300)
  }
  

  # Figures 10, 11, 12, 13: Heavy-Rain & ExEvE Component Contribution Bars

  if (!is.null(share_path)) {
    sh <- fread(share_path, colClasses = c(basin = "character"))
    
    # Heavy precipitation contributions (Figures 10–13)
    hr_flux <- sh[
      event_definition == "heavy_precipitation" & component %in% c("P", "AET", "PET", "Q", "Q_surf"),
      .(extreme_pct = mean(event_percent_of_annual, na.rm = TRUE)),
      by = component
    ]
    hr_flux[, other_pct := 100 - extreme_pct]
    hr_long <- melt(hr_flux, id.vars = "component", variable.name = "part", value.name = "pct")
    hr_long[, part := fifelse(part == "extreme_pct", "Heavy-rain days (> Q90)", "Other days")]
    hr_long[, component := factor(component, levels = rev(c("P", "Q_surf", "Q", "AET", "PET")))]
    
    flux_plot <- ggplot(hr_long, aes(x = component, y = pct, fill = part)) +
      geom_col(width = 0.65) +
      geom_text(
        aes(label = sprintf("%.1f%%", pct)),
        position = position_stack(vjust = 0.5),
        size = 3.5, color = "white", fontface = "bold"
      ) +
      coord_flip() +
      scale_fill_manual(values = c("Heavy-rain days (> Q90)" = "#1F78B4", "Other days" = "#B2DF8A")) +
      labs(
        title = "Mean Annual Flux Shares on Heavy-Precipitation Days vs. Other Days",
        subtitle = sub_txt,
        x = NULL,
        y = "Share of Annual Total (%)",
        fill = NULL
      ) +
      theme_thesis()
    
    ggsave(file.path(fig_dir, "10_flux_contributions_heavy_rain.png"), flux_plot, width = 8.5, height = 4.8, dpi = 300)
    
    # Storage movement (|delta_TWS|) on heavy-rain days (Figure 11)
    hr_tws <- sh[
      event_definition == "heavy_precipitation" & component == "TWS_movement",
      .(
        extreme_pct = mean(event_percent_of_annual, na.rm = TRUE),
        event_net   = mean(event_net_change_mm, na.rm = TRUE),
        other_net   = mean(other_net_change_mm, na.rm = TRUE)
      )
    ]
    
    if (nrow(hr_tws) > 0L) {
      tws_long <- data.table(
        label = "Storage Movement\n(|ΔTWS|)",
        part  = c("Heavy-rain days (> Q90)", "Other days"),
        pct   = c(hr_tws$extreme_pct, 100 - hr_tws$extreme_pct),
        note  = c(
          sprintf("%.1f%% (Net: %+.1f mm/yr)", hr_tws$extreme_pct, hr_tws$event_net),
          sprintf("%.1f%% (Net: %+.1f mm/yr)", 100 - hr_tws$extreme_pct, hr_tws$other_net)
        )
      )
      
      storage_plot <- ggplot(tws_long, aes(x = label, y = pct, fill = part)) +
        geom_col(width = 0.45) +
        geom_text(
          aes(label = note),
          position = position_stack(vjust = 0.5),
          size = 3.5, color = "white", fontface = "bold"
        ) +
        coord_flip() +
        scale_fill_manual(values = c("Heavy-rain days (> Q90)" = "#1F78B4", "Other days" = "#B2DF8A")) +
        labs(
          title = "Annual Terrestrial Water Storage Movement on Heavy-Rain Days",
          subtitle = sub_txt,
          x = NULL,
          y = "Share of Annual |ΔTWS| (%)",
          fill = NULL
        ) +
        theme_thesis()
      
      ggsave(file.path(fig_dir, "11_storage_change_heavy_rain.png"), storage_plot, width = 8.5, height = 3.2, dpi = 300)
      
      # Combined plot (fixes undefined combined_plot from earlier script)
      combined_plot <- (flux_plot / storage_plot) +
        plot_layout(heights = c(3, 1.3), guides = "collect") &
        theme(legend.position = "bottom")
      
      ggsave(file.path(fig_dir, "12_all_components_heavy_rain_and_storage.png"), combined_plot, width = 9, height = 7, dpi = 300)
    }
    
    # Standalone annual precipitation share bar (Figure 13)
    p_only <- hr_long[component == "P"]
    p13 <- ggplot(p_only, aes(x = "Annual Precipitation (P)", y = pct, fill = part)) +
      geom_col(width = 0.45) +
      geom_text(
        aes(label = sprintf("%.1f%%", pct)),
        position = position_stack(vjust = 0.5),
        size = 4, color = "white", fontface = "bold"
      ) +
      coord_flip() +
      scale_fill_manual(values = c("Heavy-rain days (> Q90)" = "#1F78B4", "Other days" = "#B2DF8A")) +
      labs(
        title = "Annual Precipitation Contribution from Heavy-Rain Days",
        subtitle = sub_txt,
        x = NULL,
        y = "Share of Annual Precipitation (%)",
        fill = NULL
      ) +
      theme_thesis()
    
    ggsave(file.path(fig_dir, "13_annual_precipitation_contribution.png"), p13, width = 8, height = 3, dpi = 300)
    
    # ExEvE-day component contributions (Figure 14)
    ex_flux <- sh[
      tolower(event_definition) %in% c("extreme_aet", "extreme_evaporation") &
        component %in% c("P", "AET", "PET", "Q", "Q_surf", "TWS_movement"),
      .(extreme_pct = mean(event_percent_of_annual, na.rm = TRUE)),
      by = component
    ]
    if (nrow(ex_flux) > 0L) {
      ex_flux[, other_pct := 100 - extreme_pct]
      ex_long <- melt(ex_flux, id.vars = "component", variable.name = "part", value.name = "pct")
      ex_long[, part := fifelse(part == "extreme_pct", "ExEvE days", "Other days")]
      
      p14 <- ggplot(ex_long, aes(x = component, y = pct, fill = part)) +
        geom_col(width = 0.65) +
        geom_text(
          aes(label = sprintf("%.1f%%", pct)),
          position = position_stack(vjust = 0.5),
          size = 3.4, color = "white", fontface = "bold"
        ) +
        coord_flip() +
        scale_fill_manual(values = c("ExEvE days" = "#D95F02", "Other days" = "#CCCCCC")) +
        labs(
          title = "Mean Annual Water-Cycle Shares During Extreme AET Events (ExEvEs)",
          subtitle = sub_txt,
          x = NULL,
          y = "Share of Annual Total (%)",
          fill = NULL
        ) +
        theme_thesis()
      
      ggsave(file.path(fig_dir, "14_component_contributions_exeves.png"), p14, width = 8.5, height = 5, dpi = 300)
    }
  }
  

  # Figure 15: Multi-Panel Annual Water-Balance Time Series (1960–2019)

  wb_long <- melt(
    wb,
    id.vars = "year",
    measure.vars = intersect(c("P_mm", "AET_mm", "PET_mm", "Q_mm", "Q_surf_mm", "mean_TWS_mm"), names(wb)),
    variable.name = "metric",
    value.name = "val"
  )
  
  p15 <- ggplot(wb_long, aes(x = year, y = val)) +
    geom_line(color = "#2B5C8F", linewidth = 0.7) +
    geom_smooth(method = "lm", se = FALSE, color = "#D95F02", linetype = "dashed", linewidth = 0.8) +
    facet_wrap(~ metric, scales = "free_y", ncol = 2) +
    labs(
      title = "Annual Terrestrial Water-Cycle Time Series (1960–2019)",
      subtitle = sub_txt,
      x = "Year",
      y = "Annual Value (mm or mm/yr)"
    ) +
    theme_thesis()
  
  ggsave(file.path(fig_dir, "15_annual_water_balance_timeseries.png"), p15, width = 10, height = 7.5, dpi = 300)
  

  # Figure 16: Seasonal Trend Heatmap (DJF, MAM, JJA, SON)

  if (!is.null(seas_path)) {
    st <- fread(seas_path, colClasses = c(basin = "character"))
    st[, season := factor(season, levels = c("DJF", "MAM", "JJA", "SON"))]
    st[, sig_mark := fifelse(significant_at_0_05, "*", "")]
    
    p16 <- ggplot(st, aes(x = season, y = component, fill = sen_slope_per_decade)) +
      geom_tile(color = "white", linewidth = 0.6) +
      geom_text(aes(label = sprintf("%.1f%s", sen_slope_per_decade, sig_mark)), size = 3.6) +
      scale_fill_gradient2(low = "#B2182B", mid = "white", high = "#2166AC", midpoint = 0) +
      labs(
        title = "Seasonal Sen's Slopes (mm/decade; * denotes BH-adjusted p <= 0.05)",
        subtitle = sub_txt,
        x = "Meteorological Season",
        y = NULL,
        fill = "mm/decade"
      ) +
      theme_thesis()
    
    ggsave(file.path(fig_dir, "16_seasonal_trend_heatmap.png"), p16, width = 8, height = 5, dpi = 300)
  }
  

  # Figure 17: Partitioned Annual Trend Decomposition (Total vs. Extreme vs. Other)

  if (!is.null(tr_path)) {
    tr <- fread(tr_path, colClasses = c(basin = "character"))
    mm_tr <- tr[column %in% c("P_total_mm", "P_heavy_mm", "P_other_mm", "AET_total_mm", "AET_event_mm", "AET_other_mm")]
    mm_tr[, label := factor(column, levels = rev(c(
      "P_total_mm", "P_heavy_mm", "P_other_mm",
      "AET_total_mm", "AET_event_mm", "AET_other_mm"
    )))]
    mm_tr[, sig_flag := fifelse(significant_at_0_05, "Significant (p <= 0.05)", "Not significant")]
    
    p17 <- ggplot(mm_tr, aes(x = label, y = sen_slope_per_decade, fill = sig_flag)) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
      geom_col(width = 0.6) +
      coord_flip() +
      scale_fill_manual(values = c("Significant (p <= 0.05)" = "#E15759", "Not significant" = "#8C969E")) +
      labs(
        title = "Extreme vs. Non-Extreme Decomposition of Annual P and AET Trends",
        subtitle = sub_txt,
        x = NULL,
        y = "Sen's Slope (mm per decade)",
        fill = NULL
      ) +
      theme_thesis()
    
    ggsave(file.path(fig_dir, "17_extreme_vs_other_trend_decomposition.png"), p17, width = 8.5, height = 4.8, dpi = 300)
  }
  
  message("Generated single-basin figures for ", cname, " in ", fig_dir)
}


# PART 2: Comparative Three-Region Synthesis Figures (Objective 4)

comp_dir     <- file.path(base_table_dir, "comparative")
comp_fig_dir <- file.path(base_fig_dir, "comparative")
dir.create(comp_fig_dir, recursive = TRUE, showWarnings = FALSE)

comp_shares_file <- file.path(comp_dir, "comparative_mean_extreme_shares.csv")
comp_lags_file   <- file.path(comp_dir, "comparative_storage_lags.csv")

if (file.exists(comp_shares_file)) {
  csh <- fread(comp_shares_file)
  if (uniqueN(csh$country) >= 2L) {
    csh[, country := factor(country, levels = c("Ireland", "Czechia", "Spain"))]
    
    p_comp_sh <- ggplot(
      csh[component %in% c("P", "AET", "PET", "Q", "Q_surf", "TWS_movement")],
      aes(x = component, y = mean_share_pct, fill = country)
    ) +
      geom_col(position = position_dodge(width = 0.75), width = 0.65) +
      facet_wrap(~ event_definition, scales = "free_x") +
      scale_fill_manual(values = c("Ireland" = "#2B8CBE", "Czechia" = "#31A354", "Spain" = "#E6550D")) +
      labs(
        title = "Extreme-Day Shares Across the European Hydroclimate Gradient",
        subtitle = "Atlantic (Ireland) -> Continental (Czechia) -> Mediterranean (Spain)",
        x = NULL,
        y = "Mean Share of Annual Total (%)",
        fill = "Region"
      ) +
      theme_thesis()
    
    ggsave(file.path(comp_fig_dir, "18_comparative_extreme_shares.png"), p_comp_sh, width = 10, height = 5.5, dpi = 300)
  }
}

if (file.exists(comp_lags_file)) {
  clg <- fread(comp_lags_file)
  if (uniqueN(clg$country) >= 2L) {
    clg[, country := factor(country, levels = c("Ireland", "Czechia", "Spain"))]
    
    p_comp_lg <- ggplot(clg, aes(x = days_after_rain, y = mean_storage_change_mm, color = country, linetype = rain_group)) +
      geom_hline(yintercept = 0, linetype = "dotted", color = "grey50") +
      geom_line(linewidth = 1) +
      geom_point(size = 2) +
      scale_color_manual(values = c("Ireland" = "#2B8CBE", "Czechia" = "#31A354", "Spain" = "#E6550D")) +
      labs(
        title = "Post-Rainfall Storage Response Across Hydroclimatic Regimes",
        subtitle = "Mean ΔTWS (Days 0 to +7) after Normal vs. Extreme Wet Days",
        x = "Days After Rainfall Event",
        y = "Mean ΔTWS Relative to Day -1 (mm)",
        color = "Region",
        linetype = "Event Type"
      ) +
      theme_thesis()
    
    ggsave(file.path(comp_fig_dir, "19_comparative_storage_lags.png"), p_comp_lg, width = 9.5, height = 5.2, dpi = 300)
  }
}

message("Step 10 complete: Figures saved under ", base_fig_dir)