# Linking Daily Hydroclimatic Extremes to Long-Term Terrestrial Water-Cycle Trends Along a European Hydro-Climate Gradient

MSc thesis, Faculty of Environmental Sciences, Czech University of Life Sciences Prague. Supervisor: doc. Mgr. Ing. Ioannis Markonis, Ph.D.

## Research scope
Compare Ireland (Atlantic), Czech Republic (Continental), and Spain (Mediterranean), nominally over 1961–2020 subject to verified data availability. 
Analyze precipitation (P), actual evapotranspiration (ET), potential evapotranspiration (PET), runoff (Q), and total terrestrial water storage (S). 
Examine heavy precipitation and extreme evaporation events and their contributions to long-term trends.

## Repository Structure

```text
├── R/
│   ├── 00_install_packages.R          # Install and verify required R packages
│   ├── 00_config.R                    # Central paths, study settings, and shared trend helpers
│   ├── 01_download_zenodo.R           # Download and MD5-verify Zenodo datasets (v1 & v2)
│   ├── 02_inspect_raw_data.R          # Read-only audit of raw daily data, dates, units & duplicates
│   ├── 03_select_study_basins.R       # Select qualifying study basins (>=90% national overlap)
│   ├── 04_prepare_daily_and_wb.R      # Daily wide tables, delta_TWS, water-balance closure & seasons
│   ├── 05_detect_daily_extremes.R     # Wet-day P > Q90 and 5-day pentad Q80/Q95 ExEvE detection
│   ├── 06_partition_contributions.R   # Decompose annual/seasonal fluxes into extreme vs. other days
│   ├── 07_trend_and_variability.R     # Sen's slope, Mann–Kendall (+ BH), moving-window SD & quantiles
│   ├── 08_event_storage_lags.R        # Day 0 to +7 terrestrial water storage (TWS) & Q lag responses
│   ├── 09_cross_region_synthesis.R    # Multi-basin / cross-region comparative synthesis tables
│   ├── 10_generate_figures.R          # Single-basin diagnostic and trend figures (1960–2019)
│   ├── 11_spain_regional_synthesis.R  # 24-basin Spanish regional ensemble summary & Budyko/lag figures
│   └── 12_spain_basin_map.R           # Spatial distribution map of Spanish basins & ExEvE trends
├── docs/
│   ├── research-plan.md               # Living scientific plan, hypotheses & methodological decisions
│   └── literature.md                  # Verified bibliography with DOIs and thesis relevance
├── results/
│   ├── tables/                        # Audit logs, basin summaries, trend & lag tables
│   └── figures/                       # High-resolution publication-ready figures
├── AGENTS.md                          # Project-wide rules for AI-assisted research workflows
├── history.md                         # Chronological scientific, technical & AI-contribution log
└── README.md                          # Project overview and reproducibility guide
