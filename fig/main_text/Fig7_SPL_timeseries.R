
# ============================================================
# Ocean gliders for PAM
# ============================================================
# Greta Jankauskaite | @gretajan97
# ============================================================
# Fig7_SPL_timeseries.R
# ============================================================

# Calculate daily SPL exceedance levels for the cleaned 63 Hz, 125 Hz, and 8 kHz data.
# Generate time-series plots showing daily SPL exceedance levels during the mission.

source("setup.R")

# ------------------------------------------------------------
# 1. Load cleaned data and define paths
# ------------------------------------------------------------

noise_file <- file.path(
  output_dir, "noise", "timeseries",
  "CESCAB_SPL_63Hz_125Hz_8kHz.rds"
)
data <- readRDS(noise_file)

nc_file <- file.path(
  input_dir, "glider_data",
  "dep0008_sl3u1064_scb-sl3u1064_L1_2024-08-01_data_dt.nc"
)

mpa_file <- file.path(
  carto_dir, "MPA", "Limite_Archipielago_Cabrera.shp"
)

outdir <- file.path(output_dir, "noise", "fig")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# 2. Identify periods within Cabrera MPA
# ------------------------------------------------------------

nc <- ncdf4::nc_open(nc_file)

track <- tibble::tibble(
  lon = as.numeric(ncdf4::ncvar_get(nc, "longitude")),
  lat = as.numeric(ncdf4::ncvar_get(nc, "latitude")),
  time = as.numeric(ncdf4::ncvar_get(nc, "time"))
)

ncdf4::nc_close(nc)

track <- track |>
  dplyr::filter(
    is.finite(lon),
    is.finite(lat),
    is.finite(time),
    time > 0
  ) |>
  dplyr::mutate(
    time = as.POSIXct(
      time,
      origin = "1970-01-01",
      tz = "UTC"
    )
  ) |>
  dplyr::arrange(time) |>
  dplyr::distinct(time, .keep_all = TRUE)

cabrera_MPA <- sf::st_read(mpa_file, quiet = TRUE) |>
  sf::st_transform(crs = 4326)

track_sf <- sf::st_as_sf(
  track,
  coords = c("lon", "lat"),
  crs = 4326
)

track$inside_MPA <- lengths(
  sf::st_intersects(track_sf, cabrera_MPA)
) > 0

# Identify consecutive periods inside and outside the MPA.

track$period_id <- data.table::rleid(track$inside_MPA)

mpa_periods <- track |>
  dplyr::group_by(period_id, inside_MPA) |>
  dplyr::summarise(
    start = min(time),
    end = max(time),
    .groups = "drop"
  ) |>
  dplyr::filter(inside_MPA)


# ------------------------------------------------------------
# 3. Calculate SPL exceedance levels
# ------------------------------------------------------------

# Ln is the SPL exceeded by n% of estimates within each time bin.

calculate_el <- function(data, band, period, min_samples) {
  
  if (!band %in% c("Hz63", "Hz125", "kHz8")) {
    stop("Unknown band: ", band)
  }
  
  if (!period %in% c("hour", "day")) {
    stop("Unknown period: ", period)
  }
  
  group_time <- lubridate::floor_date(data$Time, unit = period)
  
  band_data <- data.frame(
    Time = group_time,
    SPL = data[[band]]
  )
  
  band_data |>
    dplyr::filter(
      !is.na(Time),
      is.finite(SPL)
    ) |>
    dplyr::group_by(Time) |>
    dplyr::filter(dplyr::n() >= min_samples) |>
    dplyr::summarise(
      n = dplyr::n(),
      L99 = as.numeric(stats::quantile(SPL, 0.01, type = 5)),
      L90 = as.numeric(stats::quantile(SPL, 0.10, type = 5)),
      L75 = as.numeric(stats::quantile(SPL, 0.25, type = 5)),
      L50 = as.numeric(stats::quantile(SPL, 0.50, type = 5)),
      L25 = as.numeric(stats::quantile(SPL, 0.75, type = 5)),
      L10 = as.numeric(stats::quantile(SPL, 0.90, type = 5)),
      L1 = as.numeric(stats::quantile(SPL, 0.99, type = 5)),
      .groups = "drop"
    )
}


# ------------------------------------------------------------
# 4. Define time-series plot
# ------------------------------------------------------------

plot_el <- function(stats_data) {
  
  plot_theme <- if (exists("theme_article", mode = "function")) {
    theme_article()
  } else {
    ggplot2::theme_bw()
  }
  
  ggplot2::ggplot(stats_data, ggplot2::aes(x = Time)) +
    
    # Light blue shading: periods within Cabrera MPA.
    ggplot2::geom_rect(
      data = mpa_periods,
      ggplot2::aes(
        xmin = start,
        xmax = end,
        ymin = -Inf,
        ymax = Inf
      ),
      inherit.aes = FALSE,
      fill = "darkblue",
      colour = NA,
      alpha = 0.1
    ) +
    
    # Pink shading: middle 80% of SPL estimates.
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = L90, ymax = L10),
      fill = "#E8B2A3",
      alpha = 0.9
    ) +
    
    # Blue shading: interquartile range.
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = L75, ymax = L25),
      fill = "lightskyblue1",
      alpha = 0.9
    ) +
    
    # Dashed lines: upper and lower exceedance levels.
    ggplot2::geom_line(
      ggplot2::aes(y = L1),
      linetype = "dashed",
      linewidth = 0.6
    ) +
    
    ggplot2::geom_line(
      ggplot2::aes(y = L99),
      linetype = "dashed",
      linewidth = 0.6
    ) +
    
    # Dark blue line: median.
    ggplot2::geom_line(
      ggplot2::aes(y = L50),
      colour = "darkblue",
      linewidth = 0.8
    ) +
    
    ggplot2::scale_x_datetime(
      date_breaks = "3 days",
      date_labels = "%m/%d",
      timezone = "UTC"
    ) +
    
    ggplot2::labs(
      x = "Date (UTC)",
      y = "SPL (dB re 1 µPa)"
    ) +
    
    plot_theme +
    
    ggplot2::theme(
      plot.title = ggplot2::element_blank(),
      plot.subtitle = ggplot2::element_blank(),
      axis.text = ggplot2::element_text(size = 14),
      axis.title.x = ggplot2::element_text(
        size = 15,
        margin = ggplot2::margin(t = 12)
      ),
      axis.title.y = ggplot2::element_text(
        size = 15,
        margin = ggplot2::margin(r = 12)
      )
    )
}


# ------------------------------------------------------------
# 5. Define manuscript panels
# ------------------------------------------------------------

panels <- list(
  Fig7a_daily_63Hz = list(
    band = "Hz63",
    period = "day",
    min_samples = 800L
  ),
  Fig7b_daily_125Hz = list(
    band = "Hz125",
    period = "day",
    min_samples = 800L
  ),
  FigS_daily_8kHz = list(
    band = "kHz8",
    period = "day",
    min_samples = 800L
  )
)


# ------------------------------------------------------------
# 6. Save panels
# ------------------------------------------------------------

for (panel_name in names(panels)) {
  
  config <- panels[[panel_name]]
  
  values <- calculate_el(
    data,
    config$band,
    config$period,
    config$min_samples
  )
  
  if (!nrow(values)) stop("No valid time bins for: ", panel_name)
  
  plot <- plot_el(values)
  
  ggplot2::ggsave(
    filename = file.path(outdir, paste0(panel_name, ".png")),
    plot = plot,
    width = 8,
    height = 3,
    dpi = 300
  )
  
  message("Saved ", panel_name, " (", nrow(values), " time bins)")
}


# ------------------------------------------------------------
# 7. Save common legend
# ------------------------------------------------------------

grDevices::png(
  file.path(outdir, "SPL_legend.png"),
  width = 2,
  height = 1.5,
  units = "in",
  res = 300
)

grid::grid.newpage()

grid::grid.rect(
  gp = grid::gpar(fill = "white", col = "grey65")
)

# Median and dashed exceedance-level lines.

grid::grid.segments(
  x0 = 0.10,
  y0 = c(0.82, 0.65, 0.52),
  x1 = 0.32,
  y1 = c(0.82, 0.65, 0.52),
  gp = grid::gpar(
    col = c("darkblue", "black", "black"),
    lty = c(1, 2, 2),
    lwd = c(1.8, 1.5, 1.5)
  )
)

# Pink shading.

grid::grid.rect(
  x = 0.21,
  y = 0.35,
  width = 0.22,
  height = 0.08,
  gp = grid::gpar(
    fill = grDevices::adjustcolor("#E8B2A3", alpha.f = 0.9),
    col = NA
  )
)

# Pink background beneath the blue interquartile ribbon.

grid::grid.rect(
  x = 0.21,
  y = 0.21,
  width = 0.22,
  height = 0.08,
  gp = grid::gpar(
    fill = grDevices::adjustcolor("#E8B2A3", alpha.f = 0.9),
    col = NA
  )
)

grid::grid.rect(
  x = 0.21,
  y = 0.21,
  width = 0.22,
  height = 0.08,
  gp = grid::gpar(
    fill = grDevices::adjustcolor("lightskyblue1", alpha.f = 0.9),
    col = NA
  )
)

grid::grid.text(
  label = c(
    "L50 (median)",
    "L1",
    "L99",
    "L90–L10",
    "L75–L25"
  ),
  x = 0.40,
  y = c(0.82, 0.65, 0.52, 0.35, 0.21),
  just = "left",
  gp = grid::gpar(cex = 0.9)
)

grDevices::dev.off()


# ------------------------------------------------------------
# 8. Calculate daily L50 ranges for Results
# ------------------------------------------------------------

daily_63 <- calculate_el(
  data, "Hz63", "day", min_samples = 800L
)

daily_125 <- calculate_el(
  data, "Hz125", "day", min_samples = 800L
)

daily_L50_ranges <- data.frame(
  Band = c("63 Hz", "125 Hz"),
  Minimum_L50 = c(
    min(daily_63$L50),
    min(daily_125$L50)
  ),
  Maximum_L50 = c(
    max(daily_63$L50),
    max(daily_125$L50)
  )
)

print(daily_L50_ranges, digits = 6)

# Daily L50 ranges (dB re 1 µPa):
# 63 Hz: 77.0–82.8
# 125 Hz: 79.1–82.9

