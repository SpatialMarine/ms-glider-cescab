
# ============================================================
# Ocean gliders for PAM
# ============================================================
# Greta Jankauskaite | @gretajan97
# ============================================================
# FigS6_ERA5_wind_speed_timeseries.R
#
# Calculate 10 m wind speed from ERA5 u and v components and
# extract hourly values along the glider track using the nearest recorded position.
# Calculate and plot daily mean wind speeds.
# ============================================================

source("setup.R")

# ------------------------------------------------------------
# 1. Define paths
# ------------------------------------------------------------

nc_dir <- file.path(input_dir, "glider_data")
wind_dir <- file.path(input_dir, "wind-speed")

outdir <- file.path(output_dir, "noise", "fig")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

nc_file <- file.path(
  nc_dir,
  "dep0008_sl3u1064_scb-sl3u1064_L1_2024-08-01_data_dt.nc"
)

mpa_file <- file.path(
  carto_dir, "MPA", "Limite_Archipielago_Cabrera.shp"
)

wind_file_aug <- file.path(
  wind_dir, "ae443b3896c3b5f7977a9fac1bbe9fc5.grib"
)

wind_file_sep <- file.path(
  wind_dir, "cee3fe406ed2498efbdfaad22d6cea54.grib"
)

# ------------------------------------------------------------
# 2. Import glider track
# ------------------------------------------------------------

nc <- nc_open(nc_file)

track_df <- tibble(
  lon = as.numeric(ncvar_get(nc, "longitude")),
  lat = as.numeric(ncvar_get(nc, "latitude")),
  time = as.numeric(ncvar_get(nc, "time"))
)

nc_close(nc)

track_df <- track_df %>%
  filter(
    is.finite(lon),
    is.finite(lat),
    is.finite(time),
    time > 0
  ) %>%
  mutate(
    time = as.POSIXct(
      time,
      origin = "1970-01-01",
      tz = "UTC"
    )
  ) %>%
  arrange(time)


# ------------------------------------------------------------
# 3. Identify periods within Cabrera MPA
# ------------------------------------------------------------

cabrera_MPA <- sf::st_read(mpa_file, quiet = TRUE) %>%
  sf::st_transform(crs = 4326)

mpa_track <- track_df %>%
  distinct(time, .keep_all = TRUE)

track_sf <- sf::st_as_sf(
  mpa_track,
  coords = c("lon", "lat"),
  crs = 4326
)

mpa_track$inside_MPA <- lengths(
  sf::st_intersects(track_sf, cabrera_MPA)
) > 0

mpa_track$period_id <- data.table::rleid(mpa_track$inside_MPA)

mpa_periods <- mpa_track %>%
  group_by(period_id, inside_MPA) %>%
  summarise(
    start = min(time),
    end = max(time),
    .groups = "drop"
  ) %>%
  filter(inside_MPA)


# ------------------------------------------------------------
# 4. Import ERA5 wind data
# ------------------------------------------------------------

data_aug <- rast(wind_file_aug)
data_sep <- rast(wind_file_sep)


# ------------------------------------------------------------
# 5. Calculate 10 m wind speed from u and v components
# ------------------------------------------------------------

# August
nlay <- nlyr(data_aug)

# Odd layers = u; even layers = v.
u <- data_aug[[seq(1, nlay, by = 2)]]
v <- data_aug[[seq(2, nlay, by = 2)]]

# Check timestamp alignment.
stopifnot(all(time(u) == time(v)))

ws_aug <- sqrt(u^2 + v^2)

time(ws_aug) <- time(u)

names(ws_aug) <- paste0(
  "WS10_", format(time(ws_aug), "%Y%m%d_%H")
)


# September
nlay <- nlyr(data_sep)

u <- data_sep[[seq(1, nlay, by = 2)]]
v <- data_sep[[seq(2, nlay, by = 2)]]

stopifnot(all(time(u) == time(v)))

ws_sep <- sqrt(u^2 + v^2)

time(ws_sep) <- time(u)

names(ws_sep) <- paste0(
  "WS10_", format(time(ws_sep), "%Y%m%d_%H")
)

# Combine August and September.
ws_cescab <- c(ws_aug, ws_sep)


# ------------------------------------------------------------
# 6. Retain ERA5 hours within the mission
# ------------------------------------------------------------

t_ws <- time(ws_cescab)

mission_start <- as.POSIXct(
  "2024-08-01 14:00:00",
  tz = "UTC"
)

mission_end <- max(track_df$time)

keep <- t_ws >= mission_start & t_ws <= mission_end

ws_mission <- ws_cescab[[keep]]
t_mission <- t_ws[keep]


# ------------------------------------------------------------
# 7. Match hourly ERA5 timestamps to glider positions
# ------------------------------------------------------------

data.table::setDT(track_df)
data.table::setkey(track_df, time)

# Find the nearest glider position for each ERA5 timestamp.
track_hourly <- track_df[
  .(t_mission),
  roll = "nearest"
]

stopifnot(nrow(track_hourly) == nlyr(ws_mission))


# ------------------------------------------------------------
# 8. Extract wind speed along the glider track
# ------------------------------------------------------------

pts <- terra::vect(
  track_hourly[, .(lon, lat)],
  crs = "EPSG:4326"
)

pts <- terra::project(pts, terra::crs(ws_mission))

n <- nlyr(ws_mission)

ws_vals <- sapply(seq_len(n), function(i) {
  terra::extract(
    ws_mission[[i]],
    pts[i, ],
    method = "bilinear"
  )[1, 2]
})

ws_ts <- data.frame(
  time = t_mission,
  lon = track_hourly$lon,
  lat = track_hourly$lat,
  ws = ws_vals
)

head(ws_ts)


# ------------------------------------------------------------
# 9. Define common plot theme
# ------------------------------------------------------------

wind_theme <- theme_article() +
  theme(
    plot.title = element_blank(),
    plot.subtitle = element_blank(),
    axis.text = element_text(size = 14),
    axis.title.x = element_text(
      size = 15,
      margin = margin(t = 12)
    ),
    axis.title.y = element_text(
      size = 15,
      margin = margin(r = 12)
    )
  )


# ------------------------------------------------------------
# 10. Calculate daily mean wind speed
# ------------------------------------------------------------

# Average hourly ERA5 wind speeds along the track within each UTC day.
wind_daily <- ws_ts %>%
  filter(is.finite(ws)) %>%
  group_by(date = as.Date(time, tz = "UTC")) %>%
  summarise(
    mean_ws = mean(ws),
    n_hours = n(),
    .groups = "drop"
  ) %>%
  mutate(
    time = as.POSIXct(date, tz = "UTC")
  )


# ------------------------------------------------------------
# 11. Plot daily mean wind speed
# ------------------------------------------------------------

wind_daily_plot <- ggplot(
  wind_daily,
  aes(x = time, y = mean_ws)
) +
  
  # Blue shading: periods within Cabrera MPA.
  geom_rect(
    data = mpa_periods,
    aes(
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
  
  geom_line(
    colour = "darkblue",
    linewidth = 0.8
  ) +
  
  scale_x_datetime(
    date_breaks = "3 days",
    date_labels = "%m/%d",
    timezone = "UTC"
  ) +
  
  labs(
    x = "Date (UTC)",
    y = "Mean 10 m wind speed (m/s)"
  ) +
  
  wind_theme

ggsave(
  filename = file.path(outdir, "wind-speed-timeseries.png"),
  plot = wind_daily_plot,
  width = 8,
  height = 3,
  dpi = 300,
  bg = "white"
)