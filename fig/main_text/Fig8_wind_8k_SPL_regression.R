
# ============================================================
# Ocean gliders for PAM
# ============================================================

# Greta Jankauskaite | @gretajan97

# ============================================================
# Fig8_wind_8kHz_SPL_regression.R
#
# Calculate median 8-kHz third-octave SPLs per recording and match
# them to the nearest hourly ERA5 wind observations along the
# glider track.
# Fit a linear regression between median SPL and log10-transformed
# wind speed for recordings matched to wind speeds ≥3 m/s.
# ============================================================

source("setup.R")

# ------------------------------------------------------------
# 1. Define paths
# ------------------------------------------------------------

noise_file <- file.path(
  output_dir, "noise", "timeseries",
  "CESCAB_SPL_63Hz_125Hz_8kHz.rds"
)

nc_file <- file.path(
  input_dir, "glider_data",
  "dep0008_sl3u1064_scb-sl3u1064_L1_2024-08-01_data_dt.nc"
)

wind_dir <- file.path(input_dir, "wind-speed")

wind_file_aug <- file.path(
  wind_dir, "ae443b3896c3b5f7977a9fac1bbe9fc5.grib"
)

wind_file_sep <- file.path(
  wind_dir, "cee3fe406ed2498efbdfaad22d6cea54.grib"
)

outdir <- file.path(output_dir, "noise", "fig-nnn")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)


# ------------------------------------------------------------
# 2. Import and prepare SPL data
# ------------------------------------------------------------

noise <- readRDS(noise_file)

# Calculate one median 8-kHz SPL per 30-second recording.
noise8kHz <- noise %>%
  filter(is.finite(kHz8)) %>%
  group_by(FileStart) %>%
  summarise(
    median_8kHz = median(kHz8),
    .groups = "drop"
  ) %>%
  rename(ValueTime = FileStart)


# ------------------------------------------------------------
# 3. Import glider track
# ------------------------------------------------------------

nc <- nc_open(nc_file)

track_df <- data.frame(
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
    time = as.POSIXct(time, origin = "1970-01-01", tz = "UTC")
  ) %>%
  arrange(time)


# ------------------------------------------------------------
# 4. Import ERA5 wind data
# ------------------------------------------------------------

data_aug <- rast(wind_file_aug)
data_sep <- rast(wind_file_sep)

# Separate the u and v wind components.
u_aug <- data_aug[[seq(1, nlyr(data_aug), by = 2)]]
v_aug <- data_aug[[seq(2, nlyr(data_aug), by = 2)]]

u_sep <- data_sep[[seq(1, nlyr(data_sep), by = 2)]]
v_sep <- data_sep[[seq(2, nlyr(data_sep), by = 2)]]


# ------------------------------------------------------------
# 5. Calculate 10 m wind speed
# ------------------------------------------------------------

ws_aug <- sqrt(u_aug^2 + v_aug^2)
ws_sep <- sqrt(u_sep^2 + v_sep^2)

time(ws_aug) <- time(u_aug)
time(ws_sep) <- time(u_sep)

# Combine August and September wind-speed rasters.
ws_all <- c(ws_aug, ws_sep)


# ------------------------------------------------------------
# 6. Subset wind data to the mission period
# ------------------------------------------------------------

mission_start <- as.POSIXct(
  "2024-08-01 14:00:00", tz = "UTC"
)

mission_end <- max(track_df$time)

keep <- time(ws_all) >= mission_start &
  time(ws_all) <= mission_end

ws_mission <- ws_all[[which(keep)]]

t_mission <- time(ws_mission)


# ------------------------------------------------------------
# 7. Match hourly wind observations to glider positions
# ------------------------------------------------------------

setDT(track_df)
setkey(track_df, time)

# Find the nearest glider position for each ERA5 timestamp.
track_hourly <- track_df[.(t_mission), roll = "nearest"]


# ------------------------------------------------------------
# 8. Extract wind speeds along the glider track
# ------------------------------------------------------------

pts <- terra::vect(
  track_hourly[, .(lon, lat)],
  crs = "EPSG:4326"
)

pts <- terra::project(pts, terra::crs(ws_mission))

# Extract wind speed using bilinear spatial interpolation.
ws_values <- sapply(
  seq_len(nlyr(ws_mission)),
  function(i) {
    terra::extract(
      ws_mission[[i]],
      pts[i, ],
      method = "bilinear",
      ID = FALSE
    )[[1]]
  }
)

wind <- data.frame(
  time = t_mission,
  lon = track_hourly$lon,
  lat = track_hourly$lat,
  ws = ws_values
)


# ------------------------------------------------------------
# 9. Match SPLs to wind speed
# ------------------------------------------------------------

# Match each recording to the nearest wind observation within one hour.
# If two observations are equally close, retain the earlier one.
data <- noise8kHz %>%
  fuzzyjoin::difference_inner_join(
    wind,
    by = c("ValueTime" = "time"),
    max_dist = as.difftime(1, units = "hours")
  ) %>%
  arrange(ValueTime, time) %>%
  group_by(ValueTime) %>%
  slice_min(
    abs(as.numeric(difftime(ValueTime, time, units = "secs"))),
    n = 1,
    with_ties = FALSE
  ) %>%
  ungroup()


# ------------------------------------------------------------
# 10. Fit linear regression
# ------------------------------------------------------------

reg_data <- data %>%
  filter(
    is.finite(ws),
    ws >= 3,
    is.finite(median_8kHz)
  )

model <- lm(
  median_8kHz ~ log10(ws),
  data = reg_data
)

summary(model)


# ------------------------------------------------------------
# 11. Generate model predictions and equation
# ------------------------------------------------------------

prediction <- data.frame(
  ws = 10^seq(
    log10(min(reg_data$ws)),
    log10(max(reg_data$ws)),
    length.out = 200
  )
)

prediction$SPL <- predict(model, newdata = prediction)

# Format the regression equation using mathematical notation.
equation <- sprintf(
  "atop(plain(SPL) == %.2f + %.2f * log[10](italic(U)), italic(R)^2 == %.3f)",
  coef(model)[1],
  coef(model)[2],
  summary(model)$r.squared
)


# ------------------------------------------------------------
# 12. Plot SPL against wind speed
# ------------------------------------------------------------

p <- ggplot(reg_data, aes(x = ws, y = median_8kHz)) +
  
  geom_point(
    shape = 16,
    size = 2,
    colour = "lightskyblue1",
    alpha = 0.9
  ) +
  
  geom_line(
    data = prediction,
    aes(x = ws, y = SPL),
    colour = "royalblue4",
    linewidth = 1.2
  ) +
  
  annotate(
    "text",
    x = min(reg_data$ws),
    y = Inf,
    label = equation,
    parse = TRUE,
    hjust = 0,
    vjust = 1.3,
    size = 4.5
  ) +
  
  scale_x_log10() +
  
  scale_y_continuous(
    breaks = seq(70, 110, 5),
    minor_breaks = seq(70, 110, 1)
  ) +
  
  labs(
    x = expression("Wind speed [" * m~s^{-1} * "]"),
    y = "8 kHz 1/3-octave band SPL (dB re 1 µPa)"
  ) +
  
  theme_article() +
  
  theme(
    panel.grid.major = element_line(
      linewidth = 0.3,
      colour = "grey70",
      linetype = "dotted"
    ),
    panel.grid.minor = element_line(
      linewidth = 0.4,
      colour = "grey65",
      linetype = "dotted"
    ),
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

print(p)


# ------------------------------------------------------------
# 13. Save figure
# ------------------------------------------------------------

ggsave(
  filename = file.path(outdir, "8kHz-wind-regression.png"),
  plot = p,
  width = 6,
  height = 6,
  dpi = 300,
  bg = "white"
)


# Main regression results (wind speeds >= 3 m/s):
# n = 4621 recordings
# SPL = 72.09 + 16.05 * log10(ws)
# R² = 0.478
# F(1, 4619) = 4233, p < 0.001
