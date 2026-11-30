
# ============================================================
# Ocean gliders for PAM
# ============================================================

# Greta Jankauskaite | @gretajan97

# ============================================================
# Fig4_diel_patterns_plots.R
# ============================================================

source("setup.R")

# ------------------------------------------------------------
# 1. Define paths
# ------------------------------------------------------------
indir <- file.path(output_dir, "cetaceans", "detection-stats")
nc_dir <- file.path(input_dir, "glider_data")

nc_file <- file.path(
  nc_dir,
  "dep0008_sl3u1064_scb-sl3u1064_L1_2024-08-01_data_dt.nc"
)

outdir <- file.path(output_dir, "cetaceans", "fig")
if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)

# ------------------------------------------------------------
# 2. Import file-level presence/absence table
# ------------------------------------------------------------
files_presAbs <- read.csv(
  file.path(indir, "file_presence_absence.csv"),
  stringsAsFactors = FALSE
) %>%
  mutate(
    # The timestamps stored in the CSV represent UTC
    fileStartUTC = lubridate::ymd_hms(fileStartUTC, tz = "UTC"),
    fileEndUTC   = lubridate::ymd_hms(fileEndUTC,   tz = "UTC")
  )

# ------------------------------------------------------------
# 3. Convert recording midpoints from UTC to local time
# ------------------------------------------------------------
files_presAbs <- files_presAbs %>%
  mutate(
    fileMidUTC = fileStartUTC + (fileEndUTC - fileStartUTC) / 2,
    fileMidLocal = lubridate::with_tz(
      fileMidUTC,
      tzone = "Europe/Madrid"
    ),
    hourLocal = lubridate::hour(fileMidLocal)
  )

# ------------------------------------------------------------
# 4. Calculate day/night boundaries
# ------------------------------------------------------------

# Read the glider track.
track_nc <- ncdf4::nc_open(nc_file)

track_data <- tibble(
  longitude = as.numeric(ncdf4::ncvar_get(track_nc, "longitude")),
  latitude = as.numeric(ncdf4::ncvar_get(track_nc, "latitude")),
  time = as.numeric(ncdf4::ncvar_get(track_nc, "time"))
)

ncdf4::nc_close(track_nc)

track_data <- track_data %>%
  mutate(
    time = as.POSIXct(time, origin = "1970-01-01", tz = "UTC"),
    longitude = if_else(
      is.finite(longitude) & abs(longitude) <= 180,
      longitude, NA_real_
    ),
    latitude = if_else(
      is.finite(latitude) & abs(latitude) <= 90,
      latitude, NA_real_
    )
  ) %>%
  filter(!is.na(time)) %>%
  distinct(time, .keep_all = TRUE) %>%
  arrange(time)

# Calculate sunrise and sunset at the glider track centroid.
# Follow the same procedure as in glmm.R.
positions <- track_data %>%
  filter(is.finite(longitude), is.finite(latitude)) %>%
  sf::st_as_sf(coords = c("longitude", "latitude"), crs = 4326)

centroid <- positions %>%
  sf::st_transform(32631) %>%
  sf::st_union() %>%
  sf::st_centroid() %>%
  sf::st_transform(4326) %>%
  sf::st_coordinates()

sun_times <- suncalc::getSunlightTimes(
  date = sort(unique(
    as.Date(files_presAbs$fileMidLocal, tz = "Europe/Madrid")
  )),
  lat = centroid[1, "Y"],
  lon = centroid[1, "X"],
  keep = c("sunrise", "sunset"),
  tz = "Europe/Madrid"
)

# Round deployment-median sunrise and sunset to the nearest hour.
local_hour <- function(x) {
  lubridate::hour(x) +
    lubridate::minute(x) / 60 +
    lubridate::second(x) / 3600
}

day_start <- round(median(local_hour(sun_times$sunrise)))
night_start <- round(median(local_hour(sun_times$sunset)))

day_start
night_start

# ------------------------------------------------------------
# 5. Calculate hourly recording effort
# ------------------------------------------------------------
effort_hour <- files_presAbs %>%
  count(hourLocal, name = "total_files") %>%
  complete(hourLocal = 0:23, fill = list(total_files = 0)) %>%
  mutate(
    observation_minutes = total_files * 30 / 60
  )

effort_summary <- effort_hour %>%
  summarise(
    mean_obs = mean(observation_minutes),
    sd_obs   = sd(observation_minutes),
    min_obs  = min(observation_minutes),
    max_obs  = max(observation_minutes)
  )

effort_summary

# ------------------------------------------------------------
# 6. Prepare hourly detection percentages by species group
# ------------------------------------------------------------
detected_hour <- bind_rows(
  files_presAbs %>%
    group_by(hourLocal) %>%
    summarise(
      detected_files = sum(pres_Del | pres_Gg),
      .groups = "drop"
    ) %>%
    mutate(group = "Delphinidae"),
  
  files_presAbs %>%
    group_by(hourLocal) %>%
    summarise(
      detected_files = sum(pres_Pm),
      .groups = "drop"
    ) %>%
    mutate(group = "Physeter macrocephalus")
) %>%
  complete(
    group = c("Delphinidae", "Physeter macrocephalus"),
    hourLocal = 0:23,
    fill = list(detected_files = 0)
  )

plot_data <- detected_hour %>%
  left_join(effort_hour, by = "hourLocal") %>%
  mutate(
    percentage = ifelse(
      total_files > 0,
      100 * detected_files / total_files,
      NA_real_
    ),
    hour = factor(sprintf("%02d", hourLocal),
                  levels = sprintf("%02d", 0:23))
  )

# ------------------------------------------------------------
# 7. Plot sperm whale diel detections
# ------------------------------------------------------------
sperm_wh_p <- ggplot(
  filter(plot_data, group == "Physeter macrocephalus"),
  aes(x = hour, y = percentage)
) +
  annotate(
    "rect",
    xmin = 0, xmax = day_start + 1,
    ymin = -Inf, ymax = Inf,
    fill = "grey90", alpha = 0.7
  ) +
  annotate(
    "rect",
    xmin = night_start + 1, xmax = 25,
    ymin = -Inf, ymax = Inf,
    fill = "grey90", alpha = 0.7
  ) +
  geom_bar(stat = "identity", fill = "#FCA636FF", alpha = 0.9) +
  labs(
    x = "Hour of day",
    y = "Percentage of data with target signals"
  ) +
  scale_x_discrete(
    drop = FALSE,
    expand = c(0, 0),
    breaks = sprintf("%02d", seq(0, 23, by = 2))
  ) +
  scale_y_continuous(
    limits = c(0, 35),
    breaks = seq(0, 35, by = 5)
  ) +
  theme_bw(base_size = 14) +
  theme(
    axis.title = element_text(size = 15),
    axis.text = element_text(size = 14, color = "gray20"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_blank(),
    axis.line = element_line(color = "gray40"),
    legend.position = "none"
  )

ggsave(
  file.path(outdir, "sp_wh_diel.png"),
  sperm_wh_p,
  width = 7,
  height = 6,
  dpi = 300
)

# ------------------------------------------------------------
# 8. Prepare hourly detection percentages by signal type
# ------------------------------------------------------------
detected_hour_signalType <- bind_rows(
  files_presAbs %>%
    group_by(hourLocal) %>%
    summarise(
      detected_files = sum(del_clicks | Gg_clicks),
      .groups = "drop"
    ) %>%
    mutate(signalType = "clicks"),
  
  files_presAbs %>%
    group_by(hourLocal) %>%
    summarise(
      detected_files = sum(del_whistles | Gg_whistles),
      .groups = "drop"
    ) %>%
    mutate(signalType = "whistles")
) %>%
  complete(
    hourLocal = 0:23,
    signalType = c("clicks", "whistles"),
    fill = list(detected_files = 0)
  )

plot_data_signalType <- detected_hour_signalType %>%
  left_join(effort_hour, by = "hourLocal") %>%
  mutate(
    percentage = ifelse(
      total_files > 0,
      100 * detected_files / total_files,
      NA_real_
    ),
    hour = factor(sprintf("%02d", hourLocal),
                  levels = sprintf("%02d", 0:23))
  )

# ------------------------------------------------------------
# 9. Plot clicks separately
# ------------------------------------------------------------
click_p <- ggplot(
  filter(plot_data_signalType, signalType == "clicks"),
  aes(x = hour, y = percentage)
) +
  annotate(
    "rect",
    xmin = 0, xmax = day_start + 1,
    ymin = -Inf, ymax = Inf,
    fill = "grey90", alpha = 0.7
  ) +
  annotate(
    "rect",
    xmin = night_start + 1, xmax = 25,
    ymin = -Inf, ymax = Inf,
    fill = "grey90", alpha = 0.7
  ) +
  geom_bar(stat = "identity", fill = "#7D2D3F", alpha = 0.9) +
  labs(
    x = "Hour of day",
    y = "Percentage of data with target signals"
  ) +
  scale_x_discrete(
    drop = FALSE,
    expand = c(0, 0),
    breaks = sprintf("%02d", seq(0, 23, by = 2))
  ) +
  scale_y_continuous(
    limits = c(0, 35),
    breaks = seq(0, 35, by = 5) # standardise for figure
  ) +
  theme_bw(base_size = 14) +
  theme(
    axis.title = element_text(size = 15),
    axis.text = element_text(size = 14, color = "gray20"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_blank(),
    axis.line = element_line(color = "gray40"),
    legend.position = "none"
  )

ggsave(
  file.path(outdir, "click_diel.png"),
  click_p,
  width = 7,
  height = 6,
  dpi = 300
)

# ------------------------------------------------------------
# 10. Plot whistles separately
# ------------------------------------------------------------
whistle_p <- ggplot(
  filter(plot_data_signalType, signalType == "whistles"),
  aes(x = hour, y = percentage)
) +
  annotate(
    "rect",
    xmin = 0, xmax = day_start + 1,
    ymin = -Inf, ymax = Inf,
    fill = "grey90", alpha = 0.7
  ) +
  annotate(
    "rect",
    xmin = night_start + 1, xmax = 25,
    ymin = -Inf, ymax = Inf,
    fill = "grey90", alpha = 0.7
  ) +
  geom_bar(stat = "identity", fill = "#E8B2A3", alpha = 0.9) +
  labs(
    x = "Hour of day",
    y = "Percentage of data with target signals"
  ) +
  scale_x_discrete(
    drop = FALSE,
    expand = c(0, 0),
    breaks = sprintf("%02d", seq(0, 23, by = 2))
  ) +
  scale_y_continuous(
    limits = c(0, 35),
    breaks = seq(0, 35, by = 5)
  ) +
  theme_bw(base_size = 14) +
  theme(
    axis.title = element_text(size = 15),
    axis.text = element_text(size = 14, color = "gray20"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_blank(),
    axis.line = element_line(color = "gray40"),
    legend.position = "none"
  )

ggsave(
  file.path(outdir, "whistles_diel.png"),
  whistle_p,
  width = 7,
  height = 6,
  dpi = 300
)

