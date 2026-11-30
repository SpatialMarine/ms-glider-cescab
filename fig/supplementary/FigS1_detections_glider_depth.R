
# ============================================================
# Ocean gliders for PAM
# ============================================================
# Greta Jankauskaite | @gretajan97
# ============================================================
# FigS1_detections_glider_depth.R
#
# Plot the glider dive profile with file-level acoustic detections
# and vertical density distributions of detections across depths 
# for the three cetacean signal types.
# ============================================================

source("setup.R")

# ------------------------------------------------------------
# 1. Define paths
# ------------------------------------------------------------

indir <- file.path(output_dir, "cetaceans", "detection-stats")
nc_dir <- file.path(input_dir, "glider_data")

outdir <- file.path(output_dir, "cetaceans", "fig")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)


# ------------------------------------------------------------
# 2. Import file-level presence/absence table
# ------------------------------------------------------------

files_presAbs <- read.csv(
  file.path(indir, "file_presence_absence.csv"),
  stringsAsFactors = FALSE
) %>%
  select(-any_of("X")) %>%
  mutate(
    fileStartUTC = ymd_hms(fileStartUTC, tz = "UTC"),
    fileEndUTC = ymd_hms(fileEndUTC, tz = "UTC"),
    fileMidUTC = fileStartUTC +
      (fileEndUTC - fileStartUTC) / 2
  ) %>%
  arrange(fileStartUTC)


# ------------------------------------------------------------
# 3. Import glider depth profile
# ------------------------------------------------------------

nc_file <- file.path(
  nc_dir,
  "dep0008_sl3u1064_scb-sl3u1064_L1_2024-08-01_data_dt.nc"
)

nc <- nc_open(nc_file)

track <- tibble(
  time = as.numeric(ncvar_get(nc, "time_ctd")),
  depth_ctd = as.numeric(ncvar_get(nc, "depth_ctd"))
)

nc_close(nc)

track <- track %>%
  filter(
    is.finite(time),
    time > 0,
    is.finite(depth_ctd)
  ) %>%
  mutate(
    time = as.POSIXct(
      time,
      origin = "1970-01-01",
      tz = "UTC"
    ),
    depth = abs(depth_ctd)
  ) %>%
  arrange(time) %>%
  distinct(time, .keep_all = TRUE)


# ------------------------------------------------------------
# 4. Match depth to each recording midpoint
# ------------------------------------------------------------

nearest_value <- function(time, value, target) {
  
  x <- as.numeric(time)
  y <- value
  q <- as.numeric(target)
  
  ans <- rep(NA_real_, length(q))
  
  valid <- which(
    is.finite(q) &
      q >= min(x) &
      q <= max(x)
  )
  
  i <- findInterval(q[valid], x)
  
  before <- pmax(i, 1L)
  after <- pmin(i + 1L, length(x))
  
  nearest <- ifelse(
    abs(q[valid] - x[before]) <=
      abs(q[valid] - x[after]),
    before,
    after
  )
  
  ans[valid] <- y[nearest]
  
  ans
}

files_presAbs$depth <- nearest_value(
  track$time,
  track$depth,
  files_presAbs$fileMidUTC
)


# ------------------------------------------------------------
# 5. Prepare file-level detections by signal type
# ------------------------------------------------------------

# Combine unidentified delphinid and Risso's dolphin clicks.
# Each recording contributes once per detected signal type.

detection_points <- files_presAbs %>%
  transmute(
    file,
    fileMidUTC,
    depth,
    delphinid_clicks = as.logical(del_clicks) |
      as.logical(Gg_clicks),
    delphinid_whistles = as.logical(del_whistles),
    sperm_clicks = as.logical(pres_Pm)
  ) %>%
  pivot_longer(
    cols = c(
      delphinid_clicks,
      delphinid_whistles,
      sperm_clicks
    ),
    names_to = "group",
    values_to = "presence"
  ) %>%
  filter(
    presence == TRUE,
    !is.na(fileMidUTC),
    is.finite(depth),
    between(depth, 0, 1000)
  ) %>%
  mutate(
    group = factor(
      group,
      levels = c(
        "delphinid_clicks",
        "delphinid_whistles",
        "sperm_clicks"
      ),
      labels = c(
        "Delphinid echolocation clicks",
        "Delphinid whistles",
        "Sperm whale echolocation clicks"
      )
    )
  ) %>%
  distinct(file, group, .keep_all = TRUE)


# ------------------------------------------------------------
# 6. Define colours and common theme
# ------------------------------------------------------------

signal_colours <- c(
  "Delphinid echolocation clicks" = "#7D2D3F",
  "Delphinid whistles" = "#E8B2A3",
  "Sperm whale echolocation clicks" = "#FCA636FF"
)

depth_theme <- theme_bw(base_size = 14) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_blank(),
    axis.line = element_line(colour = "grey40"),
    axis.text = element_text(
      size = 14,
      colour = "grey20"
    ),
    axis.title = element_text(size = 15),
    axis.title.x = element_text(
      margin = margin(t = 12)
    ),
    axis.title.y = element_text(
      margin = margin(r = 12)
    ),
    legend.title = element_blank(),
    legend.position = "bottom"
  )


# ------------------------------------------------------------
# 7. Panel A: glider dive profile with acoustic detections
# ------------------------------------------------------------

depth_profile <- ggplot() +
  
  # Faint grey glider dive profile.
  geom_line(
    data = track,
    aes(x = time, y = depth),
    colour = "grey70",
    linewidth = 0.3,
    alpha = 0.5
  ) +
  
  # File-level detections.
  geom_point(
    data = detection_points,
    aes(
      x = fileMidUTC,
      y = depth,
      colour = group
    ),
    size = 1.5,
    alpha = 0.85
  ) +
  
  scale_colour_manual(
    values = signal_colours
  ) +
  
  scale_y_reverse(
    limits = c(1000, 0),
    breaks = seq(0, 1000, by = 200),
    expand = expansion(mult = c(0, 0))
  ) +
  
  scale_x_datetime(
    date_breaks = "3 days",
    date_labels = "%m/%d",
    timezone = "UTC"
  ) +
  
  labs(
    x = "Date (UTC)",
    y = "Glider depth (m)"
  ) +
  
  depth_theme +
  
  guides(
    colour = guide_legend(
      nrow = 1,
      override.aes = list(
        size = 3,
        alpha = 1
      )
    )
  )

#depth_profile


# ------------------------------------------------------------
# 8. Vertical density distributions
# ------------------------------------------------------------

depth_density <- ggplot(
  detection_points,
  aes(
    x = -depth,
    colour = group,
    fill = group
  )
) +
  geom_density(
    alpha = 0.20,
    linewidth = 1.2,
    adjust = 1,
    bounds = c(-Inf, 0),
    trim = FALSE
  ) +
  scale_colour_manual(
    values = signal_colours
  ) +
  scale_fill_manual(
    values = signal_colours
  ) +
  scale_x_continuous(
    breaks = seq(-900, 0, by = 100),
    labels = abs,
    expand = expansion(mult = c(0, 0))
  ) +
  scale_y_continuous(
    breaks = c(0, 0.0004, 0.0008, 0.0012),
    labels = scales::label_number(accuracy = 0.0001),
    expand = expansion(mult = c(0, 0.05))
  ) +
  coord_flip(
    xlim = c(-950, 0)
  ) +
  labs(
    x = "Glider depth (m)",
    y = "Density of detections"
  ) +
  theme_bw(base_size = 14) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.5
    ),
    axis.text.x = element_text(
      size = 10,
      colour = "grey20"
    ),
    axis.text.y = element_text(
      size = 14,
      colour = "grey20"
    ),
    axis.title.x = element_text(
      size = 14,
      margin = margin(t = 12)
    ),
    axis.title.y = element_text(
      size = 14,
      margin = margin(r = 12)
    ),
    legend.position = "none",
    plot.margin = margin(10, 15, 10, 15)
  )

#depth_density

ggsave(
  filename = file.path(
    outdir,
    "detections-glider-depth-density.png"
  ),
  plot = depth_density,
  width = 4,
  height = 5,
  dpi = 300,
  bg = "white"
)

