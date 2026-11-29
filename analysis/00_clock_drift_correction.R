
# ============================================================
# Ocean gliders for PAM | CESCAB
# ============================================================
# 00_clock_drift_correction.R
#
# # Estimate clock drift between the DMON2 and glider clocks by comparing changes in acoustic energy with pump ON/OFF transitions recorded in glider logs.
# Use a two-pass linear regression approach to estimate the temporal offset and correct recording start timestamps.
# Rename FLAC files using corrected timestamps.
# Existing noise labels are removed for subsequent screening; audio content remains unchanged.

# IMPORTANT: Do not run this script on the FLAC files in the "1_CESCAB-raw-flac" folder published on Zenodo (https://zenodo.org/records/20702261).
# The published recording timestamps have already been corrected; this script is provided for transparency and reproducibility.
#
# ============================================================

library(dplyr)
library(stringr)
library(ncdf4)
library(tuneR)


# source("setup.R")
flac_dir <- file.path(input_dir, "1_CESCAB-raw-flac") 
L0_file <- "E:/PhD/CESCAB/Data/High-frequency/noisy_files/dep0008_sl3u1064_scb-sl3u1064_L0_2024-08-01_data_dt.nc"
decoder <- "C:/Users/Zoologia Marina/Downloads/ffmpeg-9.1-essentials_build/ffmpeg-9.1-essentials_build/bin/ffmpeg.exe"
n_per_day <- 6
pass1_days <- 15
step_min <- 6

mapping_csv <- file.path(flac_dir, "CESCAB_clock_correction.csv")

# ------------------------------------------------------------
# FLAC decoding (to a temporary WAV)
# ------------------------------------------------------------
if (decoder == "") {
  cand <- Sys.which(c("flac", "sox", "ffmpeg"))
  cand <- c(cand[nzchar(cand)], path.expand("~/bin/ffmpeg"))
  decoder <- cand[file.exists(cand)][1]
}
if (is.na(decoder) || !file.exists(decoder)) stop("No FLAC decoder found: set 'decoder'.")
dec_name <- basename(decoder)
cat("FLAC decoder:", decoder, "\n")

read_flac <- function(path) {
  tmp <- tempfile(fileext = ".wav"); on.exit(unlink(tmp))
  if (grepl("^flac", dec_name)) {
    system2(decoder, c("-d", "-s", "-f", "-o", shQuote(tmp), shQuote(path)))
  } else if (grepl("^sox", dec_name)) {
    system2(decoder, c(shQuote(path), "-b", "16", "-c", "1", shQuote(tmp)))
  } else {
    system2(decoder, c("-loglevel", "error", "-y", "-i", shQuote(path),
                       "-ac", "1", "-c:a", "pcm_s16le", shQuote(tmp)))
  }
  w <- readWave(tmp)
  x <- if (is(w, "WaveMC")) as.numeric(w@.Data[, 1]) else as.numeric(w@left)
  list(x = x, fs = as.numeric(w@samp.rate))
}

# ------------------------------------------------------------
# Glider L0: pump transitions
# ------------------------------------------------------------
nc <- nc_open(L0_file)
ops <- tibble(time = as.numeric(ncvar_get(nc, "m_present_time")),
              pump = as.numeric(ncvar_get(nc, "m_is_de_pump_moving")))
nc_close(nc)
ops <- ops %>% filter(is.finite(time), time > 946684800) %>% arrange(time)

# pump on/off transitions: midpoint between the last sample before and the first after
# (L0 samples the pump state every ~4 s); isolated transitions only
tr <- ops %>% filter(!is.na(pump)) %>%
  mutate(prev = lag(pump), prev_t = lag(time)) %>%
  filter(!is.na(prev), pump != prev, time - prev_t <= 6) %>%
  transmute(t_change = (time + prev_t) / 2, type = ifelse(pump == 1, "on", "off"))
tr <- tr %>% filter(c(Inf, diff(t_change)) > 40, c(diff(t_change), Inf) > 40)

# ------------------------------------------------------------
# 30-s FLAC files (start time from the file name)
# ------------------------------------------------------------
files <- tibble(path = list.files(flac_dir, "\\.flac$", recursive = TRUE, full.names = TRUE,
                                  ignore.case = TRUE)) %>%
  mutate(file = basename(path),
         t0 = as.numeric(as.POSIXct(str_extract(file, "\\d{8}_\\d{6}"),
                                    format = "%Y%m%d_%H%M%S", tz = "UTC"))) %>%
  filter(!is.na(t0)) %>%
  arrange(t0)
cat("FLAC files:", nrow(files), "\n")
start_t <- min(files$t0)

a_test <- read_flac(files$path[1])
cat("Test file:", files$file[1], "- sample rate:", a_test$fs,
    "- duration (s):", length(a_test$x) / a_test$fs, "\n")
rm(a_test)

# ============================================================
# 1. OFFSET BETWEEN AUDIO AND L0
# ============================================================

# energy in the 1-8 kHz band, 0.25-s frames
band_db <- function(path) {
  a <- read_flac(path); x <- a$x; fs <- a$fs
  fr <- round(0.25 * fs); nf <- floor(length(x) / fr)
  f <- (0:(fr - 1)) * fs / fr
  sel <- f >= 1000 & f <= 8000
  sapply(seq_len(nf), function(i) {
    s <- x[((i - 1) * fr + 1):(i * fr)]
    10 * log10(sum(Mod(fft(s - mean(s)))[sel]^2) + 1)
  })
}

# best single step in the energy (up for "on", down for "off")
measure <- function(p) {
  p$audio_s <- NA_real_; p$step_dB <- NA_real_
  for (i in seq_len(nrow(p))) {
    r <- tryCatch({
      db <- band_db(p$path[i]); nf <- length(db)
      ks <- 2:(nf - 2)
      d <- sapply(ks, function(j) mean(db[(j + 1):nf]) - mean(db[1:j]))
      if (p$type[i] == "off") d <- -d
      c(ks[which.max(d)] * 0.25, max(d, na.rm = TRUE))
    }, error = function(e) c(NA, NA))
    p$audio_s[i] <- r[1]; p$step_dB[i] <- round(r[2], 1)
    if (i %% 20 == 0) cat("  done:", i, "of", nrow(p), "\n")
  }
  p %>% mutate(clear = !is.na(step_dB) & step_dB >= step_min)
}

# transitions -> file and expected position (s) in the audio, given a predicted offset
locate <- function(offset_fun) {
  pred <- offset_fun((tr$t_change - start_t) / 86400)
  k <- findInterval(tr$t_change + pred - 2, files$t0)
  tr %>% mutate(k = k, pred = pred) %>% filter(k > 0) %>%
    mutate(file = files$file[k], path = files$path[k], t0 = files$t0[k],
           L0_s = t_change - t0, expected_s = L0_s + pred,
           day = str_extract(file, "\\d{8}"),
           days_from_start = (t_change - start_t) / 86400) %>%
    filter(expected_s >= 2, expected_s <= 28)
}

options(width = 200)
set.seed(1)

# ---- pass 1: no offset assumed, first days only ----
cat("\nPASS 1 (first", pass1_days, "days)\n")
p1 <- locate(function(d) 0 * d) %>% filter(days_from_start <= pass1_days) %>%
  group_by(day) %>% slice_sample(n = n_per_day) %>% ungroup()
cat("Files:", nrow(p1), "\n")
p1 <- measure(p1) %>% mutate(offset_s = round(audio_s - L0_s, 1))
cl1 <- p1 %>% filter(clear)
cat("Clear transitions:", nrow(cl1), "of", nrow(p1), "\n")
print(p1 %>% select(day, file, type, L0_s, audio_s, offset_s, step_dB, clear) %>%
        mutate(L0_s = round(L0_s, 1)), n = Inf)
fit1 <- lm(offset_s ~ days_from_start, data = cl1)
cat("\nPass 1: offset = a + b * days\n"); print(round(coef(fit1), 3))
cat("Residual SD (s):", round(sigma(fit1), 2), "\n")

# ---- pass 2: transitions selected with the pass-1 line, whole mission ----
cat("\nPASS 2 (whole mission)\n")
off_fun <- function(d) coef(fit1)[1] + coef(fit1)[2] * d
p2 <- locate(off_fun) %>% group_by(day) %>% slice_sample(n = n_per_day) %>% ungroup()
cat("Files:", nrow(p2), "\n")
p2 <- measure(p2) %>% mutate(resid_s = round(audio_s - expected_s, 1),
                             offset_s = round(audio_s - L0_s, 1))
cl2 <- p2 %>% filter(clear)
cat("Clear transitions:", nrow(cl2), "of", nrow(p2), "\n")
print(cl2 %>% group_by(day) %>%
        summarise(n = n(), median_offset = median(offset_s), median_resid = median(resid_s),
                  max_abs_resid = max(abs(resid_s)), .groups = "drop"), n = Inf)

fit2 <- lm(offset_s ~ days_from_start, data = cl2)
clock_a <- unname(coef(fit2)[1]); clock_b <- unname(coef(fit2)[2])
cat("\nFinal: offset (s) =", round(clock_a, 3), "+", round(clock_b, 3), "* days since",
    format(as.POSIXct(start_t, origin = "1970-01-01", tz = "UTC")), "UTC\n")
cat("Residual SD (s):", round(sigma(fit2), 2), "\n")
cat("Largest residuals:\n")
print(cl2 %>% mutate(r = round(residuals(fit2), 1)) %>% arrange(desc(abs(r))) %>%
        select(day, file, offset_s, r) %>% head(10))

# ============================================================
# 2. CORRECT TIMESTAMPS AND RENAME FILES
# ============================================================
f <- files %>%
  mutate(offset = clock_a + clock_b * (t0 - start_t) / 86400,
         t_corr = t0 - offset,
         corrected_start = as.POSIXct(t_corr, origin = "1970-01-01", tz = "UTC"),
         new_file = paste0("CESCAB_", format(as.POSIXct(round(t_corr),
                                                        origin = "1970-01-01", tz = "UTC"),
                                             "%Y%m%d_%H%M%S", tz = "UTC"), ".flac"),
         new_path = file.path(dirname(path), new_file))

print(f %>% select(file, offset, new_file) %>% head())
print(f %>% select(file, offset, new_file) %>% tail())

# Save the original-to-corrected mapping before renaming.
write.csv(f %>% transmute(original_file = file, corrected_file = new_file,
                          original_start = as.POSIXct(t0, origin = "1970-01-01", tz = "UTC"),
                          corrected_start, offset_seconds = offset),
          mapping_csv, row.names = FALSE)

# Rename FLAC files
file.rename(f$path, f$new_path)

