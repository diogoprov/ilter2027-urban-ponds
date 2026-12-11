# 00_fetch_climate.R
# ==============================================================================
# 🌦️ Purpose: download the climate series used in 08_climate.R into
#    data/raw/climate/ (run once; files are then treated as raw, read-only).
#    - NASA POWER daily (MERRA-2; 0.5° x 0.625°) at the centroid of the Campo
#      Grande ponds: T2M_MAX, T2M_MIN, T2M (°C), PRECTOTCORR (mm/day), RH2M (%).
#    - CHIRPS v3 daily precipitation (DAILY_RNL, 0.05°, station-blended) at
#      each of Leandro's 20 Campo Grande pond coordinates, from Google Earth
#      Engine via analysis/00_fetch_chirps3_gee.py (Python `ee`; needs an EE-
#      registered Cloud project, set in Settings). CHIRPS v2.0 from ClimateSERV
#      (> 5 min per year) and from the CHC file server (stopped answering) was
#      tried first; see logs/DECISIONS.md.
#    Period 1991-01-01 to 2024-06-30 (1991–2020 = normal).
#    The brclimr products (BR-DWGD, TerraClimate) end in 2020–2021, before the
#    last two surveys, so they were not used. Pond-level microclimate products
#    (e.g. ERA5-Land downscaling) need credentials and were not used.
# Inputs : data/raw/leandro_2023/ponds_coord.txt
# Outputs: data/raw/climate/nasapower_daily_campo_grande_1991_2024.csv
#          data/raw/climate/chirps3_daily_ponds_1991_2024.csv (+ chirps3_parts/)
# ==============================================================================

# ⚙️ Settings ----
# ==============================================================================
date_start <- "1991-01-01"
date_end   <- "2024-06-30"
overwrite  <- FALSE   # TRUE forces a new download
gee_project <- "leandrocgr"  # Google Cloud project registered for Earth Engine

suppressPackageStartupMessages({
  library(nasapower)
  library(here)
})
stamp <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"), "|", ..., "\n")

# 📁 Paths ----
# ==============================================================================
out_dir <- here("data", "raw", "climate")
f_power <- file.path(out_dir, "nasapower_daily_campo_grande_1991_2024.csv")
xy <- read.delim(here("data", "raw", "leandro_2023", "ponds_coord.txt"))
xy <- xy[grepl("_cg$", xy$Ponds), ]

# 1. 🌡️ NASA POWER at the pond centroid ----
# ==============================================================================
if (overwrite || !file.exists(f_power)) {
  w <- get_power(community = "ag", pars = c("T2M_MAX", "T2M_MIN", "T2M", "PRECTOTCORR", "RH2M"),
                 lonlat = c(mean(xy$lon), mean(xy$lat)), temporal_api = "daily",
                 dates = c(date_start, date_end))
  stopifnot(!any(w[, c("T2M_MAX", "T2M_MIN", "PRECTOTCORR", "RH2M")] == -999, na.rm = TRUE))  # POWER nodata
  write.csv(w, f_power, row.names = FALSE)
}
stamp("🌡️ POWER file:", f_power)

# 2. 🌧️ CHIRPS v3 at each pond, from Google Earth Engine ----
# ==============================================================================
# The CHC file server (CHIRPS v2.0 COGs) stopped answering on 2026-12-11 and
# ClimateSERV took > 5 min per year; the earlier COG reader is archived in
# archive/analysis/00_fetch_climate_chirps2_cog_2026-12-11.R.
f_chirps3 <- file.path(out_dir, "chirps3_daily_ponds_1991_2024.csv")
if (overwrite || !file.exists(f_chirps3)) {
  status <- system2("python3", c("-I", here("analysis", "00_fetch_chirps3_gee.py"), "--project", gee_project))
  if (status != 0) stop("CHIRPS v3 extraction failed; see its log, rerun to resume")
}
stamp("✅ Done")
