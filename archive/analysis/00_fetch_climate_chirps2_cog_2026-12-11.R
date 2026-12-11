# 00_fetch_climate.R
# ==============================================================================
# 🌦️ Purpose: download the climate series used in 08_climate.R into
#    data/raw/climate/ (run once; files are then treated as raw, read-only).
#    - NASA POWER daily (MERRA-2; 0.5° x 0.625°) at the centroid of the Campo
#      Grande ponds: T2M_MAX, T2M_MIN, T2M (°C), PRECTOTCORR (mm/day), RH2M (%).
#    - CHIRPS v2.0 precipitation (0.05°, station-blended) at each of Leandro's
#      20 Campo Grande pond coordinates, read from the cloud-optimised GeoTIFFs
#      of the CHC server (data.chc.ucsb.edu/products/CHIRPS/v2.0/): monthly
#      1991-01 to 2024-06 (normals and season totals) and daily for 1 Sep–30 Apr
#      of the three survey seasons (pre-visit rain). The ClimateSERV API was
#      tried first and abandoned: > 5 min per year of daily data.
#    NASA POWER period 1991-01-01 to 2024-06-30 (1991–2020 = normal).
#    The brclimr products (BR-DWGD, TerraClimate) end in 2020–2021, before the
#    last two surveys, so they were not used. Pond-level microclimate products
#    (e.g. ERA5-Land downscaling) need credentials and were not used.
# Inputs : data/raw/leandro_2023/ponds_coord.txt
# Outputs: data/raw/climate/nasapower_daily_campo_grande_1991_2024.csv
#          data/raw/climate/chirps_monthly_ponds_1991_2024.csv
#          data/raw/climate/chirps_daily_ponds_surveys.csv
# ==============================================================================

# ⚙️ Settings ----
# ==============================================================================
date_start <- "1991-01-01"
date_end   <- "2024-06-30"
overwrite  <- FALSE   # TRUE forces a new download
workers    <- 8       # parallel readers of the remote COGs (PSOCK; GDAL is not fork-safe)
survey_days <- c(seq(as.Date("2018-09-01"), as.Date("2019-04-30"), by = "day"),
                 seq(as.Date("2021-09-01"), as.Date("2022-04-30"), by = "day"),
                 seq(as.Date("2023-09-01"), as.Date("2024-04-30"), by = "day"))
chc <- "https://data.chc.ucsb.edu/products/CHIRPS/v2.0"

suppressPackageStartupMessages({
  library(nasapower)
  library(parallel)
  library(here)
})
stamp <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"), "|", ..., "\n")

# 📁 Paths ----
# ==============================================================================
out_dir <- here("data", "raw", "climate")
f_power <- file.path(out_dir, "nasapower_daily_campo_grande_1991_2024.csv")
f_month <- file.path(out_dir, "chirps_monthly_ponds_1991_2024.csv")
f_daily <- file.path(out_dir, "chirps_daily_ponds_surveys.csv")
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

# 2. 🌧️ CHIRPS at each pond, from the remote COGs ----
# ==============================================================================
# One remote read per file; all inputs are passed as arguments so the PSOCK
# workers need nothing from the master session
read_one <- function(i, urls, labels, pts, ponds) {
  for (attempt in 1:3) {
    v <- tryCatch(terra::extract(terra::rast(paste0("/vsicurl/", urls[i])), pts)[, 1], error = function(e) NULL)
    if (!is.null(v)) return(data.frame(when = labels[i], pond = ponds, pr = v))
    Sys.sleep(5)
  }
  data.frame(when = labels[i], pond = ponds, pr = NA_real_)  # failed read stays NA, never 0
}
read_cogs <- function(urls, labels) {
  cl <- makeCluster(workers)
  on.exit(stopCluster(cl), add = TRUE)  # workers are stopped even on error
  res <- parLapply(cl, seq_along(urls), read_one, urls = urls, labels = labels,
                   pts = as.matrix(xy[, c("lon", "lat")]), ponds = xy$Ponds)
  do.call(rbind, res)
}
if (overwrite || !file.exists(f_month)) {
  months <- format(seq(as.Date(date_start), as.Date(date_end), by = "month"), "%Y.%m")
  m <- read_cogs(file.path(chc, "global_monthly", "cogs", paste0("chirps-v2.0.", months, ".cog")), months)
  stamp("🌧️ CHIRPS monthly:", nrow(m), "rows | NA:", sum(is.na(m$pr)), "| negative (nodata):", sum(m$pr < 0, na.rm = TRUE))
  write.csv(m, paste0(f_month, ".tmp"), row.names = FALSE); file.rename(paste0(f_month, ".tmp"), f_month)  # atomic
}
if (overwrite || !file.exists(f_daily)) {
  urls <- file.path(chc, "global_daily", "cogs", "p05", format(survey_days, "%Y"),
                    paste0("chirps-v2.0.", format(survey_days, "%Y.%m.%d"), ".cog"))
  d <- read_cogs(urls, as.character(survey_days))
  stamp("🌧️ CHIRPS daily:", nrow(d), "rows | NA:", sum(is.na(d$pr)), "| negative (nodata):", sum(d$pr < 0, na.rm = TRUE))
  write.csv(d, paste0(f_daily, ".tmp"), row.names = FALSE); file.rename(paste0(f_daily, ".tmp"), f_daily)
}
stamp("✅ Done")
