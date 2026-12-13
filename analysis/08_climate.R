# 08_climate.R
# ==============================================================================
# 🌦️ Purpose: describe the weather of each survey season against the 1991–2020
#    normal, as a more direct driver than the ENSO index, and check whether
#    pond-level rainfall differences track pond-level temporal change.
#    Rain: CHIRPS v3 daily (DAILY_RNL, 0.05°) per pond from Google Earth Engine
#    (00_fetch_chirps3_gee.py); NASA POWER PRECTOTCORR (city, 0.5°) is the fallback.
#    Windows (from the survey records):
#      2018-19  surveys 22 Oct – 21 Dec 2018 (Carol's visit dates, dados_coleta.xlsx)
#      2021-22  surveys 22 Nov 2021 – 13 Apr 2022 (Marcos's visit dates)
#      2023-24  surveys 19 Sep 2023 – 21 Mar 2024 (Leandro's visit dates, species_CG.xlsx;
#               until 2026-12-13 the window ran to 30 Apr 2024, from measured individuals
#               that included a trip outside his two visits)
#    Metrics per season: rainfall from September to the month in which the
#    surveys ended (water that filled the ponds), rainfall in the 30 days before each visit,
#    mean Tmax and RH in the survey window, and hot days (Tmax above the 90th
#    percentile of the same calendar days in 1991–2020); each as a z-score
#    against the same calendar window in 1991–2020.
#    ⚠️ Three seasons only: climate is a season-level variable confounded with
#    observer and protocol, so this is descriptive. The pond-level part uses
#    CHIRPS (0.05°), whose cells are ~5 km, so the within-city contrast is small.
#    🌧️ Rain source (Settings): CHIRPS v3 when its file exists, otherwise NASA POWER
#    PRECTOTCORR (one 0.5° cell for the whole city). With NASA POWER the
#    pond-level part (section 4) is skipped and climate_ponds.csv is not written.
# Inputs : data/raw/climate/{nasapower_daily_campo_grande_1991_2024.csv,
#                            chirps3_daily_ponds_1991_2024.csv}
#          data/derived/{crosswalk.csv, carol_visits.csv, marcos_visits.csv, leandro_visits.csv,
#                        temporal_beta_draws.csv}
# Outputs: data/derived/climate_season.csv, climate_visits.csv, climate_ponds.csv
# ==============================================================================

# ⚙️ Settings ----
# ==============================================================================
normal_years  <- 1991:2020
# "chirps" (CHIRPS v3 per pond, 0.05°) or "nasapower" (city, 0.5°, fallback)
rain_source <- if (file.exists(here::here("data", "raw", "climate", "chirps3_daily_ponds_1991_2024.csv"))) "chirps" else "nasapower"
pre_visit_days <- 30
season_win <- tibble::tribble(
  ~season,   ~fill_start,  ~survey_start, ~survey_end,
  "2018-19", "2018-09-01", "2018-10-22",  "2018-12-21",
  "2021-22", "2021-09-01", "2021-11-22",  "2022-04-13",
  "2023-24", "2023-09-01", "2023-09-19",  "2024-03-21"
)

suppressPackageStartupMessages({
  library(tidyverse)
  library(here)
})
stamp <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"), "|", ..., "\n")

# 📁 Paths ----
# ==============================================================================
rawc <- here("data", "raw", "climate")
der  <- here("data", "derived")

# 1. 📥 Daily series ----
# ==============================================================================
power <- read_csv(file.path(rawc, "nasapower_daily_campo_grande_1991_2024.csv"), show_col_types = FALSE) |>
  transmute(date = as.Date(YYYYMMDD), tmax = T2M_MAX, tmin = T2M_MIN, rh = RH2M, pr_power = PRECTOTCORR)
stamp("🌧️ Rain source:", rain_source)
if (rain_source == "chirps") {
chirps <- read_csv(file.path(rawc, "chirps3_daily_ponds_1991_2024.csv"), show_col_types = FALSE,
                   col_types = cols(date = col_date(), pond = col_character(), pr = col_double())) |>
  transmute(leandro = pond, date, pr)
stamp("📥 POWER days:", nrow(power), "| NA:", sum(is.na(power)),
      "| CHIRPS v3 daily rows:", nrow(chirps), "NA:", sum(is.na(chirps$pr)), "negative:", sum(chirps$pr < 0, na.rm = TRUE))
chirps <- chirps |> mutate(pr = if_else(pr < 0, NA_real_, pr))  # nodata guard; none expected
# monthly totals per pond (month start as date); a month with any NA day stays NA
chirps_m <- chirps |> group_by(leandro, month = floor_date(date, "month")) |> summarise(pr = sum(pr), .groups = "drop")
pr_city <- chirps_m |> group_by(date = month) |> summarise(pr = mean(pr, na.rm = TRUE), n = sum(!is.na(pr)))
pr_daily <- chirps  # per pond
} else {
  stamp("📥 POWER days:", nrow(power), "| NA:", sum(is.na(power)), "| negative rain:", sum(power$pr_power < 0, na.rm = TRUE))
  # aggregate to month starts so rain_fill uses the same monthly window as with CHIRPS
  pr_city <- power |> group_by(date = floor_date(date, "month")) |> summarise(pr = sum(pr_power), n = n())
  pr_daily <- power |> transmute(date, pr = pr_power)  # one series for all ponds
}
xw <- read_csv(file.path(der, "crosswalk.csv"), show_col_types = FALSE)

# The same calendar window shifted to each normal year (handles Sep–Apr spans)
window_sum <- function(series, start, end, var, fun) {
  s <- as.Date(start); e <- as.Date(end)
  shift <- as.integer(format(s, "%Y")) - normal_years
  normals <- map_dbl(shift, \(k) {
    rng <- c(s, e) %m-% years(k)  # lubridate: same calendar days k years earlier
    fun(series[[var]][series$date >= rng[1] & series$date <= rng[2]])
  })
  obs <- fun(series[[var]][series$date >= s & series$date <= e])
  tibble(value = obs, normal_mean = mean(normals), normal_sd = sd(normals),
         z = (obs - mean(normals)) / sd(normals), pct_rank = mean(normals < obs))
}

# 2. 📊 Season-level weather vs normal ----
# ==============================================================================
# hot-day threshold: 90th percentile of daily Tmax for each calendar day-of-year (±7 d) in the normal
doy_thr <- power |>
  filter(as.integer(format(date, "%Y")) %in% normal_years) |>
  mutate(doy = as.integer(format(date, "%j")))
thr <- map_dbl(1:366, \(d) quantile(doy_thr$tmax[abs(((doy_thr$doy - d + 183) %% 366) - 183) <= 7], 0.9))
power <- power |> mutate(hot = as.integer(tmax > thr[as.integer(format(date, "%j"))]))

season_clim <- season_win |>
  rowwise() |>
  mutate(
    # monthly rain: September through the month the surveys ended (month starts compared)
    rain_fill = list(window_sum(pr_city, fill_start, floor_date(as.Date(survey_end), "month"), "pr", \(x) sum(x, na.rm = TRUE))),
    tmax_mean = list(window_sum(power, survey_start, survey_end, "tmax", mean)),
    rh_mean   = list(window_sum(power, survey_start, survey_end, "rh", mean)),
    hot_days  = list(window_sum(power, survey_start, survey_end, "hot", sum))
  ) |>
  ungroup() |>
  pivot_longer(rain_fill:hot_days, names_to = "metric") |>
  unnest(value)
print(season_clim |> select(season, metric, value, normal_mean, z, pct_rank) |>
        mutate(across(where(is.numeric), \(x) round(x, 2))), n = Inf)
season_clim <- season_clim |> mutate(rain_source = rain_source)
write_csv(season_clim, file.path(der, "climate_season.csv"))

# 3. 📅 Rain in the 30 days before each dated visit ----
# ==============================================================================
visits <- bind_rows(
  read_csv(file.path(der, "carol_visits.csv"), show_col_types = FALSE) |> distinct(marcos, date) |> mutate(season = "2018-19"),
  read_csv(file.path(der, "marcos_visits.csv"), show_col_types = FALSE) |> distinct(marcos, date) |> mutate(season = "2021-22"),
  read_csv(file.path(der, "leandro_visits.csv"), show_col_types = FALSE) |> distinct(marcos, date) |> mutate(season = "2023-24")
) |>
  filter(!is.na(marcos)) |>
  left_join(select(xw, marcos, leandro), by = "marcos") |>
  filter(!is.na(leandro))
visits <- visits |>
  rowwise() |>
  mutate(rain_pre30 = {
    x <- if (rain_source == "chirps") pr_daily[pr_daily$leandro == leandro, ] else pr_daily
    sum(x$pr[x$date > date - pre_visit_days & x$date <= date], na.rm = TRUE)
  }) |>
  ungroup()
print(visits |> group_by(season) |> summarise(n_visits = n(), rain_pre30_median = median(rain_pre30),
                                              prop_dry = mean(rain_pre30 < 50)))
write_csv(visits, file.path(der, "climate_visits.csv"))

# 4. 🗺️ Pond-level rainfall (CHIRPS) and pond-level temporal change ----
# ==============================================================================
if (rain_source == "nasapower") {
  stamp("⏭️ Pond-level rain skipped: NASA POWER has one cell for the city")
} else {
pond_rain <- season_win |>
  rowwise() |>
  mutate(r = list(chirps_m |> filter(month >= as.Date(fill_start), month <= floor_date(as.Date(survey_end), "month")) |>
                    group_by(leandro) |> summarise(rain_fill = sum(pr, na.rm = TRUE)))) |>
  ungroup() |>
  select(season, r) |> unnest(r) |>
  left_join(select(xw, marcos, leandro), by = "leandro") |>
  filter(!is.na(marcos))
stamp("🗺️ Within-season CV of pond rainfall:",
      paste(pond_rain |> group_by(season) |> summarise(cv = round(sd(rain_fill) / mean(rain_fill), 3)) |>
              with(paste(season, cv)), collapse = "; "))
pairs <- tribble(~pair, ~s1, ~s2,
                 "2018-19 → 2021-22", "2018-19", "2021-22",
                 "2021-22 → 2023-24", "2021-22", "2023-24",
                 "2018-19 → 2023-24", "2018-19", "2023-24")
D <- read_csv(file.path(der, "temporal_beta_draws.csv"), show_col_types = FALSE) |>
  group_by(pair, marcos) |> summarise(D = median(D), .groups = "drop")
pond_tab <- pairs |>
  rowwise() |>
  mutate(x = list(inner_join(pond_rain |> filter(season == s1) |> select(marcos, r1 = rain_fill),
                             pond_rain |> filter(season == s2) |> select(marcos, r2 = rain_fill), by = "marcos"))) |>
  unnest(x) |>
  mutate(abs_rain_change = abs(r2 - r1)) |>
  inner_join(D, by = c("pair", "marcos"))
rho <- pond_tab |> group_by(pair) |>
  summarise(n_ponds = n(), rho_D_rainchange = cor(D, abs_rain_change, method = "spearman"),
            p = cor.test(D, abs_rain_change, method = "spearman", exact = FALSE)$p.value)
print(rho)
write_csv(pond_tab, file.path(der, "climate_ponds.csv"))
}
stamp("✅ Done")
