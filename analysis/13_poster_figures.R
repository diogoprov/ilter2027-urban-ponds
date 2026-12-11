# 13_poster_figures.R
# ==============================================================================
# 🐸 Purpose: final figures for the ILTER 2027 poster (plan: manuscript/poster_plan.md).
#    Same data as the working figures of 11_figures.R and 12_synchrony_saovicente.R,
#    redrawn at print size with one theme: large type, no captions inside the image
#    (captions go in the poster text), short statement titles.
#      P1_design      : pond map on an OpenStreetMap/CARTO basemap, coloured by urban cover, + survey timeline
#      P2_climate     : season weather anomalies vs 1991–2020
#      P3_baseline    : within-season baseline vs between-year change (key figure)
#      P4_diversity   : richness per pond at equal coverage + net homogenization by urban half
#      P5_drivers     : standardized slopes of the six pond covariates (GLMM screen)
#      P6_synchrony   : São Vicente 2014–17, deseasonalized anomalies + variance ratio
#      qr_website.svg : QR code to the poster website (GitHub Pages)
# Inputs : data/derived/*.csv (01–12), data/raw/leandro_2023/ponds_coord.txt,
#          data/raw/saovicente_2014_17/siste_loc.txt
# Outputs: figures/poster/P*.{pdf,png}; working figures fig1–fig9 are untouched.
# ==============================================================================

# ⚙️ Settings ----
# ==============================================================================
col_w_cm  <- 25      # one poster column on A0 portrait with 3 columns (assumption; size not set by ILTER)
base_pt   <- 24      # base font size at print size; readable at ~1.5 m
# Season colours validated with the dataviz validator (CVD ΔE >= 10.8, normal ΔE >= 23); two fall below
# 3:1 contrast on white, so seasons always carry a shape and a text label as well.
col_season <- c("2018-19" = "#f47230", "2021-22" = "#257de0", "2023-24" = "#00b894")
shp_season <- c("2018-19" = 16, "2021-22" = 17, "2023-24" = 15)
col_pc     <- c(Extinction = "#ec4647", Colonization = "#257de0")   # validated pair, both >= 3:1
enso_lab   <- c("2018-19" = "2018-19\nweak El Niño", "2021-22" = "2021-22\nLa Niña", "2023-24" = "2023-24\nstrong El Niño")
pair_lab   <- c("2018-19 → 2021-22" = "2018 →\n2021", "2021-22 → 2023-24" = "2021 →\n2023", "2018-19 → 2023-24" = "2018 →\n2023")
site_url   <- "https://provetelab.org/ilter2027-urban-ponds/"  # GitHub Pages of diogoprov/ilter2027-urban-ponds
crs_utm    <- 31981  # SIRGAS 2000 / UTM zone 21S, metres (Campo Grande)
basemap    <- "OpenStreetMap"  # standard OSM tiles, no API key (CARTO now watermarks keyless requests); attribution printed on the map
map_fade   <- 0.45   # tiles converted to grey and faded towards white (0 = white, 1 = full grey) so pond colours dominate
map_buffer <- 1500   # m around the ponds
tile_cache <- here::here("data", "derived", "basemap_tiles")  # tiles cached so reruns do not hit the tile server

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
  library(sf)
  library(maptiles)
  library(tidyterra)
  library(here)
})
stamp <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"), "|", ..., "\n")
der <- here("data", "derived")
out <- here("figures", "poster")
dir.create(out, showWarnings = FALSE)
theme_set(theme_minimal(base_size = base_pt) +
            theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
                  axis.line = element_line(colour = "grey55", linewidth = 0.5),
                  plot.title = element_text(face = "bold", size = rel(1)), plot.title.position = "plot",
                  strip.text = element_text(face = "bold"), legend.position = "top"))
save_p <- function(p, name, h_cm, w_cm = col_w_cm) {
  ggsave(file.path(out, paste0(name, ".pdf")), p, width = w_cm, height = h_cm, units = "cm", device = cairo_pdf)
  ggsave(file.path(out, paste0(name, ".png")), p, width = w_cm, height = h_cm, units = "cm", dpi = 300, bg = "white")
  stamp("💾", name, sprintf("(%.0f × %.0f cm)", w_cm, h_cm))
}
cov  <- read_csv(file.path(der, "pond_covariates.csv"), show_col_types = FALSE)
core <- cov$marcos[cov$n_seasons == 3]

# P1. 🗺️ Design: map + timeline ----
# ==============================================================================
ponds <- read.delim(here("data", "raw", "leandro_2023", "ponds_coord.txt")) |>
  filter(str_detect(Ponds, "_cg$")) |>
  left_join(cov |> select(leandro, marcos, n_seasons, urb_2022), by = c(Ponds = "leandro")) |>
  st_as_sf(coords = c("lon", "lat"), crs = 4326) |>
  st_transform(crs_utm) |>
  mutate(set = if_else(n_seasons %in% 3, "Core (3 seasons)", "Other ponds", missing = "Other ponds"))
stamp("🗺️ Ponds mapped:", nrow(ponds), "| with urban cover:", sum(!is.na(ponds$urb_2022)),
      "| CRS:", st_crs(ponds)$epsg)
sv <- read.delim(here("data", "raw", "saovicente_2014_17", "siste_loc.txt")) |>
  st_as_sf(coords = c("lon", "lat"), crs = 4326) |>
  st_transform(crs_utm) |>
  summarise(geometry = st_centroid(st_union(geometry)))
ext <- st_as_sfc(st_bbox(st_union(ponds, sv))) |> st_buffer(map_buffer, endCapStyle = "SQUARE")
tiles <- get_tiles(ext, provider = basemap, crop = TRUE, project = TRUE, cachedir = tile_cache)
grey <- 0.30 * tiles[[1]] + 0.59 * tiles[[2]] + 0.11 * tiles[[3]]   # luminance
grey <- 255 - (255 - grey) * map_fade
tiles <- c(grey, grey, grey)
names(tiles) <- c("red", "green", "blue")
stamp("🗺️ Basemap:", basemap, "| tiles CRS:", terra::crs(tiles, describe = TRUE)$code, "| cells:", terra::ncell(tiles))
bb <- st_bbox(ext)
sb_x <- bb["xmin"] + 500; sb_y <- bb["ymin"] + 500    # 2 km scale bar inside the lower-left corner
p1a <- ggplot() +
  geom_spatraster_rgb(data = tiles, maxcell = Inf) +
  geom_sf(data = ponds, aes(fill = urb_2022, shape = set), size = 6, colour = "grey15", stroke = 0.8) +
  geom_sf(data = sv, shape = 23, size = 7, fill = "white", colour = "grey15", stroke = 1.2) +
  geom_sf_text(data = sv, label = "São Vicente\n(2014–17)", nudge_x = -1500, nudge_y = 1100, hjust = 1, size = base_pt / 3.6, lineheight = 0.9) +
  annotate("segment", x = sb_x, xend = sb_x + 2000, y = sb_y, yend = sb_y, linewidth = 1.5) +
  annotate("text", x = sb_x + 1000, y = sb_y + 250, label = "2 km", vjust = 0, size = base_pt / 3.6) +
  scale_fill_gradient(low = "#e6eef8", high = "#16365f", na.value = "grey70", name = "Urban cover\nwithin 500 m (%)\ngrey = not measured") +
  scale_shape_manual(values = c("Core (3 seasons)" = 21, "Other ponds" = 24), name = NULL) +
  guides(shape = guide_legend(override.aes = list(fill = "grey70")), fill = guide_colourbar(barheight = unit(5, "cm"))) +
  coord_sf(crs = crs_utm, datum = NA, expand = FALSE) +
  theme_void(base_size = base_pt) +
  theme(legend.position = "right", plot.title = element_text(face = "bold"), plot.title.position = "plot",
        plot.caption = element_text(size = rel(0.45), colour = "grey35")) +
  labs(title = "20 ponds in Campo Grande, Brazil", caption = get_credit(basemap))
cs <- read_csv(file.path(der, "climate_season.csv"), show_col_types = FALSE) |>
  distinct(season, survey_start, survey_end)
tl <- bind_rows(cs |> transmute(label = enso_lab[season], start = survey_start, end = survey_end, season),
                tibble(label = "São Vicente\nmonthly", start = as.Date("2014-08-01"), end = as.Date("2017-08-31"), season = "ref")) |>
  arrange(start) |>
  mutate(lab_y = c(0.4, 1.6, 0.4, 1.6))   # alternate label heights so neighbouring labels do not overlap
p1b <- ggplot(tl, aes(y = 0)) +
  geom_segment(aes(x = start, xend = end, yend = 0, colour = season), linewidth = 7) +
  geom_text(aes(x = start + (end - start) / 2, label = label, y = lab_y), size = base_pt / 3.6, lineheight = 0.9, vjust = 0) +
  scale_colour_manual(values = c(col_season, ref = "grey55"), guide = "none") +
  scale_x_date(limits = as.Date(c("2014-01-01", "2025-12-31")), date_breaks = "2 years", date_labels = "%Y") +
  scale_y_continuous(limits = c(-0.3, 2.6)) +
  theme(axis.text.y = element_blank(), axis.title = element_blank(), panel.grid = element_blank(),
        axis.line.y = element_blank()) +
  labs(title = "Survey windows")
save_p(p1a / p1b + plot_layout(heights = c(3, 1)), "P1_design", 30)

# P2. 🌦️ Climate ----
# ==============================================================================
cl <- read_csv(file.path(der, "climate_season.csv"), show_col_types = FALSE) |>
  mutate(metric = factor(recode(metric, rain_fill = "Rain", tmax_mean = "Max. temperature",
                                rh_mean = "Relative humidity", hot_days = "Hot days"),
                         levels = rev(c("Rain", "Max. temperature", "Hot days", "Relative humidity"))))
p2 <- ggplot(cl, aes(z, metric, colour = season, shape = season)) +
  annotate("rect", xmin = -1, xmax = 1, ymin = -Inf, ymax = Inf, fill = "grey93") +
  geom_vline(xintercept = 0, colour = "grey50", linewidth = 0.5) +
  geom_point(size = 7, position = position_dodge(0.55)) +
  scale_colour_manual(values = col_season, labels = enso_lab, name = NULL) +
  scale_shape_manual(values = shp_season, labels = enso_lab, name = NULL) +
  theme(panel.grid.major.x = element_line(colour = "grey90"), legend.key.height = unit(2.2, "lines")) +
  labs(x = "Anomaly vs 1991–2020 (SD units)", y = NULL, title = "2023-24 was the hottest and driest season")
save_p(p2, "P2_climate", 17)

# P3. 📏 Baseline vs between-year change ----
# ==============================================================================
base <- read_csv(file.path(der, "phenology_baseline.csv"), show_col_types = FALSE) |>
  filter(type %in% c("2021-22 random 2+2 visits", "2021-22 first 2 vs last 2 visits")) |>
  transmute(group = recode(type, "2021-22 random 2+2 visits" = "Random\nvisits",
                           "2021-22 first 2 vs last 2 visits" = "Early vs\nlate"),
            D, kind = "Same season (2021-22)")
betw <- read_csv(file.path(der, "temporal_beta_draws.csv"), show_col_types = FALSE) |>
  group_by(pair, marcos) |>
  summarise(D = median(D), .groups = "drop") |>
  transmute(group = recode(pair, !!!pair_lab), D, kind = "Between seasons")
b3 <- bind_rows(base, betw) |>
  mutate(group = factor(group, levels = c("Random\nvisits", "Early vs\nlate", unname(pair_lab))),
         kind = factor(kind, levels = c("Same season (2021-22)", "Between seasons")))
p3 <- ggplot(b3, aes(group, D)) +
  geom_boxplot(aes(fill = kind), width = 0.6, outlier.shape = NA, colour = "grey25", linewidth = 0.6) +
  geom_jitter(width = 0.12, height = 0, size = 3, colour = "grey20", alpha = 0.7) +
  scale_fill_manual(values = c("Same season (2021-22)" = "grey85", "Between seasons" = "#9cc6f2"), name = NULL) +
  scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) +
  theme(panel.grid.major.y = element_line(colour = "grey90")) +
  labs(x = NULL, y = "Change in composition\nof a pond (Sørensen)", title = "Only 2018 → 2021 exceeds the sampling baseline")
save_p(p3, "P3_baseline", 18)

# P4. 🌐 Richness at equal coverage + homogenization by urban half ----
# ==============================================================================
a <- read_csv(file.path(der, "coverage_alpha.csv"), show_col_types = FALSE) |>
  filter(q == 0) |>
  group_by(marcos) |>
  filter(n() == 2) |>
  ungroup()
p4a <- ggplot(a, aes(season, qTD, group = marcos)) +
  geom_line(colour = "grey60", linewidth = 0.7) +
  geom_point(aes(colour = season, shape = season), size = 5) +
  scale_colour_manual(values = col_season, guide = "none") +
  scale_shape_manual(values = shp_season, guide = "none") +
  scale_x_discrete(labels = c("2018-19" = "2018", "2023-24" = "2023")) +
  labs(x = NULL, y = "Species per pond\n(equal coverage)", title = "Richness rose")
urb_cut <- median(cov$urb_2022[cov$marcos %in% core])
eu <- read_csv(file.path(der, "ecopart_urban_summary.csv"), show_col_types = FALSE) |>
  filter(component == "Total change", pair != "2018-19 → 2023-24") |>  # 2018 → 2023 has no interval (no 2021 draws)
  mutate(pair = factor(str_replace(recode(pair, !!!pair_lab), "\n", " "), levels = str_replace(unname(pair_lab), "\n", " ")),
         urban_group = recode(urban_group, "less urban" = sprintf("Less urban\n(≤ %.0f%%)", urb_cut),
                              "more urban" = sprintf("More urban\n(> %.0f%%)", urb_cut)))
p4b <- ggplot(eu, aes(median, urban_group)) +
  geom_vline(xintercept = 0, colour = "grey50", linewidth = 0.5) +
  geom_pointrange(aes(xmin = lo, xmax = hi), size = 1.2, linewidth = 1.2, colour = "grey20") +
  facet_wrap(~pair, ncol = 1) +
  theme(panel.grid.major.x = element_line(colour = "grey90")) +
  labs(x = "Net change in spatial β\n(< 0 = homogenization)", y = NULL, title = "Less urban ponds changed most:\ndifferentiated, then homogenized")
save_p(p4a + p4b + plot_layout(widths = c(1, 1.6)), "P4_diversity", 18)

# P5. 🧮 Drivers screen ----
# ==============================================================================
dr <- read_csv(file.path(der, "drivers_effects.csv"), show_col_types = FALSE) |>
  mutate(covariate = recode(covariate, urb_2022 = "Urban cover", mean_heat = "Landscape heat",
                            log_area = "Pond area (log)", float_veg = "Floating vegetation",
                            fish_yes = "Fish present", rain_change = "Rain change"),
         covariate = fct_reorder(covariate, slope_median))
p5 <- ggplot(dr, aes(slope_median, covariate)) +
  geom_vline(xintercept = 0, colour = "grey50", linewidth = 0.5) +
  geom_pointrange(aes(xmin = lo, xmax = hi), size = 1.2, linewidth = 1.2, colour = "grey20") +
  theme(panel.grid.major.x = element_line(colour = "grey90")) +
  labs(x = "Effect on temporal change\n(standardized slope, 95% CrI)", y = NULL,
       title = "No pond attribute explains change")
save_p(p5, "P5_drivers", 15)

# P6. 🔁 São Vicente synchrony ----
# ==============================================================================
mo <- read_csv(file.path(der, "synchrony_saovicente_monthly.csv"), show_col_types = FALSE)
mean_anom <- mo |> group_by(ym) |> summarise(anom = mean(anom))
p6a <- ggplot(mo, aes(ym, anom, group = species)) +
  annotate("rect", xmin = as.Date("2015-08-01"), xmax = as.Date("2016-07-31"), ymin = -Inf, ymax = Inf, fill = "grey92") +
  annotate("text", x = as.Date("2016-01-15"), y = 2.1, label = "Aug 2015–Jul 2016", size = base_pt / 3.8) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
  geom_line(colour = "grey70", linewidth = 0.4) +
  geom_line(data = mean_anom, aes(ym, anom), colour = "black", linewidth = 1.3, inherit.aes = FALSE) +
  labs(x = NULL, y = "Abundance anomaly\n(phenology removed)", title = "Species (grey) vary independently")
sy <- read_csv(file.path(der, "synchrony_saovicente.csv"), show_col_types = FALSE) |>
  filter(metric == "VR") |>
  mutate(lab = case_when(scale == "raw counts" ~ "Raw counts",
                         window == "Aug 2014 – Aug 2017" ~ "Phenology removed",
                         TRUE ~ paste0("  ", str_extract(window, "\\d{4}"), "–", str_sub(str_extract(window, "\\d{4}$"), 3, 4))),
         lab = fct_rev(fct_inorder(lab)))
p6b <- ggplot(sy, aes(y = lab)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
  geom_errorbar(aes(xmin = null_lo, xmax = null_hi), width = 0.3, orientation = "y", colour = "grey55", linewidth = 1) +
  geom_point(aes(x = observed), size = 5) +
  labs(x = "Variance ratio (> 1 synchronous)", y = NULL, title = "Synchrony vs null (bars)")
save_p(p6a / p6b + plot_layout(heights = c(1, 1.1)), "P6_synchrony", 26)

# QR. 🔗 Website ----
# ==============================================================================
# ecl "M" (15% recovery) keeps the code sparse enough to scan from ~1 m at 75 mm wide.
qrcode::generate_svg(qrcode::qr_code(site_url, ecl = "M"), file.path(out, "qr_website.svg"), show = FALSE)
stamp("🔗 QR ->", site_url)
stamp("✅ Poster figures in", out)
