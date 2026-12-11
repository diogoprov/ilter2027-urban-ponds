# 14_animations.R
# ==============================================================================
# 🐸 Purpose: animated figures for the poster website (reached by QR code).
#    anim_trajectories.gif : the 12 core ponds moving through composition space
#      (PCoA of √Sørensen, the trajectory space of 07_trajectories.R) from
#      2018-19 to 2021-22 to 2023-24, coloured by urban cover, with fading trails.
#    The 2021-22 position is one effort-matched draw (the figure draw of 07), so
#    the animation illustrates trajectories; inference is in 02–07.
#    anim_richness.gif : the same 12 ponds on the Campo Grande map (OpenStreetMap,
#      as P1), point size and colour = observed species richness in each season.
#      2018-19 and 2023-24 are the full surveys; 2021-22 is the median over the 999
#      effort-matched draws of 02 (Marcos's visits subsampled to the effort of the
#      other surveys), so the three seasons are comparable in effort, not in
#      coverage; the coverage-standardized comparison is in 05 / poster P4.
# Inputs : data/derived/trajectory_pcoa.csv, temporal_beta_draws.csv,
#          pond_covariates.csv, data/raw/leandro_2023/ponds_coord.txt
# Outputs: figures/web/anim_trajectories.gif, figures/web/anim_richness.gif
# ==============================================================================

# ⚙️ Settings ----
# ==============================================================================
width_px  <- 1100
height_px <- 900
res_dpi   <- 110   # text scale in the GIF
fps       <- 20
n_frames  <- 120   # ~6 s per loop
seed      <- 20261211  # gifski/gganimate are deterministic; kept for symmetry with other scripts
basemap    <- "OpenStreetMap"   # same tiles as P1 (13_poster_figures.R), no API key
map_fade   <- 0.45
map_buffer <- 1500              # m around the ponds
crs_utm    <- 31981             # SIRGAS 2000 / UTM 21S
season_lab <- c("2018-19" = "2018-19 · weak El Niño", "2021-22" = "2021-22 · La Niña", "2023-24" = "2023-24 · strong El Niño")

suppressPackageStartupMessages({
  library(tidyverse)
  library(gganimate)
  library(sf)
  library(maptiles)
  library(tidyterra)
  library(here)
})
stamp <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"), "|", ..., "\n")
out <- here("figures", "web")
dir.create(out, showWarnings = FALSE, recursive = TRUE)

# 1. 📥 Data ----
# ==============================================================================
tj <- read_csv(here("data", "derived", "trajectory_pcoa.csv"), show_col_types = FALSE) |>
  mutate(season_lab = factor(season_lab[season], levels = season_lab))
stamp("📥 Ponds:", n_distinct(tj$marcos), "| seasons:", n_distinct(tj$season), "| NA scores:", sum(is.na(tj$PCo1)))
stopifnot(!anyNA(tj$PCo1), all(count(tj, marcos)$n == 3))

# 2. 🎞️ Animation ----
# ==============================================================================
p <- ggplot(tj, aes(PCo1, PCo2, group = marcos, fill = urb_2022)) +
  geom_hline(yintercept = 0, colour = "grey90") +
  geom_vline(xintercept = 0, colour = "grey90") +
  # static layer: season_lab dropped so gganimate draws the full trajectory in every frame
  geom_path(data = tj |> arrange(marcos, season) |> select(-season_lab), mapping = aes(PCo1, PCo2, group = marcos),
            colour = "grey85", linewidth = 0.5, inherit.aes = FALSE) +
  geom_point(shape = 21, size = 5, colour = "grey15", stroke = 0.6) +
  scale_fill_gradient(low = "#e6eef8", high = "#16365f", name = "Urban cover\nwithin 500 m (%)") +
  coord_equal() +
  theme_minimal(base_size = 14) +
  theme(panel.grid = element_blank(), plot.title = element_text(face = "bold", size = 18)) +
  labs(x = sprintf("PCo1 (%.1f%%)", tj$var1[1]), y = sprintf("PCo2 (%.1f%%)", tj$var2[1]),
       title = "{closest_state}",
       subtitle = "12 ponds in composition space (√Sørensen); grey lines: full trajectories",
       caption = "2021-22: one effort-matched draw. Data: Campo Grande pond surveys.") +
  transition_states(season_lab, transition_length = 2, state_length = 2, wrap = FALSE) +
  ease_aes("cubic-in-out")
anim <- animate(p, nframes = n_frames, fps = fps, width = width_px, height = height_px, res = res_dpi,
                renderer = gifski_renderer(loop = TRUE), end_pause = 20)
gif_path <- file.path(out, "anim_trajectories.gif")
anim_save(gif_path, anim)
stamp("💾", gif_path, sprintf("(%.1f MB)", file.size(gif_path) / 1e6))

# 3. 🗺️ Richness on the map ----
# ==============================================================================
# The 12 core ponds are those in pair 2018-19 → 2023-24 (sampled in all three seasons).
tb <- read_csv(here("data", "derived", "temporal_beta_draws.csv"), show_col_types = FALSE)
core <- tb |> filter(pair == "2018-19 → 2023-24") |> distinct(marcos, S1, S2)
rich <- bind_rows(
  core |> transmute(marcos, season = "2018-19", S = S1),
  tb |> filter(pair == "2018-19 → 2021-22", marcos %in% core$marcos) |>
    group_by(marcos) |> summarise(S = median(S2), .groups = "drop") |> mutate(season = "2021-22"),
  core |> transmute(marcos, season = "2023-24", S = S2)
) |>
  mutate(season_lab = factor(season_lab[season], levels = season_lab))
stamp("🐸 Richness rows:", nrow(rich), "| ponds:", n_distinct(rich$marcos), "| NA:", sum(is.na(rich$S)),
      "| median S by season:", paste(tapply(rich$S, rich$season, median), collapse = " / "))
stopifnot(nrow(rich) == 3 * nrow(core), !anyNA(rich$S))

cov <- read_csv(here("data", "derived", "pond_covariates.csv"), show_col_types = FALSE)
xy <- read.delim(here("data", "raw", "leandro_2023", "ponds_coord.txt")) |>
  filter(str_detect(Ponds, "_cg$")) |>
  inner_join(cov |> select(leandro, marcos), by = c(Ponds = "leandro")) |>
  filter(marcos %in% core$marcos) |>
  st_as_sf(coords = c("lon", "lat"), crs = 4326) |>
  st_transform(crs_utm)
stamp("📍 Core ponds with coordinates:", nrow(xy), "of", nrow(core), "| CRS:", st_crs(xy)$epsg)
stopifnot(nrow(xy) == nrow(core))
rich_xy <- rich |>
  left_join(xy |> mutate(x = st_coordinates(geometry)[, 1], y = st_coordinates(geometry)[, 2]) |>
              st_drop_geometry() |> select(marcos, x, y), by = "marcos")

ext <- st_as_sfc(st_bbox(xy)) |> st_buffer(map_buffer, endCapStyle = "SQUARE")
tiles <- get_tiles(ext, provider = basemap, crop = TRUE, project = TRUE,
                   cachedir = here("data", "derived", "basemap_tiles"))
grey <- 0.30 * tiles[[1]] + 0.59 * tiles[[2]] + 0.11 * tiles[[3]]
grey <- 255 - (255 - grey) * map_fade
tiles <- c(grey, grey, grey)
names(tiles) <- c("red", "green", "blue")

# Richness is a magnitude: one sequential hue, light → dark, plus size, plus the number itself.
pr <- ggplot(rich_xy, aes(x, y, group = marcos)) +
  geom_spatraster_rgb(data = tiles, maxcell = Inf) +
  geom_point(aes(size = S, fill = S), shape = 21, colour = "grey15", stroke = 0.6, alpha = 0.95) +
  geom_text(aes(label = round(S)), size = 4, fontface = "bold", nudge_x = 650, hjust = 0) +
  scale_fill_gradient(low = "#fde0c5", high = "#b4370f", limits = range(rich$S), name = "Species\nrichness") +
  scale_size_area(max_size = 14, limits = c(0, max(rich$S)), guide = "none") +
  coord_sf(crs = crs_utm, datum = NA, expand = FALSE) +
  theme_void(base_size = 14) +
  theme(plot.title = element_text(face = "bold", size = 18, margin = margin(b = 10)), legend.position = "right",
        plot.title.position = "plot", plot.caption.position = "plot",
        plot.caption = element_text(hjust = 0, colour = "grey35"), plot.margin = margin(10, 10, 10, 10)) +
  labs(title = "{closest_state}",
       caption = paste0("Observed species richness in the 12 ponds sampled in all three seasons.\n2021-22: median over 999 effort-matched draws. Map tiles ", get_credit(basemap))) +
  transition_states(season_lab, transition_length = 2, state_length = 3, wrap = FALSE) +
  ease_aes("cubic-in-out")
anim_r <- animate(pr, nframes = n_frames, fps = fps, width = 820, height = 1000, res = res_dpi,
                  renderer = gifski_renderer(loop = TRUE), end_pause = 20)
gif_r <- file.path(out, "anim_richness.gif")
anim_save(gif_r, anim_r)
stamp("💾", gif_r, sprintf("(%.1f MB)", file.size(gif_r) / 1e6))
