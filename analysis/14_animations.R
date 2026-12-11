# 14_animations.R
# ==============================================================================
# 🐸 Purpose: animated figure for the poster website (reached by QR code).
#    anim_trajectories.gif : the 12 core ponds moving through composition space
#      (PCoA of √Sørensen, the trajectory space of 07_trajectories.R) from
#      2018-19 to 2021-22 to 2023-24, coloured by urban cover, with fading trails.
#    The 2021-22 position is one effort-matched draw (the figure draw of 07), so
#    the animation illustrates trajectories; inference is in 02–07.
# Inputs : data/derived/trajectory_pcoa.csv
# Outputs: figures/web/anim_trajectories.gif
# ==============================================================================

# ⚙️ Settings ----
# ==============================================================================
width_px  <- 1100
height_px <- 900
res_dpi   <- 110   # text scale in the GIF
fps       <- 20
n_frames  <- 120   # ~6 s per loop
seed      <- 20261211  # gifski/gganimate are deterministic; kept for symmetry with other scripts
season_lab <- c("2018-19" = "2018-19 · weak El Niño", "2021-22" = "2021-22 · La Niña", "2023-24" = "2023-24 · strong El Niño")

suppressPackageStartupMessages({
  library(tidyverse)
  library(gganimate)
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
