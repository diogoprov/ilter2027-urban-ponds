# 07_trajectories.R
# ==============================================================================
# 🐸 Purpose: community trajectory analysis (De Cáceres et al. 2019, Ecol.
#    Monogr. 89:e01350, doi:10.1002/ecm.1350; Sturbois et al. 2021, Ecol.
#    Model. 440:109400, doi:10.1016/j.ecolmodel.2020.109400; R package ecotraj)
#    of the 12 core ponds over three seasons, in √Sørensen space.
#    Per pond: segment lengths (2018→21, 21→23), path length, net change
#    (2018→23), directionality and the angle between segments. A path much
#    longer than the net change means the 2021-22 composition departed and then
#    returned, i.e. a season-specific excursion rather than a trend.
# Inputs : data/derived/{pa_long.csv, marcos_draws.rds, crosswalk.csv,
#                        pond_covariates.csv, pcoa_scores_median_draw.csv}
# Outputs: data/derived/trajectory_metrics_draws.csv, trajectory_metrics.csv,
#          trajectory_summary.csv, trajectory_pcoa.csv (median draw, for the figure)
# ==============================================================================

# ⚙️ Settings ----
# ==============================================================================
n_draws <- 199   # Marcos 2-visit draws (as in 02/03)

suppressPackageStartupMessages({
  library(tidyverse)
  library(vegan)
  library(ecotraj)
  library(here)
})
stamp <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"), "|", ..., "\n")

# 📁 Paths ----
# ==============================================================================
der <- here("data", "derived")

# 1. 📥 Data ----
# ==============================================================================
xw   <- read_csv(file.path(der, "crosswalk.csv"), show_col_types = FALSE)
core <- sort(xw$marcos[xw$n_seasons == 3])
pa   <- read_csv(file.path(der, "pa_long.csv"), show_col_types = FALSE)
taxa <- sort(unique(pa$taxon))
mat <- function(s) pa |> filter(season == s, marcos %in% core) |> select(-season) |>
  complete(marcos, taxon = taxa, fill = list(pa = 0)) |>
  pivot_wider(names_from = taxon, values_from = pa) |>
  column_to_rownames("marcos") |> as.matrix() |> (\(m) m[core, taxa])()
m18 <- mat("2018-19"); m23 <- mat("2023-24")
all_draws <- readRDS(file.path(der, "marcos_draws.rds"))
pcoa_draw <- read_csv(file.path(der, "pcoa_scores_median_draw.csv"), show_col_types = FALSE)$draw[1]  # chosen in 03
urb <- read_csv(file.path(der, "pond_covariates.csv"), show_col_types = FALSE) |> select(marcos, urb_2022)
stamp("📥 Core ponds:", length(core), "| draws:", n_draws, "| figure draw:", pcoa_draw)

traj_of <- function(m21) {
  x <- rbind(m18, m21[core, taxa], m23)
  d <- sqrt(vegdist(x, method = "bray", binary = TRUE))  # √Sørensen is Euclidean-embeddable
  defineTrajectories(d, sites = rep(core, 3), surveys = rep(1:3, each = length(core)))
}

# 2. 📏 Trajectory metrics over Marcos draws ----
# ==============================================================================
metrics <- map_dfr(seq_len(n_draws), \(k) {
  tr <- traj_of(all_draws[[k]])
  len <- trajectoryLengths(tr)
  net <- trajectoryLengths(tr, relativeToInitial = TRUE)  # distance of each survey from the first
  tibble(marcos = rownames(len), draw = k,
         seg_2018_2021 = len$S1, seg_2021_2023 = len$S2, path = len$Path,
         net_2018_2023 = net[, ncol(net) - 1],
         directionality = trajectoryDirectionality(tr),
         angle_deg = trajectoryMetrics(tr)$mean_angle)
})
stopifnot(all(abs(metrics$net_2018_2023 - metrics$net_2018_2023[metrics$draw == 1][match(metrics$marcos, core)]) < 1e-12))  # 2018→23 does not depend on the Marcos draw
# Directionality and angle are undefined (NA, not applicable) when a segment has
# length 0, i.e. identical composition in consecutive seasons
stamp("📏 Undefined angle/directionality (zero-length segment):", sum(is.na(metrics$angle_deg)), "of", nrow(metrics))
write_csv(metrics, file.path(der, "trajectory_metrics_draws.csv"))

per_pond <- metrics |>
  group_by(marcos) |>
  summarise(across(seg_2018_2021:angle_deg, \(x) median(x, na.rm = TRUE))) |>
  mutate(straightness = net_2018_2023 / path) |>   # 1 = straight trend, << 1 = out and back
  left_join(urb, by = "marcos")
write_csv(per_pond, file.path(der, "trajectory_metrics.csv"))

# 3. 📊 Summary across ponds, and relation with urban cover ----
# ==============================================================================
by_draw <- metrics |>
  mutate(straightness = net_2018_2023 / path) |>
  left_join(urb, by = "marcos") |>
  group_by(draw) |>
  summarise(seg1 = mean(seg_2018_2021), seg2 = mean(seg_2021_2023), net = mean(net_2018_2023),
            straightness = mean(straightness), directionality = mean(directionality, na.rm = TRUE),
            prop_seg1_longer = mean(seg_2018_2021 > seg_2021_2023),
            rho_path_urb = cor(path, urb_2022, method = "spearman"),
            rho_net_urb = cor(net_2018_2023, urb_2022, method = "spearman"))
traj_sum <- by_draw |>
  pivot_longer(-draw) |>
  group_by(metric = name) |>
  summarise(median = median(value), lo = quantile(value, 0.025), hi = quantile(value, 0.975))
print(traj_sum |> mutate(across(where(is.numeric), \(x) round(x, 3))))
write_csv(traj_sum, file.path(der, "trajectory_summary.csv"))

# 4. 🗺️ Ordination of the figure draw (same draw as the PCoA of 03) ----
# ==============================================================================
tr <- traj_of(all_draws[[pcoa_draw]])
pc <- cmdscale(tr$d, k = 2, eig = TRUE)
var_expl <- round(100 * pc$eig[1:2] / sum(pc$eig[pc$eig > 0]), 1)
tibble(marcos = rep(core, 3), season = rep(c("2018-19", "2021-22", "2023-24"), each = length(core)),
       PCo1 = pc$points[, 1], PCo2 = pc$points[, 2], draw = pcoa_draw,
       var1 = var_expl[1], var2 = var_expl[2]) |>
  left_join(urb, by = "marcos") |>
  write_csv(file.path(der, "trajectory_pcoa.csv"))
stamp("🗺️ Trajectory PCoA axes:", var_expl[1], "%,", var_expl[2], "%")
stamp("✅ Done")
