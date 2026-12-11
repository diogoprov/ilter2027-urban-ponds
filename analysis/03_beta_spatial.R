# 03_beta_spatial.R
# ==============================================================================
# 🐸 Purpose: spatial (among-pond) beta diversity in each breeding season, on
#    the 12 ponds sampled in all three seasons. Asks whether communities were
#    more homogeneous in El Niño seasons (2018-19, 2023-24) than in the La Niña
#    season (2021-22): multi-site Sørensen and its turnover/nestedness parts
#    (Baselga 2010), dispersion around the season centroid (PERMDISP), and a
#    PERMANOVA of season with permutations restricted within ponds.
# Inputs : data/derived/{pa_long.csv, marcos_draws.rds, crosswalk.csv}
# Outputs: data/derived/spatial_beta_draws.csv     season x draw (multi-site)
#          data/derived/dispersion_draws.csv       pond x season x draw
#          data/derived/permanova_draws.csv        draw-level PERMANOVA / PERMDISP
#          data/derived/pcoa_scores_median_draw.csv ordination for the poster
# ==============================================================================

# ⚙️ Settings ----
# ==============================================================================
n_test_draws <- 199   # Marcos draws used for PERMANOVA/PERMDISP tests
nperm        <- 999   # permutations per test
seed         <- 20261211

suppressPackageStartupMessages({
  library(tidyverse)
  library(betapart)
  library(vegan)
  library(here)
})
stamp <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"), "|", ..., "\n")
out <- here("data", "derived")

# 1. 📥 Core ponds and matrices ----
# ==============================================================================
pa_long      <- read_csv(file.path(out, "pa_long.csv"), show_col_types = FALSE)
marcos_draws <- readRDS(file.path(out, "marcos_draws.rds"))
crosswalk    <- read_csv(file.path(out, "crosswalk.csv"), show_col_types = FALSE)
core  <- crosswalk |> filter(n_seasons == 3) |> pull(marcos) |> sort()
taxa_all <- colnames(marcos_draws[[1]])
stamp("🐸 Core ponds:", length(core))

to_matrix <- function(df) {
  df |>
    select(marcos, taxon, pa) |>
    complete(marcos, taxon = taxa_all, fill = list(pa = 0L)) |>
    pivot_wider(names_from = taxon, values_from = pa) |>
    column_to_rownames("marcos") |> as.matrix()
}
m2018 <- to_matrix(filter(pa_long, season == "2018-19"))[core, ]
m2023 <- to_matrix(filter(pa_long, season == "2023-24"))[core, ]

# 2. 🧮 Multi-site beta per season ----
# ==============================================================================
multi <- function(m) unlist(beta.multi(m, index.family = "sorensen"))
fixed <- bind_rows(
  tibble(season = "2018-19", draw = 1, !!!as.list(multi(m2018)), gamma = sum(colSums(m2018) > 0), alpha = mean(rowSums(m2018))),
  tibble(season = "2023-24", draw = 1, !!!as.list(multi(m2023)), gamma = sum(colSums(m2023) > 0), alpha = mean(rowSums(m2023)))
)
marcos_multi <- map_dfr(seq_along(marcos_draws), \(k) {
  m <- marcos_draws[[k]][core, ]
  tibble(season = "2021-22", draw = k, !!!as.list(multi(m)), gamma = sum(colSums(m) > 0), alpha = mean(rowSums(m)))
})
spatial <- bind_rows(fixed, marcos_multi)
write_csv(spatial, file.path(out, "spatial_beta_draws.csv"))
spatial |>
  group_by(season) |>
  summarise(across(c(alpha, gamma, beta.SOR, beta.SIM, beta.SNE),
                   \(x) sprintf("%.2f [%.2f–%.2f]", median(x), quantile(x, .025), quantile(x, .975)))) |>
  print(width = 200)

# 3. 🧪 PERMANOVA (season, blocked by pond) and PERMDISP per draw ----
# ==============================================================================
# Ponds with no detection in a season would give undefined Sørensen; check first
stopifnot(all(rowSums(m2018) > 0), all(rowSums(m2023) > 0))
set.seed(seed)
tests <- map(seq_len(n_test_draws), \(k) {
  m21 <- marcos_draws[[k]][core, ]
  stopifnot(all(rowSums(m21) > 0))
  Y <- rbind(m2018, m21, m2023)
  meta <- tibble(marcos = rep(core, 3), season = factor(rep(c("2018-19", "2021-22", "2023-24"), each = length(core))))
  d <- vegdist(Y, method = "bray", binary = TRUE)   # binary Bray-Curtis = Sørensen
  perm <- adonis2(d ~ season, data = meta, permutations = how(nperm = nperm, blocks = meta$marcos))
  disp <- betadisper(d, meta$season, type = "centroid")
  pdisp <- permutest(disp, permutations = nperm)
  list(
    summary = tibble(draw = k, R2_season = perm$R2[1], F_season = perm$F[1], p_season = perm$`Pr(>F)`[1],
                     F_disp = pdisp$tab$F[1], p_disp = pdisp$tab$`Pr(>F)`[1]),
    disp = meta |> mutate(dist_centroid = disp$distances, draw = k)
  )
})
perm_tbl <- map_dfr(tests, "summary")
disp_tbl <- map_dfr(tests, "disp")
write_csv(perm_tbl, file.path(out, "permanova_draws.csv"))
write_csv(disp_tbl, file.path(out, "dispersion_draws.csv"))
perm_tbl |>
  summarise(R2_season = median(R2_season), share_p_season_05 = mean(p_season < 0.05), p_season_median = median(p_season),
            share_p_disp_05 = mean(p_disp < 0.05), p_disp_median = median(p_disp)) |>
  print()
disp_tbl |> group_by(season, draw) |> summarise(m = mean(dist_centroid), .groups = "drop") |>
  group_by(season) |> summarise(dispersion = sprintf("%.3f [%.3f–%.3f]", median(m), quantile(m, .025), quantile(m, .975))) |>
  print()

# 4. 🗺️ PCoA of one representative draw (median multi-site βSOR) for the poster ----
# ==============================================================================
rep_draw <- marcos_multi |> slice_min(abs(beta.SOR - median(beta.SOR)), n = 1, with_ties = FALSE) |> pull(draw)
Y <- rbind(m2018, marcos_draws[[rep_draw]][core, ], m2023)
d <- vegdist(Y, method = "bray", binary = TRUE)
pc <- cmdscale(sqrt(d), k = 2, eig = TRUE)   # sqrt makes Sørensen Euclidean, avoiding negative eigenvalues
var_expl <- round(100 * pc$eig[1:2] / sum(pc$eig[pc$eig > 0]), 1)
tibble(marcos = rep(core, 3), season = rep(c("2018-19", "2021-22", "2023-24"), each = length(core)),
       PCo1 = pc$points[, 1], PCo2 = pc$points[, 2], draw = rep_draw,
       var1 = var_expl[1], var2 = var_expl[2]) |>
  write_csv(file.path(out, "pcoa_scores_median_draw.csv"))
stamp("🗺️ PCoA on draw", rep_draw, "| variance explained:", paste(var_expl, collapse = ", "))
stamp("✅ Done")
