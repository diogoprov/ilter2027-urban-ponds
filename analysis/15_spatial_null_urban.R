# 15_spatial_null_urban.R
# ==============================================================================
# 🐸 Purpose: test whether temporal change of the 12 core ponds is associated
#    with urban cover once the spatial structure of urban cover is kept.
#    If urban cover is spatially clustered (less urban ponds at the city edges),
#    a free permutation of ponds treats clustered values as independent and can
#    give a p value that is too low; section 2 checks whether it is. Here urban cover is replaced by spatial surrogates
#    (comdynamite::env_surrogates; Viladomat et al. 2014, doi:10.1111/biom.12139):
#    values with the same spatial autocorrelation as the observed ones but no
#    relation to the communities. The statistic is Spearman's rho between urban
#    cover and each response; p values are two-sided.
#      Responses (per pond):
#        D_2018_2023 : Sørensen dissimilarity 2018-19 vs 2023-24 (02, single draw)
#        path        : trajectory path length in √Sørensen space (07, median of draws)
#      (07's net change 2018 → 2023 is √D, so its rank correlation equals D's and it is not repeated)
#        rich_gain   : species gained, S(2023-24) − S(2018-19) (02)
#      Nulls: "parametric" (site permutations that follow a Gaussian field with
#      the fitted exponential range; keeps the observed values), "variogram"
#      (smoothed permutations matched to the variogram), and free permutations.
#    ⚠️ The validation of env_surrogates used 280–400 sites; with 12 ponds the
#    fitted range is poorly determined, so these p values are a robustness check,
#    not a new test with known error rates.
# Inputs : data/derived/{temporal_beta_draws,trajectory_metrics,pond_covariates}.csv,
#          data/raw/leandro_2023/ponds_coord.txt
# Outputs: data/derived/spatial_null_urban.csv (one row per response × null),
#          data/derived/spatial_null_urban_draws.csv (null rho per draw)
# ==============================================================================

# ⚙️ Settings ----
# ==============================================================================
n_null <- 999        # surrogates per method (parametric fits a field per draw; 999 keeps the run short)
seed   <- 20261211   # fixed so null distributions are reproducible
crs_utm <- 31981     # SIRGAS 2000 / UTM 21S, metres; distances for the surrogates

suppressPackageStartupMessages({
  library(tidyverse)
  library(sf)
  library(comdynamite)
  library(here)
})
stamp <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"), "|", ..., "\n")
der <- here("data", "derived")
stamp("📦 comdynamite", as.character(packageVersion("comdynamite")))

# 1. 📥 Responses and urban cover ----
# ==============================================================================
tb <- read_csv(file.path(der, "temporal_beta_draws.csv"), show_col_types = FALSE) |>
  filter(pair == "2018-19 → 2023-24") |>
  transmute(marcos, D_2018_2023 = D, rich_gain = S2 - S1)
tm <- read_csv(file.path(der, "trajectory_metrics.csv"), show_col_types = FALSE) |>
  select(marcos, path)
cov <- read_csv(file.path(der, "pond_covariates.csv"), show_col_types = FALSE) |>
  select(marcos, leandro, urb_2022)
xy <- read.delim(here("data", "raw", "leandro_2023", "ponds_coord.txt")) |>
  st_as_sf(coords = c("lon", "lat"), crs = 4326) |>
  st_transform(crs_utm)
xy <- tibble(leandro = xy$Ponds, x = st_coordinates(xy)[, 1], y = st_coordinates(xy)[, 2])

ponds <- tb |>
  inner_join(tm, by = "marcos") |>
  inner_join(cov, by = "marcos") |>
  inner_join(xy, by = "leandro") |>
  arrange(marcos)
stamp("📥 Ponds:", nrow(ponds), "| NA per column:",
      paste(names(ponds), colSums(is.na(ponds)), sep = "=", collapse = " "))
stopifnot(nrow(ponds) == 12, !anyNA(ponds))
responses <- c("D_2018_2023", "path", "rich_gain")
coords <- as.matrix(ponds[, c("x", "y")]) / 1000   # km, so the fitted range reads in km
stamp("📏 Pond distances (km): min", round(min(dist(coords)), 2), "| median", round(median(dist(coords)), 2),
      "| max", round(max(dist(coords)), 2))

# 2. 🎲 Null urban cover ----
# ==============================================================================
set.seed(seed)
urb <- matrix(ponds$urb_2022, ncol = 1, dimnames = list(NULL, "urb_2022"))
nulls <- list(
  parametric = env_surrogates(urb, coords, n = n_null, method = "parametric"),
  variogram  = env_surrogates(urb, coords, n = n_null, method = "variogram"),
  free       = replicate(n_null, urb[sample(nrow(urb)), , drop = FALSE], simplify = FALSE)
)
# Do the surrogates keep the spatial pattern? Mantel-type check: correlation between
# |Δurban| and distance, observed vs the mean over surrogates of each method.
dd <- as.vector(dist(coords))
dist_cor <- function(u) cor(as.vector(dist(u)), dd, method = "spearman")
stamp("🧭 cor(|Δurban|, distance): observed", round(dist_cor(urb), 2), "|",
      paste(names(nulls), sapply(nulls, \(l) round(mean(sapply(l, dist_cor)), 2)), sep = " ", collapse = " | "))

# 3. 📐 Observed vs null rho ----
# ==============================================================================
null_rho <- imap(nulls, \(l, meth) map(l, \(u) sapply(responses, \(r) cor(u[, 1], ponds[[r]], method = "spearman"))) |>
                   bind_rows() |>
                   mutate(method = meth, draw = row_number())) |>
  bind_rows() |>
  pivot_longer(all_of(responses), names_to = "response", values_to = "rho")
obs <- tibble(response = responses,
              rho_obs = sapply(responses, \(r) cor(ponds$urb_2022, ponds[[r]], method = "spearman")))
res <- null_rho |>
  left_join(obs, by = "response") |>
  group_by(response, method) |>
  summarise(rho_obs = first(rho_obs),
            null_lo = quantile(rho, 0.025, na.rm = TRUE), null_hi = quantile(rho, 0.975, na.rm = TRUE),
            # two-sided, counting the observed value as one draw
            p = (sum(abs(rho) >= abs(first(rho_obs)) - 1e-12, na.rm = TRUE) + 1) / (sum(!is.na(rho)) + 1),
            n_null = sum(!is.na(rho)), .groups = "drop") |>
  mutate(across(c(rho_obs, null_lo, null_hi), \(v) round(v, 3)), p = round(p, 3),
         method = factor(method, levels = names(nulls))) |>
  arrange(response, method)
print(res, n = Inf)

write_csv(res, file.path(der, "spatial_null_urban.csv"))
write_csv(null_rho, file.path(der, "spatial_null_urban_draws.csv"))
stamp("💾 spatial_null_urban.csv,", "spatial_null_urban_draws.csv (", nrow(null_rho), "rows )")
# RUN LOG 2026-12-11 17:25 America/Campo_Grande: 12 ponds, 0 NA; distances 1.7–26.6 km. Urban cover shows no
#   spatial structure among the core ponds (Spearman cor(|Δurban|, distance) = −0.01; surrogates 0.14–0.21).
#   rho with urban cover: D +0.13 (p 0.61–0.71), path −0.36 (p 0.20–0.25), richness gain −0.37 (p 0.12–0.21),
#   same conclusion under all three nulls. Possibly stale if inputs change.
