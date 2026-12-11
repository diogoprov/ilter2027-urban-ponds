# 05_coverage.R
# ==============================================================================
# 🐸 Purpose: diversity standardised by sample coverage, so that seasons are
#    compared at the same completeness rather than the same raw effort.
#    1. Gamma diversity of the 12 core ponds per season, incidence-based with
#       ponds as sampling units (Hill numbers q = 0, 1, 2; Chao et al. 2021,
#       MEE 12:1926, doi:10.1111/2041-210X.13682; iNEXT.3D). Pond incidence is
#       the one quantity all three surveys share.
#    2. Alpha diversity per pond at a common coverage, abundance-based, for the
#       two surveys with counts (Carol 2018, Leandro 2023-24).
#    3. Coverage-standardised beta, beta_C = gamma(C) / mean alpha(C) (Engel et
#       al. 2021, Ecosphere 12:e03745, doi:10.1002/ecs2.3745), for the same two
#       surveys. Implemented here with iNEXT.3D, not with the betaC package
#       (not on CRAN); the target coverage rule is ours (see Settings).
# Inputs : data/derived/{pa_long.csv, abund_long.csv, marcos_draws.rds, crosswalk.csv}
# Outputs: data/derived/coverage_gamma.csv, coverage_alpha.csv, coverage_betaC.csv
# ==============================================================================

# ⚙️ Settings ----
# ==============================================================================
n_marcos_draws <- 199   # Marcos 2-visit draws used for 2021-22 (as in 02/03)
nboot          <- 200   # bootstrap replicates for single-matrix seasons
seed           <- 20261211
q_orders       <- c(0, 1, 2)
# Target coverage: the smallest coverage any compared sample reaches at twice
# its size (the extrapolation limit recommended for iNEXT), so that no estimate
# extrapolates beyond 2x the observed sample.

suppressPackageStartupMessages({
  library(tidyverse)
  library(iNEXT.3D)
  library(here)
})
stamp <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"), "|", ..., "\n")

# 📁 Paths ----
# ==============================================================================
der <- here("data", "derived")

# 1. 📥 Data ----
# ==============================================================================
xw   <- read_csv(file.path(der, "crosswalk.csv"), show_col_types = FALSE)
core <- xw$marcos[xw$n_seasons == 3]
pa   <- read_csv(file.path(der, "pa_long.csv"), show_col_types = FALSE) |> filter(marcos %in% core)
ab   <- read_csv(file.path(der, "abund_long.csv"), show_col_types = FALSE) |> filter(marcos %in% core)
set.seed(seed)  # bootstrap and draw selection
marcos_draws <- readRDS(file.path(der, "marcos_draws.rds"))
marcos_draws <- marcos_draws[seq_len(n_marcos_draws)]
stamp("📥 Core ponds:", length(core))

# incidence frequency vector: number of ponds, then occupied-pond counts per taxon
inc_freq <- function(m) { f <- colSums(m > 0); c(nrow(m), f[f > 0]) }
pa_mat <- function(s) pa |> filter(season == s) |>
  pivot_wider(names_from = taxon, values_from = pa) |> column_to_rownames("marcos") |> as.matrix()

# 2. 🌐 Gamma diversity, incidence-based, at a common coverage ----
# ==============================================================================
inc <- c(list(`2018-19` = inc_freq(pa_mat("2018-19")), `2023-24` = inc_freq(pa_mat("2023-24"))),
         setNames(map(marcos_draws, \(m) inc_freq(m[core, ])), paste0("2021-22#", seq_len(n_marcos_draws))))
info <- DataInfo3D(inc, datatype = "incidence_freq")
C_gamma <- min(info$`SC(2T)`)
stamp("🌐 Observed pond-incidence coverage: 2018", round(info$`SC(T)`[1], 3), "| 2023-24", round(info$`SC(T)`[2], 3),
      "| 2021-22 median", round(median(info$`SC(T)`[-(1:2)]), 3), "| target C =", round(C_gamma, 3))

gamma_single <- estimate3D(inc[1:2], diversity = "TD", q = q_orders, datatype = "incidence_freq",
                           base = "coverage", level = C_gamma, nboot = nboot) |>
  transmute(season = Assemblage, q = Order.q, SC, qTD, lo = qTD.LCL, hi = qTD.UCL)
gamma_marcos <- estimate3D(inc[-(1:2)], diversity = "TD", q = q_orders, datatype = "incidence_freq",
                           base = "coverage", level = C_gamma, nboot = 0) |>
  group_by(q = Order.q) |>
  # spread across draws = uncertainty from which 2 visits were kept
  summarise(SC = first(SC), lo = quantile(qTD, 0.025), hi = quantile(qTD, 0.975), qTD = median(qTD)) |>
  mutate(season = "2021-22")
gamma <- bind_rows(gamma_single, gamma_marcos) |>
  mutate(obs_coverage = c(info$`SC(T)`[1:2], median(info$`SC(T)`[-(1:2)]))[match(season, c("2018-19", "2023-24", "2021-22"))]) |>
  arrange(q, season)
print(gamma |> mutate(across(where(is.numeric), \(x) round(x, 2))))
write_csv(gamma, file.path(der, "coverage_gamma.csv"))

# 3. 🔍 Alpha diversity per pond, abundance-based (Carol vs Leandro) ----
# ==============================================================================
ab_list <- ab |>
  filter(abund > 0) |>
  group_by(season, marcos) |>
  summarise(v = list(abund), n = sum(abund), .groups = "drop") |>
  mutate(id = paste(season, marcos, sep = "|"))
ab_info <- DataInfo3D(setNames(ab_list$v, ab_list$id), datatype = "abundance")
# ponds with one individual or one species have no defined coverage curve;
# they are reported but dropped from the coverage comparison
usable <- ab_info |> filter(n > 1, S.obs > 1)
C_alpha <- min(usable$`SC(2n)`)
stamp("🔍 Pond samples:", nrow(ab_info), "| usable:", nrow(usable), "| n range", paste(range(ab_info$n), collapse = "-"),
      "| target C =", round(C_alpha, 3))
# iNEXT::estimateD (same estimators) is used for ponds, because estimate3D refuses
# samples with fewer than 5 species, which would drop the poorest ponds
alpha <- iNEXT::estimateD(setNames(ab_list$v, ab_list$id)[usable$Assemblage], q = q_orders,
                          datatype = "abundance", base = "coverage", level = C_alpha, nboot = 0) |>
  separate(Assemblage, c("season", "marcos"), sep = "\\|") |>
  transmute(season, marcos, q = Order.q, SC, m, qTD = qD)
paired <- alpha |>
  select(season, marcos, q, qTD) |>
  pivot_wider(names_from = season, values_from = qTD) |>
  filter(!is.na(`2018-19`), !is.na(`2023-24`)) |>
  mutate(change = `2023-24` - `2018-19`)
alpha_tab <- paired |>
  group_by(q) |>
  summarise(n_ponds = n(), median_2018 = median(`2018-19`), median_2023 = median(`2023-24`),
            median_change = median(change), prop_increase = mean(change > 0),
            wilcoxon_p = wilcox.test(`2023-24`, `2018-19`, paired = TRUE, exact = FALSE)$p.value)
print(alpha_tab |> mutate(across(where(is.numeric), \(x) round(x, 3))))
write_csv(left_join(alpha, ab_info |> select(Assemblage, n, S.obs, `SC(n)`) |>
                      separate(Assemblage, c("season", "marcos"), sep = "\\|"), by = c("season", "marcos")),
          file.path(der, "coverage_alpha.csv"))

# 4. 🧩 beta_C: gamma(C) / mean alpha(C), Carol vs Leandro ----
# ==============================================================================
# same ponds in both seasons, so gamma is the pool of the same sites
both <- ab_list |> filter(id %in% usable$Assemblage) |> count(marcos) |> filter(n == 2) |> pull(marcos)
betaC <- map_dfr(c("2018-19", "2023-24"), \(s) {
  ponds <- ab_list |> filter(season == s, marcos %in% both)
  pool  <- ab |> filter(season == s, marcos %in% ponds$marcos) |> group_by(taxon) |>
    summarise(abund = sum(abund)) |> filter(abund > 0) |> pull(abund)
  g <- iNEXT::estimateD(list(gamma = pool), q = 0, datatype = "abundance", base = "coverage", level = C_alpha, nboot = 0)$qD
  a <- alpha |> filter(season == s, q == 0, marcos %in% ponds$marcos) |> pull(qTD)
  tibble(season = s, n_ponds = length(a), C = C_alpha, gamma_C = g, alpha_C = mean(a), beta_C = g / mean(a),
         beta_obs = length(pool) / mean(ponds$v |> map_int(length)))  # Whittaker's beta, raw counts
})
print(betaC |> mutate(across(where(is.numeric), \(x) round(x, 3))))
write_csv(betaC, file.path(der, "coverage_betaC.csv"))
stamp("✅ Done")
