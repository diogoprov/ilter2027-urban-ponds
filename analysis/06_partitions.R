# 06_partitions.R
# ==============================================================================
# 🐸 Purpose: partitions of beta diversity across space and time, 12 core ponds.
#    1. Change in spatial beta diversity between seasons split into
#       homogenization and differentiation caused by local extinctions and
#       colonizations (Tatsumi et al. 2021, Ecol. Lett. 24:1063,
#       doi:10.1111/ele.13720; abundance version Tatsumi et al. 2022, MEE
#       13:2042, doi:10.1111/2041-210X.13921; R package ecopart, GitHub
#       communityecologist/ecopart). Multi-site Whittaker's beta.
#    2. The same within more and less urban ponds (urban homogenization).
#    3. Species-level contributions (for the traits step).
#    4. Total beta diversity of the pond x season design split into space,
#       time and space-x-time components (Khattar et al. 2021, Ecography
#       44:1391, doi:10.1111/ecog.05726), with a null model that shuffles each
#       species' occurrences among seasons within each pond.
# Inputs : data/derived/{pa_long.csv, abund_long.csv, marcos_draws.rds,
#                        crosswalk.csv, pond_covariates.csv}; R/khattar_bd_partition.R
# Outputs: data/derived/ecopart_draws.csv, ecopart_summary.csv,
#          ecopart_urban_summary.csv, ecopart_species.csv,
#          khattar_draws.csv, khattar_summary.csv
# ==============================================================================

# ⚙️ Settings ----
# ==============================================================================
n_draws    <- 199   # Marcos 2-visit draws (as in 02/03)
n_kh_draws <- 49    # draws for the Khattar partition (slower, pairwise loop)
n_null     <- 99    # null matrices per draw for the Khattar partition
seed       <- 20261211

suppressPackageStartupMessages({
  library(tidyverse)
  library(ecopart)
  library(adespatial)  # beta.div.comp, used by BD_partition
  library(here)
})
source(here("R", "khattar_bd_partition.R"))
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
m18 <- mat("2018-19")
m23 <- mat("2023-24")
draws <- readRDS(file.path(der, "marcos_draws.rds"))[seq_len(n_draws)] |>
  map(\(m) m[core, taxa])
urb <- read_csv(file.path(der, "pond_covariates.csv"), show_col_types = FALSE) |>
  filter(marcos %in% core) |>
  mutate(urban_group = if_else(urb_2022 > median(urb_2022), "more urban", "less urban"))
stamp("📥 Core ponds:", length(core), "| taxa:", length(taxa),
      "| urban split at", round(median(urb$urb_2022), 1), "% urban cover")

# 2. 🔀 Homogenization / differentiation (ecopart, Whittaker's beta) ----
# ==============================================================================
part <- function(d1, d2, ponds = core) {
  d1 <- d1[ponds, , drop = FALSE]; d2 <- d2[ponds, , drop = FALSE]
  keep <- colSums(d1) + colSums(d2) > 0  # species absent from both times add nothing
  four <- ecopart.multi(d1[, keep], d2[, keep], index = "whittaker", components = "four")
  tibble(component = names(four), value = unname(four))
}
run_pairs <- function(ponds = core) bind_rows(
  imap_dfr(draws, \(m, k) part(m18, m, ponds) |> mutate(pair = "2018-19 → 2021-22", draw = k)),
  imap_dfr(draws, \(m, k) part(m, m23, ponds) |> mutate(pair = "2021-22 → 2023-24", draw = k)),
  part(m18, m23, ponds) |> mutate(pair = "2018-19 → 2023-24", draw = NA_integer_)
)
summ <- function(x) x |>
  group_by(pair, component) |>
  summarise(median = median(value), lo = quantile(value, 0.025), hi = quantile(value, 0.975), .groups = "drop")

ep <- run_pairs()
# total change in Whittaker's beta = sum of the four components (negative = homogenization)
ep <- bind_rows(ep, ep |> group_by(pair, draw) |> summarise(value = sum(value), .groups = "drop") |>
                  mutate(component = "Total change"))
write_csv(ep, file.path(der, "ecopart_draws.csv"))
ep_sum <- summ(ep)
print(ep_sum |> mutate(across(where(is.numeric), \(x) round(x, 3))), n = Inf)
write_csv(ep_sum, file.path(der, "ecopart_summary.csv"))

# Abundance version (normalized abundance-based Whittaker's beta, Baselga 2017),
# only where counts exist: 2018-19 → 2023-24
ab <- read_csv(file.path(der, "abund_long.csv"), show_col_types = FALSE) |>
  filter(marcos %in% core) |>
  complete(marcos, taxon = taxa, season, fill = list(abund = 0))
amat <- function(s) ab |> filter(season == s) |> select(-season) |>
  pivot_wider(names_from = taxon, values_from = abund) |> column_to_rownames("marcos") |>
  as.matrix() |> (\(m) m[core, taxa])()
a18 <- amat("2018-19"); a23 <- amat("2023-24")
keep <- colSums(a18) + colSums(a23) > 0
ep_ab <- ecopart.multi(a18[, keep], a23[, keep], index = "baselga", components = "four")
stamp("🔢 Abundance-based (Baselga) 2018-19 → 2023-24:",
      paste(names(ep_ab), round(ep_ab, 3), sep = " = ", collapse = "; "))
write_csv(bind_rows(ep_sum, tibble(pair = "2018-19 → 2023-24 (abundance)", component = names(ep_ab),
                                   median = unname(ep_ab), lo = NA, hi = NA)),
          file.path(der, "ecopart_summary.csv"))

# 3. 🏙️ Urban homogenization: the same within more and less urban ponds ----
# ==============================================================================
ep_urb <- map_dfr(split(urb$marcos, urb$urban_group), \(p) {
  x <- run_pairs(p)
  bind_rows(x, x |> group_by(pair, draw) |> summarise(value = sum(value), .groups = "drop") |>
              mutate(component = "Total change")) |> summ()
}, .id = "urban_group")
print(ep_urb |> filter(component == "Total change") |> mutate(across(where(is.numeric), \(x) round(x, 3))))
write_csv(ep_urb, file.path(der, "ecopart_urban_summary.csv"))

# 4. 🐸 Species-level components, 2018-19 → 2023-24 (P/A and abundance) ----
# ==============================================================================
keep_pa <- colSums(m18) + colSums(m23) > 0
sp_pa <- ecopart.multi(m18[, keep_pa], m23[, keep_pa], index = "whittaker", components = "sp")
sp_ab <- ecopart.multi(a18[, keep], a23[, keep], index = "baselga", components = "sp")
species <- bind_rows(
  as_tibble(sp_pa, rownames = "component") |> mutate(index = "whittaker (P/A)"),
  as_tibble(sp_ab, rownames = "component") |> mutate(index = "baselga (abundance)")
) |>
  pivot_longer(-c(component, index), names_to = "taxon") |>
  left_join(tibble(taxon = taxa, ponds_2018 = colSums(m18), ponds_2023 = colSums(m23)), by = "taxon")
write_csv(species, file.path(der, "ecopart_species.csv"))

# 5. 🧭 Khattar et al. space / time / space-x-time partition ----
# ==============================================================================
# rows named "T_S" as BD_partition requires: T1 = 2018-19, T2 = 2021-22, T3 = 2023-24
stack3 <- function(m21) {
  x <- rbind(m18, m21, m23)
  rownames(x) <- paste0(rep(c("T1", "T2", "T3"), each = length(core)), "_", rep(core, 3))
  x[, colSums(x) > 0]
}
kh_one <- function(x) {
  map_dfr(c("Total", "Turnover", "Nestedness"), \(comp) {
    r <- BD_partition(x, Component = comp)
    tibble(component = comp, dimension = c("Space", "SPT", "Time"),
           share = unname(r$BDpartition[c("Space", "SPT", "Time")] / r$BDpartition["Total"]),
           avg_contribution = as.numeric(r$`Avg. Cont to BDtotal`),
           BDtotal = unname(r$BDpartition["Total"]))
  })
}
# Null: within each pond, each species' three seasonal values are shuffled
# independently, keeping how often each species occurs in each pond but
# breaking any order or synchrony among seasons.
shuffle_time <- function(x) {
  pond <- sub("^T[0-9]_", "", rownames(x))
  for (p in unique(pond)) {
    i <- which(pond == p)
    x[i, ] <- apply(x[i, , drop = FALSE], 2, \(v) v[sample.int(length(v))])
  }
  x
}
set.seed(seed)  # makes the null matrices reproducible
kh <- map_dfr(seq_len(n_kh_draws), \(k) {
  x <- stack3(draws[[k]])
  obs <- kh_one(x) |> mutate(draw = k)
  null <- map_dfr(seq_len(n_null), \(j) {
    r <- BD_partition(shuffle_time(x), Component = "Total")
    tibble(dimension = c("Space", "SPT", "Time"), null_avg = as.numeric(r$`Avg. Cont to BDtotal`))
  })
  ses <- null |> group_by(dimension) |>
    summarise(null_mean = mean(null_avg), null_sd = sd(null_avg),
              p_lower = (sum(null_avg <= obs$avg_contribution[obs$component == "Total" & obs$dimension == cur_group()$dimension]) + 1) / (n_null + 1))
  left_join(obs, ses |> mutate(component = "Total"), by = c("component", "dimension"))
})
stamp("🧭 Khattar draws done:", n_kh_draws)
write_csv(kh, file.path(der, "khattar_draws.csv"))
kh_sum <- kh |>
  mutate(ses = (avg_contribution - null_mean) / null_sd) |>
  group_by(component, dimension) |>
  summarise(share = median(share), avg_contribution = median(avg_contribution),
            null_mean = median(null_mean), ses = median(ses), p_lower = median(p_lower),
            BDtotal = median(BDtotal), .groups = "drop")
print(kh_sum |> mutate(across(where(is.numeric), \(x) round(x, 4))), n = Inf)
write_csv(kh_sum, file.path(der, "khattar_summary.csv"))
stamp("✅ Done")
