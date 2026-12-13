# 04_phenology_baseline.R
# ==============================================================================
# 🐸 Purpose: a within-season baseline for temporal beta diversity. Marcos
#    visited each pond 2–7 times in one breeding season (Nov 2021–Apr 2022), so
#    two disjoint pairs of his visits show how different two 2-visit surveys of
#    the SAME season can be, from detection and phenology alone. If the
#    between-year dissimilarity is not larger than this baseline, the surveys
#    hold no evidence of change between years.
#    Two baselines per pond:
#      - random: two disjoint random pairs of visits (detection + phenology)
#      - early vs late: the first two vs the last two visits (phenology-weighted)
#    A third, for Leandro 2023-24: early (Sep–Oct 2023) vs late (Feb–Mar 2024)
#    visit, in the 10 ponds whose two visits fall in different windows (the other
#    10 had both visits in Feb–Mar 2024); from his per-visit counts (species_CG.xlsx).
# Inputs : data/derived/{marcos_visits.csv, leandro_visits.csv, temporal_beta_draws.csv,
#                        crosswalk.csv}
# Outputs: data/derived/phenology_baseline_draws.csv   pond x draw D (random)
#          data/derived/phenology_baseline.csv         per pond and type
#          data/derived/phenology_vs_between.csv       baseline vs between-year D
# ==============================================================================

# ⚙️ Settings ----
# ==============================================================================
n_visits  <- 2      # size of each sample, as in the between-year comparison
min_vis   <- 4      # ponds need >= 2 * n_visits visits for two disjoint samples
n_draws   <- 999    # random disjoint splits per pond
seed      <- 20261211
leandro_split <- as.Date("2024-01-01")  # early window before, late window after

suppressPackageStartupMessages({
  library(tidyverse)
  library(here)
})
stamp <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"), "|", ..., "\n")

# 📁 Paths ----
# ==============================================================================
der <- here("data", "derived")

# Sørensen dissimilarity between two 0/1 vectors; NA if both are empty
sor <- function(x, y) {
  a <- sum(x & y); b <- sum(x & !y); c <- sum(!x & y)
  if (a + b + c == 0) NA_real_ else (b + c) / (2 * a + b + c)
}

# 1. 📥 Marcos visit matrices ----
# ==============================================================================
visits <- read_csv(file.path(der, "marcos_visits.csv"), show_col_types = FALSE)
taxa <- sort(unique(visits$taxon))
by_pond <- visits |>
  group_by(marcos) |>
  filter(n_distinct(date) >= min_vis) |>
  group_split()
stamp("📥 Ponds with >=", min_vis, "visits:", length(by_pond))

# 2. 🎲 Random and early-vs-late splits ----
# ==============================================================================
set.seed(seed)  # makes the random splits reproducible
split_d <- function(v, d1, d2) {
  m1 <- v |> filter(date %in% d1) |> group_by(taxon) |> summarise(pa = max(pa)) |> pull(pa, taxon)
  m2 <- v |> filter(date %in% d2) |> group_by(taxon) |> summarise(pa = max(pa)) |> pull(pa, taxon)
  sor(m1[taxa] > 0, m2[taxa] > 0)
}
draws <- map_dfr(by_pond, \(v) {
  dates <- sort(unique(v$date))
  random <- map_dbl(seq_len(n_draws), \(k) {
    pick <- sample(dates, 2 * n_visits)
    split_d(v, pick[1:n_visits], pick[(n_visits + 1):(2 * n_visits)])
  })
  tibble(marcos = v$marcos[1], draw = seq_len(n_draws), D = random,
         D_early_late = split_d(v, head(dates, n_visits), tail(dates, n_visits)),
         n_visits_pond = length(dates))
})
write_csv(draws, file.path(der, "phenology_baseline_draws.csv"))

# 3. 📅 Leandro early vs late visit ----
# ==============================================================================
# Per-visit counts (species_CG.xlsx, 2026-12-13) replace the dated measured individuals used
# before, which covered only part of the detections (see logs/DECISIONS.md, 2026-12-13).
leandro <- read_csv(file.path(der, "leandro_visits.csv"), show_col_types = FALSE) |>
  filter(!is.na(marcos)) |>
  mutate(window = if_else(date < leandro_split, "early", "late"))
taxa_l <- sort(unique(c(taxa, na.omit(leandro$taxon))))   # Marcos's taxa plus any recorded only by Leandro
leandro_d <- leandro |>
  group_by(marcos) |>
  filter(n_distinct(window) == 2) |>
  group_modify(\(v, k) tibble(D = sor(taxa_l %in% v$taxon[v$window == "early"],
                                      taxa_l %in% v$taxon[v$window == "late"]))) |>
  ungroup()
stamp("📅 Leandro ponds with both windows:", nrow(leandro_d))

# 4. 📊 Baseline vs between-year D ----
# ==============================================================================
baseline <- bind_rows(
  draws |> group_by(marcos) |> summarise(D = median(D, na.rm = TRUE), n_na = sum(is.na(D))) |>
    mutate(type = "2021-22 random 2+2 visits"),
  draws |> distinct(marcos, D = D_early_late) |> mutate(type = "2021-22 first 2 vs last 2 visits"),
  leandro_d |> mutate(type = "2023-24 early vs late visit")
)
write_csv(baseline, file.path(der, "phenology_baseline.csv"))

between <- read_csv(file.path(der, "temporal_beta_draws.csv"), show_col_types = FALSE) |>
  group_by(pair, marcos) |>
  summarise(D = median(D), .groups = "drop")

# Paired by pond: between-year D minus the pond's random within-season baseline
comparison <- between |>
  inner_join(filter(baseline, type == "2021-22 random 2+2 visits") |> select(marcos, D_within = D), by = "marcos") |>
  mutate(excess = D - D_within)
summary_tab <- bind_rows(
  baseline |> group_by(type) |>
    summarise(n_ponds = n(), D_median = median(D, na.rm = TRUE),
              D_q25 = quantile(D, 0.25, na.rm = TRUE), D_q75 = quantile(D, 0.75, na.rm = TRUE)),
  between |> group_by(type = paste("between:", pair)) |>
    summarise(n_ponds = n(), D_median = median(D), D_q25 = quantile(D, 0.25), D_q75 = quantile(D, 0.75))
)
print(summary_tab, width = Inf)
excess_tab <- comparison |>
  group_by(pair) |>
  summarise(n_ponds = n(), excess_median = median(excess),
            prop_ponds_above_baseline = mean(excess > 0),
            # sign test: are more ponds above their own baseline than expected by chance?
            sign_test_p = binom.test(sum(excess > 0), sum(excess != 0))$p.value)
print(excess_tab, width = Inf)
write_csv(left_join(comparison, excess_tab, by = "pair"), file.path(der, "phenology_vs_between.csv"))
stamp("✅ Done")
