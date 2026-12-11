# 02_beta_temporal.R
# ==============================================================================
# 🐸 Purpose: temporal beta diversity of each pond between breeding seasons
#    2018-19 (weak El Niño), 2021-22 (La Niña) and 2023-24 (strong El Niño).
#    Per pond and pair of seasons: Sørensen dissimilarity (D) split into
#    species losses (B) and gains (C) (Temporal Beta Index; Legendre 2019) and
#    into turnover (βsim) and nestedness (βsne) (Baselga 2010).
#    Marcos's season enters as 999 effort-matched draws (2 visits per pond),
#    so every statistic involving 2021-22 is a distribution over draws.
# Inputs : data/derived/{pa_long.csv, marcos_draws.rds, crosswalk.csv}
# Outputs: data/derived/temporal_beta_draws.csv   pond x pair x draw
#          data/derived/temporal_beta_summary.csv pond x pair (median, 95% interval)
#          data/derived/tbi_tests.csv             TBI permutation tests per pond x pair
# ==============================================================================

# ⚙️ Settings ----
# ==============================================================================
nperm_tbi  <- 999    # permutations of the TBI test for each pond
n_tbi_draws <- 199   # Marcos draws on which the (slower) TBI test is run;
                     # D, B, C and the Baselga parts use all 999 draws
seed       <- 20261211

suppressPackageStartupMessages({
  library(tidyverse)
  library(adespatial)
  library(betapart)
  library(here)
})
stamp <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"), "|", ..., "\n")

# 📁 Paths ----
out <- here("data", "derived")

# 1. 📥 Matrices per season ----
# ==============================================================================
pa_long      <- read_csv(file.path(out, "pa_long.csv"), show_col_types = FALSE)
marcos_draws <- readRDS(file.path(out, "marcos_draws.rds"))
crosswalk    <- read_csv(file.path(out, "crosswalk.csv"), show_col_types = FALSE)
taxa_all     <- colnames(marcos_draws[[1]])

to_matrix <- function(df) {
  df |>
    select(marcos, taxon, pa) |>
    complete(marcos, taxon = taxa_all, fill = list(pa = 0L)) |>  # taxon absent from a dataset = not detected
    pivot_wider(names_from = taxon, values_from = pa) |>
    column_to_rownames("marcos") |> as.matrix()
}
m2018 <- to_matrix(filter(pa_long, season == "2018-19"))
m2023 <- to_matrix(filter(pa_long, season == "2023-24"))

# Pairs of seasons, each on the ponds sampled in both
pairs <- tribble(
  ~pair,                   ~from,     ~to,
  "2018-19 → 2021-22",     "2018-19", "2021-22",   # El Niño → La Niña
  "2021-22 → 2023-24",     "2021-22", "2023-24",   # La Niña → El Niño
  "2018-19 → 2023-24",     "2018-19", "2023-24"    # El Niño → El Niño
)
get_mat <- function(season, draw) switch(season, "2018-19" = m2018, "2021-22" = draw, "2023-24" = m2023)

# 2. 🧮 D, B, C and Baselga parts for one pair of matrices ----
# ==============================================================================
# Binary Sørensen: a = shared, b = lost (only in t1), c = gained (only in t2)
# D = (b + c) / (2a + b + c); B = b / (2a + b + c); C = c / (2a + b + c) (Legendre 2019)
# βsim = min(b, c) / (a + min(b, c)); βsne = D - βsim (Baselga 2010)
pair_stats <- function(m1, m2) {
  ponds <- intersect(rownames(m1), rownames(m2))
  m1 <- m1[ponds, taxa_all, drop = FALSE]; m2 <- m2[ponds, taxa_all, drop = FALSE]
  a <- rowSums(m1 & m2); b <- rowSums(m1 & !m2); c <- rowSums(!m1 & m2)
  den <- 2 * a + b + c
  tibble(marcos = ponds, a, b, c,
         S1 = rowSums(m1), S2 = rowSums(m2),
         D = (b + c) / den, B = b / den, C = c / den,
         beta_sim = pmin(b, c) / (a + pmin(b, c)),
         beta_sne = D - pmin(b, c) / (a + pmin(b, c)))
}

# Sanity check against betapart on the pair without draws
chk_bp  <- beta.temp(m2018[intersect(rownames(m2018), rownames(m2023)), ],
                     m2023[intersect(rownames(m2018), rownames(m2023)), ], index.family = "sorensen")
chk_own <- pair_stats(m2018, m2023)
stopifnot(isTRUE(all.equal(unname(chk_bp$beta.sor), unname(chk_own$D))),
          isTRUE(all.equal(unname(chk_bp$beta.sim), unname(chk_own$beta_sim))))
stamp("✅ Own Sørensen parts match betapart::beta.temp")

# 3. 🔁 All pairs x draws ----
# ==============================================================================
draws_tbl <- map_dfr(seq_along(marcos_draws), \(k) {
  map_dfr(seq_len(nrow(pairs)), \(i) {
    pair_stats(get_mat(pairs$from[i], marcos_draws[[k]]), get_mat(pairs$to[i], marcos_draws[[k]])) |>
      mutate(pair = pairs$pair[i], draw = k)
  })
})
# The 2018 → 2023 pair has no Marcos data, so its rows are identical across draws; keep one
draws_tbl <- draws_tbl |> filter(!(pair == "2018-19 → 2023-24" & draw > 1))
# A pond with no species in both seasons would give 0/0; none expected
stamp("🧮 NaN in D:", sum(is.nan(draws_tbl$D)))
stopifnot(!any(is.nan(draws_tbl$D)))
write_csv(draws_tbl, file.path(out, "temporal_beta_draws.csv"))

summ <- draws_tbl |>
  pivot_longer(c(S1, S2, D, B, C, beta_sim, beta_sne), names_to = "stat") |>
  group_by(pair, marcos, stat) |>
  summarise(median = median(value), lo = quantile(value, 0.025), hi = quantile(value, 0.975), .groups = "drop")
write_csv(summ, file.path(out, "temporal_beta_summary.csv"))

# Overview: mean over ponds, per draw, then median and 95% interval over draws.
# Pairs cover 13, 18 and 12 ponds; 'core' restricts all pairs to the 12 ponds
# sampled in all three seasons so that pairs are comparable.
core <- crosswalk |> filter(n_seasons == 3) |> pull(marcos)
overview <- bind_rows(mutate(draws_tbl, ponds = "all available"),
                      mutate(filter(draws_tbl, marcos %in% core), ponds = "core (3 seasons)")) |>
  group_by(ponds, pair, draw) |>
  summarise(n_ponds = n(), across(c(D, B, C, beta_sim, beta_sne), mean), .groups = "drop") |>
  group_by(ponds, pair, n_ponds) |>
  summarise(across(c(D, B, C, beta_sim, beta_sne),
                   \(x) sprintf("%.2f [%.2f–%.2f]", median(x), quantile(x, .025), quantile(x, .975))),
            .groups = "drop")
print(overview, width = 200)
write_csv(overview, file.path(out, "temporal_beta_overview.csv"))

# 4. 🧪 TBI permutation tests (is a pond's change larger than expected by chance?) ----
# ==============================================================================
# Note: with presence/absence, TBI permutes each species independently between
# the two surveys; p-values are per pond, uncorrected, and for 2021-22 pairs they
# are summarised as the share of draws with p < 0.05.
set.seed(seed)
run_tbi <- function(m1, m2) {
  ponds <- intersect(rownames(m1), rownames(m2))
  t <- TBI(m1[ponds, ], m2[ponds, ], method = "%difference", pa.tr = TRUE,
           nperm = nperm_tbi, BCD = TRUE, test.BC = TRUE, test.t.perm = FALSE, clock = FALSE)
  tibble(marcos = ponds, TBI = t$TBI, p_tbi = t$p.TBI,
         B_den = t$BCD.mat[, 1], C_den = t$BCD.mat[, 2],
         paired_t_p = t$t.test_B.C[1, "p.param"], C_minus_B_mean = t$t.test_B.C[1, "mean(C-B)"])
}
tbi_fixed <- run_tbi(m2018, m2023) |> mutate(pair = "2018-19 → 2023-24", draw = 1)
tbi_draws <- map_dfr(seq_len(n_tbi_draws), \(k) {
  bind_rows(run_tbi(m2018, marcos_draws[[k]]) |> mutate(pair = "2018-19 → 2021-22"),
            run_tbi(marcos_draws[[k]], m2023) |> mutate(pair = "2021-22 → 2023-24")) |>
    mutate(draw = k)
})
tbi_all <- bind_rows(tbi_fixed, tbi_draws)
# Check the TBI's D equals ours (same Sørensen)
chk <- tbi_fixed |> left_join(filter(draws_tbl, pair == "2018-19 → 2023-24"), by = "marcos")
stopifnot(isTRUE(all.equal(unname(chk$TBI), unname(chk$D))))
tbi_summary <- tbi_all |>
  group_by(pair, marcos) |>
  summarise(TBI_median = median(TBI), share_p05 = mean(p_tbi < 0.05),
            B_minus_C_p_median = median(paired_t_p), .groups = "drop")
write_csv(tbi_summary, file.path(out, "tbi_tests.csv"))
tbi_summary |> mutate(core = marcos %in% core) |> group_by(pair, core) |>
  summarise(n_ponds = n(), ponds_sig_in_most_draws = sum(share_p05 > 0.5),
            B_vs_C_p_median = median(B_minus_C_p_median)) |> print()
stamp("✅ Done")
