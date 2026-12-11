# 12_synchrony_saovicente.R
# ==============================================================================
# 🐸 Purpose: species synchrony and community stability in a nearby peri-urban
#    anuran community sampled monthly with a constant protocol (São Vicente
#    Institute, Campo Grande; 5 ponds, Aug 2014 – Aug 2017; Severgnini et al.
#    2024, Ecology and Evolution 14: e70628; data: FigShare
#    10.6084/m9.figshare.24470161.v2). Our three-season pond data cannot
#    support synchrony (counts exist for two seasons only, and season, observer,
#    and protocol are confounded), so this series is used as an independent,
#    constant-protocol reference for whether species fluctuate together.
#
#    Unit of time: calendar month. Counts of all sampling nights in a month are
#    summed, because each pond was surveyed once a month (2 h per pond) spread
#    over 2–3 nights with 1–3 ponds per night; a single night is not a whole
#    community sample. Pond identity per date is not in the public data, so all
#    5 ponds are pooled and spatial synchrony cannot be computed.
#
#    Seasonality: breeding phenology alone makes most species peak together,
#    so synchrony of raw monthly counts is expected to be high for trivial
#    reasons. We therefore also compute synchrony on deseasonalized anomalies:
#    log(x + 1) minus that species' mean for the same calendar month across
#    years. Only three to four values define each monthly mean, so anomalies
#    are noisy.
#
#    Metrics: variance ratio (VR = var(total) / sum var(species); Schluter
#    1984), Loreau & de Mazancourt (2008) phi, Gross et al. (2014) mean
#    correlation of each species with the rest, and community stability
#    (mean/sd of total). Raw-scale values come from codyn 2.0.6. codyn drops
#    values <= 0 inside synchrony(), so anomaly-scale values use the same
#    formulas coded below; they are checked against codyn on the raw scale.
#    Null: independent cyclic shift of each species' series (as in
#    codyn::variance_ratio), which keeps each species' autocorrelation and
#    breaks covariation among species.
# Inputs : data/raw/saovicente_2014_17/spe_turn.txt (counts per sampling night)
# Outputs: data/derived/synchrony_saovicente.csv,
#          data/derived/synchrony_saovicente_monthly.csv
#          figures/fig9_synchrony_saovicente.{png,pdf}
# ==============================================================================

# ⚙️ Settings ----
# ==============================================================================
min_months <- 6      # keep species recorded in at least this many months (rare species add zeros, not covariation)
n_perm     <- 9999   # cyclic-shift null permutations
seed       <- 20261211  # fixed so null intervals are reproducible

suppressPackageStartupMessages({
  library(tidyverse)
  library(codyn)
  library(patchwork)
  library(here)
})
stamp <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"), "|", ..., "\n")
raw_dir <- here("data", "raw", "saovicente_2014_17")
der     <- here("data", "derived")
fig_dir <- here("figures")

# 1. 📥 Data: nights → months ----
# ==============================================================================
nights <- read.delim(file.path(raw_dir, "spe_turn.txt"), check.names = FALSE) |>
  as_tibble() |>
  mutate(date = dmy(date))
stamp("📥 Sampling nights:", nrow(nights), "| species:", ncol(nights) - 3,
      "| NA cells:", sum(is.na(nights)))
stopifnot(!anyNA(nights))

long_nights <- nights |>
  pivot_longer(-c(year, month, date), names_to = "species", values_to = "abund")

monthly <- long_nights |>
  group_by(ym = floor_date(date, "month"), species) |>
  summarise(abund = sum(abund), n_nights = n_distinct(date), .groups = "drop") |>
  mutate(cal_month = month(ym),
         # hydrological year Aug–Jul, labelled by its starting year
         hyd_year = if_else(cal_month >= 8, year(ym), year(ym) - 1L))
months_all <- seq(min(monthly$ym), max(monthly$ym), by = "month")
stamp("🗓️ Months sampled:", n_distinct(monthly$ym), "of", length(months_all),
      "| missing:", paste(format(setdiff(as.character(months_all), as.character(unique(monthly$ym)))), collapse = ", "),
      "(left missing, not filled)")

occ <- monthly |> group_by(species) |> summarise(n_months = sum(abund > 0), total = sum(abund))
keep <- occ$species[occ$n_months >= min_months]
stamp("🔎 Species kept (>=", min_months, "months):", length(keep), "of", nrow(occ),
      "| share of individuals kept:", round(sum(occ$total[occ$species %in% keep]) / sum(occ$total), 3))

monthly <- monthly |>
  filter(species %in% keep) |>
  mutate(t = match(ym, sort(unique(ym))),            # sequential index; the gap month is skipped
         log_abund = log1p(abund)) |>
  group_by(species, cal_month) |>
  mutate(anom = log_abund - mean(log_abund),        # deseasonalized anomaly
         n_years_month = n()) |>
  ungroup()

# 2. 🧮 Metrics (matrix: time × species) ----
# ==============================================================================
to_mat <- function(d, v) d |> select(t, species, all_of(v)) |>
  pivot_wider(names_from = species, values_from = all_of(v)) |>
  arrange(t) |> select(-t) |> as.matrix()
vr_fun    <- function(m) var(rowSums(m)) / sum(apply(m, 2, var))
phi_fun   <- function(m) var(rowSums(m)) / sum(apply(m, 2, sd))^2
gross_fun <- function(m) mean(sapply(seq_len(ncol(m)), \(i) cor(m[, i], rowSums(m[, -i, drop = FALSE]))))
stab_fun  <- function(m) mean(rowSums(m)) / sd(rowSums(m))
cyc_null <- function(m, fun, n) {
  nt <- nrow(m)
  replicate(n, fun(apply(m, 2, \(x) { k <- sample.int(nt, 1) - 1; if (k == 0) x else c(x[(k + 1):nt], x[1:k]) })))
}
summ <- function(m, scale_lab, window) {
  obs <- c(VR = vr_fun(m), phi_Loreau = phi_fun(m), Gross = gross_fun(m))
  nul <- sapply(c(vr_fun, phi_fun, gross_fun), \(f) cyc_null(m, f, n_perm))
  tibble(scale = scale_lab, window = window, n_months = nrow(m), n_species = ncol(m),
         metric = names(obs), observed = obs,
         null_median = apply(nul, 2, median),
         null_lo = apply(nul, 2, quantile, 0.025), null_hi = apply(nul, 2, quantile, 0.975),
         p_greater = (colSums(nul >= rep(obs, each = n_perm)) + 1) / (n_perm + 1),
         p_less    = (colSums(nul <= rep(obs, each = n_perm)) + 1) / (n_perm + 1))
}

set.seed(seed)
m_raw  <- to_mat(monthly, "abund")
m_anom <- to_mat(monthly, "anom")

# ✅ our formulas reproduce codyn on the raw scale
cd <- monthly |> select(t, species, abund)
chk <- c(VR = variance_ratio(cd, "t", "species", "abund", bootnumber = 1)$VR - vr_fun(m_raw),
         phi = synchrony(cd, "t", "species", "abund", metric = "Loreau") - phi_fun(m_raw),
         gross = synchrony(cd, "t", "species", "abund", metric = "Gross") - gross_fun(m_raw))
stamp("✅ codyn vs own formulas (differences):", paste(names(chk), signif(chk, 3), collapse = "; "))
stopifnot(all(abs(chk) < 1e-8))

res <- bind_rows(
  summ(m_raw,  "raw counts", "Aug 2014 – Aug 2017"),
  summ(m_anom, "deseasonalized log(x+1)", "Aug 2014 – Aug 2017"),
  # one hydrological year at a time (Aug–Jul), anomalies only; 12 months each, exploratory
  map_dfr(2014:2016, \(y) {
    d <- monthly |> filter(hyd_year == y) |> mutate(t = match(ym, sort(unique(ym))))
    d <- d |> group_by(species) |> filter(var(anom) > 0) |> ungroup()   # a species constant within the year carries no covariance
    summ(to_mat(d, "anom"), "deseasonalized log(x+1)", paste0("Aug ", y, " – Jul ", y + 1))
  })
)
stab <- tibble(scale = "raw counts", window = "Aug 2014 – Aug 2017",
               community_stability = community_stability(cd, "t", "abund"),
               mean_species_stability = mean(apply(m_raw, 2, \(x) mean(x) / sd(x))))
stamp("📊 Results"); print(res |> mutate(across(where(is.numeric), \(x) signif(x, 3))), n = Inf, width = Inf)
stamp("📊 Stability (mean/sd of monthly totals):", round(stab$community_stability, 2),
      "| mean species-level stability:", round(stab$mean_species_stability, 2))

write_csv(left_join(res, stab, by = c("scale", "window")), file.path(der, "synchrony_saovicente.csv"))
write_csv(monthly |> select(ym, hyd_year, cal_month, n_nights, species, abund, anom),
          file.path(der, "synchrony_saovicente_monthly.csv"))

# 3. 🖼️ Figure ----
# ==============================================================================
tot <- monthly |> group_by(ym) |> summarise(total = sum(abund), total_anom = sum(anom))
pA <- ggplot(monthly, aes(ym, log_abund, group = species)) +
  geom_line(colour = "grey70", linewidth = 0.3) +
  geom_line(data = tot, aes(ym, log1p(total), group = 1), colour = "black", linewidth = 0.8, inherit.aes = FALSE) +
  labs(x = NULL, y = "log(abundance + 1)", title = "A. Monthly counts: species (grey), community total (black)") +
  theme_classic(base_size = 10)
pB <- ggplot(monthly, aes(ym, anom, group = species)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
  geom_line(colour = "grey70", linewidth = 0.3) +
  geom_line(data = tot, aes(ym, total_anom / length(keep), group = 1), colour = "black", linewidth = 0.8, inherit.aes = FALSE) +
  labs(x = NULL, y = "Anomaly from monthly mean", title = "B. Deseasonalized: species (grey), mean anomaly (black)") +
  theme_classic(base_size = 10)
pC <- res |> filter(metric == "VR") |>
  mutate(lab = paste0(scale, "\n", window), lab = fct_inorder(lab)) |>
  ggplot(aes(y = fct_rev(lab))) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
  geom_errorbar(aes(xmin = null_lo, xmax = null_hi), width = 0.25, orientation = "y", colour = "grey50") +
  geom_point(aes(x = observed), size = 2.5) +
  labs(x = "Variance ratio (observed, point; 95% cyclic-shift null, bar)", y = NULL,
       title = "C. Species synchrony (VR > 1 synchronous, < 1 compensatory)") +
  theme_classic(base_size = 10)
fig <- (pA / pB / pC) + plot_layout(heights = c(1, 1, 1.1)) +
  plot_annotation(caption = paste0("São Vicente Institute, Campo Grande; 5 ponds pooled; ", length(keep),
                                   " species recorded in >= ", min_months, " months. Data: Severgnini et al. (2024)."))
ggsave(file.path(fig_dir, "fig9_synchrony_saovicente.png"), fig, width = 7, height = 8.5, dpi = 300)
ggsave(file.path(fig_dir, "fig9_synchrony_saovicente.pdf"), fig, width = 7, height = 8.5, device = cairo_pdf)  # cairo keeps the en-dash in labels
stamp("💾 Wrote synchrony_saovicente*.csv and fig9_synchrony_saovicente.{png,pdf}")
