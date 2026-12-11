# 10_model_drivers.R
# ==============================================================================
# 🐸 Purpose: screen pond attributes other than urban cover as correlates of
#    temporal change (D), and ask which species were gained or lost.
#    A. One beta-binomial GLMM per covariate (same likelihood and priors as
#       09_model_urbanisation.R): (b + c) | trials(2a + b + c) ~ pair + x_z +
#       (1 | pond), 12 core ponds × 3 pairs. One covariate at a time because 12
#       ponds cannot support a joint model; results are a screen, not a test of
#       mechanisms. Covariates: urban cover 2022, landscape heat (mean_heat),
#       log pond area, floating vegetation, fish (yes/no), and the absolute
#       change in pond rainfall between the two seasons of a pair (CHIRPS,
#       pair-specific; dropped automatically while climate_ponds.csv is
#       absent, i.e. when 08 ran on NASA POWER rain). Hydroperiod is left out: only 2 of 12 core ponds are
#       temporary.
#    B. Species gained or lost between 2018-19 and 2023-24 (change in number of
#       core ponds occupied, and ecopart colonization/extinction contributions)
#       against body size (median snout–vent length, Leandro's measurements).
#       Other traits (reproductive mode, habitat breadth) are not in the data
#       files and were not compiled here.
# Inputs : data/derived/{temporal_beta_draws.csv, pond_covariates.csv, crosswalk.csv,
#                        climate_ponds.csv, ecopart_species.csv, pa_long.csv}
#          data/raw/leandro_2023/traits.txt
# Outputs: figures/si_ppcheck_drivers.png
#          data/derived/drivers_effects.csv, drivers_diagnostics.csv,
#          species_change_size.csv
# ==============================================================================

# ⚙️ Settings ----
# ==============================================================================
n_fit   <- 5      # Marcos draws per covariate (posteriors pooled)
chains  <- 4
iter    <- 2000
cores   <- 4
seed    <- 20261211
covariates <- c("urb_2022", "mean_heat", "log_area", "float_veg", "fish_yes", "rain_change")
# pond-level rain exists only with CHIRPS (see 08_climate.R)
if (!file.exists(here::here("data", "derived", "climate_ponds.csv"))) covariates <- setdiff(covariates, "rain_change")

suppressPackageStartupMessages({
  library(tidyverse)
  library(brms)
  stopifnot(requireNamespace("cmdstanr", quietly = TRUE))  # brms backend; listed here so renv records it
  library(here)
})
stamp <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"), "|", ..., "\n")
der <- here("data", "derived")

# 1. 📥 Data ----
# ==============================================================================
xw   <- read_csv(file.path(der, "crosswalk.csv"), show_col_types = FALSE)
core <- xw$marcos[xw$n_seasons == 3]
cov <- read_csv(file.path(der, "pond_covariates.csv"), show_col_types = FALSE) |>
  filter(marcos %in% core) |>
  mutate(log_area = log(area), fish_yes = as.integer(fish == "yes"))
rain <- if ("rain_change" %in% covariates) {
  read_csv(file.path(der, "climate_ponds.csv"), show_col_types = FALSE) |>
    select(pair, marcos, rain_change = abs_rain_change)
} else NULL
stamp("🧮 Covariates screened:", paste(covariates, collapse = ", "))
draws <- read_csv(file.path(der, "temporal_beta_draws.csv"), show_col_types = FALSE) |>
  filter(marcos %in% core) |>
  mutate(n_unique = b + c, n_occ = 2 * a + b + c,
         pair = factor(pair, levels = c("2018-19 → 2021-22", "2021-22 → 2023-24", "2018-19 → 2023-24"))) |>
  left_join(cov, by = "marcos")
# join rain only when present, so `pair` stays a factor with the order set above
if ("rain_change" %in% covariates) draws <- draws |> left_join(rain |> mutate(pair = factor(pair, levels(draws$pair))), by = c("pair", "marcos"))
stopifnot(!anyNA(select(draws, all_of(covariates))))
# standardise each covariate over the pond × pair rows (fish too, so slopes are per SD)
draws <- draws |> mutate(across(all_of(covariates), \(x) (x - mean(x)) / sd(x), .names = "{.col}_z"))

set.seed(seed)
fit_draws <- sample(unique(draws$draw[draws$pair != "2018-19 → 2023-24"]), n_fit)
data_list <- map(fit_draws, \(k) bind_rows(filter(draws, pair != "2018-19 → 2023-24", draw == k),
                                           filter(draws, pair == "2018-19 → 2023-24")))
stopifnot(all(map_int(data_list, nrow) == 3 * length(core)))

# 2. 🧮 One model per covariate ----
# ==============================================================================
priors <- c(
  prior(normal(0, 1.5), class = Intercept),
  prior(normal(0, 1),   class = b),
  prior(exponential(1), class = sd),
  prior(gamma(2, 0.1),  class = phi)
)
res <- map(covariates, \(v) {
  stamp("🧮 Fitting", v)
  form <- bf(as.formula(paste0("n_unique | trials(n_occ) ~ pair + ", v, "_z + (1 | marcos)")))
  fits <- brm_multiple(form, data = data_list, family = beta_binomial(), prior = priors,
                       chains = chains, iter = iter, cores = cores, seed = seed,
                       backend = "cmdstanr", refresh = 0, silent = 2, combine = FALSE,
                       control = list(adapt_delta = 0.95))
  diag <- map_dfr(seq_along(fits), \(i) {
    s <- summary(fits[[i]])
    fx <- bind_rows(as_tibble(s$fixed), as_tibble(s$spec_pars), as_tibble(s$random$marcos))
    np <- nuts_params(fits[[i]])
    tibble(covariate = v, dataset = i, max_rhat = max(fx$Rhat), min_bulk_ess = min(fx$Bulk_ESS),
           min_tail_ess = min(fx$Tail_ESS), divergences = sum(np$Value[np$Parameter == "divergent__"]))
  })
  fit <- combine_models(mlist = fits, check_data = FALSE)
  slope <- as_draws_df(fit)[[paste0("b_", v, "_z")]]
  # posterior predictive check on the first dataset (unique occurrences b + c)
  ppc <- pp_check(fits[[1]], ndraws = 100) + ggtitle(v) + theme(legend.position = "none")
  list(diag = diag, ppc = ppc,
       eff = tibble(covariate = v, slope_median = median(slope), lo = quantile(slope, .025),
                    hi = quantile(slope, .975), prob_positive = mean(slope > 0)))
})
diag <- map_dfr(res, "diag")
write_csv(diag, file.path(der, "drivers_diagnostics.csv"))
print(diag |> group_by(covariate) |> summarise(max_rhat = max(max_rhat), min_bulk_ess = min(min_bulk_ess),
                                               min_tail_ess = min(min_tail_ess), divergences = sum(divergences)))
ggsave(here("figures", "si_ppcheck_drivers.png"),
       patchwork::wrap_plots(map(res, "ppc"), ncol = 3), width = 9, height = 5.5, dpi = 200)
stamp("🖼️ PPC written: figures/si_ppcheck_drivers.png")
eff <- map_dfr(res, "eff")
print(eff |> mutate(across(where(is.numeric), \(x) round(x, 3))))
write_csv(eff, file.path(der, "drivers_effects.csv"))

# 3. 🐸 Species gained or lost vs body size ----
# ==============================================================================
pa <- read_csv(file.path(der, "pa_long.csv"), show_col_types = FALSE) |> filter(marcos %in% core)
occ <- pa |> filter(season %in% c("2018-19", "2023-24")) |>
  group_by(taxon, season) |> summarise(ponds = sum(pa), .groups = "drop") |>
  pivot_wider(names_from = season, values_from = ponds, values_fill = 0) |>
  mutate(occ_change = `2023-24` - `2018-19`)
size <- read.delim(here("data", "raw", "leandro_2023", "traits.txt")) |>
  filter(region == "cg") |>
  mutate(taxon = if_else(str_starts(especie, "Elachistocleis"), "Elachistocleis_spp", especie)) |>
  group_by(taxon) |>
  summarise(svl_median_mm = median(crc, na.rm = TRUE), n_measured = sum(!is.na(crc)))
contrib <- read_csv(file.path(der, "ecopart_species.csv"), show_col_types = FALSE) |>
  filter(index == "whittaker (P/A)") |>
  select(taxon, component, value) |>
  pivot_wider(names_from = component, values_from = value)
sp <- occ |> left_join(size, by = "taxon") |> left_join(contrib, by = "taxon") |>
  filter(`2018-19` + `2023-24` > 0)
stamp("🐸 Taxa in core ponds 2018/2023:", nrow(sp), "| without body size:", sum(is.na(sp$svl_median_mm)))
print(sp |> arrange(desc(occ_change)) |> select(taxon, `2018-19`, `2023-24`, occ_change, svl_median_mm), n = Inf)
ct <- with(filter(sp, !is.na(svl_median_mm)), cor.test(occ_change, log(svl_median_mm), method = "spearman", exact = FALSE))
stamp("📏 Spearman occupancy change vs log SVL: rho =", round(ct$estimate, 2), "| p =", signif(ct$p.value, 2),
      "| n =", sum(!is.na(sp$svl_median_mm)))
write_csv(sp, file.path(der, "species_change_size.csv"))
stamp("✅ Done")
