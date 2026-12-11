# 09_model_urbanisation.R
# ==============================================================================
# 🐸 Purpose: does temporal change in pond composition differ between pairs of
#    seasons (El Niño → La Niña, La Niña → El Niño, El Niño → El Niño) and with
#    urban cover? Bayesian beta-binomial GLMM of the Sørensen numerator:
#    (b + c) unique occurrences out of (2a + b + c), so the fitted proportion
#    is the temporal Sørensen dissimilarity D of each pond.
#    Marcos's season is resampled, so the model is fitted to n_fit draws with
#    brm_multiple and the posteriors are pooled.
# Inputs : data/derived/{temporal_beta_draws.csv, pond_covariates.csv, crosswalk.csv}
# Outputs: data/derived/model_D_fit.rds, model_D_summary.csv, model_D_diagnostics.csv
#          figures/si_ppcheck_model_D.png
# ==============================================================================

# ⚙️ Settings ----
# ==============================================================================
n_fit   <- 20     # Marcos draws the model is fitted to (posteriors pooled)
chains  <- 4
iter    <- 2000   # per chain, half warm-up
cores   <- 4
seed    <- 20261211

suppressPackageStartupMessages({
  library(tidyverse)
  library(brms)
  stopifnot(requireNamespace("cmdstanr", quietly = TRUE))  # brms backend; listed here so renv records it
  library(here)
})
stamp <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"), "|", ..., "\n")
out <- here("data", "derived")
fig <- here("figures")

# 1. 📥 Data: core ponds, three pairs ----
# ==============================================================================
crosswalk <- read_csv(file.path(out, "crosswalk.csv"), show_col_types = FALSE)
core <- crosswalk |> filter(n_seasons == 3) |> pull(marcos)
cov  <- read_csv(file.path(out, "pond_covariates.csv"), show_col_types = FALSE) |>
  filter(marcos %in% core) |>
  mutate(urb_z = (urb_2022 - mean(urb_2022)) / sd(urb_2022))  # urban cover barely changed 2018-2022 (see README), so one value per pond
stamp("🏙️ Urban cover 2022 of core ponds: mean", round(mean(cov$urb_2022), 1), "| sd", round(sd(cov$urb_2022), 1))

draws <- read_csv(file.path(out, "temporal_beta_draws.csv"), show_col_types = FALSE) |>
  filter(marcos %in% core) |>
  mutate(n_unique = b + c, n_occ = 2 * a + b + c,
         pair = factor(pair, levels = c("2018-19 → 2021-22", "2021-22 → 2023-24", "2018-19 → 2023-24"))) |>
  left_join(select(cov, marcos, urb_2022, urb_z), by = "marcos")
stopifnot(!anyNA(draws$urb_z))

set.seed(seed)
fit_draws <- sample(unique(draws$draw[draws$pair != "2018-19 → 2023-24"]), n_fit)
data_list <- map(fit_draws, \(k) {
  bind_rows(filter(draws, pair != "2018-19 → 2023-24", draw == k),
            filter(draws, pair == "2018-19 → 2023-24"))   # this pair has no Marcos data
})
stopifnot(all(map_int(data_list, nrow) == 3 * length(core)))

# 2. 🧮 Model with explicit priors ----
# ==============================================================================
# logit scale: intercept prior centred on D = 0.5 and wide enough for 0.1-0.9;
# coefficients ±2 on the logit scale cover very large effects; pond SD and
# phi weakly informative.
priors <- c(
  prior(normal(0, 1.5), class = Intercept),
  prior(normal(0, 1),   class = b),
  prior(exponential(1), class = sd),
  prior(gamma(2, 0.1),  class = phi)
)
form <- bf(n_unique | trials(n_occ) ~ pair * urb_z + (1 | marcos))

# Prior predictive check on one dataset
prior_fit <- brm(form, data = data_list[[1]], family = beta_binomial(), prior = priors,
                 sample_prior = "only", chains = 2, iter = 1000, seed = seed,
                 backend = "cmdstanr", refresh = 0, silent = 2)
pp_prior <- posterior_predict(prior_fit) / matrix(data_list[[1]]$n_occ, nrow = 1000, ncol = nrow(data_list[[1]]), byrow = TRUE)
stamp("🔮 Prior predictive D quantiles (2.5, 50, 97.5%):", paste(round(quantile(pp_prior, c(.025, .5, .975)), 2), collapse = ", "))

# combine = FALSE keeps one fit per dataset, so R-hat, ESS and divergences can
# be checked per fit (R-hat of pooled draws is inflated by between-dataset spread)
fits <- brm_multiple(form, data = data_list, family = beta_binomial(), prior = priors,
                     chains = chains, iter = iter, cores = cores, seed = seed,
                     backend = "cmdstanr", refresh = 0, silent = 2, combine = FALSE,
                     control = list(adapt_delta = 0.95))

# 3. 🩺 Diagnostics per dataset: R-hat, bulk/tail ESS, divergences ----
# ==============================================================================
diag_each <- map_dfr(seq_along(fits), \(i) {
  f <- fits[[i]]; s <- summary(f)
  fx_sd <- bind_rows(as_tibble(s$fixed), as_tibble(s$spec_pars), as_tibble(s$random$marcos))
  np <- nuts_params(f)
  tibble(dataset = i, draw = fit_draws[i], max_rhat = max(fx_sd$Rhat), min_bulk_ess = min(fx_sd$Bulk_ESS),
         min_tail_ess = min(fx_sd$Tail_ESS), divergences = sum(np$Value[np$Parameter == "divergent__"]))
})
write_csv(diag_each, file.path(out, "model_D_diagnostics.csv"))
diag <- diag_each |> summarise(max_rhat = max(max_rhat), min_bulk_ess = min(min_bulk_ess),
                               min_tail_ess = min(min_tail_ess), total_divergences = sum(divergences),
                               n_datasets = n(), post_warmup_draws_per_dataset = chains * iter / 2)
fit <- combine_models(mlist = fits, check_data = FALSE)
saveRDS(fit, file.path(out, "model_D_fit.rds"))
print(diag)

# 4. 📊 Posterior summaries ----
# ==============================================================================
fx <- as_tibble(fixef(fit), rownames = "term")
print(fx)
write_csv(fx, file.path(out, "model_D_summary.csv"))

# Expected D per pair at mean urban cover, and slope of D on urban cover per pair
nd <- expand_grid(pair = levels(draws$pair), urb_z = 0, n_occ = 100)
ep <- posterior_epred(fit, newdata = nd, re_formula = NA) / 100
pair_D <- tibble(pair = nd$pair,
                 D_median = apply(ep, 2, median), D_lo = apply(ep, 2, quantile, .025), D_hi = apply(ep, 2, quantile, .975))
print(pair_D)
write_csv(pair_D, file.path(out, "model_D_pairs.csv"))
contr <- tibble(
  contrast = c("El Niño→El Niño minus El Niño→La Niña", "El Niño→El Niño minus La Niña→El Niño"),
  median = c(median(ep[, 3] - ep[, 1]), median(ep[, 3] - ep[, 2])),
  lo = c(quantile(ep[, 3] - ep[, 1], .025), quantile(ep[, 3] - ep[, 2], .025)),
  hi = c(quantile(ep[, 3] - ep[, 1], .975), quantile(ep[, 3] - ep[, 2], .975)),
  prob_lt0 = c(mean(ep[, 3] - ep[, 1] < 0), mean(ep[, 3] - ep[, 2] < 0)))
print(contr)
write_csv(contr, file.path(out, "model_D_contrasts.csv"))

# Fitted curves over the observed urban range, for the figure
nd2 <- expand_grid(pair = levels(draws$pair), urb_2022 = seq(0, 95, by = 2.5), n_occ = 100) |>
  mutate(urb_z = (urb_2022 - mean(cov$urb_2022)) / sd(cov$urb_2022))
ep2 <- posterior_epred(fit, newdata = nd2, re_formula = NA) / 100
nd2 |> mutate(D_median = apply(ep2, 2, median), D_lo = apply(ep2, 2, quantile, .025), D_hi = apply(ep2, 2, quantile, .975)) |>
  select(-n_occ) |> write_csv(file.path(out, "model_D_curves.csv"))

# 5. 🔍 Posterior predictive check ----
# ==============================================================================
p <- pp_check(fit, ndraws = 100) + ggtitle("Posterior predictive check: unique occurrences (b + c)")
ggsave(file.path(fig, "si_ppcheck_model_D.png"), p, width = 6, height = 4, dpi = 200)
stamp("✅ Done")
