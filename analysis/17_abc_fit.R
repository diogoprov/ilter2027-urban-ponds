# 17_abc_fit.R
# ==============================================================================
# 🐸 Purpose: fit the random-forest ABC (comdynamite::abc_fit) on the reference table of
#    16_abc_setup.R and check it in the order that decides what can be interpreted:
#    (1) recovery on pseudo-observations from the prior (R², coverage of 90% intervals),
#    (2) whether the observation lies inside the simulated statistics (abc_diagnose),
#    (3) the posterior, (4) posterior predictive checks with new simulations, on the fitted
#    statistics and on two held out of the fit. Only parameters with recovery R² ≥
#    r2_min are reported as informative; the others are left at "prior not updated".
# Inputs : data/derived/abc_table.rds, abc_observed_stats.csv, abc_observed_heldout.csv, abc_simulator.rds
# Outputs: data/derived/abc_recovery.csv, abc_posterior.csv, abc_diagnose.csv, abc_ppc.csv,
#          abc_importance.csv; run log logs/runs/17_abc_fit.log
# ==============================================================================

# ⚙️ Settings ----
# ==============================================================================
ntree    <- 500
ncores   <- 12
n_test   <- 300      # pseudo-observations for recovery
level    <- 0.9      # credible interval
r2_min   <- 0.3      # below this, the statistics barely narrow the prior
n_ppc    <- 500
seed     <- 20261212

suppressPackageStartupMessages({
  library(tidyverse)
  library(comdynamite)
  library(here)
})
options(comdynamite.cite = FALSE)
stamp <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"), "|", ..., "\n")
der <- here("data", "derived")

# 1. 📥 Table and observation ----
# ==============================================================================
tab <- as.data.frame(readRDS(file.path(der, "abc_table.rds")))
observed <- read_csv(file.path(der, "abc_observed_stats.csv"), show_col_types = FALSE) |> deframe()
stats  <- names(observed)
params <- setdiff(names(tab), stats)
params <- params[sapply(tab[params], is.numeric)]
# Simulations where a core pond ended empty give NA dissimilarities; they cannot be compared with
# the observation (no core pond was empty in the field), so they are dropped, and counted.
ok <- complete.cases(tab[c(params, stats)]) & apply(is.finite(as.matrix(tab[stats])), 1, all)
stamp("📥 Table:", nrow(tab), "simulations |", sum(!ok), "dropped (NA statistics) |", sum(ok), "kept")
stamp("   parameters:", paste(params, collapse = ", "))
tab <- tab[ok, c(params, stats)]

# 2. 🔁 Recovery ----
# ==============================================================================
rec <- abc_recovery(tab, parameters = params, statistics = stats, n_test = n_test, level = level,
                    ntree = ntree, ncores = ncores, seed = seed)
print(rec, digits = 2)
write_csv(as_tibble(rec, rownames = "parameter"), file.path(der, "abc_recovery.csv"))

# 3. 🌲 Fit and diagnose the observation ----
# ==============================================================================
fit <- abc_fit(tab, parameters = params, statistics = stats, ntree = ntree, ncores = ncores)
dia <- abc_diagnose(fit, observed)
print(dia[c("parameter", "n_positive", "ess", "n_outside", "outside")], digits = 2)
write_csv(dia |> mutate(outside = map_chr(outside, \(v) paste(v, collapse = ";"))), file.path(der, "abc_diagnose.csv"))

# 4. 📈 Posterior ----
# ==============================================================================
post <- predict(fit, observed, level = level, ncores = ncores)
post <- as_tibble(post)
rec_r2 <- as_tibble(rec) |> select(parameter, r2, coverage)
post <- post |>
  left_join(rec_r2, by = "parameter") |>
  mutate(informative = r2 >= r2_min,
         prior_low = map_dbl(parameter, \(p) min(tab[[p]])),
         prior_high = map_dbl(parameter, \(p) max(tab[[p]])))
print(post, n = Inf, width = Inf)
write_csv(post, file.path(der, "abc_posterior.csv"))
imp <- abc_importance(fit)
write_csv(as_tibble(imp), file.path(der, "abc_importance.csv"))

# 5. 🔍 Posterior predictive checks with new simulations ----
# ==============================================================================
# Rows are drawn from the posterior weights, and each drawn parameter set is simulated again
# (simulator saved by 16) and observed with new detection draws. Two statistics were held out of the fit
# (trajectory directionality, SD among ponds of D 2018-19 → 2023-24), so they test the model out of sample;
# the 13 fitted statistics check whether the posterior reproduces what it was fitted on.
kit <- readRDS(file.path(der, "abc_simulator.rds"))
heldout <- read_csv(file.path(der, "abc_observed_heldout.csv"), show_col_types = FALSE) |> deframe()
future::plan(future::multicore, workers = ncores)
ppc <- abc_ppc(fit, c(observed, heldout), tab, statistics = c(stats, names(heldout)), n = n_ppc,
               simulate = kit$simulate, setup = function() kit$shared, summarise = kit$summarise_ppc, seed = seed)
future::plan(future::sequential)
ppc <- as_tibble(ppc) |> mutate(held_out = statistic %in% names(heldout))
print(ppc, n = Inf)
write_csv(ppc, file.path(der, "abc_ppc.csv"))
stamp("🔍 PPC (new simulations):", n_ppc, "draws | statistics with p < 0.05:",
      paste(ppc$statistic[ppc$p < 0.05], collapse = ", "))

# RUN LOG 2026-12-11 17:40 America/Campo_Grande: 10000 simulations, 3234 dropped (empty core ponds), 6766 kept.
#   Recovery R² ≥ 0.3: avail 0.72, log_dispersal 0.53, inter_max 0.51, extirpation 0.33; coverage 0.86–0.94.
#   Not identifiable (R² < 0.14): clim_effect, b_size, log_kernel, lambda, sigma_mean, log_detect.
#   Posterior (median, 90%): avail 0.71 (0.43–0.95); log10 emigration −1.80 (−3.20 to −0.92);
#   inter_max 0.15 (0.02–0.35); extirpation 0.078 (0.017–0.095), against the prior's upper limit 0.1.
#   Observation inside the table for all statistics; ESS 71–182. PPC (table rows): no p < 0.05. Possibly stale.
# RUN LOG 2026-12-11 19:41 America/Campo_Grande: rerun with comdynamite 53af2d8 (package availability/visits).
#   6774 of 10000 kept. Recovery R² ≥ 0.3: avail 0.77, log_dispersal 0.56, inter_max 0.47; extirpation fell to
#   0.25 (below r2_min). Posterior: avail 0.67 (0.41–0.95), log10 emigration −1.89 (−3.52 to −0.85),
#   inter_max 0.16 (0.02–0.39). PPC with 500 new simulations: no p < 0.05; held-out traj_dir p = 0.98,
#   D_18_23_sd p = 0.55. Supersedes the RUN LOG above. Possibly stale.
# RUN LOG 2026-12-11 21:29 America/Campo_Grande: redesign (all ponds, Marcos visits). 6924 of 10000 kept. Recovery
#   R²: avail 0.85, log_dispersal 0.61, inter_max 0.52, extirpation 0.40 (informative); log_detect 0.29, others < 0.11.
#   Posterior: avail 0.74 (0.50–0.97), log10 emigration −1.78 (−3.68 to −0.78), inter_max 0.12 (0.02–0.31),
#   extirpation 0.073 (0.029–0.098). PPC: fitted statistics all p > 0.1; held-out traj_dir observed 0.33 vs predicted
#   0.49 (0.36–0.68), p = 0.028 and 0.064 in two reruns (forests with 12 threads are not deterministic). Possibly stale.
# RUN LOG 2026-12-13 18:05 America/Campo_Grande: per-visit data of 2018 and 2023-24. Recovery R²: avail 0.85, log_dispersal 0.60,
#   inter_max 0.54, extirpation 0.41, log_detect 0.28; others ≤ 0.11. PPC: no statistic p < 0.05; traj_dir p 0.085.
#   Supersedes the RUN LOGs above. Possibly stale.
