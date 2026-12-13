# 19_abc_reversible.R
# ==============================================================================
# 🐸 Purpose: test whether reversible fluctuations explain the low directionality of the
#    pond trajectories. In the posterior predictive check of 17, ponds turned back between
#    seasons more than the full model allows (held-out traj_dir 0.33 vs 0.49 predicted). The
#    full model has one source of change between seasons that is shared and, over the three
#    surveys, directional: the city's rain fell steadily (z = −0.08, −0.83, −2.16). Two
#    reversible processes are added to it, one at a time:
#      - fluct: each pond's hydrology deviates every season by an independent normal draw
#               (SD fluct_sd), not tied to rain and not carried over (e.g., local hydroperiod);
#      - skip:  each local population breeds (calls) in a season with probability `breed`,
#               independently among seasons; it persists but skips the pond that season.
#      - dorm:  individuals are dormant (do not breed, are not counted, do not compete or
#               disperse) in a season with probability 1 − germination and survive dormancy with
#               probability `survival` (comdynamite::dormancy_control; experimental). Unlike skip,
#               each individual decides on its own, and dormancy feeds back on the dynamics.
#    For each model: fit (fitted statistics of 16), posterior of the new parameter, and a
#    posterior predictive check with new simulations on the held-out statistics. Then
#    random-forest model choice among full, fluct, skip and dorm, first on the fitted statistics
#    only (the clean test), then adding the held-out ones (exploratory: these statistics
#    motivated the new models, so this second choice is not an independent test).
# Inputs : data/derived/abc_simulator.rds, abc_observed_stats.csv, abc_observed_heldout.csv
# Outputs: data/derived/abc_table_rev_<model>.rds, abc_rev_coverage.csv, abc_rev_recovery.csv,
#          abc_rev_posterior.csv, abc_rev_ppc.csv, abc_rev_choice.csv;
#          run log logs/runs/19_abc_reversible.log
# ==============================================================================

# ⚙️ Settings ----
# ==============================================================================
extra_prior <- list(
  fluct = list(fluct_sd = c(0, 40)),   # SD of the seasonal deviation of each pond's hydrology (0–100 scale; observed SD among ponds ≈ 22)
  skip  = list(breed = c(0.3, 1)),     # probability that a local population breeds in a season
  dorm  = list(germination = c(0.05, 1),   # probability that an individual is active (breeds) in a season
               survival = c(0.5, 1))       # survival of a dormant (non-breeding) individual over a season
)
n_table  <- 10000     # simulations per model, as in 16 and 18
workers  <- 12
ntree    <- 500
n_test   <- 300       # recovery test simulations
level    <- 0.9
n_ppc    <- 500       # new simulations per model for the posterior predictive check
resume   <- TRUE      # keep model tables already written; FALSE forces new ones
seed     <- 20261215

suppressPackageStartupMessages({
  library(tidyverse)
  library(comdynamite)
  library(here)
})
options(comdynamite.cite = FALSE)
stamp <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"), "|", ..., "\n")
der <- here("data", "derived")

# 1. 📥 Simulator and observation ----
# ==============================================================================
kit <- readRDS(file.path(der, "abc_simulator.rds"))
observed <- read_csv(file.path(der, "abc_observed_stats.csv"), show_col_types = FALSE) |> deframe()
heldout  <- read_csv(file.path(der, "abc_observed_heldout.csv"), show_col_types = FALSE) |> deframe()
stats  <- names(observed)
hstats <- names(heldout)
stamp("📥 Observed held-out:", paste(hstats, round(heldout, 3), collapse = " | "))

# 2. 🧪 Reference tables (fitted and held-out statistics) ----
# ==============================================================================
# full is simulated again here because its table of 16 has no held-out statistics; the simulator is the
# same (the new processes are off unless the scenario carries their parameter).
priors <- c(list(full = kit$prior), map(extra_prior, \(p) c(kit$prior, p)))
tables <- list()
for (m in names(priors)) {
  out <- file.path(der, paste0("abc_table_rev_", m, ".rds"))
  if (resume && file.exists(out)) {
    tables[[m]] <- as.data.frame(readRDS(out))
    stamp("♻️", m, "table read from disk")
    next
  }
  future::plan(future::multicore, workers = workers)
  t0 <- Sys.time()
  tab <- abc_table(priors[[m]], kit$simulate, n = n_table, setup = function() kit$shared,
                   summarise = kit$summarise_ppc, seed = seed + match(m, names(priors)))
  future::plan(future::sequential)
  saveRDS(tab, paste0(out, ".tmp")); file.rename(paste0(out, ".tmp"), out)   # atomic write
  tables[[m]] <- as.data.frame(tab)
  stamp("💾", m, ":", nrow(tables[[m]]), "simulations in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min")
}
# Simulations whose ponds all emptied give NA statistics and are dropped, as in 17 and 18
all_stats <- c(stats, hstats)
complete <- imap(tables, \(t, m) {
  params <- names(priors[[m]])
  t[complete.cases(t[c(params, all_stats)]) & apply(is.finite(as.matrix(t[all_stats])), 1, all), c(params, all_stats)]
})
stamp("📥 Complete rows:", paste(names(complete), map_int(complete, nrow), collapse = " | "))

# Prior predictive position of the observation: share of each model's table below the observed value
coverage <- imap(complete, \(t, m) tibble(model = m, statistic = all_stats,
                                          observed = c(observed, heldout)[all_stats],
                                          q05 = map_dbl(all_stats, \(s) quantile(t[[s]], 0.05)),
                                          q50 = map_dbl(all_stats, \(s) quantile(t[[s]], 0.50)),
                                          q95 = map_dbl(all_stats, \(s) quantile(t[[s]], 0.95)),
                                          share_below = map_dbl(all_stats, \(s) mean(t[[s]] < c(observed, heldout)[[s]])))) |>
  bind_rows()
print(coverage |> filter(statistic %in% c(hstats, "D_18_21", "D_21_23", "D_18_23")) |>
        mutate(across(where(is.numeric), \(v) round(v, 3))), n = Inf)
write_csv(coverage, file.path(der, "abc_rev_coverage.csv"))

# 3. 🌲 Fit, recovery, posterior and posterior predictive check per model ----
# ==============================================================================
rec_all <- list(); post_all <- list(); ppc_all <- list()
for (m in names(complete)) {
  params <- names(priors[[m]])
  tab <- complete[[m]]
  rec <- abc_recovery(tab, parameters = params, statistics = stats, n_test = n_test, level = level,
                      ntree = ntree, ncores = workers, seed = seed)
  fit <- abc_fit(tab, parameters = params, statistics = stats, ntree = ntree, ncores = workers)
  post <- as_tibble(predict(fit, observed, level = level, ncores = workers)) |>
    left_join(as_tibble(rec) |> select(parameter, r2, coverage), by = "parameter")
  future::plan(future::multicore, workers = workers)
  ppc <- abc_ppc(fit, c(observed, heldout), tab, statistics = all_stats, n = n_ppc,
                 simulate = kit$simulate, setup = function() kit$shared, summarise = kit$summarise_ppc, seed = seed)
  future::plan(future::sequential)
  rec_all[[m]]  <- as_tibble(rec) |> mutate(model = m)
  post_all[[m]] <- post |> mutate(model = m)
  ppc_all[[m]]  <- as_tibble(ppc) |> mutate(model = m, held_out = statistic %in% hstats)
  stamp("🌲", m, "| new parameter:",
        paste(post$parameter[post$parameter %in% names(extra_prior[[m]])],
              round(post$estimate[post$parameter %in% names(extra_prior[[m]])], 3),
              "R²", round(post$r2[post$parameter %in% names(extra_prior[[m]])], 2), collapse = " "),
        "| PPC p traj_dir:", round(ppc_all[[m]]$p[ppc_all[[m]]$statistic == "traj_dir"], 3),
        "| fitted statistics with p < 0.05:", paste(ppc_all[[m]]$statistic[!ppc_all[[m]]$held_out & ppc_all[[m]]$p < 0.05], collapse = ", "))
}
rec_all <- bind_rows(rec_all); post_all <- bind_rows(post_all); ppc_all <- bind_rows(ppc_all)
write_csv(rec_all, file.path(der, "abc_rev_recovery.csv"))
write_csv(post_all, file.path(der, "abc_rev_posterior.csv"))
write_csv(ppc_all, file.path(der, "abc_rev_ppc.csv"))
print(post_all |> select(model, parameter, estimate, low, high, r2) |> mutate(across(where(is.numeric), \(v) round(v, 3))), n = Inf)
print(ppc_all |> filter(held_out) |> select(model, statistic, observed, median, low, high, p) |>
        mutate(across(where(is.numeric), \(v) round(v, 3))))

# 4. ⚖️ Model choice ----
# ==============================================================================
# Balanced tables (same number of complete rows per model, as in 18). Pairwise contrasts against full
# isolate one process at a time; the three-model choice is reported as well.
set.seed(seed)
n_use <- min(map_int(complete, nrow))
ref <- imap(complete, \(t, m) t[sample(nrow(t), n_use), all_stats] |> mutate(model = m)) |> bind_rows()
ref$model <- factor(ref$model, levels = names(complete))
stamp("⚖️", n_use, "rows per model")
choose_on <- function(r, s, label) {
  ch <- abc_choose(r, statistics = s, ntree = ntree, ncores = workers)
  pr <- predict(ch, c(observed, heldout)[s], ntree = ntree, ncores = workers)
  tibble(contrast = paste(levels(droplevels(r$model)), collapse = " vs "), statistics = label,
         oob_error = unname(ch$error[1]), chosen = as.character(pr$model), probability = pr$probability)
}
contrasts <- list(levels(ref$model), c("full", "fluct"), c("full", "skip"), c("fluct", "skip"),
                  c("full", "dorm"), c("skip", "dorm"))
choice <- bind_rows(
  map(contrasts, \(k) choose_on(ref |> filter(model %in% k) |> mutate(model = droplevels(model)), stats, "fitted")),
  map(contrasts, \(k) choose_on(ref |> filter(model %in% k) |> mutate(model = droplevels(model)), all_stats,
                                "fitted + held-out (exploratory)"))
)
print(choice |> mutate(across(where(is.numeric), \(v) round(v, 3))))
write_csv(choice, file.path(der, "abc_rev_choice.csv"))
stamp("✅ Done")
# RUN LOG 2026-12-11 23:41 America/Campo_Grande: complete rows full 6309, fluct 5853, skip 6401. PPC traj_dir p: full 0.048,
#   fluct 0.044, skip 0.304 (predicted 0.41, 0.30–0.57, vs observed 0.33). breed 0.86 (0.67–0.98), R² 0.79; fluct_sd 17
#   (1.7–38), R² −0.06. Choice on fitted statistics: full vs skip error 0.15, skip P = 0.87; full vs fluct error 0.48;
#   three models error 0.42, skip P = 0.77. Possibly stale.
# RUN LOG 2026-12-12 00:36 America/Campo_Grande: skip via observe_detection(step_availability); dorm added. Complete rows full
#   6309, fluct 5853, skip 6384, dorm 9060. PPC traj_dir p: full 0.04, fluct 0.02, skip 0.21, dorm 0.10. breed 0.84
#   (0.67–0.97), R² 0.75; germination and survival R² < 0.05. Fitted statistics: full vs skip error 0.15 (skip 0.86);
#   skip vs dorm 0.12 (skip 0.75); full vs dorm 0.33 (dorm 0.69); four models 0.49 (skip 0.57). Supersedes the RUN LOG
#   above. Possibly stale.
# RUN LOG 2026-12-13 18:05 America/Campo_Grande: per-visit data. 5853 rows per model. PPC traj_dir p: full 0.068, fluct 0.069, skip
#   0.25, dorm 0.17. breed 0.83 (0.65–0.97), R² 0.75. Fitted: full vs skip 0.15 (skip 0.89); skip vs dorm 0.12 (skip 0.68);
#   full vs dorm 0.33 (dorm 0.79); full vs fluct 0.48; four models 0.49 (skip 0.65). Supersedes the RUN LOGs above. Possibly stale.
