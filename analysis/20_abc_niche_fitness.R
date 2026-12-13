# 20_abc_niche_fitness.R
# ==============================================================================
# 🐸 Purpose: ask whether the departure from neutrality (18) comes from niche differences,
#    fitness differences, or both (in the sense of Chesson 2000, as framed for metacommunities
#    by Thompson et al. 2020). All models include the per-season breeding probability of 19
#    (skip), the model that passed the posterior predictive check. Models:
#      - full:         niches on hydrology (optima, breadth), unequal r_max (2–8), phylogenetic
#                      competition (stabilizing when inter_max < 1) — the skip table of 19;
#      - niche_only:   niches and competition as in full; equal r_max (5) and equal niche breadth;
#      - fitness_only: flat niches, interspecific = intraspecific competition, unequal r_max (2–8);
#      - neutral:      flat niches, equal r_max, interspecific = intraspecific competition.
#    Niche breadth is held equal in niche_only because a broader niche lets a species grow well in
#    more ponds, which is a fitness difference. Climate is fixed at 0 where niches are flat (the
#    environment then has no effect).
#    Random-forest model choice on the fitted statistics, and on fitted + held-out statistics
#    (directionality is legitimate information once skip is in every model).
# Inputs : data/derived/abc_simulator.rds, abc_table_rev_skip.rds (from 19), abc_observed_stats.csv,
#          abc_observed_heldout.csv
# Outputs: data/derived/abc_table_nf_<model>.rds, abc_nf_coverage.csv, abc_nf_confusion.csv, abc_nf_choice.csv;
#          run log logs/runs/20_abc_niche_fitness.log
# ==============================================================================

# ⚙️ Settings ----
# ==============================================================================
breed_prior <- c(0.3, 1)   # as in 19
n_table  <- 10000
workers  <- 12
ntree    <- 500
resume   <- TRUE           # keep model tables already written; FALSE forces new ones
seed     <- 20261216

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
stats <- names(observed)
all_stats <- c(stats, names(heldout))
obs_all <- c(observed, heldout)

# 2. 🧪 Models ----
# ==============================================================================
# fixed: values that replace the prior of the processes switched off; switches are read by the simulator of 16
models <- list(
  niche_only   = list(equal_fitness = TRUE),
  fitness_only = list(flat_niche = TRUE, equal_comp = TRUE, sigma_mean = NA, lambda = NA, inter_max = NA, clim_effect = 0),
  neutral      = list(neutral = TRUE, sigma_mean = NA, lambda = NA, inter_max = NA, clim_effect = 0)
)
base_prior <- c(kit$prior, list(breed = breed_prior))
tables <- list(full = as.data.frame(readRDS(file.path(der, "abc_table_rev_skip.rds"))))
for (m in names(models)) {
  out <- file.path(der, paste0("abc_table_nf_", m, ".rds"))
  if (resume && file.exists(out)) {
    tables[[m]] <- as.data.frame(readRDS(out))
    stamp("♻️", m, "table read from disk")
    next
  }
  fixed <- models[[m]]
  prior_m <- base_prior[setdiff(names(base_prior), names(fixed))]
  sim_m <- function(scenario, shared) kit$simulate(modifyList(scenario, fixed), shared)
  future::plan(future::multicore, workers = workers)
  t0 <- Sys.time()
  tab <- abc_table(prior_m, sim_m, n = n_table, setup = function() kit$shared, summarise = kit$summarise_ppc,
                   seed = seed + match(m, names(models)))
  future::plan(future::sequential)
  saveRDS(tab, paste0(out, ".tmp")); file.rename(paste0(out, ".tmp"), out)   # atomic write
  tables[[m]] <- as.data.frame(tab)
  stamp("💾", m, ":", nrow(tables[[m]]), "simulations in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min")
}

# 3. ⚖️ Balance and coverage ----
# ==============================================================================
complete <- map(tables, \(t) t[complete.cases(t[all_stats]) & apply(is.finite(as.matrix(t[all_stats])), 1, all), all_stats])
n_ok <- map_int(complete, nrow)
stamp("⚖️ Complete rows per model:", paste(names(n_ok), n_ok, collapse = " | "))
set.seed(seed)
n_use <- min(n_ok)
ref <- imap(complete, \(t, m) t[sample(nrow(t), n_use), ] |> mutate(model = m)) |> bind_rows()
ref$model <- factor(ref$model, levels = names(tables))
stamp("⚖️", n_use, "rows per model")
coverage <- imap(complete, \(t, m) tibble(model = m, statistic = all_stats, observed = obs_all[all_stats],
                                          inside_99 = map_lgl(all_stats, \(s) between(obs_all[[s]], quantile(t[[s]], 0.005),
                                                                                      quantile(t[[s]], 0.995))))) |>
  bind_rows()
print(coverage |> group_by(model) |> summarise(n_outside = sum(!inside_99), outside = paste(statistic[!inside_99], collapse = ", ")))
write_csv(coverage, file.path(der, "abc_nf_coverage.csv"))

# 4. 🌲 Model choice ----
# ==============================================================================
choose_on <- function(k, s, label) {
  r <- ref |> filter(model %in% k) |> mutate(model = droplevels(model))
  ch <- abc_choose(r, statistics = s, ntree = ntree, ncores = workers)
  pr <- predict(ch, obs_all[s], ntree = ntree, ncores = workers)
  list(row = tibble(contrast = paste(k, collapse = " vs "), statistics = label, oob_error = unname(ch$error[1]),
                    chosen = as.character(pr$model), probability = pr$probability),
       confusion = as_tibble(as.data.frame.matrix(ch$confusion), rownames = "true_model") |>
         mutate(contrast = paste(k, collapse = " vs "), statistics = label))
}
contrasts <- list(names(tables),                  # all four
                  c("full", "niche_only"),        # do fitness differences matter, given niches?
                  c("full", "fitness_only"),      # do niche differences matter, given fitness differences?
                  c("niche_only", "fitness_only"),
                  c("fitness_only", "neutral"))   # do fitness differences alone depart from neutrality?
res <- c(map(contrasts, \(k) choose_on(k, stats, "fitted")),
         map(contrasts, \(k) choose_on(k, all_stats, "fitted + held-out")))
choice <- map(res, "row") |> bind_rows()
confusion <- map(res, "confusion") |> bind_rows()
print(choice |> mutate(across(where(is.numeric), \(v) round(v, 3))))
print(confusion |> filter(contrast == paste(names(tables), collapse = " vs ")))
write_csv(choice, file.path(der, "abc_nf_choice.csv"))
write_csv(confusion, file.path(der, "abc_nf_confusion.csv"))
stamp("✅ Done")
# RUN LOG 2026-12-11 23:50 America/Campo_Grande: complete rows full 6401, niche_only 5622, fitness_only 4514, neutral 4617 →
#   4514 each. Outside central 99%: fitness_only and neutral S_18–S_23, G_18–G_23; full and niche_only none. Fitted
#   statistics: four models error 0.38, niche_only P = 0.58; full vs niche_only 0.30 (niche_only 0.62); full vs
#   fitness_only 0.10 (full 1.0); niche_only vs fitness_only 0.05 (niche_only 1.0); fitness_only vs neutral 0.22
#   (neutral 1.0). With held-out statistics: same. Possibly stale.
# RUN LOG 2026-12-12 00:47 America/Campo_Grande: rerun with step_availability. Rows 4511 each. Same coverage failures for
#   fitness_only and neutral. full vs niche_only 0.30 (niche_only 0.56); full vs fitness_only 0.10 (full 1.0); niche_only vs
#   fitness_only 0.05 (niche_only 1.0); fitness_only vs neutral 0.22 (neutral 1.0). Supersedes the RUN LOG above. Possibly stale.
# RUN LOG 2026-12-13 18:05 America/Campo_Grande: per-visit data. 4511 rows per model; fitness_only and neutral outside for S and G of
#   all seasons. full vs niche_only 0.31 (niche_only 0.61); full vs fitness_only 0.10 (full 1.0); niche_only vs fitness_only
#   0.05 (niche_only 1.0); fitness_only vs neutral 0.22 (neutral 1.0). Supersedes the RUN LOG above. Possibly stale.
