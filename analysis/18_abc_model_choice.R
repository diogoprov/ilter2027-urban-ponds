# 18_abc_model_choice.R
# ==============================================================================
# 🐸 Purpose: contrast metacommunity models for the Campo Grande ponds by random-forest ABC
#    model choice (comdynamite::abc_choose; Pudlo et al. 2016, as cited in ?abc_choose).
#    Each model is the simulator of 16 with some processes switched off:
#      - full:      species sorting on hydrology, phylogenetic competition, rain-driven
#                   shifts of the environment, dispersal, extirpation (the table of 16);
#      - static:    as full, with the environment constant (clim_effect = 0);
#      - no_comp:   as full, without interspecific competition (inter_max = 0);
#      - neutral:   flat niches, equal maximum growth, and interspecific competition
#                   equal to intraspecific (species equivalent); dispersal, extirpation,
#                   and observation as in full.
#    The confusion matrix says which contrasts the data can resolve; the chosen model
#    and its posterior probability are interpreted only for those.
# Inputs : data/derived/abc_simulator.rds, abc_table.rds (full), abc_observed_stats.csv
# Outputs: data/derived/abc_table_<model>.rds, abc_choice_confusion.csv, abc_choice_error.csv,
#          abc_choice_observed.csv, abc_choice_coverage.csv; run log logs/runs/18_abc_model_choice.log
# ==============================================================================

# ⚙️ Settings ----
# ==============================================================================
n_table   <- 10000     # simulations per model, as in the full table of 16
workers   <- 12
ntree     <- 500
resume    <- TRUE      # keep model tables already written; FALSE forces new ones
seed      <- 20261214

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
stats <- names(observed)

# 2. 🧪 Models: fixed values replace the prior of the processes switched off ----
# ==============================================================================
models <- list(
  static  = list(clim_effect = 0),
  no_comp = list(inter_max = 0),
  neutral = list(neutral = TRUE, sigma_mean = NA, lambda = NA, inter_max = NA, clim_effect = 0)
)
tables <- list(full = as.data.frame(readRDS(file.path(der, "abc_table.rds"))))
for (m in names(models)) {
  out <- file.path(der, paste0("abc_table_", m, ".rds"))
  if (resume && file.exists(out)) {
    tables[[m]] <- as.data.frame(readRDS(out))
    stamp("♻️", m, "table read from disk")
    next
  }
  fixed <- models[[m]]
  prior_m <- kit$prior[setdiff(names(kit$prior), names(fixed))]
  sim_m <- function(scenario, shared) kit$simulate(modifyList(scenario, fixed), shared)
  future::plan(future::multicore, workers = workers)
  t0 <- Sys.time()
  tab <- abc_table(prior_m, sim_m, n = n_table, setup = function() kit$shared, summarise = kit$summarise,
                   seed = seed + match(m, names(models)))
  future::plan(future::sequential)
  saveRDS(tab, paste0(out, ".tmp")); file.rename(paste0(out, ".tmp"), out)   # atomic write
  tables[[m]] <- as.data.frame(tab)
  stamp("💾", m, ":", nrow(tables[[m]]), "simulations in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min")
}

# 3. ⚖️ Balance the models ----
# ==============================================================================
# Simulations whose ponds all emptied give NA statistics and are dropped, as in 17. The share dropped
# differs among models, so each model is subsampled to the same number of complete rows: otherwise the
# forest would favour the model with more rows, an implicit prior.
complete <- map(tables, \(t) t[complete.cases(t[stats]) & apply(is.finite(as.matrix(t[stats])), 1, all), stats])
n_ok <- map_int(complete, nrow)
stamp("⚖️ Complete rows per model:", paste(names(n_ok), n_ok, collapse = " | "))
set.seed(seed)
n_use <- min(n_ok)
ref <- imap(complete, \(t, m) t[sample(nrow(t), n_use), ] |> mutate(model = m)) |> bind_rows()
ref$model <- factor(ref$model, levels = names(tables))
stamp("⚖️", n_use, "rows per model")

# How far the observation is from each model: statistics outside the central 99% of that model's table
coverage <- imap(complete, \(t, m) tibble(model = m, statistic = stats,
                                          inside_99 = map_lgl(stats, \(s) between(observed[[s]], quantile(t[[s]], 0.005),
                                                                                  quantile(t[[s]], 0.995))))) |>
  bind_rows()
print(coverage |> group_by(model) |> summarise(outside = paste(statistic[!inside_99], collapse = ", "), n_outside = sum(!inside_99)))
write_csv(coverage, file.path(der, "abc_choice_coverage.csv"))

# 4. 🌲 Model choice ----
# ==============================================================================
choice <- abc_choose(ref, statistics = stats, ntree = ntree, ncores = workers)
stamp("🌲 Out-of-bag error:"); print(choice$error)
stamp("🌲 Confusion (rows: true model; columns: chosen):"); print(choice$confusion)
write_csv(as_tibble(as.data.frame.matrix(choice$confusion), rownames = "true_model"), file.path(der, "abc_choice_confusion.csv"))
write_csv(tibble(error = list(choice$error)) |> unnest_longer(error, indices_to = "what"), file.path(der, "abc_choice_error.csv"))
chosen <- predict(choice, observed, ntree = ntree, ncores = workers)
print(chosen)
write_csv(as_tibble(chosen), file.path(der, "abc_choice_observed.csv"))

# Pairwise contrasts of each reduced model against full, which isolate one process at a time
pairwise <- map(setdiff(names(tables), "full"), \(m) {
  r <- ref |> filter(model %in% c("full", m)) |> mutate(model = droplevels(model))
  ch <- abc_choose(r, statistics = stats, ntree = ntree, ncores = workers)
  pr <- predict(ch, observed, ntree = ntree, ncores = workers)
  tibble(contrast = paste("full vs", m), oob_error = unname(ch$error[1]), chosen = as.character(pr$model),
         probability = pr$probability)
}) |> bind_rows()
print(pairwise)
write_csv(pairwise, file.path(der, "abc_choice_pairwise.csv"))
# RUN LOG 2026-12-11 21:35 America/Campo_Grande: complete rows full 6924, static 7299, no_comp 7343, neutral 6316 → 6316 each.
#   Observation outside the central 99% of the neutral table for S_21, S_23, G_18, G_21, G_23; inside the others.
#   Four models: OOB error 0.40 (full and static confused); chosen static, P = 0.61. Pairwise: full vs neutral error
#   0.22, full chosen, P = 0.92; full vs no_comp error 0.13, no_comp chosen, P = 0.72; full vs static error 0.43
#   (near 0.5: not resolvable), static P = 0.64. Possibly stale.
# RUN LOG 2026-12-13 18:05 America/Campo_Grande: per-visit data. 6316 rows per model; neutral outside central 99% for S_21, S_23,
#   G_18–G_23. Four models OOB 0.40 (static 0.61). full vs static 0.41 (static 0.67); full vs no_comp 0.13 (no_comp 0.70);
#   full vs neutral 0.22 (full 0.94). Supersedes the RUN LOG above. Possibly stale.
