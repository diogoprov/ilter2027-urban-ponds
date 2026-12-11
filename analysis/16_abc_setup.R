# 16_abc_setup.R
# ==============================================================================
# 🐸 Purpose: set up a process-based metacommunity simulation of the Campo Grande
#    ponds (comdynamite::simulate_metacommunity, after Thompson et al. 2020) and an
#    ABC (random-forest ABC of comdynamite: abc_table → abc_fit) that asks which
#    dispersal, niche, competition, climate and detection settings reproduce the
#    three surveys (2018-19, 2021-22, 2023-24) and the within-season baseline.
#    This script builds the inputs, the simulator and the statistics, computes the
#    observed statistics and runs a short PILOT. The full reference table (Settings:
#    run_table) is a separate, longer run, to be confirmed first.
#
#    Model, one step = one breeding season (Sep–Apr):
#      - 20 Campo Grande ponds (all of Leandro's), regional pool of 53 species and
#        phylogeny from comdynamite's `anurans` (GBIF lentic breeders of the Cerrado
#        within 200 km; see ?anurans).
#      - Niche axis = hydrology score of each pond (0–100, ?anurans), shifted every
#        season by clim_effect × the z-score of that season's rain (CHIRPS v3, city
#        mean, Sep–Apr vs 1991–2020): dry seasons act like smaller, shallower ponds.
#        Burn-in seasons draw z from the observed 1991–2013 seasons.
#      - Emigration per species = 10^log_dispersal × (CRC / median CRC)^b_size; CRC
#        drawn each simulation from N(species mean, species SE) (Leandro's measured
#        individuals in Campo Grande).
#      - Local populations are lost with probability `extirpation` per season.
#      - Observation: on each visit a species present is available (calling) with
#        probability `avail`, and an available population of N individuals is
#        detected with probability 1 − (1 − p)^N; 3 visits in 2018-19
#        (Carol), 2 in 2021-22 (Marcos, effort-matched) and 2023-24 (Leandro), and a
#        second independent 2-visit sample in 2021-22 for the within-season baseline.
#    Statistics (12 core ponds, presence/absence): mean richness and gamma per
#    season, mean Sørensen D per pair of seasons, the within-season baseline D,
#    richness–hydrology correlation, and the community mean CRC in 2018-19 and
#    2023-24.
#    ⚠️ Taxa outside the pool and tree (Adenomera diptyx, Elachistocleis spp.) are
#    left out of both observed and simulated statistics.
# Inputs : comdynamite::anurans; data/derived/{pa_long,pond_covariates,phenology_baseline}.csv,
#          data/derived/marcos_draws.rds; data/raw/leandro_2023/traits.txt;
#          data/raw/climate/chirps3_daily_ponds_1991_2024.csv
# Outputs: data/derived/crc_species.csv, abc_season_climate.csv, abc_observed_stats.csv,
#          abc_pilot_table.csv, abc_observed_heldout.csv, abc_simulator.rds (simulator for 17),
#          and abc_table.rds when run_table = TRUE
# ==============================================================================

# ⚙️ Settings ----
# ==============================================================================
burn_in    <- 400        # seasons with resampled 1991–2013 climate before 2014
first_year <- 2014       # first season (Sep 2014–Apr 2015) of the explicit climate
last_year  <- 2023       # last season (Sep 2023–Apr 2024)
visits     <- c("2018-19" = 3, "2021-22" = 2, "2023-24" = 2)  # survey effort (see logs/DECISIONS.md, effort matching)
prior <- list(                       # uniform priors
  log_dispersal = c(-4, log10(0.3)), # emigration probability, as in vignette("abc")
  log_kernel    = log10(c(0.5, 20)), # dispersal kernel scale (km)
  sigma_mean    = c(5, 100),         # mean niche breadth (hydrology units)
  lambda        = c(0, 1),           # phylogenetic signal of niche optima (Pagel's lambda)
  inter_max     = c(0, 1),           # strongest interspecific competition (phylogenetically structured)
  clim_effect   = c(-30, 30),        # shift of the niche axis per SD of seasonal rain (sign left open)
  b_size        = c(-1, 1),          # allometry of emigration on CRC
  log_detect    = c(-2, log10(0.8)), # per-individual detection per visit
  avail         = c(0.1, 1),         # probability that a species present is calling (available) on a visit
  extirpation   = c(0, 0.1)          # probability that a local population is lost in a season (0.3 emptied half the pilot)
)
n_pilot    <- 200        # pilot simulations (timing, coverage of the observed statistics)
run_table  <- TRUE       # full reference table (confirmed by DBP 2026-12-11)
n_table    <- 10000
workers    <- 12         # of 18 cores
seed       <- 20261211

suppressPackageStartupMessages({
  library(tidyverse)
  library(comdynamite)
  library(here)
})
options(comdynamite.cite = FALSE)
stamp <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"), "|", ..., "\n")
der  <- here("data", "derived")
stamp("📦 comdynamite", as.character(packageVersion("comdynamite")))

# 1. 🗺️ Ponds, pool and phylogeny ----
# ==============================================================================
cg    <- anurans$city == "Campo Grande"
pond_id <- rownames(anurans$comm)[cg]                      # Leandro's ids, P01_cg …
pool  <- anurans$pool[cg, ]
pool  <- pool[, colSums(pool) > 0]
species <- colnames(pool)
site_id <- paste0("site", seq_along(pond_id))              # simulate_metacommunity names sites site1 …
rownames(pool) <- site_id
tree  <- ape::keep.tip(anurans$tree, species)
hydro <- anurans$env[cg, "hydrology"]
cov   <- read_csv(file.path(der, "pond_covariates.csv"), show_col_types = FALSE)
core  <- cov |> filter(n_seasons == 3) |> transmute(marcos, leandro, site = site_id[match(leandro, pond_id)]) |> arrange(marcos)
stamp("🗺️ Ponds:", length(pond_id), "| core:", nrow(core), "| pool species:", length(species),
      "| hydrology range:", paste(round(range(hydro)), collapse = "–"))
stopifnot(nrow(core) == 12, !anyNA(core$site))

# 2. 📏 CRC per species (mean ± SE) ----
# ==============================================================================
crc <- read.delim(here("data", "raw", "leandro_2023", "traits.txt")) |>
  filter(region == "cg", !is.na(crc)) |>
  group_by(species = especie) |>
  summarise(n = n(), crc_mean = mean(crc), crc_se = sd(crc) / sqrt(n), .groups = "drop")
# Species measured once have no SE: give them the median relative SE (SE / mean) of species with n ≥ 5
rel_se <- median(with(filter(crc, n >= 5), crc_se / crc_mean))
crc <- crc |>
  mutate(se_source = if_else(is.na(crc_se), "imputed: median SE/mean of species with n >= 5", "observed"),
         crc_se = if_else(is.na(crc_se), crc_mean * rel_se, crc_se))
crc$in_pool <- crc$species %in% species
write_csv(crc, file.path(der, "crc_species.csv"))
stamp("📏 CRC species:", nrow(crc), "| n = 1 (SE imputed):", sum(crc$se_source != "observed"),
      "| relative SE used:", round(rel_se, 3), "| pool species without CRC (emigration not scaled):",
      sum(!species %in% crc$species), "of", length(species))
crc_pool <- crc |> filter(in_pool)

# 3. 🌧️ Seasonal rain z-scores ----
# ==============================================================================
rain <- read_csv(here("data", "raw", "climate", "chirps3_daily_ponds_1991_2024.csv"), show_col_types = FALSE,
                 col_types = cols(date = col_date(), pond = col_character(), pr = col_double())) |>
  mutate(pr = if_else(pr < 0, NA_real_, pr),
         season_year = if_else(month(date) >= 9, year(date), year(date) - 1L)) |>   # Sep y – Aug y+1
  filter(month(date) %in% c(9:12, 1:4)) |>                                          # breeding season Sep–Apr
  group_by(pond, season_year) |>
  summarise(pr = sum(pr), n_days = n(), .groups = "drop") |>
  group_by(season_year) |>
  summarise(rain = mean(pr), n_days = first(n_days), .groups = "drop") |>
  filter(season_year >= 1991, season_year <= last_year)
normal <- rain |> filter(season_year %in% 1991:2019)   # seasons that start and end inside 1991–2020
rain <- rain |> mutate(z = (rain - mean(normal$rain)) / sd(normal$rain))
write_csv(rain, file.path(der, "abc_season_climate.csv"))
stamp("🌧️ Seasons:", nrow(rain), "| z 2018, 2021, 2023:",
      paste(round(rain$z[match(c(2018, 2021, 2023), rain$season_year)], 2), collapse = ", "),
      "| days per season:", paste(unique(rain$n_days), collapse = "/"))
z_burn <- rain$z[rain$season_year < first_year]
z_obs  <- rain$z[match(first_year:last_year, rain$season_year)]
stopifnot(!anyNA(z_obs))
rec_steps <- burn_in + match(c(2018, 2021, 2023), first_year:last_year)

# 4. 📊 Statistics ----
# ==============================================================================
sor <- function(a, b) {                 # Sørensen dissimilarity of two 0/1 vectors; NA if both empty
  s <- sum(a) + sum(b)
  if (s == 0) NA_real_ else 1 - 2 * sum(a & b) / s
}
mean_sor <- function(m1, m2) mean(sapply(seq_len(nrow(m1)), \(i) sor(m1[i, ], m2[i, ])), na.rm = TRUE)
crc_vec <- setNames(crc_pool$crc_mean, crc_pool$species)
cwm_crc <- function(m) {                # mean over ponds of the mean CRC of the measured species present
  m <- m[, colnames(m) %in% names(crc_vec), drop = FALSE]
  v <- apply(m, 1, \(r) if (sum(r) == 0) NA_real_ else mean(crc_vec[colnames(m)[r > 0]]))
  mean(v, na.rm = TRUE)
}
# m18, m21, m23: core ponds × pool species, 0/1; m21b: second independent 2021-22 sample
pond_stats <- function(m18, m21, m21b, m23, h) {
  rs <- list(m18, m21, m23)
  c(S_18 = mean(rowSums(m18)), S_21 = mean(rowSums(m21)), S_23 = mean(rowSums(m23)),
    G_18 = sum(colSums(m18) > 0), G_21 = sum(colSums(m21) > 0), G_23 = sum(colSums(m23) > 0),
    D_18_21 = mean_sor(m18, m21), D_21_23 = mean_sor(m21, m23), D_18_23 = mean_sor(m18, m23),
    D_base = mean_sor(m21, m21b),
    r_hydro = mean(sapply(rs, \(m) suppressWarnings(cor(rowSums(m), h, method = "spearman"))), na.rm = TRUE),
    crc_18 = cwm_crc(m18), crc_23 = cwm_crc(m23))
}

# Held-out statistics, not used to fit the forests, only in the posterior predictive check of 17:
# directionality of each pond's trajectory 2018-19 → 2021-22 → 2023-24 (comdynamite::summary_stats,
# trajectory = TRUE; issue #272) and the SD among ponds of D 2018-19 → 2023-24 (how unevenly ponds changed).
# Path length is left out because it is the sum of D_18_21 and D_21_23, already fitted.
heldout_stats <- function(m18, m21, m23) {
  arr <- array(c(m18, m21, m23), dim = c(dim(m18), 3), dimnames = list(rownames(m18), colnames(m18), c("s18", "s21", "s23")))
  c(traj_dir = unname(summary_stats(arr, trajectory = TRUE)["traj_directionality"]),
    D_18_23_sd = sd(sapply(seq_len(nrow(m18)), \(i) sor(m18[i, ], m23[i, ])), na.rm = TRUE))
}

# 5. 👀 Observed statistics ----
# ==============================================================================
pa <- read_csv(file.path(der, "pa_long.csv"), show_col_types = FALSE)
obs_mat <- function(s) {
  m <- matrix(0, nrow(core), length(species), dimnames = list(core$marcos, species))
  x <- pa |> filter(season == s, marcos %in% core$marcos, taxon %in% species, pa == 1)
  m[cbind(x$marcos, x$taxon)] <- 1
  m
}
dropped <- setdiff(unique(pa$taxon[pa$pa == 1 & pa$marcos %in% core$marcos]), species)
stamp("👀 Taxa left out (not in pool/tree):", paste(dropped, collapse = ", "))
m18 <- obs_mat("2018-19")
m23 <- obs_mat("2023-24")
draws <- readRDS(file.path(der, "marcos_draws.rds"))
h_core <- hydro[match(core$leandro, pond_id)]
to_pool <- function(d) {
  m <- matrix(0, nrow(core), length(species), dimnames = list(core$marcos, species))
  keep <- intersect(colnames(d), species)
  m[, keep] <- (d[core$marcos, keep, drop = FALSE] > 0) * 1
  m
}
# 2021-22 enters through the 999 effort-matched draws: statistics per draw, then the median.
# The baseline D comes from 04 (two disjoint 2-visit samples per pond), not from these draws.
base <- read_csv(file.path(der, "phenology_baseline.csv"), show_col_types = FALSE) |>
  filter(str_detect(type, "random"), marcos %in% core$marcos)
per_draw <- map(draws, \(d) pond_stats(m18, to_pool(d), to_pool(d), m23, h_core)) |> bind_rows()
observed <- apply(per_draw, 2, median, na.rm = TRUE)
observed["D_base"] <- mean(base$D, na.rm = TRUE)
stamp("👀 Observed (2021-22 = median of", nrow(per_draw), "draws; baseline from", nrow(base), "core ponds):")
print(round(observed, 3))
write_csv(enframe(observed, "statistic", "observed"), file.path(der, "abc_observed_stats.csv"))
heldout <- map(draws, \(d) heldout_stats(m18, to_pool(d), m23)) |> bind_rows() |> apply(2, median, na.rm = TRUE)
stamp("👀 Held-out (median of draws):", paste(names(heldout), round(heldout, 3), collapse = " | "))
write_csv(enframe(heldout, "statistic", "observed"), file.path(der, "abc_observed_heldout.csv"))

# 6. 🧪 Simulator ----
# ==============================================================================
shared <- list(coords = anurans$coords[cg, ], hydro = hydro, tree = tree, pool = pool, species = species,
               crc = crc_pool, z_burn = z_burn, z_obs = z_obs, rec_steps = rec_steps, core_site = core$site,
               h_core = h_core, burn_in = burn_in, visits = visits)
simulate_ponds <- function(scenario, shared) {
  sp <- shared$species
  z  <- c(sample(shared$z_burn, shared$burn_in, replace = TRUE), shared$z_obs)
  env_time <- outer(shared$hydro, scenario$clim_effect * z, "+")
  # emigration scaled by body size; species without a measured CRC keep the base rate
  crc_draw <- setNames(rnorm(nrow(shared$crc), shared$crc$crc_mean, shared$crc$crc_se), shared$crc$species)
  rel <- rep(1, length(sp)); names(rel) <- sp
  rel[names(crc_draw)] <- (pmax(crc_draw, 1) / median(shared$crc$crc_mean))^scenario$b_size
  disp <- pmin(10^scenario$log_dispersal * rel, 1)
  landscape <- landscape_points(shared$coords, shared$hydro, 10^scenario$log_kernel, lonlat = TRUE)
  simulate_metacommunity(landscape,
                         species_traits(shared$tree, scenario$lambda, sigma_mean = scenario$sigma_mean,
                                        sigma_sd = scenario$sigma_mean / 2),
                         competition_matrix(shared$tree, "phylo", inter_max = scenario$inter_max),
                         dispersal = disp, n_steps = length(z), env_time = env_time,
                         pool = shared$pool, record_steps = shared$rec_steps,
                         extirpation = scenario$extirpation)
}
# Per-individual detection alone finds a species of tens of individuals almost always; anurans are missed
# mostly because they are not calling on the night. observe_detection() (comdynamite ≥ commit 53af2d8,
# issues #270–#271) has availability per visit and one number of visits per recorded step. It replaced a
# hand-written version of the same model on 2026-12-11 (same mean and SD of detected presences over 300
# draws). The 2021-22 baseline is a second, independent observation of the same season.
summarise_ponds <- function(sim, shared, scenario = NULL) {
  a <- attr(sim, "obs")
  look <- function() observe_detection(sim, detection = 10^a[["log_detect"]], visits = unname(shared$visits),
                                       record = "presence", availability = a[["avail"]])$series[shared$core_site, , ]
  s1 <- look(); s2 <- look()
  pond_stats(s1[, , 1], s1[, , 2], s2[, , 2], s1[, , 3], shared$h_core)
}
# for the posterior predictive check (17): fitted plus held-out statistics from the same observation
summarise_ppc <- function(sim, shared) {
  a <- attr(sim, "obs")
  s1 <- observe_detection(sim, detection = 10^a[["log_detect"]], visits = unname(shared$visits),
                          record = "presence", availability = a[["avail"]])$series[shared$core_site, , ]
  s2 <- observe_detection(sim, detection = 10^a[["log_detect"]], visits = unname(shared$visits),
                          record = "presence", availability = a[["avail"]])$series[shared$core_site, , ]
  c(pond_stats(s1[, , 1], s1[, , 2], s2[, , 2], s1[, , 3], shared$h_core),
    heldout_stats(s1[, , 1], s1[, , 2], s1[, , 3]))
}
# detection is an observation parameter: the simulator carries it to the summary as an attribute
simulate <- function(scenario, shared) {
  sim <- simulate_ponds(scenario, shared)
  attr(sim, "obs") <- c(log_detect = scenario$log_detect, avail = scenario$avail)
  sim
}

# The simulator, its shared inputs and the summaries are saved for 17 (posterior predictive check with new
# simulations). The functions get an environment that holds the helpers they call, so they run after
# readRDS() in a fresh session with comdynamite attached.
kit <- new.env(parent = globalenv())
for (f in c("sor", "mean_sor", "cwm_crc", "crc_vec", "pond_stats", "heldout_stats", "simulate_ponds",
            "summarise_ponds", "summarise_ppc", "simulate")) {
  obj <- get(f)
  if (is.function(obj)) environment(obj) <- kit
  assign(f, obj, envir = kit)
}
saveRDS(list(shared = shared, prior = prior, simulate = kit$simulate, summarise = kit$summarise_ponds,
             summarise_ppc = kit$summarise_ppc), file.path(der, "abc_simulator.rds"))

# 7. 🚦 Pilot ----
# ==============================================================================
future::plan(future::multicore, workers = workers)
t0 <- Sys.time()
pilot <- abc_table(prior, simulate, n = n_pilot, setup = function() shared,
                   summarise = function(sim, shared) summarise_ponds(sim, shared), seed = seed)
secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
pilot_df <- as.data.frame(pilot)
write_csv(pilot_df, file.path(der, "abc_pilot_table.csv"))
stat_names <- names(observed)
cover <- tibble(statistic = stat_names, observed = observed,
                sim_q05 = sapply(stat_names, \(s) quantile(pilot_df[[s]], 0.05, na.rm = TRUE)),
                sim_q50 = sapply(stat_names, \(s) quantile(pilot_df[[s]], 0.50, na.rm = TRUE)),
                sim_q95 = sapply(stat_names, \(s) quantile(pilot_df[[s]], 0.95, na.rm = TRUE)),
                sim_na  = sapply(stat_names, \(s) sum(is.na(pilot_df[[s]])))) |>
  mutate(inside_90 = observed >= sim_q05 & observed <= sim_q95)
print(cover |> mutate(across(where(is.numeric), \(v) round(v, 3))), n = Inf)
stamp("🚦 Pilot:", n_pilot, "simulations in", round(secs), "s with", workers, "workers →",
      "estimated", round(n_table * secs / n_pilot / 60, 1), "min for", n_table)

# 8. 🧮 Full reference table (only when confirmed) ----
# ==============================================================================
if (run_table) {
  tab <- abc_table(prior, simulate, n = n_table, setup = function() shared,
                   summarise = function(sim, shared) summarise_ponds(sim, shared), seed = seed + 1)
  saveRDS(tab, file.path(der, "abc_table.rds"))
  stamp("💾 abc_table.rds:", nrow(as.data.frame(tab)), "simulations")
}
future::plan(future::sequential)
# RUN LOG 2026-12-11 17:34 America/Campo_Grande: 20 ponds (12 core), pool 53 species, CRC for 27 (4 with SE imputed,
#   26 pool species unscaled). Rain z 2018/2021/2023 seasons = −0.08/−0.83/−2.16. Observed: S 6.2/7.6/8.9,
#   D 0.44/0.31/0.43, baseline 0.28. Pilot (200 sims, 2 s): all 13 observed statistics inside the simulated 90% range
#   after adding availability and extirpation ≤ 0.1; with per-individual detection only, simulated D was ~0.05 and
#   D_18_21, D_18_23 fell outside. 60 of 200 simulations had empty core ponds (NA dissimilarities). Possibly stale.
