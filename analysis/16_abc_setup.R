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
#        drawn each simulation from a lognormal with the species mean and SE
#        (comdynamite::draw_trait_means; Leandro's measured individuals in Campo Grande).
#      - Local populations are lost with probability `extirpation` per season.
#      - Observation (comdynamite::observe_detection): on each visit a species present
#        is available (calling) with probability `avail`, and an available population
#        of N individuals is detected with probability 1 − (1 − p)^N. Every pond keeps
#        the visits it had: 3 in 2018-19 (Carol, 12 ponds), 2–7 in 2021-22 (Marcos,
#        18 ponds, all his visits), 2 in 2023-24 (Leandro, 20 ponds).
#    Statistics (presence/absence, all ponds surveyed in each season): mean richness and
#    gamma per season, mean Sørensen D per pair of seasons (ponds shared by the pair),
#    the within-season baseline D (two disjoint 2-visit halves of Marcos's ponds with
#    ≥ 4 visits), per season the mean fraction of a pond's visits in which a recorded
#    species was detected and the share recorded in one visit only (all three surveys
#    have per-visit records since 2026-12-13), the richness–hydrology correlation, and
#    the community mean CRC per season.
#    ⚠️ Adenomera diptyx (outside the pool and tree) is left out; Elachistocleis is one
#    taxon (genus) in observed and simulated statistics; Marcos's P10 is left out (no
#    counterpart among Leandro's ponds, so no coordinates or hydrology).
# Inputs : comdynamite::anurans (pool, tree, coordinates, hydrology; not its `comm`, which pools Leandro's 2023-24
#          visits with 2021-23 records); data/derived/{pond_covariates,carol_visits,marcos_visits,leandro_visits,
#          phenology_baseline_draws}.csv; data/raw/leandro_2023/traits.txt;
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
seed       <- 20261213

suppressPackageStartupMessages({
  library(tidyverse)
  library(comdynamite)
  library(here)
})
options(comdynamite.cite = FALSE)
stamp <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"), "|", ..., "\n")
der  <- here("data", "derived")
stamp("📦 comdynamite", as.character(packageVersion("comdynamite")))

# 1. 🗺️ Ponds, pool, phylogeny and survey design ----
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
# Statistics use the taxa that all three surveys can tell apart: Elachistocleis was recorded to genus in
# 2018-19 and 2021-22 (Elachistocleis spp.), so the three pool species of the genus are one taxon here.
# Adenomera diptyx is outside the pool and tree and cannot be simulated.
genus_elach <- grep("^Elachistocleis_", species, value = TRUE)
stat_taxa   <- c(setdiff(species, genus_elach), "Elachistocleis")
collapse_taxa <- function(m) {          # sites × pool species (0/1, NA rows) → sites × stat_taxa
  out <- cbind(m[, setdiff(species, genus_elach), drop = FALSE],
               Elachistocleis = apply(m[, genus_elach, drop = FALSE], 1, max))
  out[, stat_taxa, drop = FALSE]
}
# Survey design: visits per pond (rows = the 20 simulated ponds) and season; NA = not surveyed.
# Marcos's P10 has no counterpart among Leandro's ponds, so it has no coordinates or hydrology in
# `anurans` and is left out of 2018-19 and 2021-22. Leandro's P11_cg and P13_cg are in no other survey.
seasons <- c("2018-19", "2021-22", "2023-24")
# Per-visit records of the three surveys (01): pond (Leandro's id), season, date, taxon, pa. Empty visits are kept
# (taxon NA), so that each pond has the number of visits it had in the field.
cv <- read_csv(file.path(der, "carol_visits.csv"), show_col_types = FALSE) |>
  left_join(cov |> select(marcos, leandro), by = "marcos") |>
  transmute(leandro, season = "2018-19", date, taxon, pa = as.integer(abund > 0))
mv <- read_csv(file.path(der, "marcos_visits.csv"), show_col_types = FALSE) |>
  left_join(cov |> select(marcos, leandro), by = "marcos") |>
  transmute(leandro, season = "2021-22", date, taxon, pa)
lv <- read_csv(file.path(der, "leandro_visits.csv"), show_col_types = FALSE) |>
  transmute(leandro, season = "2023-24", date, taxon, pa = if_else(is.na(taxon), 0L, 1L))
visits_all <- bind_rows(cv, mv, lv) |>
  filter(!is.na(leandro), leandro %in% pond_id) |>
  mutate(taxon = if_else(str_detect(taxon, "^Elachistocleis"), "Elachistocleis", taxon))
n_vis <- visits_all |> distinct(leandro, season, date) |> count(leandro, season)
design <- matrix(NA_integer_, length(pond_id), 3, dimnames = list(pond_id, seasons))
design[cbind(n_vis$leandro, n_vis$season)] <- n_vis$n   # Carol 3, Marcos 2–7, Leandro 2 visits
rownames(design) <- site_id
k_max <- max(design, na.rm = TRUE)
base_sites <- site_id[which(design[, "2021-22"] >= 4)]                  # two disjoint 2-visit samples (as in 04)
stamp("🗺️ Ponds:", length(pond_id), "| surveyed per season:", paste(colSums(!is.na(design)), collapse = "/"),
      "| Marcos visits:", paste(range(design[, 2], na.rm = TRUE), collapse = "–"), "| baseline ponds:", length(base_sites),
      "| pool species:", length(species), "| statistic taxa:", length(stat_taxa))
stopifnot(sum(!is.na(design[, 1])) == 12, sum(!is.na(design[, 2])) == 18, sum(!is.na(design[, 3])) == 20,
          all(design[, 1] == 3, na.rm = TRUE), all(design[, 3] == 2))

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
# One function computes the statistics of the observed and of the simulated surveys, from:
#   pres: list of three matrices (ponds × stat_taxa, 0/1, NA rows for ponds not surveyed that season);
#   vis:  list of three visit arrays, ponds × stat_taxa × k_max (0/1; NA beyond each pond's visits and for
#         ponds not surveyed that season).
sor <- function(a, b) {                 # Sørensen dissimilarity of two 0/1 vectors; NA if both empty
  s <- sum(a) + sum(b)
  if (s == 0) NA_real_ else 1 - 2 * sum(a & b) / s
}
pair_sor <- function(m1, m2) {          # per pond, ponds surveyed in both seasons
  k <- which(!is.na(m1[, 1]) & !is.na(m2[, 1]))
  sapply(k, \(i) sor(m1[i, ], m2[i, ]))
}
# CRC per statistic taxon; the genus Elachistocleis takes the CRC of E. bicolor, the only one measured
crc_vec <- setNames(crc_pool$crc_mean, crc_pool$species)
names(crc_vec)[names(crc_vec) %in% genus_elach] <- "Elachistocleis"
crc_vec <- crc_vec[names(crc_vec) %in% stat_taxa]
cwm_crc <- function(m) {                # mean over surveyed ponds of the mean CRC of the measured taxa present
  m <- m[!is.na(m[, 1]), colnames(m) %in% names(crc_vec), drop = FALSE]
  v <- apply(m, 1, \(r) if (sum(r) == 0) NA_real_ else mean(crc_vec[colnames(m)[r > 0]]))
  mean(v, na.rm = TRUE)
}
visit_stats <- function(v) {           # fraction of a pond's visits with the species, share seen in one visit only
  n <- apply(v[, 1, , drop = FALSE], 1, \(x) sum(!is.na(x)))
  hits <- apply(v, c(1, 2), sum, na.rm = TRUE)[n > 0, , drop = FALSE]
  c(freq = mean((hits / n[n > 0])[hits > 0]), one = mean(hits[hits > 0] == 1))
}
survey_stats <- function(pres, vis, h, base_sites) {
  rich <- lapply(pres, \(m) rowSums(m))                    # NA for ponds not surveyed
  surveyed <- lapply(pres, \(m) !is.na(m[, 1]))
  vs <- lapply(vis, visit_stats)
  v21 <- vis[[2]]
  half <- function(k) apply(v21[base_sites, , k, drop = FALSE], c(1, 2), max)
  a <- half(1:2); b <- half(3:4)
  c(S_18 = mean(rich[[1]], na.rm = TRUE), S_21 = mean(rich[[2]], na.rm = TRUE), S_23 = mean(rich[[3]], na.rm = TRUE),
    G_18 = sum(colSums(pres[[1]], na.rm = TRUE) > 0), G_21 = sum(colSums(pres[[2]], na.rm = TRUE) > 0),
    G_23 = sum(colSums(pres[[3]], na.rm = TRUE) > 0),
    D_18_21 = mean(pair_sor(pres[[1]], pres[[2]]), na.rm = TRUE),
    D_21_23 = mean(pair_sor(pres[[2]], pres[[3]]), na.rm = TRUE),
    D_18_23 = mean(pair_sor(pres[[1]], pres[[3]]), na.rm = TRUE),
    D_base = mean(sapply(seq_len(nrow(a)), \(i) sor(a[i, ], b[i, ])), na.rm = TRUE),
    vis_freq_18 = vs[[1]][["freq"]], vis_freq_21 = vs[[2]][["freq"]], vis_freq_23 = vs[[3]][["freq"]],
    vis_one_18 = vs[[1]][["one"]], vis_one_21 = vs[[2]][["one"]], vis_one_23 = vs[[3]][["one"]],
    r_hydro = mean(sapply(1:3, \(s) suppressWarnings(cor(rich[[s]][surveyed[[s]]], h[surveyed[[s]]],
                                                         method = "spearman"))), na.rm = TRUE),
    crc_18 = cwm_crc(pres[[1]]), crc_21 = cwm_crc(pres[[2]]), crc_23 = cwm_crc(pres[[3]]))
}
# Held-out statistics, not used to fit the forests, only in the posterior predictive check of 17:
# directionality of the trajectories of the ponds surveyed in all three seasons (comdynamite::summary_stats,
# trajectory = TRUE; issue #272) and the SD among ponds of D 2018-19 → 2023-24 (how unevenly ponds changed).
# Path length is left out because it is the sum of D_18_21 and D_21_23, already fitted.
heldout_stats <- function(pres) {
  k <- which(Reduce(`&`, lapply(pres, \(m) !is.na(m[, 1]))))
  arr <- array(unlist(lapply(pres, \(m) m[k, ])), dim = c(length(k), ncol(pres[[1]]), 3),
               dimnames = list(rownames(pres[[1]])[k], colnames(pres[[1]]), c("s18", "s21", "s23")))
  c(traj_dir = unname(summary_stats(arr, trajectory = TRUE)["traj_directionality"]),
    D_18_23_sd = sd(pair_sor(pres[[1]], pres[[3]]), na.rm = TRUE))
}

# 5. 👀 Observed statistics ----
# ==============================================================================
# Each season's visits, in date order, as an array ponds × taxa × visit; the season record is their union.
visit_array <- function(s) {
  v <- array(NA_real_, c(length(site_id), length(stat_taxa), k_max), dimnames = list(site_id, stat_taxa, NULL))
  x <- visits_all |> filter(season == s) |>
    group_by(leandro) |> mutate(visit = dense_rank(date)) |> ungroup()
  nv <- x |> distinct(leandro, visit)
  v[cbind(rep(match(nv$leandro, pond_id), each = length(stat_taxa)), rep(seq_along(stat_taxa), nrow(nv)),
          rep(nv$visit, each = length(stat_taxa)))] <- 0
  x <- x |> filter(pa == 1, taxon %in% stat_taxa) |> distinct(leandro, taxon, visit)
  v[cbind(match(x$leandro, pond_id), match(x$taxon, stat_taxa), x$visit)] <- 1   # numeric indices (visits have no names)
  v
}
vis_obs <- lapply(seasons, visit_array)
union_visits <- function(v) apply(v, c(1, 2), \(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE))
o18 <- union_visits(vis_obs[[1]]); o21 <- union_visits(vis_obs[[2]]); o23 <- union_visits(vis_obs[[3]])
dropped <- setdiff(unique(visits_all$taxon[visits_all$pa == 1]), stat_taxa)
stamp("👀 Taxa left out (not in pool/tree):", paste(dropped, collapse = ", "),
      "| ponds with records 2018/2021/2023:", paste(sapply(list(o18, o21, o23), \(m) sum(!is.na(m[, 1]))), collapse = "/"))
observed <- survey_stats(list(o18, o21, o23), vis_obs, hydro, base_sites)
# Observed baseline from 04 (random disjoint pairs of visits, averaged over its draws): ordering the visits by
# date (1–2 vs 3–4) would compare early with late visits, which mixes phenology into the baseline. In the
# simulations visits are exchangeable, so 1–2 vs 3–4 is already a random split.
base_obs <- read_csv(file.path(der, "phenology_baseline_draws.csv"), show_col_types = FALSE) |>
  left_join(cov |> select(marcos, leandro), by = "marcos") |>
  filter(site_id[match(leandro, pond_id)] %in% base_sites)
observed["D_base"] <- mean(base_obs$D, na.rm = TRUE)
stamp("👀 Observed (baseline from", n_distinct(base_obs$marcos), "ponds of 04):")
print(round(observed, 3))
write_csv(enframe(observed, "statistic", "observed"), file.path(der, "abc_observed_stats.csv"))
heldout <- heldout_stats(list(o18, o21, o23))
stamp("👀 Held-out:", paste(names(heldout), round(heldout, 3), collapse = " | "))
write_csv(enframe(heldout, "statistic", "observed"), file.path(der, "abc_observed_heldout.csv"))

# 6. 🧪 Simulator ----
# ==============================================================================
shared <- list(coords = anurans$coords[cg, ], hydro = hydro, tree = tree, pool = pool, species = species,
               crc = crc_pool, z_burn = z_burn, z_obs = z_obs, rec_steps = rec_steps, burn_in = burn_in,
               design = design, k_max = k_max, base_sites = base_sites)
simulate_ponds <- function(scenario, shared) {
  sp <- shared$species
  z  <- c(sample(shared$z_burn, shared$burn_in, replace = TRUE), shared$z_obs)
  env_time <- outer(shared$hydro, scenario$clim_effect * z, "+")
  # reversible fluctuation (19): each pond's hydrology deviates every season by an independent normal draw
  # (SD fluct_sd), not tied to the city's rain and not carried to the next season. Off unless the scenario
  # carries fluct_sd, so the tables of 16–18 do not depend on it (no extra random draws).
  if (!is.null(scenario$fluct_sd)) env_time <- env_time + rnorm(length(env_time), 0, scenario$fluct_sd)
  # emigration scaled by body size: CRC of each measured species drawn from a lognormal with its mean and SE
  # (comdynamite::draw_trait_means, issue #274); species never measured in Campo Grande keep the base rate
  crc_draw <- draw_trait_means(setNames(shared$crc$crc_mean, shared$crc$species), shared$crc$crc_se, scale = "log")
  rel <- rep(1, length(sp)); names(rel) <- sp
  rel[names(crc_draw)] <- (crc_draw / median(shared$crc$crc_mean))^scenario$b_size
  disp <- pmin(10^scenario$log_dispersal * rel, 1)
  landscape <- landscape_points(shared$coords, shared$hydro, 10^scenario$log_kernel, lonlat = TRUE)
  # neutral model (18, model choice): flat niches (breadth 10^4 hydrology units), equal maximum growth and
  # interspecific competition equal to intraspecific, so species differ only by chance and by emigration
  # Niche and fitness components can be switched off separately (20):
  #   flat_niche:    flat niches (no species differ in response to hydrology);
  #   equal_fitness: equal maximum growth (r_max 5) and equal niche breadth (breadth sets how much of the
  #                  landscape a species grows well in, so it is a fitness component too);
  #   equal_comp:    interspecific competition equal to intraspecific (no stabilization through competition).
  # neutral = all three. Full keeps the draws of 16–19 (r_max_range c(2, 8) is the species_traits default).
  neutral <- isTRUE(scenario$neutral)
  flat     <- neutral || isTRUE(scenario$flat_niche)
  equal_fit <- neutral || isTRUE(scenario$equal_fitness)
  equal_cmp <- neutral || isTRUE(scenario$equal_comp)
  traits <- species_traits(shared$tree, if (flat) 0 else scenario$lambda,
                           sigma_mean = if (flat) 1e4 else scenario$sigma_mean,
                           sigma_sd = if (flat || equal_fit) 0 else scenario$sigma_mean / 2,
                           rmax_range = if (equal_fit) c(5, 5) else c(2, 8))
  alpha <- if (equal_cmp) competition_matrix(shared$tree, "trait", inter_max = 1, traits = traits)  # all pairs = intraspecific
           else competition_matrix(shared$tree, "phylo", inter_max = scenario$inter_max)
  simulate_metacommunity(landscape, traits, alpha,
                         dispersal = disp, n_steps = length(z), env_time = env_time,
                         pool = shared$pool, record_steps = shared$rec_steps,
                         extirpation = scenario$extirpation,
                         # dormancy (19): each individual is active in a season with probability `germination` and
                         # a dormant one survives with probability `survival` (comdynamite::dormancy_control, after
                         # Wisnoski & Shoemaker 2022); only active individuals are counted. Off unless the scenario
                         # carries germination (dormancy = NULL is the default of simulate_metacommunity).
                         dormancy = if (!is.null(scenario$germination))
                           dormancy_control(scenario$germination, survival = scenario$survival))
}
# Observation: k_max single visits of every pond and season with comdynamite::observe_detection()
# (availability per visit, issue #270), then each pond keeps the number of visits it had in the field
# (design); ponds not surveyed in a season are NA. Keeping single visits gives the visit-level
# statistics of each survey; the season record is the union of its visits, as 1 − (1 − a(1 − (1 − p)^N))^V.
observe_survey <- function(sim, shared) {
  a <- attr(sim, "obs")
  # reversible absence (19): each local population breeds (calls) in a recorded season with probability
  # `breed`, once for all the visits of that season (comdynamite::observe_detection(step_availability),
  # issue #282). observe_detection returns only the record over visits, so the season draw is made first,
  # with perfect detection and counts (populations that skip are set to 0, the others keep their N), and
  # the single visits are then observed on that. With breed = 1 nothing is drawn (tables of 16–18 unchanged).
  if (a[["breed"]] < 1) sim <- observe_detection(sim, detection = 1, visits = 1, record = "counts",
                                                 step_availability = a[["breed"]])
  vis <- replicate(shared$k_max, observe_detection(sim, detection = 10^a[["log_detect"]], visits = 1,
                                                   record = "presence", availability = a[["avail"]])$series,
                   simplify = "array")                            # sites × species × 3 seasons × k_max
  d <- shared$design
  pres <- lapply(1:3, \(s) {
    m <- sapply(seq_len(nrow(d)), \(i) if (is.na(d[i, s])) rep(NA_real_, dim(vis)[2])
                                      else apply(vis[i, , s, seq_len(d[i, s]), drop = FALSE], 2, max))
    m <- t(m); dimnames(m) <- list(rownames(d), dimnames(vis)[[2]])
    collapse_taxa(m)
  })
  va <- lapply(1:3, \(s) {
    v <- array(NA_real_, c(nrow(d), length(stat_taxa), shared$k_max), dimnames = list(rownames(d), stat_taxa, NULL))
    for (k in seq_len(shared$k_max)) {
      m <- vis[, , s, k]; m[is.na(d[, s]) | d[, s] < k, ] <- NA
      v[, , k] <- collapse_taxa(m)
    }
    v
  })
  list(pres = pres, vis = va)
}
summarise_ponds <- function(sim, shared) {
  o <- observe_survey(sim, shared)
  survey_stats(o$pres, o$vis, shared$hydro, shared$base_sites)
}
# for the posterior predictive check (17): fitted plus held-out statistics from the same observation
summarise_ppc <- function(sim, shared) {
  o <- observe_survey(sim, shared)
  c(survey_stats(o$pres, o$vis, shared$hydro, shared$base_sites), heldout_stats(o$pres))
}
# detection is an observation parameter: the simulator carries it to the summary as an attribute
simulate <- function(scenario, shared) {
  sim <- simulate_ponds(scenario, shared)
  # breed (19): probability that a local population breeds in a season, an observation parameter like the
  # other two (applied in observe_survey); 1, no skipping, unless the scenario carries breed
  attr(sim, "obs") <- c(log_detect = scenario$log_detect, avail = scenario$avail, breed = scenario$breed %||% 1)
  sim
}

# The simulator, its shared inputs and the summaries are saved for 17 (posterior predictive check with new
# simulations). The functions get an environment that holds the helpers they call, so they run after
# readRDS() in a fresh session with comdynamite attached.
kit <- new.env(parent = globalenv())
for (f in c("sor", "pair_sor", "cwm_crc", "crc_vec", "visit_stats", "survey_stats", "heldout_stats", "collapse_taxa",
            "stat_taxa", "species", "genus_elach", "simulate_ponds", "observe_survey", "summarise_ponds",
            "summarise_ppc", "simulate")) {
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
# RUN LOG 2026-12-11 21:28 America/Campo_Grande: redesign with comdynamite 0.18.0. Ponds 12/18/20 per season, Marcos
#   4–7 visits, baseline 18 ponds, 51 statistic taxa. Observed: S 6.4/10.9/9.5, G 19/25/27, D 0.43/0.24/0.43,
#   D_base 0.29, vis_freq 0.52, vis_one 0.23, held-out traj_dir 0.33, D_18_23_sd 0.19. Table 10000 in ~1.7 min.
#   Supersedes the RUN LOG above. Possibly stale.
# RUN LOG 2026-12-13 18:05 America/Campo_Grande: visit-level statistics for all seasons. Observed S 6.4/10.9/9.2, G 19/25/25,
#   D 0.43/0.24/0.42, D_base 0.29, vis_freq 0.72/0.52/0.71, vis_one 0.29/0.23/0.58, traj_dir 0.32. Table 10000 in ~1.6 min.
#   Supersedes the RUN LOGs above. Possibly stale.
