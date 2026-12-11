# 01_build_data.R
# ==============================================================================
# 🐸 Purpose: build harmonised presence/absence data of pond anurans in Campo
#    Grande for three breeding seasons (2018 Carol Ganci, 2021-22 Marcos
#    Severgnini, 2023-24 Leandro Menezes), with a coordinate-based crosswalk
#    of pond IDs and effort-matched resamples of Marcos's visits.
# Inputs : data/raw/carol_2018/{presence_ausence.txt, coord_utm.txt,
#                                Supplementary_material_sugsDiogo.doc (Table S2)}
#          data/raw/marcos_2021/{tabela_composiçao_doutorado.xlsx,
#                                Tabela_composição_doc_Marcos+Leandro.xlsx}
#          data/raw/leandro_2023/{abundance.txt, ponds_coord.txt, environment.txt,
#                                 traits.txt, urban_cover_annual.csv}
# Outputs: data/derived/crosswalk.csv          pond IDs across the 3 datasets
#          data/derived/taxonomy.csv           original name -> harmonised taxon
#          data/derived/pa_long.csv            pond x season x taxon (Carol,
#                                              Leandro, Marcos full season)
#          data/derived/marcos_draws.rds       list of Marcos P/A matrices,
#                                              each from n_visits random visits
#          data/derived/abund_long.csv         pond x season x taxon counts
#                                              (Carol 2018 and Leandro 2023-24 only;
#                                              Marcos recorded detections, not counts)
#          data/derived/marcos_visits.csv      Marcos per-visit detections (0/1)
#          data/derived/leandro_dated.csv      Leandro 2023-24 detections by date,
#                                              from measured individuals (incomplete)
#          data/derived/pond_covariates.csv    urban cover per pond and year, and
#                                              pond environment from Leandro
# ==============================================================================

# ⚙️ Settings ----
# ==============================================================================
max_match_m   <- 300   # ponds closer than this (m) are treated as the same pond;
                       # largest accepted offset is 266 m (Marcos P07 / Leandro P18_cg),
                       # next candidate distance is > 500 m
n_visits      <- 2     # Leandro surveyed each pond twice, so Marcos is
                       # rarefied to 2 visits to match the least effort
n_draws       <- 999   # number of random visit subsets of Marcos
season_start  <- as.Date("2021-07-01")  # Marcos 2021-22 breeding season only;
season_end    <- as.Date("2022-06-30")  # his Nov-Dec 2022 visits are excluded
crs_utm       <- 32721 # WGS 84 / UTM 21S; Carol and Marcos coordinates are in it
seed          <- 20261211  # fixes the visit resamples

suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
  library(sf)
  library(here)
})
stamp <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"), "|", ..., "\n")

# 📁 Paths ----
# ==============================================================================
raw <- here("data", "raw")
out <- here("data", "derived")

# 1. 🗺️ Pond crosswalk by coordinates ----
# ==============================================================================
carol_xy <- read.delim(file.path(raw, "carol_2018", "coord_utm.txt"), strip.white = TRUE) |>
  select(pond = 1, x = 2, y = 3) |>
  mutate(across(c(x, y), as.numeric))

marcos_xy <- read_excel(file.path(raw, "marcos_2021", "Tabela_composição_doc_Marcos+Leandro.xlsx"),
                        sheet = "Informações da % de urb", .name_repair = "minimal") |>
  select(pond = 1, x = 2, y = 3) |>
  filter(!is.na(pond))

# Leandro's coordinates are lon/lat (WGS 84); project to UTM 21S to measure in metres
leandro_ll <- read.delim(file.path(raw, "leandro_2023", "ponds_coord.txt")) |>
  filter(str_detect(Ponds, "_cg$"))
leandro_xy <- st_as_sf(leandro_ll, coords = c("lon", "lat"), crs = 4326) |>
  st_transform(crs_utm) |>
  st_coordinates() |>
  as_tibble() |>
  transmute(pond = leandro_ll$Ponds, x = X, y = Y)
stamp("🗺️ Leandro ponds projected to EPSG:", crs_utm, "| x range", round(range(leandro_xy$x)), "| y range", round(range(leandro_xy$y)))

nearest <- function(a, b) {
  d <- outer(a$x, b$x, "-")^2 + outer(a$y, b$y, "-")^2
  i <- apply(d, 1, which.min)
  tibble(id = b$pond[i], dist_m = round(sqrt(d[cbind(seq_len(nrow(a)), i)])))
}

# Marcos's 19 ponds are the reference, because his and Leandro's sets overlap most
crosswalk <- marcos_xy |>
  select(marcos = pond) |>
  bind_cols(nearest(marcos_xy, carol_xy) |> rename(carol = id, dist_carol_m = dist_m)) |>
  bind_cols(nearest(marcos_xy, leandro_xy) |> rename(leandro = id, dist_leandro_m = dist_m)) |>
  mutate(carol   = if_else(dist_carol_m   <= max_match_m, carol,   NA_character_),
         leandro = if_else(dist_leandro_m <= max_match_m, leandro, NA_character_),
         n_seasons = 1L + (!is.na(carol)) + (!is.na(leandro)))  # parentheses: `!` binds looser than `+` in R
# ⚠️ Marcos P10 has the same coordinates as Carol P4 but no Leandro pond within
# 2.7 km (Leandro P09_cg matches Marcos P26); P10 stays unmatched for Leandro.
stopifnot(!any(duplicated(na.omit(crosswalk$leandro))), !any(duplicated(na.omit(crosswalk$carol))))
write_csv(crosswalk, file.path(out, "crosswalk.csv"))
stamp("🔗 Crosswalk:", sum(crosswalk$n_seasons == 3), "ponds in all 3 seasons;",
      sum(!is.na(crosswalk$leandro)), "Marcos-Leandro;", sum(!is.na(crosswalk$carol)), "Carol-Marcos")

# 2. 🏷️ Taxonomic harmonisation ----
# ==============================================================================
# Elachistocleis is pooled to genus: the non-bicolor taxon is recorded as
# E. helienneae (Carol), E. cesarii (table) and 'Emat' (Marcos), likely the same
# acoustically identified species under different names (see logs/DECISIONS.md).
# L. chaquensis (Carol) is treated as L. macrosternum, the name used later.
taxonomy <- tribble(
  ~dataset,  ~original,               ~taxon,
  "carol",   "B._punctata",           "Boana_punctata",
  "carol",   "B._raniceps",           "Boana_raniceps",
  "carol",   "D._elianeae",           "Dendropsophus_elianeae",
  "carol",   "D._minutus",            "Dendropsophus_minutus",
  "carol",   "D._nanus",              "Dendropsophus_nanus",
  "carol",   "E._bicolor",            "Elachistocleis_spp",
  "carol",   "E._helienneae",         "Elachistocleis_spp",
  "carol",   "L._chaquensis",         "Leptodactylus_macrosternum",
  "carol",   "L._fuscus",             "Leptodactylus_fuscus",
  "carol",   "L._labyrinthicus",      "Leptodactylus_labyrinthicus",
  "carol",   "L._podicipinus",        "Leptodactylus_podicipinus",
  "carol",   "P._albonotatus",        "Physalaemus_albonotatus",
  "carol",   "P._cuvieri",            "Physalaemus_cuvieri",
  "carol",   "P._nattereri",          "Physalaemus_nattereri",
  "carol",   "P._azureus",            "Pithecopus_azureus",
  "carol",   "P._platensis",          "Pseudis_platensis",
  "carol",   "R._diptycha",           "Rhinella_diptycha",
  "carol",   "S._fuscomarginatus",    "Scinax_fuscomarginatus",
  "carol",   "S._fuscovarius",        "Scinax_fuscovarius",
  "carol",   "S._nasicus",            "Scinax_nasicus",
  "marcos",  "Dnan",      "Dendropsophus_nanus",
  "marcos",  "Rdip",      "Rhinella_diptycha",
  "marcos",  "Lpod",      "Leptodactylus_podicipinus",
  "marcos",  "Bpun",      "Boana_punctata",
  "marcos",  "Lfus",      "Leptodactylus_fuscus",
  "marcos",  "Lmacro",    "Leptodactylus_macrosternum",
  "marcos",  "Llab",      "Leptodactylus_labyrinthicus",
  "marcos",  "Lele",      "Leptodactylus_elenae",
  "marcos",  "Lmys",      "Leptodactylus_mystacinus",
  "marcos",  "Dmin",      "Dendropsophus_minutus",
  "marcos",  "Deli",      "Dendropsophus_elianeae",
  "marcos",  "Sfuscomar", "Scinax_fuscomarginatus",
  "marcos",  "Sfuscovar", "Scinax_fuscovarius",
  "marcos",  "Snas",      "Scinax_nasicus",
  "marcos",  "Dmue",      "Dermatonotus_muelleri",
  "marcos",  "Emat",      "Elachistocleis_spp",
  "marcos",  "Ppla",      "Pseudis_platensis",
  "marcos",  "Pazu",      "Pithecopus_azureus",
  "marcos",  "Bran",      "Boana_raniceps",
  "marcos",  "Balb",      "Boana_albopunctata",
  "marcos",  "Pcen",      "Physalaemus_centralis",
  "marcos",  "Pcuv",      "Physalaemus_cuvieri",
  "marcos",  "Palb",      "Physalaemus_albonotatus",
  "marcos",  "Pnat",      "Physalaemus_nattereri",
  "marcos",  "Ade",       "Adenomera_diptyx",
  "marcos",  "Cmeh",      "Chiasmocleis_mehelyi",
  "marcos",  "Psalt",     "Pseudopaludicola_saltica",
  "marcos",  "Lsyp",      "Leptodactylus_syphax"
)

# 3. 📥 Carol 2018 (presence/absence, 3 visits Oct-Dec 2018) ----
# ==============================================================================
carol <- read.delim(file.path(raw, "carol_2018", "presence_ausence.txt"), check.names = FALSE) |>
  rename(carol = 1) |>
  pivot_longer(-carol, names_to = "original", values_to = "pa")
stopifnot(all(carol$original %in% taxonomy$original[taxonomy$dataset == "carol"]), !anyNA(carol$pa))

# 3b. 📥 Carol 2018 abundances (Table S2 of the supplementary material) ----
# The .doc holds Table S2 as a Word table; macOS `textutil` turns it into text
# where cells end in \a (BEL) and rows in \a\a. Counts are individuals summed
# over Carol's 3 visits.
doc_txt <- tempfile(fileext = ".txt")
stopifnot(nzchar(Sys.which("textutil")))  # macOS only; see data/raw/README.md
system2("textutil", c("-convert", "txt", "-output", shQuote(doc_txt),
                      shQuote(file.path(raw, "carol_2018", "Supplementary_material_sugsDiogo.doc"))))
s2_line <- grep("\aP1\aP2\a", readLines(doc_txt, warn = FALSE, encoding = "UTF-8"), value = TRUE, fixed = TRUE)
stopifnot(length(s2_line) == 1)
s2_cells <- strsplit(s2_line, "\a\a", fixed = TRUE)[[1]] |>
  map(\(r) str_trim(str_remove_all(strsplit(r, "\a", fixed = TRUE)[[1]], "\u00a0")))
s2_rows <- keep(s2_cells, \(x) length(x) >= 21 && str_detect(x[1], " ") && all(str_detect(x[2:21], "^[0-9]+$")))
carol_ab <- map_dfr(s2_rows, \(x) tibble(species = x[1], carol = paste0("P", 1:20), abund = as.integer(x[2:21])))
carol_total <- carol_ab |> filter(species == "Total abundance")
carol_ab <- carol_ab |> filter(species != "Total abundance") |>
  # "Rhinella diptycha" -> "R._diptycha", the coding of presence_ausence.txt
  mutate(original = paste0(str_sub(species, 1, 1), "._", word(species, 2)),
         original = recode(original, "E._helianneae" = "E._helienneae"))  # spelling of the P/A file
# Checks: column totals equal the printed totals, and the 0/1 pattern equals the P/A file
stopifnot(all(carol_ab |> count(carol, wt = abund) |> arrange(match(carol, carol_total$carol)) |> pull(n) == carol_total$abund),
          nrow(inner_join(carol_ab, carol, by = c("carol", "original"))) == nrow(carol),
          all(with(inner_join(carol_ab, carol, by = c("carol", "original")), (abund > 0) == (pa == 1))))
stamp("📥 Carol Table S2:", sum(carol_ab$abund), "individuals,", n_distinct(carol_ab$original), "species; matches P/A file")

# 4. 📥 Leandro 2023-24 (abundance, 2 visits) -> presence/absence ----
# ==============================================================================
leandro_ab <- read.delim(file.path(raw, "leandro_2023", "abundance.txt")) |>
  filter(str_detect(local, "_cg$")) |>
  rename(leandro = local) |>
  pivot_longer(-leandro, names_to = "original", values_to = "abund")
stopifnot(!anyNA(leandro_ab$abund))
# Leandro already uses binomial names; only Elachistocleis is pooled
leandro <- leandro_ab |>
  mutate(taxon = if_else(str_starts(original, "Elachistocleis"), "Elachistocleis_spp", original),
         pa = as.integer(abund > 0)) |>
  filter(leandro %in% crosswalk$leandro)
taxonomy <- bind_rows(taxonomy,
  leandro |> filter(pa == 1) |> distinct(original, taxon) |> mutate(dataset = "leandro"))
write_csv(taxonomy, file.path(out, "taxonomy.csv"))

# 5. 📥 Marcos 2021-22 (per-visit detections) ----
# ==============================================================================
marcos_visits <- read_excel(file.path(raw, "marcos_2021", "tabela_composiçao_doutorado.xlsx"), sheet = 1) |>
  mutate(date = as.Date(date), marcos = sprintf("P%02d", as.integer(loc))) |>
  filter(date >= season_start, date <= season_end, marcos %in% crosswalk$marcos) |>
  select(-loc, -help) |>
  pivot_longer(-c(date, marcos), names_to = "original", values_to = "pa")
stopifnot(all(marcos_visits$original %in% taxonomy$original[taxonomy$dataset == "marcos"]))
stamp("📥 Marcos visits in season:", n_distinct(paste(marcos_visits$marcos, marcos_visits$date)),
      "| NA cells:", sum(is.na(marcos_visits$pa)), "| values:", paste(sort(unique(marcos_visits$pa)), collapse = ","))
# Any NA would be a cell not recorded, not an absence; stop rather than guess
stopifnot(!anyNA(marcos_visits$pa))

marcos_visits <- marcos_visits |>
  left_join(filter(taxonomy, dataset == "marcos") |> select(original, taxon), by = "original") |>
  group_by(marcos, date, taxon) |>
  summarise(pa = as.integer(any(pa > 0)), .groups = "drop")
visits_per_pond <- marcos_visits |> distinct(marcos, date) |> count(marcos, name = "n_visits_season")
stamp("📅 Marcos visits per pond:", paste(range(visits_per_pond$n_visits_season), collapse = "-"))
write_csv(marcos_visits, file.path(out, "marcos_visits.csv"))
stopifnot(all(visits_per_pond$n_visits_season >= n_visits))

# 6. 🧮 Long table of all seasons on Marcos pond IDs ----
# ==============================================================================
pa_long <- bind_rows(
  carol |>
    left_join(filter(taxonomy, dataset == "carol") |> select(original, taxon), by = "original") |>
    inner_join(select(crosswalk, marcos, carol), by = "carol") |>
    group_by(marcos, taxon) |> summarise(pa = max(pa), .groups = "drop") |>
    mutate(season = "2018-19"),
  marcos_visits |>
    group_by(marcos, taxon) |> summarise(pa = max(pa), .groups = "drop") |>
    mutate(season = "2021-22_full"),
  leandro |>
    inner_join(select(crosswalk, marcos, leandro), by = "leandro") |>
    group_by(marcos, taxon) |> summarise(pa = max(pa), .groups = "drop") |>
    mutate(season = "2023-24")
)
write_csv(pa_long, file.path(out, "pa_long.csv"))

# Counts exist only for Carol (summed over 3 visits) and Leandro (2 visits)
abund_long <- bind_rows(
  carol_ab |>
    left_join(filter(taxonomy, dataset == "carol") |> select(original, taxon), by = "original") |>
    inner_join(select(crosswalk, marcos, carol), by = "carol") |>
    group_by(marcos, taxon) |> summarise(abund = sum(abund), .groups = "drop") |>
    mutate(season = "2018-19"),
  leandro |>
    inner_join(select(crosswalk, marcos, leandro), by = "leandro") |>
    group_by(marcos, taxon) |> summarise(abund = sum(abund), .groups = "drop") |>
    mutate(season = "2023-24")
)
stopifnot(all(abund_long |> mutate(pa = as.integer(abund > 0)) |>
                inner_join(pa_long, by = c("marcos", "taxon", "season"), suffix = c("", "_pa")) |>
                with(pa == pa_pa)))
write_csv(abund_long, file.path(out, "abund_long.csv"))
stamp("🔢 abund_long:", nrow(abund_long), "rows;", sum(abund_long$abund), "individuals")

# Leandro's dated detections, 2023-24, from measured individuals only: a species
# present in abundance.txt but never measured has no date (flag `undated`)
leandro_dated <- read.delim(file.path(raw, "leandro_2023", "traits.txt")) |>
  filter(region == "cg", as.Date(data) >= as.Date("2023-07-01")) |>
  transmute(leandro = local, date = as.Date(data),
            taxon = if_else(str_starts(especie, "Elachistocleis"), "Elachistocleis_spp", especie)) |>
  distinct() |>
  inner_join(select(crosswalk, marcos, leandro), by = "leandro")
undated <- abund_long |> filter(season == "2023-24", abund > 0) |>
  anti_join(leandro_dated, by = c("marcos", "taxon"))
stamp("📅 Leandro dated detections:", nrow(distinct(leandro_dated, marcos, taxon)), "pond x taxon;",
      nrow(undated), "presences without a dated record")
write_csv(leandro_dated, file.path(out, "leandro_dated.csv"))
pa_long |> filter(pa == 1) |> count(season, marcos) |> group_by(season) |>
  summarise(n_ponds = n(), richness_mean = mean(n), richness_range = paste(range(n), collapse = "-"), gamma = NA) |>
  print()
pa_long |> filter(pa == 1) |> group_by(season) |> summarise(gamma = n_distinct(taxon)) |> print()

# 7. 🎲 Effort-matched resamples of Marcos (n_visits per pond) ----
# ==============================================================================
set.seed(seed)  # makes the visit subsets reproducible
taxa_all <- sort(unique(pa_long$taxon))
visit_list <- marcos_visits |> distinct(marcos, date) |> group_by(marcos) |> summarise(dates = list(date))
marcos_draws <- map(seq_len(n_draws), \(k) {
  picked <- visit_list |> mutate(dates = map(dates, \(d) d[sample.int(length(d), n_visits)])) |> unnest(dates)
  marcos_visits |>
    semi_join(picked, by = c("marcos", "date" = "dates")) |>
    group_by(marcos, taxon) |> summarise(pa = max(pa), .groups = "drop") |>
    complete(marcos, taxon = taxa_all, fill = list(pa = 0L)) |>  # taxon not in Marcos list = not detected in that survey
    pivot_wider(names_from = taxon, values_from = pa) |>
    column_to_rownames("marcos") |> as.matrix()
})
saveRDS(marcos_draws, file.path(out, "marcos_draws.rds"))
stamp("🎲 Saved", n_draws, "Marcos draws of", n_visits, "visits; mean richness",
      round(mean(map_dbl(marcos_draws, \(m) mean(rowSums(m)))), 2))

# 8. 🏙️ Urban cover per pond and survey year (MapBiomas C9, 500 m, from Leandro's GEE run) ----
# ==============================================================================
urb <- read_csv(file.path(raw, "leandro_2023", "urban_cover_annual.csv"), show_col_types = FALSE)
stamp("🏙️ Urban cover years available:", paste(range(urb$year), collapse = "-"))
pond_cov <- crosswalk |>
  filter(!is.na(leandro)) |>
  select(marcos, carol, leandro, n_seasons) |>
  # MapBiomas C9 ends in 2022, so 2022 stands in for the 2023-24 season
  left_join(urb |> filter(year %in% c(2018, 2021, 2022)) |>
              pivot_wider(names_from = year, values_from = urban_pct, names_prefix = "urb_"),
            by = c("leandro" = "pond"))
stamp("🏙️ NA urban cover values:", sum(is.na(select(pond_cov, starts_with("urb_")))))

# Pond environment, measured once by Leandro in 2023-24. Units and the sources of
# the heat/temperature metrics are not documented in his files (to confirm with him):
# area (m2), prof (depth, cm), float_veg (% cover), hydroperiod, fish (yes/no),
# mean_heat, mean_temp, tvariance_temporal (landscape thermal metrics).
env <- read.delim(file.path(raw, "leandro_2023", "environment.txt")) |>
  filter(str_detect(ponds, "_cg$")) |>
  select(leandro = ponds, area, prof, float_veg, hydroperiod, fish,
         mean_heat, mean_temp, tvariance_temporal)
pond_cov <- left_join(pond_cov, env, by = "leandro")
stamp("🌿 NA environment values:", sum(is.na(select(pond_cov, area:tvariance_temporal))))
write_csv(pond_cov, file.path(out, "pond_covariates.csv"))
stamp("✅ Done")
