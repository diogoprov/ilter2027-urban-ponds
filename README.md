# Temporal beta diversity of pond anurans along an urban gradient in Campo Grande across ENSO phases

Preliminary analysis for a poster at ILTER 2027 (<https://www.ilter2027.com.ar>).
Status: exploratory; not for inference beyond the poster.

## Question

Does anuran composition in urban and peri-urban ponds of Campo Grande (MS, Brazil)
change more between breeding seasons of contrasting ENSO phase than between seasons
of the same phase, and does this temporal change depend on urban cover?

| Season | Survey | Collector | ENSO (NOAA ONI, Oct–Mar) | Effort |
|---|---|---|---|---|
| 2018-19 | Oct–Dec 2018 | Carolina C. Ganci | weak El Niño (+0.5 to +1.1) | 3 visits × 30 min × 3 people |
| 2021-22 | Nov 2021–Apr 2022 | Marcos R. Severgnini | La Niña (−0.7 to −0.9) | 2–7 nights per pond (rarefied to 2) |
| 2023-24 | Sep–Oct 2023 and Feb–Apr 2024 (one visit in each window at most ponds) | Leandro B. C. Menezes | strong El Niño (+1.5 to +2.0) | 2 visits |

ONI values from <https://www.cpc.ncep.noaa.gov/data/indices/oni.ascii.txt>, read on 2026-12-11.

## Pipeline (run in order from the project root)

0. `analysis/00_fetch_climate.R` – downloads NASA POWER daily (temperature, RH) and, through
   `analysis/00_fetch_chirps3_gee.py`, CHIRPS v3 daily rain per pond from Google Earth Engine
   (needs Python `earthengine-api` and an EE-registered Cloud project; ~3 min), 1991–2024, into `data/raw/climate/`.
1. `analysis/01_build_data.R` – pond crosswalk by coordinates, taxonomic harmonisation, presence/absence and
   counts per season, Marcos's visit table, 999 effort-matched draws of 2021-22, urban cover and pond environment.
   Needs macOS `textutil` to read Carol's Table S2 from the `.doc`.
2. `analysis/02_beta_temporal.R` – per-pond temporal Sørensen (D), losses (B) and gains (C) (TBI) and
   turnover/nestedness (Baselga) for the three pairs; TBI permutation tests (~3 min).
3. `analysis/03_beta_spatial.R` – multi-site beta per season, PERMANOVA (blocked by pond), PERMDISP, PCoA.
4. `analysis/04_phenology_baseline.R` – within-season baseline: D between two disjoint 2-visit samples of 2021-22.
5. `analysis/05_coverage.R` – gamma (incidence) and alpha (abundance) Hill numbers at equal coverage
   (iNEXT.3D/iNEXT; Chao et al. 2021) and beta_C (Engel et al. 2021).
6. `analysis/06_partitions.R` – homogenization/differentiation by extinction and colonization (ecopart;
   Tatsumi et al. 2021, 2022), by urban group and species; space/time/space×time partition (Khattar et al. 2021) with a null model.
7. `analysis/07_trajectories.R` – community trajectory metrics (ecotraj; De Cáceres et al. 2019).
8. `analysis/08_climate.R` – season weather vs 1991–2020 and pond-level rain change.
9. `analysis/09_model_urbanisation.R` – beta-binomial GLMM (brms, cmdstanr) of D ~ pair × urban cover + (1 | pond),
   20 draws (~ several minutes).
10. `analysis/10_model_drivers.R` – one GLMM per pond covariate (urban, heat, area, vegetation, fish, rain change);
    species gains/losses vs body size (~10 min).
11. `analysis/11_figures.R` – poster figures fig1–fig8.

Run logs are in `logs/runs/`. Packages are pinned with `renv` (`renv.lock`; run `renv::restore()`);
ecopart and cmdstanr come from GitHub/Stan repositories. The project is a git repository (no remote).

## Layout

```
data/raw/        read-only copies of the source files (SHA256SUMS); see data/raw/README.md
data/derived/    everything the scripts write; see data/derived/README.md
analysis/        numbered scripts
figures/         poster figures (png 300 dpi + pdf) and SI diagnostics
logs/            CHANGELOG.md, DECISIONS.md, runs/ (console logs)
archive/         retired files
R/               helper code (Khattar et al. BD_partition)
renv/, renv.lock package environment
```

## Main caveats

- Season, ENSO phase, observer and protocol are fully confounded: each season has one collector and
  its own protocol. The ENSO contrast is descriptive (one season per phase), not a test of ENSO.
- Survey timing differs: 2018 early season (Oct–Dec), 2023-24 split between early (Sep–Oct 2023) and late (Feb–Apr 2024) visits. Phenology
  of explosive breeders can produce apparent turnover.
- Detection is imperfect and unmodelled; presence/absence is compared after matching Marcos's effort
  to 2 visits only. Carol's and Leandro's efforts are not equalised.
- 12 ponds were surveyed in all three seasons.

## Preliminary results (run 2026-12-11; 12 core ponds unless stated)

Snapshot; the files in `data/derived/` are the record.

- Richness per pond rose across seasons: 6.4 (2018-19), 8.0 [6.9–8.9] (2021-22, 2 visits), 9.2 (2023-24).
- Temporal Sørensen D: El Niño → La Niña 0.45 [0.40–0.51]; La Niña → El Niño 0.32 [0.27–0.37];
  El Niño → El Niño 0.43. Gains (C) exceeded losses (B) in every pair (C 0.19–0.31 vs B 0.11–0.15).
  The two El Niño seasons were not more similar to each other than to the La Niña season, so the prediction that composition tracks ENSO phase is not supported.
- Few ponds changed more than expected by chance (TBI, p < 0.05 in most draws): 0, 1 and 2 of 12 ponds.
- Spatial beta was high and similar in all seasons (multi-site βSOR 0.78–0.82, mostly turnover).
  Season explained ~5% of compositional variation (PERMANOVA within ponds, median p = 0.07); no difference in dispersion (PERMDISP median p = 0.26).
- GLMM: no effect of urban cover on temporal D in any pair (95% intervals of slopes include 0);
  P(El Niño→El Niño D < La Niña→El Niño D) = 0.07. Diagnostics: max R-hat 1.01, min bulk ESS 929, 1 divergence in 80,000 draws.
- Interpretation (ours): the dominance of gains and the rising richness are more consistent with differences
  in effort and observer between surveys than with an ENSO signal; this cannot be separated with these data.
