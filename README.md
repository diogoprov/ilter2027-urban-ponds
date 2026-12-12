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
12. `analysis/12_synchrony_saovicente.R` – species synchrony (variance ratio, Loreau, Gross; codyn) and community
    stability in the São Vicente monthly series 2014–2017 (Severgnini et al. 2024), raw and deseasonalized; writes fig9.
13. `analysis/13_poster_figures.R` – final poster figures P1–P6 at print size (one A0 column, 25 cm wide) into
    `figures/poster/`; layout and rationale in `manuscript/poster_plan.md`. P1 uses OpenStreetMap tiles
    (maptiles, keyless; cached in `data/derived/basemap_tiles/`, not tracked).
14. `analysis/14_animations.R` – animated trajectories of the 12 core ponds in PCoA space →
    `figures/web/anim_trajectories.gif` (illustration; one effort-matched 2021-22 draw), and observed richness per pond on the
    OSM map → `figures/web/anim_richness.gif` (2021-22 = median of the 999 effort-matched draws of 02), and the monthly
    climate anomaly series 2014–2024 with the survey windows → `figures/web/climate_series.{png,pdf}`.
15. `analysis/15_spatial_null_urban.R` – association of temporal change with urban cover against spatial surrogates of
    urban cover (comdynamite::env_surrogates, parametric and variogram; Viladomat et al. 2014) and free permutations.
16. `analysis/16_abc_setup.R` – process-based metacommunity simulation of the 20 ponds (comdynamite 0.18.0
    `simulate_metacommunity`) forced by seasonal rain, with body-size (CRC, lognormal mean ± SE) scaled emigration and
    an availability × detection observation model that keeps each pond's real effort: 12 ponds × 3 visits (2018-19),
    18 ponds × 4–7 visits (2021-22, all of Marcos's visits), 20 ponds × 2 visits (2023-24). Observed statistics
    (16), held-out statistics, a pilot, and the 10,000-simulation reference table (~1.7 min).
17. `analysis/17_abc_fit.R` – random-forest ABC (comdynamite::abc_fit, abcrf): recovery, diagnosis of the observation,
    posterior, and posterior predictive checks with 500 new simulations (two statistics held out of the fit).
    Availability, emigration, competition, and extirpation are recovered (R² ≥ 0.3); the climate effect and the
    body-size allometry of emigration are not identifiable. Trajectory directionality (held out) is at the edge of
    the predictive distribution (p 0.03–0.06 across reruns).
18. `analysis/18_abc_model_choice.R` – ABC model choice (comdynamite::abc_choose) among full, static environment,
    no interspecific competition, and neutral models, with the confusion matrix and pairwise contrasts.
19. `analysis/19_abc_reversible.R` – adds reversible processes to the full model: independent seasonal deviations
    of each pond's hydrology (fluct), a per-season breeding probability of each local population (skip; reversible
    absence, comdynamite `observe_detection(step_availability)`, issue #282), or individual dormancy (dorm;
    `dormancy_control`). Fit, PPC with 500 new simulations, and model choice. Skip fixes the directionality misfit
    (PPC p 0.04 → 0.21) and is preferred over full (error 0.15, P = 0.86) and over dorm (error 0.12, P = 0.75);
    breed 0.84 (0.67–0.97). Fluct and the dormancy parameters are not identifiable.
20. `analysis/20_abc_niche_fitness.R` – niche versus fitness differences (all models with skip): full, niche_only
    (equal r_max and breadth), fitness_only (flat niches, unequal r_max, inter = intra competition), neutral. Niche
    differences are required (fitness_only and neutral miss richness and gamma; niche_only vs fitness_only error
    0.05, P = 1); fitness differences on top of niches are not resolvable (full vs niche_only error 0.30, niche_only
    P = 0.56).

Poster: `manuscript/poster/poster_ilter2027.typ` (A0 portrait, Typst), compiled from the project root with
`quarto typst compile --root . manuscript/poster/poster_ilter2027.typ`; logos in `manuscript/poster/logos/`.
Website for the poster QR code: https://provetelab.org/ilter2027-urban-ponds/ (GitHub Pages from `docs/` on `main`).
Rebuild with `quarto render` from the root (`_quarto.yml`, sources in `website/`), then commit `docs/` and push.

Run logs are in `logs/runs/`. Packages are pinned with `renv` (`renv.lock`; run `renv::restore()`);
ecopart and cmdstanr come from GitHub/Stan repositories. The project is a git repository; remote: https://github.com/diogoprov/ilter2027-urban-ponds (public).

## Layout

```
data/raw/        read-only copies of the source files (SHA256SUMS); see data/raw/README.md
data/derived/    everything the scripts write; see data/derived/README.md
analysis/        numbered scripts
figures/         working figures fig1–fig9 (png 300 dpi + pdf), SI diagnostics; figures/poster/ = final P1–P6; figures/web/ = GIF
website/, docs/  Quarto site sources and rendered output (for GitHub Pages)
logs/            CHANGELOG.md, DECISIONS.md, runs/ (console logs)
archive/         retired files
manuscript/      ILTER 2027 abstract draft, poster plan, poster/ (Typst source, PDF, logos)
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

Snapshot; the files in `data/derived/` are the record. Intervals for 2021-22 are 95% ranges over effort-matched draws.

**Composition change between seasons (02, 04)**
- Temporal Sørensen D: 2018-19 → 2021-22 0.45 [0.40–0.51]; 2021-22 → 2023-24 0.32 [0.27–0.37]; 2018-19 → 2023-24 0.43.
  Gains (C 0.19–0.31) exceeded losses (B 0.11–0.15) in every pair. The two El Niño seasons were not more similar to each other.
- Within-season baseline (two disjoint 2-visit samples of 2021-22, 18 ponds): median D 0.25 (random visits), 0.35 (early vs late visits).
  Only 2018-19 → 2021-22 exceeded each pond's own baseline in most ponds (11 of 12, median excess 0.17, sign test p = 0.006);
  2018-19 → 2023-24: 9 of 12 (excess 0.09, p = 0.07); 2021-22 → 2023-24: 11 of 18 (excess 0.03, p = 0.21).
- TBI: 0, 1 and 2 of 12 ponds changed more than expected by chance.

**Diversity at equal coverage (05)**
- Gamma (pond incidence, 94.5% coverage), q = 0: 18.8 [14.6–23.1] (2018-19), 23.6 [21.5–27.7] (2021-22), 22.0 [17.9–26.0] (2023-24); same ranking for q = 1 and 2.
- Alpha per pond (abundance, 93.6% coverage, 11 ponds with counts in 2018-19 and 2023-24): richness 6.7 → 8.3, 9 of 11 ponds increased (Wilcoxon p = 0.07; q = 1 and 2 similar).
- beta_C was identical in both seasons (1.94 vs 1.94), although raw Whittaker β fell from 2.75 to 2.43: the apparent spatial homogenization disappears at equal coverage.

**Homogenization and space–time partition (03, 06, 07)**
- Spatial β high and stable (multi-site βSOR 0.78–0.82, mostly turnover); PERMANOVA season R² ≈ 0.05 (median p = 0.07); PERMDISP median p = 0.26.
- ecopart (Whittaker's β, P/A): 2018-19 → 2021-22 no net change (+0.10 [−0.21, 0.45]); 2021-22 → 2023-24 homogenization (−0.55 [−0.90, −0.24]); 2018-19 → 2023-24 −0.45, driven by colonization of widespread species (colonization homogenization −1.18). Homogenization concentrated in the less urban half of the ponds (2021-22 → 2023-24: −0.53 vs −0.05).
- Khattar et al. partition (P/A): space×time 65% of BDtotal, space 32%, time 4%; time contributed more than under a null that shuffles seasons within ponds (SES = +3.9), consistent with directional change.
- Trajectories (√Sørensen): segment 1 longer than segment 2 (0.66 vs 0.54); straightness 0.54 (out-and-back through 2021-22); path length weakly lower in more urban ponds (ρ = −0.32 [−0.67, 0.06]).

**Climate (08; z vs the same window in 1991–2020)**
- 2023-24 was the driest (CHIRPS v3 rain, Sep to last survey month, z = −2.1, lowest of 1991–2020) and hottest season (mean Tmax z = +4.5; 139 hot days vs 24 normal; RH z = −2.9; NASA POWER). 2018-19 near normal; 2021-22 slightly dry (z = −0.8) and warm (Tmax z = +1.1).
- Pond-level rain varies only 2–3% within a season (ponds share 0.05° cells); its change does not track D (all p > 0.18).

**Drivers (09, 10; beta-binomial GLMMs, 12 ponds)**
- No pond covariate has a 95% interval excluding zero (urban cover, landscape heat, area, floating vegetation, fish, rain change); fish −0.24 [−0.55, 0.06] and floating vegetation +0.22 [−0.11, 0.55] are the strongest. Diagnostics: R-hat ≤ 1.01, bulk ESS ≥ 787, no divergences; PPCs adequate (`figures/si_ppcheck_drivers.png`, `si_ppcheck_model_D.png`).
- Species that gained ponds from 2018-19 to 2023-24 tend to be small (occupancy change vs log SVL ρ = −0.35, p = 0.09, 24 taxa); *Pseudis platensis* was lost from the core ponds.

**Synchrony in a constant-protocol reference series (12; São Vicente, 5 ponds pooled, 36 months, 16 species)**
- Raw monthly counts are synchronous (VR = 1.99, 95% cyclic-shift null 0.51–1.82, p = 0.011; Loreau φ = 0.23; Gross 0.18), as expected from shared breeding phenology.
- After removing each species' monthly mean (log scale), species fluctuate independently (VR = 1.04, null 0.50–1.69, p = 0.41): neither synchronous nor compensatory.
- By hydrological year: Aug 2014–Jul 2015 VR 1.08 and Aug 2015–Jul 2016 (strong El Niño year) VR 1.18, both within the null; Aug 2016–Jul 2017 VR 2.18 (p = 0.012), possibly inflated by effort (four 3-night months that year, with higher mean anomaly).
- Community stability (mean/sd of monthly totals) 1.86 vs mean species-level 0.77.
- Spatial null (15; 12 core ponds, 999 surrogates per method): urban cover has no spatial structure among the core ponds
  (Spearman cor(|Δurban|, distance) = −0.01). Spearman ρ with urban cover: D 2018→2023 +0.13 (p = 0.61–0.71),
  trajectory path −0.36 (p = 0.20–0.25), richness gain −0.37 (p = 0.12–0.21); the same under spatial surrogates and free
  permutations. env_surrogates was validated on 280–400 sites, so with 12 ponds this is a robustness check.

**Interpretation (ours)**
- Only the 2018-19 → 2021-22 change clearly exceeds what repeated sampling within one season produces; later change is within or near that baseline.
- Richness gains persist at equal coverage, but beta_C did not change, so the apparent homogenization is largely a sampling-size effect; the residual homogenization comes from widespread species colonising less urban ponds.
- 2023-24 was an extreme hot and dry season, yet it did not produce the largest compositional change. Season, observer and protocol remain confounded, so none of this is a test of ENSO or climate effects.
- Temporal change is not associated with urban cover, and this does not depend on how the null treats space.
- In the nearby constant-protocol series, species did not fluctuate together beyond phenology, and the 2015-16 El Niño year did not raise synchrony; this supports, but does not test, stability of these pond communities to a single extreme season.
