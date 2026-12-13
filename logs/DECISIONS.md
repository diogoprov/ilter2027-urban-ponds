# DECISIONS

## 2026-12-11 10:20 America/Campo_Grande — data sources for each season
- 2018-19: Carol's presence/absence (`presence_ausence.txt`), the matrix behind Ganci et al. (2021).
- 2021-22: Marcos's per-visit table (`tabela_composiçao_doutorado.xlsx`), not the summary table `Tabela_composição_doc_Marcos+Leandro.xlsx`, because per-visit data allow effort matching. The summary table's values (0–8) include visits of Nov–Dec 2022.
- 2023-24: Leandro's corrected data from `2026-Leandro Cap 1/data/derived/cleaned/` (2026-11-20), because the abundance matrix changed in ~35 cells after correction (see `2026-Leandro Cap 1/manuscript/checagem_dados_corrigidos_2026-11-16.md`). The Leandro columns of the summary table may predate the correction and were not used.

## 2026-12-11 10:20 America/Campo_Grande — pond crosswalk by coordinates
- Each collector numbered ponds differently. Ponds were matched to Marcos's 19 ponds by nearest coordinates (UTM 21S), accepting ≤ 300 m. Accepted offsets: Carol ≤ 13 m; Leandro ≤ 84 m except P14 → P07_cg (210 m) and P07 → P18_cg (266 m); next nearest candidates were > 500 m.
- Unresolved: Marcos P10 has Carol P4's exact coordinates but no Leandro pond within 2.7 km; Leandro P09_cg matches Marcos P26. P10 is excluded from pairs involving 2023-24. Leandro's P11_cg and P13_cg have no Marcos match. To be checked with Marcos and Leandro.
- Result: 12 ponds in all three seasons, 13 Carol–Marcos, 18 Marcos–Leandro.

## 2026-12-11 10:20 America/Campo_Grande — taxonomic harmonisation
- Elachistocleis pooled to genus: the non-*bicolor* taxon appears as *E. helienneae* (Carol), *E. cesarii* (summary table) and code `Emat` (Marcos), likely the same acoustically identified species under different names. Pooling avoids spurious turnover from naming.
- *Leptodactylus chaquensis* (Carol) treated as *L. macrosternum*, the name used in 2021-24. Taxonomic basis not verified here [CITAR: source for synonymy or identification change].
- *Physalaemus marmoratus* (1 record, Leandro) kept as recorded.

## 2026-12-11 10:20 America/Campo_Grande — effort matching
- Presence/absence only, because the three surveys record different quantities (P/A, nights detected, counts).
- Marcos's 2021-22 visits (2–7 per pond, Nov 2021–Apr 2022) were rarefied to 2 random visits per pond, 999 times, to match Leandro's 2 visits. Carol's 3 short visits and Leandro's 2 visits were not equalised. Rejected: using all of Marcos's visits (inflates richness, 10.7 vs ~7.8 species per pond, and turnover into 2021-22).
- Detection probability was not modelled; no repeat-visit data exist for 2018 and 2023-24 in these files.

## 2026-12-11 10:20 America/Campo_Grande — ENSO classification
- From NOAA ONI (oni.ascii.txt, read 2026-12-11): Oct–Dec 2018 +0.5 to +1.0 (weak El Niño), Nov 2021–Apr 2022 −0.7 to −0.9 (La Niña), Oct 2023–Mar 2024 +1.5 to +2.0 (strong El Niño). Classification by the ±0.5 °C threshold.
- Prediction used for the poster: if ENSO drives composition, the El Niño → El Niño pair (2018 → 2023) should be less dissimilar than the pairs that cross ENSO phases, despite being the longest interval. Season, observer and protocol are confounded with ENSO, so this is a descriptive contrast.

## 2026-12-11 10:20 America/Campo_Grande — urban cover
- MapBiomas C9 urban cover within 500 m from Leandro's GEE run (2022 latest year). Urban cover changed by at most 1.5 percentage points per pond between 2018 and 2022, so a single value (2022) is used per pond; urbanisation acts as a spatial gradient here, not as a temporal driver.

## 2026-12-11 10:20 America/Campo_Grande — model of temporal change
- Beta-binomial GLMM in brms: (b + c) | trials(2a + b + c) ~ pair × urban cover (z) + (1 | pond), so the fitted proportion is the temporal Sørensen D. Priors: Intercept N(0, 1.5), b N(0, 1), sd Exp(1), phi Gamma(2, 0.1). Fitted to 20 Marcos draws with `brm_multiple`, posteriors pooled. Rejected: Beta regression on D (D can be 0) and Gaussian on D.
- Caveat: 12 ponds and 3 non-independent pairs (each season appears in two pairs); estimates are exploratory.

## 2026-12-11 10:35 America/Campo_Grande — model check notes
- Prior predictive distribution of D spans 0–1 with mass near both ends (2.5/50/97.5% = 0, 0.5, 1): the priors are weakly informative but allow extreme ponds; with 12 ponds this was kept for the preliminary run. A tighter prior on the pond SD (e.g. Exp(2)) is an option for the final version.
- Posterior predictive check (`figures/si_ppcheck_model_D.png`) reproduces the bulk of unique occurrences; the observed second mode near 13 (ponds with many taxa) is only partly captured.

## 2026-12-11 12:03 America/Campo_Grande — crosswalk and taxonomy confirmed by DBP
- Confirmed by Diogo B. Provete (from the field team): Marcos P10 no longer exists; Leandro P11_cg and P13_cg are new ponds first surveyed by Leandro. They stay unmatched, as already coded; no change to the data.
- The *Leptodactylus chaquensis* → *L. macrosternum* name change is correct (confirmed by DBP); the [CITAR] note above is resolved for the analysis, though a published source is still needed for any text.
- *Elachistocleis helianneae* does not occur in Mato Grosso do Sul (DBP). Carol's single record (P18, 1 individual) is a misidentification; it remains pooled in `Elachistocleis_spp`, so results do not change. Which species it was is not resolved here.
- Carol's pond × species abundances exist in Table S2 of `[2021] Mestrado Carol Ganci/manuscrito/Supplementary_material_sugsDiogo.doc` (835 individuals, 20 species, 20 ponds). Parsed on 2026-12-11 and checked against `presence_ausence.txt`: 0 mismatching cells out of 400. Not yet added to `data/raw/`.
- Leandro's dated records are in `2026-Leandro Cap 1/data/derived/cleaned/traits.txt` (one row per measured individual, with date). These cover only measured individuals: 28 of 189 pond × species presences in `abundance.txt` (CG) have no measured individual, and the file also holds the 2021-22 dates. So they give incomplete visit-level detection histories for 2023-24.

## 2026-12-11 12:10 America/Campo_Grande — correction: timing of Leandro's visits
- The dated records in Leandro's `traits.txt` show his 2023-24 visits in two windows, Sep–Oct 2023 (123 records) and Feb–Apr 2024 (282 records); 15 of 20 CG ponds have dated records on 2 dates. The earlier statement "mostly Feb–Mar 2024" (taken from the single date in `environment.txt`) was wrong; README corrected. Only Marcos's 2021-22 season lacks an early (Oct) visit, which matters for any phenology argument.

## 2026-12-11 12:33 America/Campo_Grande — methods added after DBP's review (bloco rápido + drivers)
- **Within-season baseline (04):** two disjoint 2-visit samples of the same pond in 2021-22 give the dissimilarity expected from detection and phenology alone. Chosen because season, observer and protocol are confounded, and Marcos's repeated visits are the only within-season replication. Result: baseline D median 0.25 (random visits), 0.35 (early vs late); only 2018→2021 exceeds the pond's own baseline in most ponds (11 of 12, sign test p = 0.006); 2018→2023 9/12 (p = 0.07); 2021→2023 11/18 (p = 0.21). Leandro early vs late (dated records) D = 0.68 is inflated by missing dates and is reported only as a caveat.
- **Coverage standardisation (05):** gamma at 94.5% pond-incidence coverage (ponds as sampling units, the only quantity shared by the three surveys); alpha and beta_C only for the two surveys with counts. beta_C was computed with iNEXT/iNEXT.3D following the definition in Engel et al. 2021 (gamma(C)/mean alpha(C)); the betaC and mobr packages are not on CRAN and were not installed from GitHub. Target coverage = smallest coverage any compared sample reaches at 2× its size. iNEXT::estimateD used for ponds because estimate3D refuses samples with < 5 species. Result: alpha richness per pond still higher in 2023-24 than 2018 at equal coverage (+2.1 species, 9/11 ponds, Wilcoxon p = 0.07); beta_C identical (1.94 vs 1.94).
- **ecopart (06):** multi-site Whittaker's β (Tatsumi et al. 2021) replaces betapart for the change in spatial β; abundance (Baselga) version for 2018→2023 only. Urban groups split at the median urban cover of the core ponds (27.7%), 6 ponds each.
- **Khattar partition (06):** BD_partition of the authors' supplement applied to P/A (with 0/1 data, beta.div.comp "BS" quantitative = Sørensen). Null model chosen by us: each species' values shuffled among seasons within each pond (keeps per-pond frequency, breaks temporal structure). Result: time contributes least per entry, but more than under the null (SES ≈ 3.9), which we read as directional change (rising richness) rather than random fluctuation.
- **Trajectories (07):** ecotraj in √Sørensen space; straightness = net change / path. The old PCoA figure was replaced by the trajectory figure, as DBP asked.
- **Climate (00, 08):** brclimr products (BR-DWGD, TerraClimate) end in 2020–2021, so they cannot cover 2021-24. Used NASA POWER (MERRA-2, 0.5°) for temperature and humidity and CHIRPS v2.0 (0.05°) for rain at each pond. Pond-level microclimate (ERA5-Land-based downscaling) needs API credentials and was not attempted. With three seasons, climate is descriptive and confounded with observer.
- **Drivers (10):** one covariate per model (12 ponds cannot support a joint model): urban cover, mean_heat, log area, floating vegetation, fish, pair-specific rain change. Hydroperiod dropped (2 of 12 core ponds temporary). Body size (median SVL, Leandro's measurements) is the only trait available in the data; reproductive mode and habitat breadth were not compiled (no verified source in the compendium).

## 2026-12-11 13:47 America/Campo_Grande — rain from NASA POWER until CHIRPS is reachable
- data.chc.ucsb.edu stopped answering (TCP timeouts) during the parallel COG download (8 connections); ClimateSERV was too slow (> 5 min per year). DBP chose to proceed with NASA POWER PRECTOTCORR (one 0.5° cell for the city).
- `08_climate.R` picks CHIRPS when its files exist, else NASA POWER, and records `rain_source` in `climate_season.csv`. With NASA POWER the pond-level rain part is skipped, so `climate_ponds.csv` is not written and `10_model_drivers.R` drops `rain_change`.
- Result (NASA POWER): 2023-24 was the driest (rain Sep–Apr z = −2.3, lowest of 1991–2020) and hottest season (mean Tmax z = +4.5; 139 hot days vs 24 normal; RH z = −2.9). 2018-19 near normal; 2021-22 near-normal rain, warm and dry air (Tmax z = +1.1, RH z = −1.0).
- Drivers (5 covariates, R-hat ≤ 1.01, ESS > 800, 0 divergences): no slope excludes zero; fish (median −0.24, P>0 = 0.06) and floating vegetation (+0.22, P>0 = 0.91) are the strongest. Occupancy change 2018→2023 vs log SVL: ρ = −0.35, p = 0.09 (small species gained ponds).
- Next: DBP asked to try CHIRPS v3 through Google Earth Engine (catalog IDs UCSB-CHC/CHIRPS/V3/DAILY_SAT and DAILY_RNL exist). The local EE credentials have no registered Cloud project, so this waits for the project ID.

## 2026-12-11 13:55 America/Campo_Grande — rain from CHIRPS v3 (Earth Engine); supersedes the NASA POWER rain entry
- DBP asked for CHIRPS v3 through Google Earth Engine; project `leandrocgr` (found in the Cap 1 Marcos session). Product `UCSB-CHC/CHIRPS/V3/DAILY_RNL` (pentads split into days with ERA5); `DAILY_SAT` (IMERG split) rejected because it starts in 1998 and cannot give the 1991–2020 normal. 244,700 pond-days, no NA, no negative values.
- Season rain (Sep to last survey month, mean of 20 ponds): 2018-19 z = +0.4; 2021-22 z = −0.8; 2023-24 z = −2.1 (lowest of 1991–2020). Same direction as NASA POWER (z −2.3 for 2023-24). Temperature and RH stay on NASA POWER (MERRA-2, one cell).
- Within-season CV of pond rainfall is 2–3%, so pond-level rain change is mostly cell-boundary noise: rho(D, |rain change|) = 0.13, −0.41, 0.12 (all p > 0.18); GLMM slope 0.07 [−0.69, 0.86]. Kept in the screen but not interpretable as a driver.
- Driver screen unchanged otherwise (6 models, R-hat ≤ 1.01, bulk ESS ≥ 787, 0 divergences; PPCs adequate, observed second mode at 12–15 unique occurrences slightly smoothed).

## 2026-12-11 16:27 America/Campo_Grande — species synchrony from the São Vicente 2014–2017 series, not from our three seasons

- Our pond data cannot support synchrony or stability metrics (codyn, estar): counts exist for two seasons only, and season, observer, and protocol are confounded, so any shared change would reflect protocol. estar was also ruled out for now: no post-2023-24 season (no recovery), no control series.
- Used instead the monthly constant-protocol series of Severgnini et al. (2024; FigShare 10.6084/m9.figshare.24470161.v2), 5 peri-urban ponds ~0.4 km from P17_cg, Aug 2014 – Aug 2017, spanning the 2015-16 El Niño. It is a reference series, not a test of change in our ponds.
- Month = unit (nights summed; each pond surveyed once a month over 2–3 nights). Ponds are pooled because pond × night is not in the public data, so spatial (metacommunity) synchrony is not possible.
- Synchrony reported on raw counts and on deseasonalized log(x+1) anomalies, because phenology alone makes species synchronous. Species recorded in < 6 months excluded (16 of 28 kept, 97% of individuals). Null: independent cyclic shifts (codyn's), 9999 permutations. codyn::synchrony drops values ≤ 0, so anomaly-scale metrics use the same formulas coded in the script, verified against codyn on the raw scale (differences < 1e-14).

## 2026-12-11 16:40 America/Campo_Grande — poster figures: print-size, one theme, points-only map

- Poster size is not set by ILTER; figures are drawn for one column of an A0 portrait poster (25 cm wide, base 24 pt) and must be re-exported if the format differs (`col_w_cm`, `base_pt` in Settings).
- Map uses pond points only (no basemap or municipal outline) to avoid a new dependency (geobr); scale bar drawn manually in SIRGAS 2000 / UTM 21S.
- Captions removed from images; they belong in the poster text. Season colours kept from 11_figures.R (validated; two below 3:1 contrast, so seasons also carry shape and text).
- P4 urban split drops 2018 → 2023 (no uncertainty interval) and is titled as differentiation then homogenization, because less urban ponds differentiated in 2018 → 2021 (+0.31 [0.02, 0.63]) and homogenized in 2021 → 2023 (−0.52 [−0.84, −0.24]).
- P1 shows 20 Leandro ponds; 2 lack urban cover (no Marcos/MapBiomas match) and are drawn grey.

## 2026-12-11 16:50 America/Campo_Grande — basemap source, animation, and website

- Basemap: standard OpenStreetMap tiles through maptiles, converted to grey and faded so the urban-cover fill of the
  ponds dominates. CARTO Positron was tried first, but keyless requests now return a watermarked tile ("API key
  required"); ggmap was not used because its Google/Stadia sources need a key and OSM needs none. Keys exist in
  ~/.Renviron (GGMAP_GOOGLE_API_KEY, CARTO) if a keyed style is wanted later.
- GIF shows composition (PCoA trajectories of the 12 core ponds) rather than richness, because trajectories are the
  quantity the poster's argument is about; it uses the single effort-matched 2021-22 draw of 07, so it is labelled
  an illustration, not inference.
- Website is a Quarto site rendered to `docs/` so GitHub Pages can serve it; not published yet (no remote; DBP to
  choose the repository).
- Poster fitted to one A0 page by moving references, funding, and the QR into columns 2–3 instead of a full-width
  footer; P1 and P6 printed at 88–90% of column width.

## 2026-12-11 16:55 America/Campo_Grande — repository made public, raw data included

- DBP chose a single public repository (raw data, code, and site) over a private compendium plus a public site-only
  repository, accepting that the unpublished Marcos 2021, Leandro 2023, and Carol 2018 composition data become public.
  Checked before pushing: no API keys or credential files in tracked files or history.

## 2026-12-11 17:10 America/Campo_Grande — richness GIF uses effort-matched observed richness

- 2018-19 and 2023-24 richness are the full surveys; 2021-22 is the median S over the 999 effort-matched draws of 02,
  because Marcos's full visit set would inflate richness. Shown as raw counts (median 6 / 8 / 9 per pond); the
  coverage-standardized comparison stays in 05 / P4, which has only 2018-19 and 2023-24 (counts).

## 2026-12-11 17:27 America/Campo_Grande — comdynamite null: spatial surrogates, not a temporal null

- DBP asked to include the comdynamite null. comdynamite has no null model for temporal change in composition; its
  nulls are spatial (torus, rigid, patch permutations; env_surrogates), phylogenetic, or trait-based. The one that fits
  these data is env_surrogates, used to test temporal change (D 2018→2023, ecotraj path, richness gain) against urban
  cover with its spatial autocorrelation kept. The temporal null of the analysis stays the Khattar partition (06).
- Dropped 07's net change 2018→2023 as a response: it equals √D, so its rank correlation repeats D's.
- Result: urban cover is not spatially structured among the 12 core ponds (cor(|Δurban|, distance) = −0.01), so the
  premise that free permutations would be too liberal did not hold; all three nulls give the same answer (no
  association, p ≥ 0.12). Validation of env_surrogates covers 280–400 sites, not 12, so this is a robustness check.
- Trait null (community_index with SVL) not run: only 28 of 189 pond × species presences have a measured individual.

## 2026-12-11 17:36 America/Campo_Grande — ABC model for the three surveys (set-up and pilot only)

- Simulator: comdynamite::simulate_metacommunity on the 20 Campo Grande ponds with the regional pool and phylogeny of
  comdynamite's `anurans`; niche axis = hydrology score, shifted each season by clim_effect × seasonal rain z
  (CHIRPS v3, Sep–Apr); one step = one breeding season; 400 burn-in seasons with resampled 1991–2013 climate.
- CRC enters as species mean ± SE (DBP's suggestion), drawn each simulation, scaling emigration as
  (CRC / median)^b_size. Species measured once get the median relative SE of species with n ≥ 5 (0.019); the 26 pool
  species never measured in Campo Grande keep the base emigration rate. No SVL was taken from the literature.
- Adenomera diptyx and Elachistocleis spp. are outside the pool and tree and are left out of the statistics.
- Observation: per-individual detection alone (observe_detection) made simulated communities almost static
  (median D ≈ 0.05 vs observed 0.31–0.44), because tens of individuals are always detected. Added species
  availability per visit (calling) and local extirpation; extirpation prior cut from [0, 0.3] to [0, 0.1] because
  0.3 emptied half the pilot. With these, all 13 observed statistics fall inside the pilot's 90% range.
- The availability step is written in the script, not in comdynamite; to move to the package (see below).
- Not run yet: the 10,000-simulation table (≈ 1.5 min), abc_fit, recovery, and posterior predictive checks.

## 2026-12-11 17:41 America/Campo_Grande — ABC: what the three surveys can and cannot inform

- Full table run after DBP's go-ahead. 3,234 of 10,000 simulations left a core pond empty (NA dissimilarity) and were
  dropped, because no core pond was empty in the field; this conditions the table on non-empty ponds.
- Parameters are interpreted only if recovered (R² ≥ 0.3 on 300 pseudo-observations): availability (0.72), emigration
  (0.53), competition (0.51), and extirpation (0.33). Coverage of 90% intervals was 0.86–0.94.
- Not identifiable: climate effect on the niche axis (R² 0.13), body-size allometry of emigration (−0.09), kernel
  scale, phylogenetic signal, niche breadth, and per-individual detection. So this ABC cannot say whether the rain
  anomalies drove the change; the posterior of clim_effect is the prior.
- Posterior extirpation (0.078, 90% 0.017–0.095) sits against the prior's upper limit (0.1), which was cut from 0.3 in
  the pilot. The prior constrains this estimate; widening it needs a way to keep core ponds occupied (e.g. conditioning
  in the simulator rather than dropping rows).
- The posterior predictive check re-used table rows on the fitted statistics, so it is weak; a check with new
  simulations and held-out statistics is pending.

## 2026-12-11 19:42 America/Campo_Grande — ABC rerun and posterior predictive check with new simulations

- Observation model moved to comdynamite's `observe_detection()` (availability per visit, visits per step); on one
  simulation it gave the same mean and SD of detected presences as the hand-written version (300 draws).
- PPC: 500 parameter sets drawn from the posterior weights, each simulated and observed again. Two statistics held
  out of the fit: trajectory directionality (path length left out, since it is the sum of two fitted D) and the SD
  among ponds of D 2018-19 → 2023-24. No statistic had p < 0.05 (held-out p = 0.98 and 0.55). With 12 ponds the
  predictive intervals are wide, so passing the check is weak support, not validation.
- With the rerun, extirpation recovery fell from R² 0.33 to 0.25, below the 0.3 threshold, so it is no longer
  interpreted; availability (0.77), emigration (0.56), and competition (0.47) remain. The earlier 0.33 seems to have
  been Monte Carlo variation near the threshold.

## 2026-12-11 21:37 America/Campo_Grande — ABC with all ponds and Marcos's visits; model choice

- DBP asked to use Marcos's visits and every pond of each season. The ABC now keeps each pond's real effort (12 ponds ×
  3 visits in 2018-19, 18 × 4–7 in 2021-22, 20 × 2 in 2023-24) instead of the 12 core ponds and the 2-visit rarefied
  2021-22 draws. The rarefaction (02) was needed to compare raw dissimilarities; here the observation model carries the
  unequal effort, so the full data can enter. Two statistics from Marcos's visits were added (vis_freq, vis_one).
- Left out: Marcos's P10 (no counterpart among Leandro's ponds, so no coordinates or hydrology in `anurans`), and
  Adenomera diptyx (outside the pool). Leandro's P11_cg and P13_cg (2023-24 only) come from `anurans$comm`, which
  matches pa_long for the 18 shared ponds except for the Elachistocleis name.
- Fixed an inconsistency of the previous version: observed statistics dropped Elachistocleis spp. while simulated ones
  counted E. bicolor. Elachistocleis is now one taxon (genus) on both sides.
- CRC drawn with comdynamite::draw_trait_means(scale = "log"), lognormal with the species mean and SE, instead of a
  normal truncated at 1 mm.
- Within-season baseline (observed) still comes from 04's random disjoint 2+2 draws; ordering visits by date would
  compare early with late visits. In the simulations visits are exchangeable, so visits 1–2 vs 3–4 is a random split.
- Result: availability, emigration, competition, and extirpation recovered (R² 0.40–0.85). Trajectory directionality,
  held out of the fit, is lower than predicted (0.33 vs 0.49; p 0.03–0.06): ponds seem to turn back more between
  seasons than the model allows. Not resolved; the model is not judged adequate for that feature.
- Model choice (DBP: contrasting models can identify processes even if the climate effect cannot be estimated). Four
  models with balanced tables (6,316 complete rows each). Only contrasts with low out-of-bag error are interpreted:
  neutral is rejected (full vs neutral error 0.22, P(full) = 0.92; observed richness and gamma outside the neutral
  table); a model without interspecific competition is preferred over phylogenetic competition (error 0.13,
  P = 0.72, moderate); full vs static environment is not resolvable (error 0.43), so the data say nothing about the
  rain forcing. Rejected alternative: reading the four-model choice (static, P = 0.61) as support for a constant
  environment, because static and full are confused in 25–31% of their own simulations.

## 2026-12-11 23:45 America/Campo_Grande — Reversible absence explains the low directionality
- Tested two reversible processes against the directionality misfit of 17: independent seasonal deviations of pond hydrology (fluct, prior SD 0–40) and a per-season breeding probability of each local population (skip, prior 0.3–1).
- Skip fits: PPC p for traj_dir 0.30 (full 0.05, fluct 0.04); breed 0.86 (0.67–0.98), recovery R² 0.79; model choice on fitted statistics only, full vs skip error 0.15, P(skip) = 0.87. Fluct not identifiable (R² ≈ 0) and not distinguishable from full (error 0.48). Choice adding the held-out statistics is labelled exploratory because they motivated the models.
- Interpretation: about one in seven local populations is absent from a pond in a given season while persisting regionally (skipped breeding or season-level temporary emigration); this is indistinguishable from a whole-season failure to call with these data.
- Skip is applied by hand to `sim$history`; requested as step-level availability in `observe_detection()` (comdynamite issue #282).

## 2026-12-11 23:55 America/Campo_Grande — Departure from neutrality is carried by niche differences
- Four models with the skip process of 19: full, niche_only (equal r_max 5 and equal breadth; breadth counted as a fitness component), fitness_only (flat niches, r_max 2–8, interspecific = intraspecific competition), neutral.
- Niche differences required: fitness_only and neutral put observed richness and gamma (all three seasons) outside their central 99%; niche_only vs fitness_only OOB error 0.05, P(niche_only) = 1; full vs fitness_only error 0.10, P(full) = 1.
- Fitness differences on top of niches not resolvable: full vs niche_only error 0.30, niche_only P = 0.62. Same with held-out statistics added.
- Caveat: the magnitude of fitness differences is fixed (r_max 2–8), not estimated; "not resolvable" refers to that range. fitness_only vs neutral chooses neutral (P = 1), but both fail coverage, so this is only relative.

## 2026-12-12 00:50 America/Campo_Grande — Skipped breeding (population level) preferred over individual dormancy
- Dormancy (comdynamite::dormancy_control, experimental; germination 0.05–1, dormant survival 0.5–1) tested as an alternative explanation of the reversible absences. PPC traj_dir p 0.10 (skip 0.21, full 0.04); germination and survival not identifiable (R² < 0.05). Skip vs dorm error 0.12, P(skip) = 0.75; full vs dorm error 0.33. Interpretation: absences are synchronous within a population (whole population skips the pond), which individual dormancy rarely produces.
- Storage effect not testable with three seasons of incidence (needs environment–competition covariance and identifiable climate response); environment-cued germination requested as comdynamite issue #284.
- Skip now uses the package (`step_availability`), applied once per season before the single visits because observe_detection returns only the record over visits (issue #286 asks for visit-level records). Results equivalent to the workaround: breed 0.84 (0.67–0.97), full vs skip error 0.15, P = 0.86; script 20 conclusions unchanged (niche_only vs fitness_only error 0.05; full vs niche_only error 0.30).

## 2026-12-13 17:40 America/Campo_Grande — 2023-24 composition from Leandro's per-visit counts; per-visit observation for all three surveys
- Investigation: Leandro's `abundance.txt` (Campo Grande rows) pools his two 2023-24 visits with individuals from Nov 2021 – Mar 2023 (185 of 590 measured individuals in `traits.txt` are dated 2021–23, probably Marcos's surveys; DBP agrees). In presence/absence this adds five taxa to P18_cg (= Marcos P07, Carol P17) seen only on 2022-11-14 (Chiasmocleis mehelyi, Dermatonotus muelleri, Elachistocleis, Leptodactylus labyrinthicus, Physalaemus centralis); the other 19 ponds are identical. Its counts are not the sum of the 2023-24 visits and their rule is undocumented (confirmed by the comdynamite session: `anurans$comm` is that file unfiltered).
- Decision: 2023-24 presence/absence and counts come from `species_CG.xlsx` (two visits per pond). Fixes, each checked against dated measured individuals: "Leptodactylus_centralis" = Physalaemus centralis (P19_cg); Rhinella diptycha added at P14_cg on 2024-03-13 (measured on that visit, missing from the sheet; count = number measured, a lower bound). Measured individuals from dates outside the two visits (P06_cg 2023-10-30, P20_cg 2024-04-17) are left out so every pond keeps the protocol's two visits. Marcos's P10 (= "shopping_CG", visited by Leandro on 2024-03-02 and 2024-03-09) stays out: no environment or urban-cover data, one individual of one species.
- Carol's per-visit file reproduces `presence_ausence.txt` exactly; Table S2 counts are kept for abundance (one cell differs: pond 3 R. diptycha 1 vs 2). The `meses` column is ignored in favour of the date (8 rows of pond 12 carry an Excel fill series of years).
- Ponds 11 and 20 of Carol had all three visits on 17–21 Dec 2018 (Carol: probably replacement ponds). Carol's P11 (= Leandro P03_cg) stays in; its three visits are close together, so they mostly measure detection, not within-season phenology. Not corrected; noted.
- ABC: the visit-level statistics now cover all three surveys (vis_freq and vis_one per season), because Carol's and Leandro's visits are now known; previously only Marcos's visits entered. The 2023-24 observed statistics no longer use `anurans$comm`.
- Rejected: keeping `abundance.txt` with a date filter (its counts cannot be split by visit), and using `traits.txt` dates as visits (only part of the individuals were measured).
