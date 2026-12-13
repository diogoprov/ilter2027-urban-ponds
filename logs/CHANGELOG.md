# CHANGELOG

## 2026-12-11 10:20 America/Campo_Grande — compendium created
- Created `Meus Artigos/2027 - ILTER poster beta temporal/` with `data/raw`, `data/derived`, `analysis`, `figures`, `logs`, `archive`.
- Copied (not moved) 8 source files into `data/raw/` and made them read-only; checksums in `data/raw/SHA256SUMS`. Sources listed in `data/raw/README.md`.
- Added scripts `analysis/01_build_data.R` to `05_figures.R`.

## 2026-12-11 10:35 America/Campo_Grande — first full run
- Ran 01–05; console logs in `logs/runs/`; outputs in `data/derived/` and `figures/` (fig1–fig4 png/pdf, si_ppcheck_model_D.png).

## 2026-12-11 12:33 America/Campo_Grande — git, renv, new pipeline steps, renumbering
- `git init` (branch main, no commit yet) with `.gitignore` (renv library, RStudio files, `data/derived/*_fit.rds`).
- `renv::init()`; non-CRAN packages (cmdstanr, ecopart from GitHub communityecologist/ecopart, crywolf/comdynamite not used) hydrated from the user library; `renv.lock` written.
- Added to `data/raw/` (read-only, checksums appended): `carol_2018/Supplementary_material_sugsDiogo.doc` (Table S2 abundances), `leandro_2023/traits.txt` (dated measured individuals); `data/raw/climate/` downloaded by the new `analysis/00_fetch_climate.R` (NASA POWER, CHIRPS; per-year parts in `chirps_parts/`).
- Added `R/khattar_bd_partition.R` (function copied from the Khattar et al. 2021 supplement).
- Renamed: `analysis/04_model_urbanisation.R` → `analysis/09_model_urbanisation.R`; `analysis/05_figures.R` → `analysis/11_figures.R`; `logs/runs/04_model.log` → `logs/runs/09_model_urbanisation.log`.
- New: `00_fetch_climate.R`, `04_phenology_baseline.R`, `05_coverage.R`, `06_partitions.R`, `07_trajectories.R`, `08_climate.R`, `10_model_drivers.R`.
- `01_build_data.R` now also writes `abund_long.csv`, `marcos_visits.csv`, `leandro_dated.csv` and pond environment columns in `pond_covariates.csv`; the Marcos draws are unchanged (same seed and order).
- Figures: `fig3_pcoa_seasons.*` moved to `archive/figures/`, replaced by `fig3_trajectories.*`; new fig5–fig8.

## 2026-12-11 13:52 America/Campo_Grande — CHIRPS v3 from Earth Engine
- New `analysis/00_fetch_chirps3_gee.py` (Python `ee`, project `leandrocgr`), called by `00_fetch_climate.R`; writes `data/raw/climate/chirps3_daily_ponds_1991_2024.csv` and per-month parts in `data/raw/climate/chirps3_parts/`.
- The CHIRPS v2.0 COG reader of `00_fetch_climate.R` archived as `archive/analysis/00_fetch_climate_chirps2_cog_2026-12-11.R`; it never produced a file (no `chirps_monthly_*`/`chirps_daily_*` files exist).
- `08_climate.R` reads the CHIRPS v3 daily file (monthly totals derived in the script), with NASA POWER rain as fallback; `climate_season.csv` gains `rain_source`.
- `10_model_drivers.R` writes `figures/si_ppcheck_drivers.png` (posterior predictive checks) and drops `rain_change` when pond rain is unavailable.

## 2026-12-11 16:27 America/Campo_Grande — São Vicente data and synchrony script added

- Added `data/raw/saovicente_2014_17/` (FigShare files of Severgnini et al. 2024; read-only; SHA256SUMS and data/raw/README.md updated).
- Added `analysis/12_synchrony_saovicente.R` → `data/derived/synchrony_saovicente*.csv`, `figures/fig9_synchrony_saovicente.{png,pdf}`.
- renv: added codyn 2.0.6.

## 2026-12-11 16:40 America/Campo_Grande — poster figures script added

- Added `analysis/13_poster_figures.R` → `figures/poster/P1_design … P6_synchrony` (.pdf, .png). Working figures fig1–fig9 unchanged.
- `data/derived/README.md`: corrected the date range of `marcos_visits.csv`.

## 2026-12-11 16:50 America/Campo_Grande — poster layout, animation, and website

- Added `manuscript/poster/poster_ilter2027.typ` (+ compiled PDF) and `manuscript/poster/logos/` (LSB logo copied from
  Dropbox/UFMS/Laboratório/LogoTipo; UFMS logo cropped from the 2015 letterhead `UFMS-timbre_2015.png`).
- Added `analysis/14_animations.R` → `figures/web/anim_trajectories.gif`.
- Added Quarto website: `_quarto.yml`, `website/{index,figures,methods}.qmd`, rendered to `docs/`.
- `analysis/13_poster_figures.R`: P1 on an OpenStreetMap basemap; tile cache `data/derived/basemap_tiles/` git-ignored.
- renv: added maptiles, tidyterra, gganimate, gifski.

## 2026-12-11 17:00 America/Campo_Grande — affiliations filled

- Affiliations from DBP added to the poster header, `manuscript/abstract_ilter2027.md`, and `website/index.qmd`: 1 UFMS Instituto de Biociências (DBP, MAG); 2 University of Massachusetts Dartmouth (CCG); 3 UEMS (MRS); 4 UFG (LBCM).

## 2026-12-11 16:55 America/Campo_Grande — GitHub repository, Pages, and QR

- Created public repository diogoprov/ilter2027-urban-ponds from the local compendium (full history pushed) and
  enabled GitHub Pages from `main:/docs` (added `docs/.nojekyll`). Site: https://provetelab.org/ilter2027-urban-ponds/
- `analysis/13_poster_figures.R` now writes `figures/poster/qr_website.svg` (qrcode 0.3.0, added to renv); the poster
  uses it in place of the QR placeholder. Decoded with OpenCV: resolves to the site URL.

## 2026-12-11 17:05 America/Campo_Grande — funder logos

- Added `manuscript/poster/logos/{cnpq,capes,fundect}.png` from the official CNPq, CAPES, and FUNDECT visual-identity pages (gov.br, fundect.ms.gov.br); sources documented in `manuscript/poster/logos/README.md`. Replaced the funder placeholders in the poster.

## 2026-12-11 17:10 America/Campo_Grande — richness animation

- `analysis/14_animations.R` stage 3 writes `figures/web/anim_richness.gif` (12 core ponds on the OSM map, observed
  richness per season); added to `website/index.qmd`.

## 2026-12-11 17:25 America/Campo_Grande — climate series figure; slower richness GIF

- `analysis/14_animations.R` stage 4 writes `figures/web/climate_series.{png,pdf}` (monthly rain and Tmax anomalies,
  2014-01 to 2024-06, survey windows shaded with arrows); added to `website/figures.qmd`.
- Richness GIF: labels are now character (switch once per transition, no counting through decimals), 2 s per season.

## 2026-12-11 17:27 America/Campo_Grande — spatial null for change × urban cover

- Added `analysis/15_spatial_null_urban.R` → `data/derived/spatial_null_urban{,_draws}.csv`; run log in
  `logs/runs/15_spatial_null_urban.log`.
- renv: comdynamite 0.17.0.9000 from GitHub diogoprov/comdynamite@4faf557.

## 2026-12-11 17:36 America/Campo_Grande — ABC set-up, spatial null on the methods page

- Added `analysis/16_abc_setup.R` → `data/derived/{crc_species,abc_season_climate,abc_observed_stats,abc_pilot_table}.csv`;
  run log `logs/runs/16_abc_setup_pilot.log`. Full table not run.
- `website/methods.qmd`: spatial null paragraph and Viladomat et al. (2014) reference (checked on Crossref).

## 2026-12-11 17:41 America/Campo_Grande — full ABC table and fit

- `analysis/16_abc_setup.R`: `run_table = TRUE` → `data/derived/abc_table.rds`; log `logs/runs/16_abc_setup.log`.
- Added `analysis/17_abc_fit.R` → `data/derived/abc_{recovery,diagnose,posterior,importance,ppc}.csv`;
  log `logs/runs/17_abc_fit.log`. Added abcrf 2.0 to renv (needed by abc_fit).
- Opened comdynamite issues #270–#274 (availability, unequal visits, temporal incidence statistics, temporal null,
  trait SE).

## 2026-12-11 19:42 America/Campo_Grande — ABC on updated comdynamite; PPC with new simulations

- comdynamite updated in renv to 53af2d8 (issues #270–#274 implemented).
- `analysis/16_abc_setup.R`: hand-written availability step replaced by `observe_detection(availability, visits = c(3, 2, 2))`;
  adds held-out statistics → `data/derived/abc_observed_heldout.csv`, and saves the simulator → `abc_simulator.rds`.
  Table and fit rerun; `abc_ppc.csv` now holds the PPC with new simulations (it replaced the table-row PPC).

## 2026-12-11 21:37 America/Campo_Grande — ABC on all ponds and Marcos's visits; model choice

- comdynamite pinned in renv to the v0.18.0 release (b1f3a73).
- Archived the 12-core-pond versions: `archive/analysis/16_abc_setup_2026-12-11_core12ponds.R`,
  `archive/analysis/17_abc_fit_2026-12-11_core12ponds.R`.
- `analysis/16_abc_setup.R` rewritten (survey design per pond and season, visit-level observation, genus-level
  Elachistocleis, draw_trait_means, neutral mode); 16 and 17 rerun, overwriting their outputs in `data/derived/`.
- Added `analysis/18_abc_model_choice.R` → `data/derived/abc_table_{static,no_comp,neutral}.rds`,
  `abc_choice_{coverage,confusion,error,observed,pairwise}.csv`; log `logs/runs/18_abc_model_choice.log`.

## 2026-12-11 23:45 America/Campo_Grande — Reversible-fluctuation models (script 19)
- `analysis/16_abc_setup.R`: simulator gains two optional processes, off unless the scenario carries `fluct_sd` or `breed`; rerun, `abc_table.rds` byte-identical (MD5 6097d799…).
- Added `analysis/19_abc_reversible.R` → `data/derived/abc_table_rev_{full,fluct,skip}.rds`, `abc_rev_{coverage,recovery,posterior,ppc,choice}.csv`; log `logs/runs/19_abc_reversible.log`.

## 2026-12-11 23:55 America/Campo_Grande — Niche versus fitness models (script 20)
- `analysis/16_abc_setup.R`: simulator switches `flat_niche`, `equal_fitness`, `equal_comp` (neutral = all three); rerun, `abc_table.rds` byte-identical (MD5 6097d799…).
- Added `analysis/20_abc_niche_fitness.R` → `data/derived/abc_table_nf_{niche_only,fitness_only,neutral}.rds`, `abc_nf_{coverage,choice,confusion}.csv`; log `logs/runs/20_abc_niche_fitness.log`.

## 2026-12-12 00:50 America/Campo_Grande — step_availability from comdynamite; dormancy model
- `renv.lock`: comdynamite v0.18.0 → main 7688be2 (0.18.0.9000; PR #283, `observe_detection(step_availability)`).
- `analysis/16_abc_setup.R`: hand-made skip on `sim$history` replaced by `observe_detection(step_availability)` in `observe_survey()` (`breed` now travels in attr "obs"); optional `dormancy_control()` (germination, survival). Rerun; `abc_table.rds` byte-identical.
- Archived to `archive/data_derived/2026-12-12_history_workaround/`: `abc_table_rev_skip.rds`, `abc_table_nf_{niche_only,fitness_only,neutral}.rds`, `abc_rev_*.csv`, `abc_nf_*.csv` (made with the workaround). 19 and 20 rerun; new `abc_table_rev_dorm.rds`.

## 2026-12-13 17:40 America/Campo_Grande — Per-visit data of Carol (2018) and Leandro (2023-24) added
- Added to `data/raw/` (copied byte-identical from ~/Downloads, checksums appended to `SHA256SUMS`, read-only): `carol_2018/dados_coleta.xlsx` (Carol, one row per individual with visit date), `leandro_2023/species_CG.xlsx` (Leandro, counts per visit), and `carol_2018/email_carol_2026-12-13.pdf` (Carol's covering e-mail; git-ignored because it holds personal e-mail addresses; `.gitignore` gains `data/raw/carol_2018/email_*.pdf`).
- `analysis/01_build_data.R`: new outputs `data/derived/carol_visits.csv` and `leandro_visits.csv`; `leandro_2023/abundance.txt` no longer read; `data/derived/leandro_dated.csv` retired.
- `analysis/04_phenology_baseline.R` and `08_climate.R` read `leandro_visits.csv` (08 also `carol_visits.csv`) instead of `leandro_dated.csv`; 08 survey windows set to the real dates (2018: 22 Oct–21 Dec; 2023-24: 19 Sep–21 Mar). `11_figures.R` filter renamed to the new baseline label.
- `analysis/16_abc_setup.R`: observed 2018-19 and 2023-24 built from the visit tables (no longer from `pa_long` and `comdynamite::anurans$comm`); visit arrays for all seasons; statistics `vis_freq`/`vis_one` replaced by `vis_freq_18/21/23` and `vis_one_18/21/23`.
- Archived (git mv) to `archive/data_derived/2026-12-13_pooled_2018_2023_visits/`: `leandro_dated.csv` and the ABC model tables of 18–20 (`abc_table_{static,neutral,no_comp,rev_*,nf_*}.rds`), so the reruns do not resume from tables built with the old observation model; the previous `abc_table.rds` was copied there too.
