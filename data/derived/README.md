# Derived data

All files are written by `analysis/*.R` (the script number is given in the table); rerun the scripts rather than editing them.
Pond key everywhere is `marcos` (Marcos Severgnini's pond numbering, P01–P26).

| File | Script | Fields |
|---|---|---|
| `crosswalk.csv` | 01 | `marcos`, `carol`, `leandro` (NA = no pond within 300 m), `dist_carol_m`, `dist_leandro_m` (distance to nearest pond, m, even when unmatched), `n_seasons` (1–3) |
| `taxonomy.csv` | 01 | `dataset`, `original` name/code, harmonised `taxon` (`Elachistocleis_spp` pools the genus) |
| `pa_long.csv` | 01 | `marcos`, `taxon`, `pa` (0/1), `season` (`2018-19`, `2021-22_full` = all of Marcos's visits, `2023-24`). Zeros cover each survey's own species list; a missing taxon = not detected. 2023-24 comes from Leandro's per-visit counts (`species_CG.xlsx`) since 2026-12-13; it lost five P07 (= P18_cg) taxa that came only from a 2022-11-14 visit (gamma 27 → 25). |
| `marcos_draws.rds` | 01 | list of 999 matrices (19 ponds × 32 taxa, 0/1), each from 2 random visits per pond (seed 20261211) |
| `pond_covariates.csv` | 01 | IDs, `urb_2018`, `urb_2021`, `urb_2022`: % urban cover within 500 m (MapBiomas C9); pond environment from Leandro (one survey, 2023-24): `area` (m²), `prof` (depth, cm), `float_veg` (%), `hydroperiod` (permanente/temporaria), `fish` (yes/no), `mean_heat`, `mean_temp`, `tvariance_temporal` (landscape thermal metrics; units and sources undocumented in Leandro's files, to confirm). No NA. |
| `abund_long.csv` | 01 | `marcos`, `taxon`, `abund` (individuals), `season`: 2018-19 (Carol, Table S2, summed over 3 visits, marked individuals) and 2023-24 (Leandro, sum of his 2 visits from `species_CG.xlsx`; one record is a lower bound, see `leandro_visits.csv`). No counts exist for 2021-22. |
| `marcos_visits.csv` | 01 | `marcos`, `date`, `taxon`, `pa` (0/1): Marcos's per-visit detections, 22 Nov 2021 – 13 Apr 2022 (dates in the file; corrected 2026-12-11 from "Jul 2021–Jun 2022"). |
| `carol_visits.csv` | 01 | `carol`, `date`, `original`, `abund` (individuals on that visit), `taxon`, `marcos` (NA for Carol's ponds outside the crosswalk): Carol's 60 pond visits, 22 Oct – 21 Dec 2018, all 20 ponds. |
| `leandro_visits.csv` | 01 | `leandro`, `date`, `original`, `abund`, `count_source` (`species_CG` or `traits (measured individuals, lower bound)`), `taxon`, `marcos` (NA for P11_cg, P13_cg): Leandro's 40 pond visits (2 per pond, 19 Sep 2023 – 21 Mar 2024), all 20 ponds; a visit with no record is one row with `taxon` NA. Replaces `leandro_dated.csv` (archived). |
| `temporal_beta_draws.csv` | 02 | per `pair` × `marcos` × `draw`: `a` shared, `b` lost, `c` gained taxa; `S1`, `S2` richness; `D`, `B`, `C`; `beta_sim`, `beta_sne`. Pair 2018→2023 has only draw 1 (no Marcos data). |
| `temporal_beta_summary.csv` | 02 | median and 2.5/97.5% quantiles over draws per pair × pond × stat |
| `temporal_beta_overview.csv` | 02 | mean over ponds per draw, then median [95% interval]; `ponds` = all available or core (3 seasons) |
| `tbi_tests.csv` | 02 | TBI permutation test per pond × pair: `TBI_median`, `share_p05` (share of 199 draws with p < 0.05, uncorrected), `B_minus_C_p_median` (paired t-test of B vs C across ponds) |
| `spatial_beta_draws.csv` | 03 | per season × draw: `beta.SOR`, `beta.SIM`, `beta.SNE` (multi-site, 12 core ponds), `gamma`, `alpha` (mean richness) |
| `permanova_draws.csv`, `dispersion_draws.csv` | 03 | PERMANOVA (season, permutations within pond) and PERMDISP per draw (199 draws, 999 permutations) |
| `pcoa_scores_median_draw.csv` | 03 | PCoA scores of √Sørensen for the draw with median 2021-22 βSOR |
| `phenology_baseline_draws.csv` | 04 | `marcos`, `draw`, `D` between two disjoint random 2-visit samples of 2021-22, `D_early_late` (first 2 vs last 2 visits), `n_visits_pond`; 18 ponds with ≥ 4 visits |
| `phenology_baseline.csv` | 04 | per pond: baseline `D` by `type` (random, early vs late, and Leandro early vs late from dated records), `n_na` |
| `phenology_vs_between.csv` | 04 | per pair × pond: between-year `D`, `D_within` (random baseline), `excess`; per pair: share of ponds above baseline and sign-test p |
| `coverage_gamma.csv` | 05 | gamma Hill numbers (q = 0, 1, 2) of the 12 core ponds at common pond-incidence coverage `SC`; `lo`/`hi` = bootstrap 95% CI (2018-19, 2023-24) or 95% range over 199 draws (2021-22); `obs_coverage` |
| `coverage_alpha.csv` | 05 | per pond (Carol, Leandro): Hill numbers at common abundance coverage `SC`, sample size `n`, `S.obs`, observed coverage `SC(n)` |
| `coverage_betaC.csv` | 05 | `gamma_C`, `alpha_C`, `beta_C` = gamma/mean alpha at coverage `C`, raw Whittaker `beta_obs`; ponds with counts in both seasons |
| `ecopart_draws.csv`, `ecopart_summary.csv` | 06 | change in multi-site Whittaker's β between seasons, four components (extinction/colonization × homogenization/differentiation) and `Total change` (negative = homogenization); per draw and summarised; abundance-based (Baselga) rows for 2018→2023 |
| `ecopart_urban_summary.csv` | 06 | same within more and less urban core ponds (split at the median urban cover, 27.7%) |
| `ecopart_species.csv` | 06 | species-level contributions, 2018-19 → 2023-24, P/A and abundance; `ponds_2018`, `ponds_2023` |
| `khattar_draws.csv`, `khattar_summary.csv` | 06 | Khattar et al. partition of BDtotal into Space, Time and SPT for Total, Turnover and Nestedness: `share` of BDtotal, `avg_contribution` (per entry), and for Total a null (species shuffled among seasons within ponds, 99 per draw): `null_mean`, `ses`, `p_lower` |
| `trajectory_metrics_draws.csv`, `trajectory_metrics.csv`, `trajectory_summary.csv` | 07 | ecotraj metrics per pond (√Sørensen): segment lengths, `path`, `net_2018_2023`, `directionality`, `angle_deg` (NA = not applicable, zero-length segment), `straightness` = net/path; summary over draws incl. Spearman ρ with urban cover |
| `trajectory_pcoa.csv` | 07 | PCoA scores of the trajectory space for the figure draw |
| `climate_season.csv` | 08 | per season × metric (`rain_fill`, `tmax_mean`, `rh_mean`, `hot_days`): `value`, 1991–2020 `normal_mean`, `normal_sd`, `z`, `pct_rank`; `rain_source` (`chirps` or `nasapower`) |
| `climate_visits.csv` | 08 | per visit of the three surveys (crosswalk ponds): rain in the 30 days before (mm; CHIRPS per pond, or the NASA POWER city series) |
| `climate_ponds.csv` | 08 | only when CHIRPS is available. Per pair × pond: CHIRPS rain since 1 Sep in each season, `abs_rain_change`, `D` |
| `drivers_effects.csv`, `drivers_diagnostics.csv` | 10 | one beta-binomial GLMM per covariate: standardised slope (median, 95% CI, P > 0); per-fit R-hat, ESS, divergences |
| `species_change_size.csv` | 10 | per taxon: core ponds occupied 2018 and 2023, `occ_change`, median SVL (mm, Leandro), ecopart contributions |
| `model_D_*` | 09 | brms fit (`.rds`), fixed effects, diagnostics, expected D per pair, contrasts, fitted curves |
| `crc_species.csv` | 16 | snout–vent length (CRC, mm) per species from Leandro's measured individuals in Campo Grande: `n`, `crc_mean`, `crc_se` (SD/√n), `se_source` ("observed", or imputed as the median SE/mean of species with n ≥ 5 when n = 1), `in_pool` (species in the regional pool of `comdynamite::anurans`) |
| `abc_season_climate.csv` | 16 | per breeding season (`season_year` = Sep of year y to Apr of y+1, 1991–2023): city-mean CHIRPS v3 rain `rain` (mm), `n_days`, `z` against seasons 1991–2019 |
| `abc_observed_stats.csv` | 16 | observed ABC statistics (presence/absence; all ponds surveyed in each season, 12/18/20; Elachistocleis as one genus; Adenomera diptyx and Marcos's P10 left out): mean richness `S_*` and gamma `G_*` per season, mean Sørensen `D_*` per pair of seasons over the ponds shared by the pair, within-season baseline `D_base` (from 04's random 2+2 visit draws, 18 ponds), `vis_freq_18`, `vis_freq_21`, `vis_freq_23` (mean fraction of a pond's visits in which a recorded species was detected), `vis_one_*` (share of pond × species records from one visit only); per-visit records of all three surveys since 2026-12-13 (before, only 2021-22, as `vis_freq` and `vis_one`), `r_hydro` (mean Spearman ρ of richness vs hydrology), community mean CRC `crc_18`, `crc_21`, `crc_23` |
| `abc_table.rds` | 16 | full ABC reference table (10,000 simulations; `mc_abc_table`) |
| `abc_recovery.csv` | 17 | per parameter: `n` pseudo-observations, `r2`, `bias` and `width` (fractions of the prior range), `coverage` of 90% intervals and its SE |
| `abc_diagnose.csv` | 17 | per parameter: simulations with positive weight, `ess`, `khat`, statistics outside the table's central 99% |
| `abc_posterior.csv` | 17 | per parameter: posterior median `estimate`, 90% `low`/`high`, `mean`, recovery `r2`/`coverage`, `informative` (r2 ≥ 0.3), prior range from the table |
| `abc_importance.csv` | 17 | importance of each statistic for each parameter's forest |
| `abc_ppc.csv` | 17 | posterior predictive check per statistic with 500 new simulations from the posterior: observed, median, 5%/95%, two-sided `p`, `n` (draws with a defined value), `held_out` (TRUE for statistics not used in the fit) |
| `abc_observed_heldout.csv` | 16 | observed held-out statistics: `traj_dir` (mean directionality of the trajectories of the 12 ponds surveyed in all seasons, comdynamite::summary_stats) and `D_18_23_sd` (SD among ponds of Sørensen D 2018-19 → 2023-24) |
| `abc_simulator.rds` | 16 | list with `shared` inputs, `prior`, `simulate`, `summarise` (fitted statistics) and `summarise_ppc` (fitted + held-out), for re-simulation in 17; needs comdynamite attached |
| `abc_table_<model>.rds` | 18 | reference tables of the reduced models (`static`, `no_comp`, `neutral`; 10,000 simulations each) |
| `abc_choice_coverage.csv` | 18 | per model and statistic: `inside_99`, whether the observed value lies in the central 99% of that model's table |
| `abc_choice_confusion.csv` | 18 | out-of-bag confusion of the four-model choice (rows: true model; columns: chosen) |
| `abc_choice_error.csv` | 18 | out-of-bag error of the four-model choice |
| `abc_choice_observed.csv` | 18 | model chosen for the observation, its posterior probability, and the votes per model |
| `abc_choice_pairwise.csv` | 18 | each reduced model against full: out-of-bag error, chosen model, and its probability |
| `abc_table_rev_{full,fluct,skip,dorm}.rds` | 19 | reference tables (10,000 each) with fitted and held-out statistics; fluct adds `fluct_sd`, skip adds `breed`, dorm adds `germination` and `survival` |
| `abc_rev_coverage.csv` | 19 | per model and statistic: observed value, 5/50/95% quantiles of the table, `share_below` |
| `abc_rev_recovery.csv` | 19 | recovery (R², bias, coverage) of each parameter per model |
| `abc_rev_posterior.csv` | 19 | posterior (estimate, 90% interval) per model and parameter, with recovery R² |
| `abc_rev_ppc.csv` | 19 | posterior predictive check with new simulations per model; `held_out` marks traj_dir and D_18_23_sd |
| `abc_rev_choice.csv` | 19 | model choice among full, fluct, skip, dorm: OOB error, chosen model, probability, on fitted statistics and (exploratory) with held-out ones |
| `abc_table_nf_{niche_only,fitness_only,neutral}.rds` | 20 | reference tables (10,000 each, with `breed`); full is `abc_table_rev_skip.rds` |
| `abc_nf_coverage.csv` | 20 | per model and statistic: `inside_99`, observed value inside the central 99% of that model's table |
| `abc_nf_choice.csv` | 20 | niche/fitness model choice: contrast, statistic set, OOB error, chosen model, probability |
| `abc_nf_confusion.csv` | 20 | out-of-bag confusion matrices of each contrast (rows: true model) |
| `abc_pilot_table.csv` | 16 | pilot ABC table: one row per simulation, prior draws and simulated statistics (NA where core ponds were empty) |
| `spatial_null_urban.csv` | 15 | per `response` (D_2018_2023, path, rich_gain) × `method` (parametric, variogram, free): Spearman `rho_obs` with urban cover, 95% null interval `null_lo`, `null_hi`, two-sided `p`, `n_null` (999) |
| `spatial_null_urban_draws.csv` | 15 | null Spearman `rho` per `method` × `draw` × `response` |
| `synchrony_saovicente.csv` | 12 | São Vicente 2014–2017: `scale` (raw counts or deseasonalized log(x+1)), `window`, `n_months`, `n_species`, `metric` (VR, phi_Loreau, Gross), `observed`, cyclic-shift null `null_median`, `null_lo`, `null_hi` (95%), one-sided `p_greater`, `p_less` (9999 permutations); `community_stability` and `mean_species_stability` on the full raw row only (else NA) |
| `synchrony_saovicente_monthly.csv` | 12 | per month × species (16 species in ≥ 6 months): `ym`, `hyd_year` (Aug–Jul, starting year), `cal_month`, `n_nights` (effort, 2–3), `abund` (sum over nights, 5 ponds pooled), `anom` (log(x+1) minus the species' mean for that calendar month); July 2017 absent (not sampled, not filled) |
