# Raw data (read-only)

Byte-identical copies made on 2026-12-11 (files sent on 2026-12-13 added that day); checksums in `SHA256SUMS`. Do not edit; originals stay in place.

| File | Source | Content |
|---|---|---|
| `carol_2018/presence_ausence.txt` | `Meus Artigos/Dados composição LTER Campo Grande/Dados anuros - Mestrado Carol Ganci/` | 20 ponds (P1–P20, Carol's numbering) × 20 taxa, 0/1, Oct–Dec 2018 (Ganci et al. 2021, Urban Ecosystems, doi:10.1007/s11252-021-01174-8). No NA. |
| `carol_2018/coord_utm.txt` | same folder | Pond, East, North; UTM 21S (WGS 84, EPSG:32721), metres. Header has a trailing tab. |
| `carol_2018/Supplementary_material_sugsDiogo.doc` | `Meus Artigos/[2021] Mestrado Carol Ganci/manuscrito/` (added 2026-12-11) | Supplementary material of Ganci et al. (2021). Table S2 = abundance (individuals) of 20 species in ponds P1–P20 (Carol's numbering), summed over the 3 visits, 835 individuals; parsed by `analysis/01_build_data.R` (needs macOS `textutil`). Its 0/1 pattern matches `presence_ausence.txt` in all 400 cells. Table S1 = pond area and land cover. |
| `carol_2018/dados_coleta.xlsx` | Sent by Carolina Ganci by e-mail on 2026-12-13 (added 2026-12-13) | Sheet `Dados brutos`, columns A–H, one row per individual: `meses` (calendar-month label, not the visit; 8 rows of pond 12 read "outubro_2015"…"outubro_2022" with date 2018-10-25, an Excel fill series), `poça` (1–20, Carol's numbering), `data` (date), `horario` (30-min survey slot), `especies` (lower-case binomial), `crc` (mm; 47 NA = not measured), `umidade_%`, `temperatura` (°C). 834 individuals, 60 pond visits (3 per pond), 22 Oct – 21 Dec 2018. Ponds 11 and 20 had all three visits on 17–21 Dec 2018 (Carol thinks they replaced dropped ponds). Union over visits equals `presence_ausence.txt`; counts equal Table S2 except pond 3 *R. diptycha* (1 here, 2 in S2). Columns I onward are empty formatting. |
| `carol_2018/email_carol_2026-12-13.pdf` | Carol's e-mail accompanying the file | Local only (git-ignored: personal e-mail addresses). Explains the December dates of ponds 11 and 20 ("épocas" in the text = ponds). |
| `marcos_2021/tabela_composiçao_doutorado.xlsx` | `Meus Artigos/Dados composição LTER Campo Grande/` | Sheet 1: one row per pond visit (`date`, `loc` = Marcos pond number, `help` = field assistant), 28 species codes, 0/1. Nov 2021–Dec 2022; only Jul 2021–Jun 2022 is used. Codes mapped in `data/derived/taxonomy.csv`. |
| `marcos_2021/Tabela_composição_doc_Marcos+Leandro.xlsx` | same folder | Summary composition table (not used for composition) and sheet `Informações da % de urb` with UTM 21S coordinates of Marcos's 19 ponds (P01–P26). |
| `leandro_2023/abundance.txt` | `Meus Artigos/2026-Leandro Cap 1/data/derived/cleaned/` (corrected 2026-11-20) | 40 ponds (20 `_cg` Campo Grande, 20 `_sjc` São José dos Campos) × 44 species, counts. **No longer read (2026-12-13)**: its `_cg` rows pool Leandro's 2023-24 visits with individuals from Nov 2021 – Mar 2023 (e.g. five P18_cg species seen only on 2022-11-14), and its counts are not the sum of the 2023-24 visits; what they count is not documented. Kept for provenance; `species_CG.xlsx` replaces it. |
| `leandro_2023/species_CG.xlsx` | Sent by Leandro Menezes, 2026-12-13 (added 2026-12-13) | Sheet 1, columns A–I: `ID_Marcos`, `ID_Leandro` (`Pxx_cg`; NA for Marcos's P10 = `shopping_CG`, outside Leandro's 20 ponds), `reference` (place name), `lon`, `lat` (WGS 84; equal to `ponds_coord.txt`), `date` (visit), `species`, `abundance` (individuals, ≥ 1), `ausencia_spp_2Visita` (date of a visit with no record: P08_cg 2024-02-23, shopping_CG 2024-03-09). 261 rows, 2 visits per pond, 19 Sep 2023 – 21 Mar 2024; 10 ponds had one visit in Sep–Oct 2023 and one in Feb–Mar 2024, 10 had both in Feb–Mar 2024. Known slips, fixed in `analysis/01_build_data.R`: "Leptodactylus_centralis" (P19_cg) = *Physalaemus centralis*; *Rhinella diptycha* measured at P14_cg on 2024-03-13 is missing. |
| `leandro_2023/environment.txt` | same | One survey date and pond environment per pond (area, depth, hydroperiod, fish, vegetation, urban heat and land-surface temperature metrics); used as pond covariates. |
| `leandro_2023/traits.txt` | `2026-Leandro Cap 1/data/derived/cleaned/` (added 2026-12-11) | One row per measured individual: `local`, `region`, `data` (date), `individuo`, `especie`, mass (g) and morphometrics (mm). Holds 2021-22 and 2023-24 dates. Only a subset of individuals was measured. Campo Grande rows: 185 of 590 individuals are dated Nov 2021 – Mar 2023 (not Leandro's 2023-24 season); 6 dated 2023-24 records fall outside his two visits (P06_cg 2023-10-30, P20_cg 2024-04-17). Used for CRC and to add a measured species missing from `species_CG.xlsx` on a visit date. |
| `leandro_2023/ponds_coord.txt` | same | lon, lat (WGS 84, EPSG:4326). |
| `leandro_2023/urban_cover_annual.csv` | `2026-Leandro Cap 1/data/derived/spatial/` | MapBiomas Collection 9 urban area (class 24) within 500 m, % per pond and year, 1985–2022 (Google Earth Engine). |

Pond IDs differ in each dataset; `data/derived/crosswalk.csv` links them by coordinates.

## climate/ (downloaded by `analysis/00_fetch_climate.R`, 2026-12-11; read-only)
- `nasapower_daily_campo_grande_1991_2024.csv`: NASA POWER daily (MERRA-2-based meteorology, ~0.5° × 0.625°) at the centroid of the 20 Campo Grande ponds (mean lon/lat of `leandro_2023/ponds_coord.txt`, WGS84: −54.616, −20.456), 1991-01-01 to 2024-06-30. Fields: `YYYYMMDD` (date), `T2M_MAX`, `T2M_MIN`, `T2M` (°C, 2 m), `PRECTOTCORR` (mm/day), `RH2M` (%), plus `LON`, `LAT`, `YEAR`, `MM`, `DD`, `DOY`. POWER nodata is −999; none present. 12,235 days, no NA.
- `chirps3_daily_ponds_1991_2024.csv`: CHIRPS v3 daily precipitation, Earth Engine asset `UCSB-CHC/CHIRPS/V3/DAILY_RNL` (0.05°, ~5.6 km; pentad totals partitioned into days with ERA5), value of the cell under each pond (`analysis/00_fetch_chirps3_gee.py`, EE project `leandrocgr`). Fields: `date`, `pond` (Leandro's ID, `Pxx_cg`), `pr` (mm/day; empty = NA, none present). 244,700 rows = 12,235 days × 20 ponds. Ponds in the same cell share values (within-season CV of pond totals 2–3%).
- `chirps3_parts/`: the same data as monthly checkpoint files (`YYYY-MM.csv`), kept so a rerun resumes.

## saovicente_2014_17/ (downloaded 2026-12-11 from FigShare; read-only)

Public data and code of Severgnini, de Oliveira, Valério & Provete (2024) *Ecology and Evolution* 14: e70628
(doi:10.1002/ece3.70628); dataset doi:10.6084/m9.figshare.24470161.v2 (all `.txt` and `.Rmd` files; MD5
matched FigShare's supplied checksums). Same files are in the authors' local folder
`Box/Meus Artigos/[2022] - artigo Marcos/Analise_final_figshare.zip`.

- Site: São Vicente Institute, peri-urban Campo Grande; 5 ponds (A–E, `siste_loc.txt`, WGS84 lon/lat),
  ~0.4 km from our pond P17_cg. Not part of the 2018/2021/2023 pond set.
- Design: monthly visual and acoustic encounter surveys, Aug 2014 – Aug 2017, 2 h per pond per month spread
  over 2–3 nights (1–3 ponds per night); 79 sampling nights; July 2017 not sampled.
- `spe_turn.txt`: counts per sampling night (`year`, `month`, `date` dd/mm/yyyy, then 28 species codes),
  **all 5 ponds pooled**; pond identity per night is not in the public data. No NA.
- `dados_r.txt`: per night richness, abundance and weather (temp °C, prec mm, hum %, phot = photoperiod, min).
- `comp_by_pond.txt`: totals per species × pond over the whole period; `spe_year.txt`: totals per calendar
  year with number of samples; `spe_comp_inext3d.txt`: per-month matrix; `tree_pibic.nex` not downloaded.
- Species codes follow the authors' abbreviations (e.g. `Lpod` = *Leptodactylus podicipinus*).
- Used by `analysis/12_synchrony_saovicente.R`.
