# Poster plan — ILTER 2027 (draft, 2026-12-11)

## Logistics (from www.ilter2027.com.ar, read 2026-12-11)

- Meeting: San Carlos de Bariloche, 8–12 March 2027. Every oral session has an associated poster session;
  poster sessions listed for Tue 9 and Wed 10 March, 17:00–18:30 (from the program page; confirm closer to date).
- Abstract: early bird until **15 Dec 2026**, regular until 31 Jan 2027; submission via sipan.inta.gob.ar/jornadas/.
- Session 19 (ecology for cities).
- **Poster size, orientation and template are not stated on the site.** Working assumption: A0 portrait
  (84.1 × 118.9 cm), printed. [CONFIRMAR com a organização antes de diagramar]

## Message (one sentence, top of the poster)

Urban pond frog communities in Campo Grande changed between seasons less than repeated sampling within one
season would suggest, and the extreme 2023-24 El Niño did not produce the largest change.

## Layout (A0 portrait, three columns)

| Block | Content | Figure |
|---|---|---|
| Header | Title, authors (Provete … Almeida-Gomes), affiliations, logos, QR code to compendium/SI | — |
| 1. Question | Do urban pond communities change directionally across contrasting ENSO seasons? Is the change larger than sampling noise? (≤ 60 words) | — |
| 2. Design | Map of 20 ponds coloured by urban cover, São Vicente reference site; timeline of the 3 surveys with ENSO phase and survey months | **P1 new**: map + timeline |
| 3. Climate context | 2023-24 hottest and driest season in 1991–2020 | **P2** = fig8 simplified |
| 4. Change vs baseline | Only 2018 → 2021 exceeds within-season baseline | **P3** = fig5 (key figure, largest) |
| 5. Diversity and homogenization | Richness up at equal coverage; beta_C unchanged; homogenization by colonization, concentrated in less urban ponds | **P4** = fig6 alpha panel + fig7 with urban split |
| 6. Urbanization and drivers | No pond attribute explains D | **P5 new**: coefficient plot of the 6 covariates (from drivers_effects.csv), D vs urban (fig4) as inset or dropped |
| 7. Stability reference | São Vicente 2014–17: species independent once phenology removed, including the 2015-16 El Niño | **P6** = fig9 panels B + C only |
| 8. Take-home + caveats | 3 bullets; confounding of season/observer/protocol stated explicitly | — |
| Footer | Data sources (CHIRPS v3, NASA POWER, MapBiomas), packages, key references, funding | — |

Out of the poster (SI via QR): fig1 (per-pond B/C), fig2 (multi-site beta), fig3 (trajectories), PPCs.

## Figure updates (to `analysis/11_figures.R` and `12_synchrony_saovicente.R`)

1. One poster theme for all figures: sans font, base size sized for A0 viewing at ~1.5 m (axis text ≥ 24 pt at
   print size), no captions inside images (captions go in the poster text), panel titles as short statements.
2. One season palette used everywhere (2018-19, 2021-22, 2023-24) and one fixed pair for extinction/colonization;
   validate for colour-vision deficiency.
3. Export at final print size (width in cm of the poster column) so fonts do not rescale; PDF (vector) + PNG 300 dpi
   into `figures/poster/`, keeping the current fig1–fig9 as working figures.
4. P1 (new): pond map (coordinates already in data/raw; urban cover from pond_covariates) + survey timeline.
   Needs a city outline or basemap: [DECIDIR fonte — limite municipal IBGE via geobr adds a dependency].
5. P4: add the less vs more urban split of ecopart (data/derived/ecopart_urban_summary.csv) instead of three pairs.
6. P5 (new): coefficient plot (median, 95% CrI) of the six standardized covariates.
7. P6: drop panel A of fig9, shorten labels ("Raw counts", "Phenology removed", and the three years).

## Status (2026-12-11)

Figures P1–P6 done in `figures/poster/` (PDF vector + PNG 300 dpi, 25 cm wide) by `analysis/13_poster_figures.R`,
assuming A0 portrait and a points-only map. P4 shows 2018 → 2021 and 2021 → 2023 only: the 2018 → 2023 urban split
has no interval (single surveys at both ends).

Update 16:50: poster laid out in Typst (`manuscript/poster/poster_ilter2027.typ` → PDF, one A0 page, 3 columns).
P1 now on an OpenStreetMap basemap. LSB and UFMS logos in the header. Website (Quarto, `website/` → `docs/`)
with the animated PCoA trajectories, all figures, and the script list; it is meant to be served from GitHub Pages
and reached by the QR code. Still open: CNPq, CAPES, and FUNDECT logo files; QR (needs the final URL);
affiliations and contact; `[CITAR: codyn; variance ratio]`.

## Open decisions for DBP

- Poster size and orientation; funding acknowledgement text and grant numbers.
- Middle-author order and affiliations.
- Which GitHub repository serves the website (the compendium has no remote).
- Whether D vs urban (fig4) stays as a panel or only the coefficient plot.
