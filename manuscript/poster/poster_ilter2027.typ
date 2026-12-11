// ILTER 2027 poster, A0 portrait (assumed; ILTER does not state a format).
// Compile from the compendium root:
//   quarto typst compile --root . manuscript/poster/poster_ilter2027.typ
// Figures come from analysis/13_poster_figures.R (figures/poster/*.png, 25 cm wide = one column).
// Placeholders in [brackets] must be filled before printing.

#let accent = rgb("#16365f")
#let soft   = rgb("#e6eef8")
#set page(width: 841mm, height: 1189mm, margin: (x: 30mm, top: 25mm, bottom: 25mm), fill: white)
#set text(font: ("Helvetica Neue", "Helvetica", "Arial"), size: 28pt, fill: rgb("#1a1a1a"), lang: "en")
#set par(justify: false, leading: 0.55em, spacing: 0.9em)

#let block-title(t) = block(width: 100%, fill: accent, inset: (x: 14pt, y: 10pt), radius: 6pt,
  text(fill: white, weight: "bold", size: 40pt, t))
#let section(t, body) = block(width: 100%, breakable: false, above: 0pt, below: 14mm)[
  #block-title(t)
  #v(6mm)
  #body
]
#let fig(path) = image("../../figures/poster/" + path, width: 100%)
#let logo(path, h) = image("logos/" + path, height: h)
#let placeholder(t, h) = rect(width: 100%, height: h, stroke: (dash: "dashed", paint: luma(150)), radius: 6pt,
  align(center + horizon, text(fill: luma(120), size: 26pt, t)))

// ---------------------------------------------------------------- Header
#grid(columns: (1fr, 190mm), column-gutter: 20mm, align: (left + top, right + horizon),
  [
    #text(size: 74pt, weight: "bold", fill: accent)[Temporal beta diversity of pond anurans in a Neotropical city across an extreme hot and dry El Niño season]
    #v(8mm)
    #text(size: 38pt)[Diogo B. Provete#super[1], Carolina C. Ganci#super[2], Marcos R. Severgnini#super[3], Leandro B. C. Menezes#super[4], Maurício Almeida-Gomes#super[1]]
    #v(3mm)
    #text(size: 28pt, fill: luma(80))[#super[1]Instituto de Biociências, Universidade Federal de Mato Grosso do Sul, Campo Grande, Brazil · #super[2]University of Massachusetts Dartmouth, USA · #super[3]Universidade Estadual de Mato Grosso do Sul, Brazil · #super[4]Universidade Federal de Goiás, Brazil \
 \[contact e-mail\] · Session 19, Ecology for cities]
  ],
  stack(dir: ttb, spacing: 8mm, logo("lsb_horizontal_en.png", 90mm), logo("ufms.png", 80mm)),
)
#v(10mm)
#block(width: 100%, fill: soft, inset: 18pt, radius: 8pt,
  text(size: 44pt, weight: "bold", fill: accent)[Urban pond frog communities changed between seasons little more than repeated sampling within one season, and the extreme 2023-24 El Niño did not produce the largest change.])
#v(10mm)

// ---------------------------------------------------------------- Body: three columns
#grid(columns: (1fr, 1fr, 1fr), column-gutter: 20mm,
  // ---------- Column 1
  [
    #section[Question][
      Urban ponds can sustain diverse anuran communities, but whether their composition changes directionally over time is rarely known for tropical cities. Here, we asked whether pond communities in Campo Grande, central Brazil, changed across three contrasting ENSO seasons more than repeated sampling within a single season would predict.
    ]
    #section[Design][
      #align(center, image("../../figures/poster/P1_design.png", width: 88%))
      #v(4mm)
      Three independent surveys sampled the same ponds in 2018-19 (weak El Niño), 2021-22 (La Niña), and 2023-24 (strong El Niño); 12 ponds were sampled in all three. Ponds were matched across surveys by coordinates, and urban cover within 500 m comes from MapBiomas (2022).
    ]
    #section[Climate context][
      #fig("P2_climate.png")
      #v(4mm)
      Rain from September to the last survey month was the lowest, and the mean maximum temperature the highest, of the 1991–2020 record in 2023-24 (CHIRPS v3 at each pond; NASA POWER).
    ]
  ],
  // ---------- Column 2
  [
    #section[Change vs a within-season baseline][
      #fig("P3_baseline.png")
      #v(4mm)
      The baseline is the Sørensen dissimilarity between two disjoint pairs of visits to the same pond in 2021-22, either at random or early versus late in the season. Composition changed beyond each pond's own baseline only between 2018-19 and 2021-22 (11 of 12 ponds, sign test p = 0.006). Later change was similar to what two samples of the same season produced.
    ]
    #section[Diversity and homogenization][
      #fig("P4_diversity.png")
      #v(4mm)
      Richness per pond increased at equal sample coverage (9 of 11 ponds; Chao et al. 2021), mostly through colonization by widespread species, whereas coverage-based beta diversity did not change (β#sub[C] = 1.94 in both seasons; Engel et al. 2021). Partitioning the change in spatial β (Tatsumi et al. 2021) showed that less urban ponds differentiated and then homogenized, while more urban ponds did not change.
    ]
    #section[References, data, and software][
      #set text(size: 22pt)
      Chao A, et al. (2021) Methods Ecol Evol 12:1926. Engel T, et al. (2021) Ecosphere 12:e03745. Severgnini MR, de Oliveira MM, Valério LM, Provete DB (2024) Ecol Evol 14:e70628. Tatsumi S, et al. (2021) Ecol Lett 24:1063. \[CITAR: codyn; variance ratio\]

      Rain: CHIRPS v3 (Google Earth Engine). Temperature and humidity: NASA POWER. Urban cover: MapBiomas. Map tiles © OpenStreetMap contributors. R with brms, iNEXT.3D, ecopart, and codyn.
    #v(2mm)
    #text(size: 22pt)[*Funding:* CNPq, CAPES, and FUNDECT \[grant numbers to confirm\].]
    #v(4mm)
    // CNPq, CAPES, and FUNDECT logo files were not found locally: drop official PNGs into logos/ and swap these placeholders.
    #grid(columns: (1fr, 1fr, 1fr), column-gutter: 8mm,
      placeholder("[CNPq]", 28mm), placeholder("[CAPES]", 28mm), placeholder("[FUNDECT]", 28mm))
    ]
  ],
  // ---------- Column 3
  [
    #section[What explains change?][
      #fig("P5_drivers.png")
      #v(4mm)
      One beta-binomial GLMM per pond attribute (brms; pond random intercept). Neither urban cover nor any other attribute explained temporal change; all 95% credible intervals overlapped zero.
    ]
    #section[A constant-protocol reference][
      #align(center, image("../../figures/poster/P6_synchrony.png", width: 90%))
      #v(4mm)
      In a nearby peri-urban community sampled monthly from 2014 to 2017 (Severgnini et al. 2024), species fluctuated together only through shared phenology. Once seasonality was removed, they varied independently (variance ratio = 1.04 against a cyclic-shift null), including during the strong 2015-16 El Niño.
    ]
    #section[Take-home][
      #set list(marker: text(fill: accent)[■], spacing: 0.8em)
      - Change between seasons was mostly within sampling noise.
      - The extreme 2023-24 season did not produce the largest compositional change.
      - Season, observer, and protocol are confounded, so we cannot attribute change to climate.
      - Thus, these urban pond communities seem to be resilient to a single extreme season, and within-season baselines are needed before interpreting temporal turnover in long-term monitoring.
    ]
    #grid(columns: (75mm, 1fr), column-gutter: 12mm, align: (left + horizon, left + horizon),
      image("../../figures/poster/qr_website.svg", width: 75mm),
      text(size: 24pt)[*Scan for* the animated trajectories, all figures, and the code. \
 #text(size: 20pt, fill: luma(80))[provetelab.org/ilter2027-urban-ponds]],
    )
  ],
)
