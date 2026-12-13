# 11_figures.R
# ==============================================================================
# 🐸 Purpose: preliminary poster figures (ILTER 2027).
#   fig1_temporal_change_ponds : per-pond temporal Sørensen split into losses
#                                (B) and gains (C), core ponds ordered by urban cover
#   fig2_spatial_beta_seasons  : multi-site Sørensen, turnover and nestedness per season
#   fig3_trajectories          : community trajectories of the 12 core ponds
#                                (ecotraj; replaces the earlier PCoA fig3_pcoa_seasons)
#   fig4_D_vs_urban            : temporal D vs urban cover with model fit
#   fig5_baseline_vs_between   : within-season baseline vs between-year D
#   fig6_coverage              : gamma and alpha diversity at equal coverage
#   fig7_ecopart               : homogenization/differentiation by extinction and colonization
#   fig8_climate               : season weather as z-scores against 1991–2020
# Inputs : data/derived/*.csv written by 01-10
# NOTE   : the old fig3_pcoa_seasons.* files were moved to archive/figures/
# Outputs: figures/*.png (300 dpi) and *.pdf
# ==============================================================================

# ⚙️ Settings ----
# ==============================================================================
# Colours validated with the dataviz validator (all-pairs CVD ΔE >= 12.6);
# two are below 3:1 contrast on white, so every coloured mark is also labelled.
col_season <- c("2018-19" = "#f47230", "2021-22" = "#257de0", "2023-24" = "#00b894")
col_bc     <- c("Losses (B)" = "#ec4647", "Gains (C)" = "#257de0")
enso_lab   <- c("2018-19" = "2018-19\nweak El Niño", "2021-22" = "2021-22\nLa Niña", "2023-24" = "2023-24\nstrong El Niño")
enso_short <- c("2018-19" = "2018\nEl Niño", "2021-22" = "2021\nLa Niña", "2023-24" = "2023\nEl Niño")
pair_lab   <- c("2018-19 → 2021-22" = "El Niño → La Niña\n(2018 → 2021)",
                "2021-22 → 2023-24" = "La Niña → El Niño\n(2021 → 2023)",
                "2018-19 → 2023-24" = "El Niño → El Niño\n(2018 → 2023)")

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
  library(here)
})
stamp <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"), "|", ..., "\n")
out <- here("data", "derived")
fig <- here("figures")
theme_set(theme_minimal(base_size = 11) +
            theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
                  axis.line = element_line(colour = "grey60", linewidth = 0.3),
                  strip.text = element_text(face = "bold"), legend.position = "top"))
save_fig <- function(p, name, w, h) {
  ggsave(file.path(fig, paste0(name, ".png")), p, width = w, height = h, dpi = 300, bg = "white")
  ggsave(file.path(fig, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf)
}

crosswalk <- read_csv(file.path(out, "crosswalk.csv"), show_col_types = FALSE)
core <- crosswalk |> filter(n_seasons == 3) |> pull(marcos)
cov  <- read_csv(file.path(out, "pond_covariates.csv"), show_col_types = FALSE)

# 1. 📊 Per-pond losses and gains ----
# ==============================================================================
summ <- read_csv(file.path(out, "temporal_beta_summary.csv"), show_col_types = FALSE) |>
  filter(marcos %in% core) |>
  left_join(select(cov, marcos, urb_2022), by = "marcos") |>
  mutate(pond_lab = fct_reorder(sprintf("%s (%.0f%%)", marcos, urb_2022), urb_2022),
         pair = factor(pair, levels = names(pair_lab), labels = pair_lab))
bc <- summ |> filter(stat %in% c("B", "C")) |>
  mutate(component = factor(if_else(stat == "B", "Losses (B)", "Gains (C)"), levels = names(col_bc)))
dlines <- summ |> filter(stat == "D")
p1 <- ggplot(bc, aes(x = pond_lab, y = median, fill = component)) +
  geom_col(width = 0.7, colour = "white", linewidth = 0.5) +
  geom_errorbar(data = dlines, aes(x = pond_lab, ymin = lo, ymax = hi), inherit.aes = FALSE,
                width = 0, colour = "grey30", linewidth = 0.4) +
  scale_fill_manual(values = col_bc, name = NULL) +
  scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1), expand = expansion(c(0, 0.02))) +
  facet_wrap(~pair, nrow = 1) +
  coord_flip() +
  theme(panel.spacing.x = unit(1.2, "lines")) +
  labs(x = "Pond (urban cover within 500 m)", y = "Temporal Sørensen dissimilarity (D = B + C)",
       caption = "Bars: median over 999 effort-matched draws of the 2021-22 survey; whiskers: 95% interval of D.")
save_fig(p1, "fig1_temporal_change_ponds", 10, 4.5)

# 2. 📊 Multi-site beta per season ----
# ==============================================================================
sp <- read_csv(file.path(out, "spatial_beta_draws.csv"), show_col_types = FALSE) |>
  pivot_longer(c(beta.SOR, beta.SIM, beta.SNE), names_to = "component") |>
  group_by(season, component) |>
  summarise(median = median(value), lo = quantile(value, .025), hi = quantile(value, .975), .groups = "drop") |>
  mutate(component = factor(component, levels = c("beta.SOR", "beta.SIM", "beta.SNE"),
                            labels = c("Total (βSOR)", "Turnover (βSIM)", "Nestedness (βSNE)")))
p2 <- ggplot(sp, aes(x = season, y = median, colour = season)) +
  geom_pointrange(aes(ymin = lo, ymax = hi), size = 0.6, linewidth = 0.8) +
  geom_text(aes(label = sprintf("%.2f", median)), nudge_x = 0.3, size = 3.2, colour = "grey20") +
  scale_colour_manual(values = col_season, guide = "none") +
  scale_x_discrete(labels = enso_lab) +
  facet_wrap(~component, nrow = 1) +
  labs(x = NULL, y = "Multi-site dissimilarity (12 ponds)",
       caption = "2021-22: median and 95% interval over 999 effort-matched draws; other seasons are single surveys.")
save_fig(p2, "fig2_spatial_beta_seasons", 9, 3.8)

# 3. 🧭 Community trajectories (ecotraj) ----
# ==============================================================================
tj <- read_csv(file.path(out, "trajectory_pcoa.csv"), show_col_types = FALSE) |> arrange(marcos, season)
tm <- read_csv(file.path(out, "trajectory_summary.csv"), show_col_types = FALSE)
st <- tm |> filter(metric == "straightness")
p3 <- ggplot(tj, aes(PCo1, PCo2)) +
  geom_path(aes(group = marcos), colour = "grey55", linewidth = 0.35,
            arrow = arrow(length = unit(0.18, "cm"), type = "closed")) +
  geom_point(aes(colour = season, shape = season), size = 2.6) +
  scale_colour_manual(values = col_season, labels = enso_lab, name = NULL) +
  scale_shape_manual(values = c(16, 17, 15), labels = enso_lab, name = NULL) +
  coord_equal() +
  theme(legend.key.height = unit(1.6, "lines"), plot.caption = element_text(hjust = 0)) +
  labs(x = sprintf("PCo1 (%.1f%%)", tj$var1[1]), y = sprintf("PCo2 (%.1f%%)", tj$var2[1]),
       caption = sprintf(paste0("Trajectories of 12 ponds in √Sørensen space (arrows: 2018 → 2021 → 2023).\n",
                                "Net change / path length = %.2f [%.2f–%.2f]: most ponds move away in 2021-22 and partly return.\n",
                                "2021-22 = effort-matched draw %d."), st$median, st$lo, st$hi, tj$draw[1]))
save_fig(p3, "fig3_trajectories", 5.8, 5.6)

# 4. 📈 D vs urban cover with model fit ----
# ==============================================================================
curves <- read_csv(file.path(out, "model_D_curves.csv"), show_col_types = FALSE) |>
  mutate(pair = factor(pair, levels = names(pair_lab), labels = pair_lab))
dpts <- dlines
p4 <- ggplot(curves, aes(urb_2022, D_median)) +
  geom_ribbon(aes(ymin = D_lo, ymax = D_hi), fill = "grey85") +
  geom_line(linewidth = 0.8, colour = "grey20") +
  geom_pointrange(data = dpts, aes(x = urb_2022, y = median, ymin = lo, ymax = hi),
                  colour = "#257de0", size = 0.35, linewidth = 0.4) +
  facet_wrap(~pair, nrow = 1) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "Urban cover within 500 m (%, MapBiomas 2022)", y = "Temporal Sørensen dissimilarity (D)",
       caption = "Line and band: posterior median and 95% interval of a beta-binomial GLMM (pond random intercept); points: ponds.")
save_fig(p4, "fig4_D_vs_urban", 9, 3.6)
# 5. 📏 Within-season baseline vs between-year change ----
# ==============================================================================
base <- read_csv(file.path(out, "phenology_baseline.csv"), show_col_types = FALSE) |>
  filter(type != "2023-24 early vs late visit") |>   # one visit vs one visit, not comparable with 2+2; reported in text only
  transmute(group = recode(type, "2021-22 random 2+2 visits" = "Same season,\nrandom visits",
                           "2021-22 first 2 vs last 2 visits" = "Same season,\nearly vs late"),
            marcos, D, kind = "Within 2021-22 (baseline)")
betw <- read_csv(file.path(out, "temporal_beta_draws.csv"), show_col_types = FALSE) |>
  group_by(pair, marcos) |> summarise(D = median(D), .groups = "drop") |>
  transmute(group = recode(pair, !!!pair_lab), marcos, D, kind = "Between years")
bb <- bind_rows(base, betw) |>
  mutate(group = factor(group, levels = c("Same season,\nrandom visits", "Same season,\nearly vs late", unname(pair_lab))))
p5 <- ggplot(bb, aes(group, D)) +
  geom_boxplot(aes(fill = kind), width = 0.55, outlier.shape = NA, colour = "grey30", linewidth = 0.3) +
  geom_jitter(width = 0.12, height = 0, size = 1.3, colour = "grey25", alpha = 0.7) +
  scale_fill_manual(values = c("Within 2021-22 (baseline)" = "grey85", "Between years" = "#9cc6f2"), name = NULL,
                    breaks = c("Within 2021-22 (baseline)", "Between years")) +
  scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) +
  theme(plot.caption = element_text(hjust = 0)) +
  labs(x = NULL, y = "Sørensen dissimilarity of a pond (D)",
       caption = paste0("Baseline: two disjoint 2-visit samples of the same pond in 2021-22 (18 ponds).\n",
                        "Between years: median over effort-matched draws; points are ponds."))
save_fig(p5, "fig5_baseline_vs_between", 8, 4.2)

# 6. 🌐 Diversity at equal sample coverage ----
# ==============================================================================
g <- read_csv(file.path(out, "coverage_gamma.csv"), show_col_types = FALSE) |>
  mutate(q = factor(paste0("q = ", q)))
p6a <- ggplot(g, aes(season, qTD, colour = season, shape = season)) +
  geom_pointrange(aes(ymin = lo, ymax = hi), size = 0.5, linewidth = 0.7) +
  scale_colour_manual(values = col_season, guide = "none") +
  scale_shape_manual(values = c(16, 17, 15), guide = "none") +
  scale_x_discrete(labels = enso_short) +
  facet_wrap(~q, nrow = 1) +
  labs(x = NULL, y = "Hill number (12 ponds pooled)",
       title = sprintf("Gamma diversity at %.0f%% pond-incidence coverage", 100 * g$SC[1]))
a <- read_csv(file.path(out, "coverage_alpha.csv"), show_col_types = FALSE) |> filter(q == 0)
a_pair <- a |> select(season, marcos, qTD) |> group_by(marcos) |> filter(n() == 2) |> ungroup()
p6b <- ggplot(a_pair, aes(season, qTD, group = marcos)) +
  geom_line(colour = "grey60", linewidth = 0.4) +
  geom_point(aes(colour = season, shape = season), size = 2.2) +
  scale_colour_manual(values = col_season, guide = "none") +
  scale_shape_manual(values = c(16, 15), guide = "none") +
  scale_x_discrete(labels = enso_short) +
  labs(x = NULL, y = "Species richness per pond",
       title = sprintf("Per pond, %.0f%% coverage", 100 * a$SC[1]))
p6 <- p6a + p6b + plot_layout(widths = c(3, 1.3)) +
  plot_annotation(caption = paste0("Left: incidence-based (ponds as sampling units), 2021-22 interval over effort-matched draws.\n",
                                   "Right: abundance-based, the two surveys with counts; lines join the same pond."),
                  theme = theme(plot.caption = element_text(hjust = 0)))
save_fig(p6, "fig6_coverage", 10, 4)

# 7. 🔀 Homogenization and differentiation (ecopart) ----
# ==============================================================================
ep <- read_csv(file.path(out, "ecopart_summary.csv"), show_col_types = FALSE) |>
  filter(pair %in% names(pair_lab)) |>
  mutate(pair = factor(pair, levels = names(pair_lab), labels = pair_lab))
ep4 <- ep |> filter(component != "Total change") |>
  separate(component, c("process", "direction"), sep = " ") |>
  mutate(process = factor(process, levels = c("Extinction", "Colonization")),
         direction = str_to_sentence(direction))
tot <- ep |> filter(component == "Total change")
p7 <- ggplot(ep4, aes(direction, median, fill = process)) +
  geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.3) +
  geom_col(position = position_dodge(0.75), width = 0.7, colour = "white", linewidth = 0.4) +
  geom_errorbar(aes(ymin = lo, ymax = hi), position = position_dodge(0.75), width = 0, colour = "grey30") +
  geom_text(data = tot, aes(x = 1.5, y = 1.35, label = sprintf("Net change in β: %+.2f", median)),
            inherit.aes = FALSE, size = 3.2, colour = "grey20") +
  scale_fill_manual(values = c(Extinction = "#ec4647", Colonization = "#257de0"), name = NULL) +
  facet_wrap(~pair, nrow = 1) +
  labs(x = NULL, y = "Contribution to change in\nWhittaker's β (12 ponds)",
       caption = "Negative = homogenization, positive = differentiation (Tatsumi et al. 2021). 2021-22: median and 95% interval over draws.") +
  theme(plot.caption = element_text(hjust = 0))
save_fig(p7, "fig7_ecopart", 9, 4)

# 8. 🌦️ Season weather vs 1991–2020 ----
# ==============================================================================
if (file.exists(file.path(out, "climate_season.csv"))) {
  cl <- read_csv(file.path(out, "climate_season.csv"), show_col_types = FALSE)
  rain_src <- if (cl$rain_source[1] == "chirps") "CHIRPS v3 (DAILY_RNL) mean of 20 ponds" else "NASA POWER"
  cl <- cl |>
    mutate(metric = recode(metric, rain_fill = "Rain, Sep to last\nsurvey month", tmax_mean = "Mean Tmax\n(survey window)",
                           rh_mean = "Mean RH\n(survey window)", hot_days = "Hot days\n(> P90 Tmax)"))
  p8 <- ggplot(cl, aes(z, metric, colour = season, shape = season)) +
    annotate("rect", xmin = -1, xmax = 1, ymin = -Inf, ymax = Inf, fill = "grey93") +
    geom_vline(xintercept = 0, colour = "grey50", linewidth = 0.3) +
    geom_point(size = 3, position = position_dodge(0.5)) +
    scale_colour_manual(values = col_season, labels = enso_lab, name = NULL) +
    scale_shape_manual(values = c(16, 17, 15), labels = enso_lab, name = NULL) +
    theme(legend.key.height = unit(1.6, "lines"), plot.caption = element_text(hjust = 0),
          panel.grid.major.x = element_line(colour = "grey92")) +
    labs(x = "Anomaly (z-score vs the same calendar window, 1991–2020)", y = NULL,
         caption = paste0("Temperature and RH: NASA POWER (MERRA-2), Campo Grande.\nRain: ", rain_src, ". Grey band: ±1 SD."))
  save_fig(p8, "fig8_climate", 7.5, 4.2)
}
stamp("✅ Figures written to", fig)
